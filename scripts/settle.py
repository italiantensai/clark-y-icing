"""Continue each adaptive-CFL pilot at one fixed CFL, preserving its parent run."""
from pathlib import Path
import argparse
import fcntl
import hashlib
import json
import re
import shutil
import study

ROOT = Path(__file__).resolve().parents[1]


def settle(name, iterations=600, cfl=5.0):
    if iterations < 100 or cfl <= 0:
        raise ValueError("At least 100 iterations and a positive CFL are required")
    parent = ROOT / "runs" / name
    target = ROOT / "runs" / f"settled_{name}"
    target.mkdir(parents=True, exist_ok=True)
    with (target / ".lock").open("w") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        files = ("config.cfg", "mesh.su2", "restart_flow.csv", "history.csv")
        parent_hashes = {f: hashlib.sha256((parent / f).read_bytes()).hexdigest() for f in files}
        metadata = json.loads((parent / "metadata.json").read_text())
        receipt_path = parent / "execution.json"
        if receipt_path.exists():
            receipt = json.loads(receipt_path.read_text())
            for group in ("inputs", "outputs"):
                for filename, expected in receipt[group].items():
                    if hashlib.sha256((parent / filename).read_bytes()).hexdigest() != expected:
                        raise ValueError(f"Parent run provenance mismatch: {filename}")
        elif "preparation_fingerprint" in metadata:
            raise ValueError("Complete the parent solver run before continuing it")
        config = (parent / "config.cfg").read_text()
        changes = {"RESTART_SOL": "YES", "CFL_ADAPT": "NO", "CFL_NUMBER": str(cfl),
                   "ITER": str(iterations)}
        for key, value in changes.items():
            config, count = re.subn(rf"^{key}=.*$", f"{key}= {value}", config, flags=re.MULTILINE)
            if count != 1:
                raise ValueError(f"Expected exactly one {key} setting")
        config += "\nREAD_BINARY_RESTART= NO\nSOLUTION_FILENAME= seed_flow\n"
        # The solver reads seed_flow but writes restart_flow; the input stays immutable.
        shutil.copyfile(parent / "mesh.su2", target / "mesh.su2")
        shutil.copyfile(parent / "restart_flow.csv", target / "seed_flow.csv")
        (target / "config.cfg").write_text(config)
        metadata.update(continuation={"parent_case": name, "parent_sha256": parent_hashes,
                                     "fixed_cfl": cfl, "maximum_iterations": iterations},
                        status="fixed-CFL continuation prepared; convergence unchecked")
        # A new receipt is mandatory even for legacy parent runs.
        metadata["preparation_fingerprint"] = hashlib.sha256(config.encode() +
            json.dumps(parent_hashes, sort_keys=True).encode()).hexdigest()
        metadata["prepared_input_hashes"] = {
            f: hashlib.sha256((target / f).read_bytes()).hexdigest()
            for f in ("config.cfg", "mesh.su2", "seed_flow.csv")}
        (target / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
        study.solve(f"settled_{name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=list(study.settings()["cases"]), required=True)
    parser.add_argument("--iterations", type=int, default=600)
    parser.add_argument("--cfl", type=float, default=5.0)
    args = parser.parse_args()
    settle(args.case, args.iterations, args.cfl)
