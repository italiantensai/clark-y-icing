"""Create project-local tools. Ubuntu dependencies are extracted without root."""
from pathlib import Path
import hashlib
import os
import subprocess
import sys
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[1]


def download(url, target, expected):
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists():
        target.write_bytes(urllib.request.urlopen(url, timeout=180).read())
    if hashlib.sha256(target.read_bytes()).hexdigest() != expected:
        raise RuntimeError(f"Checksum mismatch: {target}; do not execute this download")


def main():
    env = ROOT / ".venv"
    python = env / "bin/python"
    if not (env / "bin/pip").is_file():
        r = subprocess.run([sys.executable, "-m", "venv", str(env)], capture_output=True)
        if r.returncode:
            helper = ROOT / ".tools/virtualenv.pyz"
            download("https://bootstrap.pypa.io/virtualenv.pyz", helper,
                     "e8da0c57cbfad27446e5f7b6c6304d2ca1612bd556a2cec4792881e3db00dbdd")
            subprocess.run([sys.executable, str(helper), str(env)], check=True)
    subprocess.run([str(python), "-m", "pip", "install", "-r", str(ROOT / "requirements-lock.txt")], check=True)
    library = ROOT / ".tools/libs/usr/lib/x86_64-linux-gnu"
    local_env = dict(os.environ, LD_LIBRARY_PATH=str(library) + ":" + os.environ.get("LD_LIBRARY_PATH", ""))
    check = subprocess.run([str(python), "-c", "import gmsh"], env=local_env, capture_output=True)
    if check.returncode:
        packages = ROOT / ".tools/deb"
        packages.mkdir(parents=True, exist_ok=True)
        subprocess.run(["apt-get", "download", "libglu1-mesa", "libopengl0", "libxft2", "libgomp1"],
                       cwd=packages, check=True)
        for package in packages.glob("*.deb"):
            subprocess.run(["dpkg-deb", "-x", str(package), str(ROOT / ".tools/libs")], check=True)
        subprocess.run([str(python), "-c", "import gmsh"], env=local_env, check=True)
    binary = ROOT / ".tools/su2/bin/SU2_CFD"
    if not binary.exists():
        archive = ROOT / ".tools/downloads/SU2_v8.6.0_linux64-omp.zip"
        download("https://github.com/su2code/SU2/releases/download/v8.6.0/SU2_v8.6.0_linux64-omp.zip", archive,
                 "b306dcb7e76caec54e376542916aae14a32abd6c2f6fa8b871ec10ffe80b41ac")
        with zipfile.ZipFile(archive) as z:
            target = ROOT / ".tools/su2"
            for name in z.namelist():
                if not (target / name).resolve().is_relative_to(target.resolve()):
                    raise RuntimeError("Unsafe archive path")
            z.extractall(target)
    binary.chmod(binary.stat().st_mode | 0o111)
    subprocess.run([str(binary), "--help"], stdout=subprocess.DEVNULL, check=True)
    print("Ready. In bash: source scripts/env.sh")


if __name__ == "__main__":
    main()
