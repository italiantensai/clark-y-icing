"""Analyze SU2 pilot outputs; a successful process exit is not convergence."""
from pathlib import Path
import csv
import hashlib
import json
import math
import sys
import numpy as np
from scipy.spatial import cKDTree
import meshio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from geometry import signed_area, source_points


def wall_polygon(path):
    lines = path.read_text().splitlines()
    points, edges = None, None
    for i, line in enumerate(lines):
        if line.startswith("NPOIN="):
            n = int(line.split("=")[1].split()[0])
            points = np.array([list(map(float, s.split()[:2])) for s in lines[i+1:i+1+n]])
        if line.startswith("MARKER_TAG=") and line.split("=")[1].strip() == "airfoil":
            n = int(lines[i+1].split("=")[1])
            edges = [list(map(int, s.split()[1:3])) for s in lines[i+2:i+2+n]]
    if points is None or edges is None:
        raise ValueError("Airfoil boundary missing")
    adjacency = {}
    for a, b in edges:
        adjacency.setdefault(a, []).append(b)
        adjacency.setdefault(b, []).append(a)
    if any(len(v) != 2 for v in adjacency.values()):
        raise ValueError("Airfoil is not one closed boundary")
    start = min(adjacency)
    ids, previous, current = [start], start, adjacency[start][0]
    while current != start:
        if current in ids:
            raise ValueError("Repeated boundary vertex")
        ids.append(current)
        nxt = adjacency[current]
        previous, current = current, nxt[0] if nxt[0] != previous else nxt[1]
    if len(ids) != len(adjacency):
        raise ValueError("Disconnected boundary")
    p = points[ids]
    return p if signed_area(p) > 0 else p[::-1]


def case_result(name, c):
    run = ROOT / "runs" / name
    metadata = json.loads((run / "metadata.json").read_text())
    recorded = metadata["settings"]
    for key in ("chord_m", "density_kg_m3", "speed_m_s", "alpha_deg", "viscosity_Pa_s"):
        if recorded[key] != c[key]:
            raise ValueError(f"{name}: saved {key} differs from current conditions")
    receipt_path = run / "execution.json"
    if receipt_path.exists():
        receipt = json.loads(receipt_path.read_text())
        for group in ("inputs", "outputs"):
            for filename, expected in receipt[group].items():
                path = run / filename
                if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
                    raise ValueError(f"{name}: saved output provenance mismatch: {filename}")
    elif "preparation_fingerprint" in metadata:
        raise ValueError(f"{name}: completed execution receipt missing; run the solver first")
    m = meshio.read(run / "flow.vtk")
    p = wall_polygon(run / "mesh.su2")
    distance, indices = cKDTree(m.points[:, :2]).query(p)
    # SU2's legacy ASCII VTK writer emits six decimals in scientific notation
    # (seven significant digits), even when POINTS is declared as double.
    steps = np.zeros_like(p)
    nonzero = p != 0
    steps[nonzero] = 10. ** (np.floor(np.log10(np.abs(p[nonzero]))) - 6)
    rounding_tolerance = np.maximum(0.51 * np.linalg.norm(steps, axis=1), 1e-12 * c["chord_m"])
    mapping_tolerance = float(np.max(rounding_tolerance))
    if np.any(distance > rounding_tolerance) or len(np.unique(indices)) != len(indices):
        raise ValueError("Surface output and input mesh do not match")
    cp = np.asarray(m.point_data["Pressure_Coefficient"])[indices].reshape(-1)
    if not np.all(np.isfinite(cp)):
        raise ValueError("Nonfinite surface pressure coefficient")
    p /= c["chord_m"]
    dp = np.roll(p, -1, axis=0) - p
    mean_cp = (cp + np.roll(cp, -1)) / 2
    fx, fy = -np.sum(mean_cp * dp[:, 1]), np.sum(mean_cp * dp[:, 0])
    alpha = math.radians(c["alpha_deg"])
    with (run / "history.csv").open() as f:
        reader = csv.DictReader(f, skipinitialspace=True)
        history = [{k.strip(' "'): float(v) for k, v in row.items()} for row in reader]
    last, tail = history[-1], history[-100:]
    cl_range = max(r["CL"] for r in tail) - min(r["CL"] for r in tail)
    cd_range = max(r["CD"] for r in tail) - min(r["CD"] for r in tail)
    residuals = {k: v for k, v in last.items() if k.startswith("rms[")}
    yplus = np.asarray(m.point_data["Y_Plus"])[indices]
    accepted = (len(tail) == 100 and last["rms[P]"] <= -9 and
                last["rms[U]"] <= -8 and last["rms[V]"] <= -8 and
                cl_range < 1e-3 and cd_range < 1e-4 and float(np.max(yplus)) < 2.)
    np.savetxt(ROOT / f"results/surface_{name}.csv", np.c_[p, cp], delimiter=",",
               header="x_c,y_c,Cp", comments="")
    summary = {
        "status": "pilot checks passed; grid convergence and experiment validation still required" if accepted
                  else "pilot checks NOT passed; do not use as a converged comparison",
        "pilot_checks_passed": accepted, "iterations": int(last["Inner_Iter"] + 1),
        "cl_total_SU2": last["CL"], "cd_total_SU2": last["CD"],
        "cl_pressure_polygon": float(fy * math.cos(alpha) - fx * math.sin(alpha)),
        "cd_pressure_polygon": float(fx * math.cos(alpha) + fy * math.sin(alpha)),
        "cl_range_last_100": cl_range, "cd_range_last_100": cd_range,
        "maximum_wall_yplus": float(np.max(yplus)), "residuals": residuals,
        "output_coordinate_type": str(m.points.dtype),
        "maximum_surface_mapping_distance_m": float(np.max(distance)),
        "surface_mapping_tolerance_m": mapping_tolerance,
        "execution_receipt_present": receipt_path.exists(),
        "mesh": json.loads((run / "metadata.json").read_text()),
        "input_sha256": {f: hashlib.sha256((run / f).read_bytes()).hexdigest()
                         for f in ("config.cfg", "mesh.su2")},
    }
    return summary, m, p, cp, history


def main():
    c = json.loads((ROOT / "config/study.json").read_text())
    names = [name for name in c["cases"] if (ROOT / f"runs/{name}/flow.vtk").is_file()]
    if not names:
        raise ValueError("No completed solver output")
    results = {n: case_result(n, c) for n in names}
    summary = {n: r[0] for n, r in results.items()}
    (ROOT / "results/pilot_conditions.toml").write_text(
        f"alpha_deg = {c['alpha_deg']}\nchord_m = {c['chord_m']}\nspeed_m_s = {c['speed_m_s']}\n")
    (ROOT / "results/pilot_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    nrows = (len(names) + 1) // 2
    fig, axes = plt.subplots(nrows, 2, figsize=(12, 3.7*nrows), squeeze=False)
    up, lo = source_points()
    for ax, name in zip(axes.flat, names):
        _, _, p, cp, _ = results[name]
        mid = (np.interp(p[:, 0], up[:, 0], up[:, 1]) + np.interp(p[:, 0], lo[:, 0], lo[:, 1])) / 2
        for mask, label in ((p[:, 1] >= mid, "upper"), (p[:, 1] < mid, "lower")):
            order = np.argsort(p[mask, 0])
            ax.plot(p[mask, 0][order], cp[mask][order], label=label, lw=1.1)
        tag = "screened pilot" if summary[name]["pilot_checks_passed"] else "unconverged pilot"
        ax.set(xlabel="x/c", ylabel="Cp", title=f"{name}: pressure ({tag})")
        ax.invert_yaxis()
        ax.legend(fontsize=8)
    for ax in list(axes.flat)[len(names):]:
        ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(ROOT / "results/pilot_pressure.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(nrows, 2, figsize=(12, 3.7*nrows), squeeze=False)
    for ax, name in zip(axes.flat, names):
        _, m, p, _, _ = results[name]
        pts = m.points[:, :2] / c["chord_m"]
        triangles = []
        for cell in m.cells:
            if cell.type == "triangle":
                triangles.append(cell.data)
            elif cell.type == "quad":
                triangles.extend([cell.data[:, [0, 1, 2]], cell.data[:, [0, 2, 3]]])
        tri = mtri.Triangulation(pts[:, 0], pts[:, 1], np.vstack(triangles))
        velocity = np.asarray(m.point_data["Velocity"])
        # INITIAL_VALUES exports velocity divided by the initial freestream speed.
        speed = np.linalg.norm(velocity[:, :2], axis=1)
        h = ax.tripcolor(tri, speed, shading="gouraud", vmin=0., vmax=1.8, cmap="viridis", rasterized=True)
        ax.fill(p[:, 0], p[:, 1], color="black")
        tag = "screened pilot" if summary[name]["pilot_checks_passed"] else "unconverged pilot"
        ax.set(xlim=(-.12, 1.35), ylim=(-.22, .32), xlabel="x/c", ylabel="y/c",
               title=f"{name}: speed / Uinf ({tag})", aspect="equal")
        fig.colorbar(h, ax=ax, label="|u|/Uinf", shrink=.75)
    for ax in list(axes.flat)[len(names):]:
        ax.set_visible(False)
    fig.tight_layout()
    fig.savefig(ROOT / "results/pilot_flow.png", dpi=160)
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    for name in names:
        hist = results[name][4]
        axes[0].plot([h["Inner_Iter"] for h in hist], [h["CL"] for h in hist], label=name)
        axes[1].plot([h["Inner_Iter"] for h in hist], [h["rms[P]"] for h in hist], label=name)
    axes[0].set(xlabel="Iteration", ylabel="CL (total)", title="Force history")
    axes[1].set(xlabel="Iteration", ylabel="log10 RMS pressure residual", title="Residual history")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ROOT / "results/pilot_convergence.png", dpi=160)
    plt.close(fig)
    for name in names:
        print(name, json.dumps({k: summary[name][k] for k in
              ("pilot_checks_passed", "cl_total_SU2", "cd_total_SU2", "maximum_wall_yplus")}))


if __name__ == "__main__":
    main()
