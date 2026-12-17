"""Prepare, solve and inspect a reproducible low-speed Clark Y pilot study."""
from pathlib import Path
import argparse
import csv
import json
import math
import os
import subprocess
import sys
import hashlib
import fcntl
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
from geometry import make_geometry, signed_area


def settings():
    return json.loads((ROOT / "config/study.json").read_text())


def geometries():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    c = settings()
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.3))
    metadata = {}
    for name, center in c["cases"].items():
        up, lo, m = make_geometry(center, c["ice_added_area_c2"], c["ice_halfwidth_arc_c"])
        metadata[name] = m
        for ax in axes:
            line, = ax.plot(up[:, 0], up[:, 1], label=name, lw=1.8,
                            color="black" if center is None else None,
                            zorder=5 if center is None else 2)
            ax.plot(lo[:, 0], lo[:, 1], color=line.get_color(), lw=1,
                    zorder=5 if center is None else 2)
        (ROOT / "results").mkdir(exist_ok=True)
        np.savetxt(ROOT / f"results/geometry_{name}.csv", np.vstack([up[::-1], lo[1:]]),
                   delimiter=",", header="x_c,y_c", comments="")
    for ax in axes:
        ax.set(xlabel="x/c", ylabel="y/c")
        ax.set_aspect("equal", adjustable="box")
    axes[0].set_title("Clark Y with static ice surrogates")
    axes[1].set(xlim=(-.025, .4), ylim=(-.035, .14), title="Equal added area, different positions")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False)
    fig.tight_layout(rect=(0, .12, 1, 1))
    fig.savefig(ROOT / "results/geometry_comparison.png", dpi=180)
    plt.close(fig)
    (ROOT / "results/geometry_metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")


def prepare(name, iterations=None):
    import gmsh
    c = settings()
    up, lo, metadata = make_geometry(c["cases"][name], c["ice_added_area_c2"], c["ice_halfwidth_arc_c"])
    chord = c["chord_m"]
    run = ROOT / "runs" / name
    run.mkdir(parents=True, exist_ok=True)
    fingerprint = hashlib.sha256(json.dumps([c, iterations], sort_keys=True).encode() +
        Path(__file__).read_bytes() + (ROOT / "python/geometry.py").read_bytes()).hexdigest()
    metadata_path = run / "metadata.json"
    if metadata_path.exists():
        previous = json.loads(metadata_path.read_text())
        hashes = previous.get("prepared_input_hashes", {})
        if previous.get("preparation_fingerprint") == fingerprint and hashes and all(
            (run / f).exists() and hashlib.sha256((run / f).read_bytes()).hexdigest() == value
            for f, value in hashes.items()
        ):
            print(f"{name}: matching prepared inputs retained")
            return
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add(name)
        geo = gmsh.model.geo
        def point(p, size=None):
            size = c["mesh"]["surface_size_c"] if size is None else size
            return geo.addPoint(float(p[0] * chord), float(p[1] * chord), 0, size * chord)
        pu = [point(p) for p in up]
        pl = [pu[0]] + [point(p) for p in lo[1:]]
        upper, lower = geo.addSpline(pu), geo.addSpline(pl)
        trailing = geo.addLine(pu[-1], pl[-1])
        inner = geo.addCurveLoop([upper, trailing, -lower])
        center = geo.addPoint(.25 * chord, 0., 0.)
        radius = c["farfield_radius_c"]
        outer = [point((.25 + radius * math.cos(a), radius * math.sin(a)), .8)
                 for a in (0, math.pi/2, math.pi, 3*math.pi/2)]
        arcs = [geo.addCircleArc(outer[i], center, outer[(i+1) % 4]) for i in range(4)]
        surface = geo.addPlaneSurface([geo.addCurveLoop(arcs), inner])
        geo.synchronize()
        gmsh.model.addPhysicalGroup(1, [upper, lower, trailing], name="airfoil")
        gmsh.model.addPhysicalGroup(1, arcs, name="farfield")
        gmsh.model.addPhysicalGroup(2, [surface], name="fluid")
        fields = gmsh.model.mesh.field
        distance = fields.add("Distance")
        fields.setNumbers(distance, "CurvesList", [upper, lower, trailing])
        fields.setNumber(distance, "Sampling", 400)
        threshold = fields.add("Threshold")
        for key, value in {"InField": distance, "SizeMin": c["mesh"]["surface_size_c"]*chord, "SizeMax": .8*chord,
                           "DistMin": .02*chord, "DistMax": 2*chord}.items():
            fields.setNumber(threshold, key, value)
        box = fields.add("Box")
        for key, value in {"VIn": c["mesh"]["front_size_c"]*chord, "VOut": .8*chord, "XMin": -.03*chord,
                           "XMax": .38*chord, "YMin": -.05*chord, "YMax": .14*chord,
                           "ZMin": -chord, "ZMax": chord}.items():
            fields.setNumber(box, key, value)
        minimum = fields.add("Min")
        fields.setNumbers(minimum, "FieldsList", [threshold, box])
        fields.setAsBackgroundMesh(minimum)
        layer = fields.add("BoundaryLayer")
        fields.setNumbers(layer, "CurvesList", [upper, lower, trailing])
        for key, value in {"Size": c["mesh"]["wall_size_c"]*chord,
                           "Thickness": c["mesh"]["layer_thickness_c"]*chord,
                           "Ratio": c["mesh"]["layer_ratio"], "Quads": 1, "IntersectMetrics": 1}.items():
            fields.setNumber(layer, key, value)
        fields.setAsBoundaryLayer(layer)
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.model.mesh.generate(2)
        _, tags, _ = gmsh.model.mesh.getElements(2)
        elements = np.concatenate(tags)
        quality = gmsh.model.mesh.getElementQualities(elements, "minSICN")
        if not np.all(np.isfinite(quality)) or np.min(quality) <= 0:
            raise RuntimeError("Invalid or inverted mesh elements")
        gmsh.write(str(run / "mesh.su2"))
        metadata.update(nodes=len(gmsh.model.mesh.getNodes()[0]), elements=len(elements),
                        min_sicn=float(np.min(quality)), chord_m=chord)
    finally:
        gmsh.finalize()
    alpha = math.radians(c["alpha_deg"])
    speed = c["speed_m_s"]
    metadata.update(reynolds=c["density_kg_m3"] * speed * chord / c["viscosity_Pa_s"],
                    settings=c, status="prepared; not a validation result")
    config = f"""% Adapted from SU2 v8.6.0 TestCases/incomp_rans/naca0012/naca0012.cfg
SOLVER= INC_RANS
KIND_TURB_MODEL= SA
MATH_PROBLEM= DIRECT
RESTART_SOL= NO
TIME_MARCHING= NO
INC_DENSITY_MODEL= CONSTANT
INC_ENERGY_EQUATION= NO
INC_DENSITY_INIT= {c['density_kg_m3']}
INC_VELOCITY_INIT= ({speed*math.cos(alpha)}, {speed*math.sin(alpha)}, 0.0)
VISCOSITY_MODEL= CONSTANT_VISCOSITY
MU_CONSTANT= {c['viscosity_Pa_s']}
REF_LENGTH= {chord}
REF_AREA= {chord}
REF_ORIGIN_MOMENT_X= {chord/4}
REF_ORIGIN_MOMENT_Y= 0.0
REF_ORIGIN_MOMENT_Z= 0.0
MARKER_HEATFLUX= (airfoil, 0.0)
MARKER_FAR= (farfield)
MARKER_PLOTTING= (airfoil)
MARKER_MONITORING= (airfoil)
NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES
CFL_NUMBER= 0.5
CFL_ADAPT= YES
CFL_ADAPT_PARAM= (0.5, 1.2, 0.05, 20.0)
ITER= {iterations or c['solver_iterations']}
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= LU_SGS
LINEAR_SOLVER_ERROR= 1E-4
LINEAR_SOLVER_ITER= 10
CONV_NUM_METHOD_FLOW= FDS
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW= VENKATAKRISHNAN
TIME_DISCRE_FLOW= EULER_IMPLICIT
CONV_NUM_METHOD_TURB= SCALAR_UPWIND
MUSCL_TURB= NO
TIME_DISCRE_TURB= EULER_IMPLICIT
CONV_FIELD= RMS_PRESSURE
CONV_RESIDUAL_MINVAL= {c['pressure_stop_log10']}
CONV_STARTITER= 100
CONV_CAUCHY_ELEMS= 100
CONV_CAUCHY_EPS= 1E-6
MESH_FILENAME= mesh.su2
MESH_FORMAT= SU2
TABULAR_FORMAT= CSV
CONV_FILENAME= history
RESTART_FILENAME= restart_flow
VOLUME_FILENAME= flow
SURFACE_FILENAME= surface_flow
HISTORY_OUTPUT= (ITER, RMS_RES, AERO_COEFF)
VOLUME_OUTPUT= (COORDINATES, SOLUTION, PRIMITIVE)
OUTPUT_FILES= (RESTART_ASCII, PARAVIEW_ASCII, SURFACE_CSV)
OUTPUT_WRT_FREQ= 1200
SCREEN_OUTPUT= (INNER_ITER, RMS_PRESSURE, RMS_NU_TILDE, LIFT, DRAG)
SCREEN_WRT_FREQ_INNER= 100
"""
    (run / "config.cfg").write_text(config)
    metadata["preparation_fingerprint"] = fingerprint
    metadata["prepared_input_hashes"] = {
        f: hashlib.sha256((run / f).read_bytes()).hexdigest() for f in ("config.cfg", "mesh.su2")}
    metadata_path.write_text(json.dumps(metadata, indent=2) + "\n")
    print(name, json.dumps({k: metadata[k] for k in ("nodes", "elements", "min_sicn", "reynolds")}))


def solve(name):
    c = settings()
    solver = Path(os.environ.get("SU2_CFD", ROOT / ".tools/su2/bin/SU2_CFD"))
    run = ROOT / "runs" / name
    input_files = ["config.cfg", "mesh.su2"]
    if (run / "seed_flow.csv").exists():
        input_files.append("seed_flow.csv")
    inputs = {f: hashlib.sha256((run / f).read_bytes()).hexdigest() for f in input_files}
    solver_hash = hashlib.sha256(solver.read_bytes()).hexdigest()
    receipt = run / "execution.json"
    if receipt.exists():
        previous = json.loads(receipt.read_text())
        if previous["inputs"] == inputs and previous["solver_sha256"] == solver_hash and all(
            (run / f).exists() and hashlib.sha256((run / f).read_bytes()).hexdigest() == value
            for f, value in previous["outputs"].items()
        ):
            print(f"{name}: matching completed run retained; check convergence separately")
            return
    receipt.unlink(missing_ok=True)
    with (run / "solver.log").open("w") as log:
        result = subprocess.run([str(solver), "-t", str(c["threads"]), "config.cfg"],
                                cwd=run, stdout=log, stderr=subprocess.STDOUT)
    if result.returncode:
        raise RuntimeError(f"SU2 failed ({result.returncode}); inspect {run}/solver.log")
    output_files = ["flow.vtk", "history.csv"]
    if (run / "restart_flow.csv").exists():
        output_files.append("restart_flow.csv")
    receipt.write_text(json.dumps({"inputs": inputs, "solver_sha256": solver_hash,
        "outputs": {f: hashlib.sha256((run / f).read_bytes()).hexdigest()
                    for f in output_files}}, indent=2) + "\n")
    print(f"{name}: SU2 exited successfully; convergence must be checked separately")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("action", choices=["geometry", "prepare", "solve"])
    parser.add_argument("--case", choices=list(settings()["cases"]), default="clean")
    parser.add_argument("--iterations", type=int)
    args = parser.parse_args()
    if args.action == "geometry":
        geometries()
    else:
        run = ROOT / "runs" / args.case
        run.mkdir(parents=True, exist_ok=True)
        with (run / ".lock").open("w") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            if args.action == "prepare":
                prepare(args.case, args.iterations)
            else:
                solve(args.case)
