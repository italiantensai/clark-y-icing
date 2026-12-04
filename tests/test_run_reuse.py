from pathlib import Path
import sys
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import study


def fake_run(tmp_path, monkeypatch, fail=False):
    run = tmp_path / "runs/clean"
    run.mkdir(parents=True)
    for name in ("config.cfg", "mesh.su2"):
        (run / name).write_text("input")
    solver = tmp_path / "solver"
    solver.write_text(f"#!{sys.executable}\n" + (
        "raise SystemExit(2)\n" if fail else
        "from pathlib import Path\np=Path('count');p.write_text(str(int(p.read_text())+1) if p.exists() else '1')\n"
        "Path('flow.vtk').write_text('test output')\nPath('history.csv').write_text('test history')\n"))
    solver.chmod(0o755)
    monkeypatch.setattr(study, "ROOT", tmp_path)
    monkeypatch.setattr(study, "settings", lambda: {"threads": 1})
    monkeypatch.setenv("SU2_CFD", str(solver))
    return run, solver


def test_reuse_rejects_changed_inputs_outputs_and_solver(tmp_path, monkeypatch):
    run, solver = fake_run(tmp_path, monkeypatch)
    study.solve("clean")
    study.solve("clean")
    assert (run / "count").read_text() == "1"
    (run / "config.cfg").write_text("different input")
    study.solve("clean")
    assert (run / "count").read_text() == "2"
    (run / "flow.vtk").write_text("corrupted output")
    study.solve("clean")
    assert (run / "count").read_text() == "3"
    solver.write_text(solver.read_text() + "# changed solver\n")
    study.solve("clean")
    assert (run / "count").read_text() == "4"


def test_solver_failure_is_not_recorded_as_success(tmp_path, monkeypatch):
    run, _ = fake_run(tmp_path, monkeypatch, fail=True)
    with pytest.raises(RuntimeError):
        study.solve("clean")
    assert not (run / "execution.json").exists()


def test_restart_seed_is_an_input_and_invalidates_reuse(tmp_path, monkeypatch):
    run, _ = fake_run(tmp_path, monkeypatch)
    seed = run / "seed_flow.csv"
    seed.write_text("first restart state")
    study.solve("clean")
    study.solve("clean")
    assert (run / "count").read_text() == "1"
    seed.write_text("different restart state")
    study.solve("clean")
    assert (run / "count").read_text() == "2"
