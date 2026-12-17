from pathlib import Path
import sys
import json
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import analyze


def prepared_case(tmp_path, monkeypatch):
    c = {"chord_m": .1502, "density_kg_m3": 1.196, "speed_m_s": 16.02,
         "alpha_deg": 5., "viscosity_Pa_s": 1.825e-5}
    run = tmp_path / "runs/clean"
    run.mkdir(parents=True)
    (run / "metadata.json").write_text(json.dumps({"settings": c, "preparation_fingerprint": "new protocol"}))
    monkeypatch.setattr(analyze, "ROOT", tmp_path)
    return c, run


def test_preparation_without_completed_execution_is_rejected(tmp_path, monkeypatch):
    c, _ = prepared_case(tmp_path, monkeypatch)
    with pytest.raises(ValueError, match="execution receipt missing"):
        analyze.case_result("clean", c)


def test_modified_input_is_rejected_before_reading_solver_fields(tmp_path, monkeypatch):
    c, run = prepared_case(tmp_path, monkeypatch)
    (run / "config.cfg").write_text("modified settings")
    (run / "execution.json").write_text(json.dumps({"inputs": {"config.cfg": "previous checksum"}, "outputs": {}}))
    with pytest.raises(ValueError, match="provenance mismatch"):
        analyze.case_result("clean", c)
