from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from geometry import make_geometry, signed_area, validate_polygon


def test_area_orientation_and_translation():
    p = np.array([[0., 0.], [2., 0.], [2., 3.], [0., 3.]])
    assert signed_area(p) == pytest.approx(6.)
    assert signed_area(p + [8., -9.]) == pytest.approx(6.)
    with pytest.raises(ValueError):
        validate_polygon(p[::-1])


@pytest.mark.parametrize("center", [None, .02, .10, .30])
def test_controlled_ice_area_and_unchanged_lower_surface(center):
    up, lo, m = make_geometry(center)
    _, clean_lo, _ = make_geometry()
    np.testing.assert_array_equal(lo, clean_lo)
    assert up[0].tolist() == [0., 0.]
    assert up[-1, 0] == pytest.approx(1.)
    assert m["added_area_c2"] == pytest.approx(0. if center is None else .0002, abs=2e-13)
    assert m["peak_normal_height_c"] >= 0


def test_ice_cannot_wrap_past_edge():
    with pytest.raises(ValueError):
        make_geometry(.0001)
    with pytest.raises(ValueError):
        make_geometry(.99)
