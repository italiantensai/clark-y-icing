from pathlib import Path
import sys
import numpy as np
import pytest
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'scripts'))
from compare_experiment import cp_from_head, interpolate_taps
from geometry import make_geometry
from gust import upward_gust


def test_water_head_sign_and_dynamic_pressure_units():
    np.testing.assert_allclose(cp_from_head([10., 0., -10.], 1.962, 10., 1000., 9.81), [-1., 0., 1.])
    with pytest.raises(ValueError): cp_from_head(1., 1.2, 0., 1000., 9.81)


def test_surface_interpolation_does_not_mix_faces():
    upper, lower, _ = make_geometry(); p = np.vstack((upper[::-1], lower[1:]))
    cp = np.r_[np.full(len(upper), -2.), np.full(len(lower)-1, .5)]
    np.testing.assert_allclose(interpolate_taps(p, cp, 'upper', [.05, .5, .9]), -2.)
    np.testing.assert_allclose(interpolate_taps(p, cp, 'lower', [.05, .5, .9]), .5)


def test_physical_gust_duration_peak_and_quiescent_endpoints():
    np.testing.assert_allclose(upward_gust([0., 1., 2.25, 3.5, 5.], 4., 2.), [0., 0., .4, 0., 0.], atol=1e-14)
    assert upward_gust(1.125, 8., 2.) / 8. == pytest.approx(.1)
    with pytest.raises(ValueError): upward_gust(1., 4., 2., full_length_over_c=0.)


@pytest.mark.parametrize('center', [.80, .95])
def test_aft_area_and_unmodified_edges(center):
    upper, lower, m = make_geometry(center); clean_up, clean_lo, _ = make_geometry()
    assert m['added_area_c2'] == pytest.approx(.0002, abs=2e-13)
    np.testing.assert_array_equal(lower, clean_lo)
    np.testing.assert_array_equal(upper[0], clean_up[0])
    np.testing.assert_array_equal(upper[-1], clean_up[-1])


def test_gust_convection_is_distinct_from_reference_velocity():
    np.testing.assert_allclose(upward_gust([1.,3.5,6.],4.,2.,convection_speed_m_s=2.),[0.,.4,0.],atol=1e-14)
    with pytest.raises(ValueError):upward_gust(1.,4.,2.,convection_speed_m_s=0.)
