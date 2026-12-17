"""Physical input waveform for planning; not a substitute for unsteady CFD."""
import numpy as np


def upward_gust(time_s, speed_m_s, chord_m, amplitude_over_U=.1,
                full_length_over_c=5., begin_time_U_over_c=2., convection_speed_m_s=None):
    if any(not np.isfinite(v) or v <= 0 for v in (speed_m_s, chord_m, full_length_over_c)):
        raise ValueError('Positive finite speed, chord and full gust length required')
    if not np.isfinite(amplitude_over_U) or amplitude_over_U < 0:
        raise ValueError('Nonnegative finite gust amplitude required')
    if not np.isfinite(begin_time_U_over_c) or begin_time_U_over_c < 0:
        raise ValueError('Nonnegative finite begin time required')
    t = np.asarray(time_s, dtype=float)
    if not np.all(np.isfinite(t)):
        raise ValueError('Finite time required')
    # A leading-edge probe; U references time/force, Ux convects the prescribed field.
    convection = speed_m_s if convection_speed_m_s is None else convection_speed_m_s
    if not np.isfinite(convection) or convection <= 0:
        raise ValueError('Positive finite convection speed required')
    begin_s = begin_time_U_over_c * chord_m / speed_m_s
    phase = (t - begin_s) * convection / (full_length_over_c * chord_m)
    inside = (phase > 0) & (phase < 1)
    return np.where(inside, amplitude_over_U*speed_m_s*.5*(1-np.cos(2*np.pi*phase)), 0.)
