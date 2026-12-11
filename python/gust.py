"""Physical input waveform for planning; not a substitute for unsteady CFD."""
import numpy as np


def upward_gust(time_s, speed_m_s, chord_m, amplitude_over_U=.1,
                full_length_over_c=5., begin_time_U_over_c=2.):
    if any(not np.isfinite(v) or v <= 0 for v in (speed_m_s, chord_m, full_length_over_c)):
        raise ValueError('Positive finite speed, chord and full gust length required')
    if not np.isfinite(amplitude_over_U) or amplitude_over_U < 0:
        raise ValueError('Nonnegative finite gust amplitude required')
    if not np.isfinite(begin_time_U_over_c) or begin_time_U_over_c < 0:
        raise ValueError('Nonnegative finite begin time required')
    t = np.asarray(time_s, dtype=float)
    if not np.all(np.isfinite(t)):
        raise ValueError('Finite time required')
    # A leading-edge probe: full duration L/U, not half-length H/U.
    phase = (t * speed_m_s/chord_m - begin_time_U_over_c) / full_length_over_c
    inside = (phase > 0) & (phase < 1)
    return np.where(inside, amplitude_over_U*speed_m_s*.5*(1-np.cos(2*np.pi*phase)), 0.)
