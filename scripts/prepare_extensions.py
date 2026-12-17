"""Generate aft geometry and proposed physical gust inputs; do not run CFD."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'python'))
from geometry import make_geometry
from gust import upward_gust


def main():
    c = json.loads((ROOT/'config/study.json').read_text())
    extension = json.loads((ROOT/'config/extensions.json').read_text())
    out = ROOT/'results/extensions'; out.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 1, figsize=(11, 6.5)); metadata = {}
    for name, center in extension['geometry_positions_x_c'].items():
        upper, lower, m = make_geometry(center, c['ice_added_area_c2'], c['ice_halfwidth_arc_c'])
        metadata[name] = m
        for ax in axes:
            line, = ax.plot(upper[:, 0], upper[:, 1], label=name, lw=1.6, color='black' if center is None else None)
            ax.plot(lower[:, 0], lower[:, 1], lw=.8, color=line.get_color())
        if name in ('aft', 'near_trailing'):
            np.savetxt(out/f'geometry_{name}.csv', np.vstack((upper[::-1], lower[1:])), header='x_c,y_c', comments='', delimiter=',')
    axes[0].set(xlim=(-.02, 1.02), ylim=(-.035, .15), title='Equal-area upper-surface surrogates | geometry only')
    axes[1].set(xlim=(.72, 1.015), ylim=(-.01, .072), title='Aft locations x/c=0.80 and 0.95; trailing edge unchanged')
    for ax in axes:
        ax.set_aspect('equal', adjustable='box'); ax.set(xlabel='x/c', ylabel='y/c'); ax.grid(alpha=.15)
    axes[0].legend(ncol=3, fontsize=8)
    fig.tight_layout(); fig.savefig(out/'geometry_aft.png', dpi=180); plt.close(fig)
    (out/'geometry_metadata.json').write_text(json.dumps(metadata, indent=2)+'\n')
    g = extension['gust']; tstar = np.linspace(0, 10, 1001); t = tstar*c['chord_m']/c['speed_m_s']
    w = upward_gust(t, c['speed_m_s'], c['chord_m'], g['amplitude_over_U'], g['full_length_over_c'], g['begin_time_U_over_c'], convection_speed_m_s=c['speed_m_s']*np.cos(np.deg2rad(c['alpha_deg'])))
    np.savetxt(out/'proposed_gust.csv', np.c_[t, tstar, w, w/c['speed_m_s']], delimiter=',', header='time_s,tU_c,w_m_s,w_U', comments='')
    fig, ax = plt.subplots(figsize=(8, 3.3)); ax.plot(tstar, w/c['speed_m_s'], color='#147AB0', lw=2)
    ax.set(xlabel='t U / c', ylabel='Upward gust w/U', title='Configured gust input at the leading edge')
    ax.grid(alpha=.2); fig.tight_layout(); fig.savefig(out/'proposed_gust.png', dpi=180); plt.close(fig)
    matrix = [dict(geometry=name, center_x_c=center, flow=flow,
                   status=('execution receipt present; see checked pilot summary' if (ROOT/'runs'/(('settled_'+name) if flow=='steady' else ('gust_'+name+'_dt0.1'))/'execution.json').exists() else 'planned; no completed execution receipt'))
              for name, center in extension['geometry_positions_x_c'].items() for flow in extension['comparison_axes']]
    with (out/'case_matrix.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=matrix[0], lineterminator='\n'); writer.writeheader(); writer.writerows(matrix)
    print(json.dumps(dict(geometry_cases=len(metadata), planned_combinations=len(matrix), peak_gust_m_s=float(np.max(w)),
                         full_duration_s=g['full_length_over_c']*c['chord_m']/(c['speed_m_s']*np.cos(np.deg2rad(c['alpha_deg']))), output_kind='geometry and input profiles; not flow fields'), indent=2))


if __name__ == '__main__':
    main()
