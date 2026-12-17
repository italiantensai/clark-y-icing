"""Compare clean CFD at experimental taps; never fit sign, angle, or pressure offset."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'python'))
from geometry import source_points
from analyze import case_result


def cp_from_head(head_mm, density, speed, water_density, gravity):
    if not all(np.isfinite(v) and v > 0 for v in (density, speed, water_density, gravity)):
        raise ValueError('Positive finite physical properties required')
    h = np.asarray(head_mm, dtype=float)
    if not np.all(np.isfinite(h)):
        raise ValueError('Nonfinite water head')
    return -water_density * gravity * h * 1e-3 / (0.5 * density * speed**2)


def surface_mask(p, surface):
    up, lo = source_points()
    mid = (np.interp(p[:, 0], up[:, 0], up[:, 1]) + np.interp(p[:, 0], lo[:, 0], lo[:, 1])) / 2
    if surface not in ('upper', 'lower'):
        raise ValueError('Expected upper or lower face')
    return p[:, 1] >= mid if surface == 'upper' else p[:, 1] < mid


def interpolate_taps(p, cp, surface, x):
    mask = surface_mask(p, surface)
    xx, yy = p[mask, 0], cp[mask]
    order = np.argsort(xx); xx, yy = xx[order], yy[order]
    if np.any(np.diff(xx) <= 0) or np.any(np.asarray(x) < xx[0]) or np.any(np.asarray(x) > xx[-1]):
        raise ValueError('Ambiguous surface or tap outside CFD surface')
    return np.interp(x, xx, yy)


def compare(input_dir):
    c = json.loads((ROOT / 'config/study.json').read_text())
    source = json.loads((input_dir / 'low_alpha5_source.json').read_text())
    for key in ('alpha_deg', 'speed_m_s', 'density_kg_m3'):
        if source[key] != c[key]:
            raise ValueError(f'Experiment / CFD condition mismatch: {key}')
    with (input_dir / 'low_alpha5_heads.csv').open() as f:
        taps = list(csv.DictReader(f))
    counts = {s: sum(t['surface'] == s for t in taps) for s in ('leading', 'upper', 'lower')}
    if counts != {'leading': 1, 'upper': 11, 'lower': 7} or len({(t['surface'], t['port']) for t in taps}) != 19:
        raise ValueError('Expected distinct common leading, 11 upper and 7 lower taps')
    diagnostic, _, p, cp, _ = case_result('settled_clean', c)
    if not diagnostic['pilot_checks_passed']:
        raise ValueError('Clean solver checks must pass before comparison')
    rows = []
    for tap in taps:
        x = float(tap['x_mm']) * 1e-3 / c['chord_m']
        measured = float(cp_from_head(float(tap['head_mm']), source['density_kg_m3'],
                         source['speed_m_s'], source['water_density_kg_m3'], source['gravity_m_s2']))
        if tap['surface'] == 'leading':
            i = np.argmin(np.linalg.norm(p, axis=1))
            if np.linalg.norm(p[i]) > 1e-7:
                raise ValueError('Common leading tap not found on wall')
            predicted = float(cp[i])
        else:
            predicted = float(interpolate_taps(p, cp, tap['surface'], [x])[0])
        rows.append(dict(surface=tap['surface'], port=int(tap['port']), x_c=x,
                         Cp_experiment=measured, Cp_CFD=predicted, Cp_error=predicted-measured,
                         source_cell=tap['cell']))
    out = input_dir / 'comparison'; out.mkdir(exist_ok=True)
    with (out / 'tap_comparison.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator='\n'); writer.writeheader(); writer.writerows(rows)
    metrics = {}
    for surface in ('upper', 'lower', 'all_surface_taps'):
        errors = np.array([r['Cp_error'] for r in rows if r['surface'] == surface or
                          surface == 'all_surface_taps' and r['surface'] != 'leading'])
        metrics[surface] = dict(count=len(errors), rmse=float(np.sqrt(np.mean(errors**2))),
                               mean_bias=float(np.mean(errors)), max_abs_error=float(np.max(np.abs(errors))))
    report = dict(status='provisional comparison; baseline NOT validated', settings=c, source=source,
                  metrics=metrics, pressure_normalization='Cp=-rho_water*g*h_mm*0.001/(rho_air*U**2/2)',
                  fit_applied=False, experimental_uncertainty_available=False,
                  unresolved=['Angle is chord-reference in slide 4; head conversion has -rho*g*h in slide 8 but +rho*g*h in slide 11; raw recording convention remains unresolved',
                              'Check raw recording/tubing correspondence and mechanical angle-setting uncertainty',
                              '2D fully turbulent RANS excludes transition, tunnel walls and finite span'],
                  private_input_sha256={f: hashlib.sha256((input_dir/f).read_bytes()).hexdigest()
                                       for f in ('low_alpha5_source.json', 'low_alpha5_heads.csv')},
                  cfd_input_sha256=diagnostic['input_sha256'])
    (ROOT/'results/baseline_validation.json').write_text(json.dumps(report, indent=2)+'\n')
    (out/'baseline_validation.json').write_text(json.dumps(report, indent=2)+'\n')
    fig, ax = plt.subplots(figsize=(9, 5.4))
    for surface, color, marker in (('upper', '#147AB0', 'o'), ('lower', '#D16A23', 's')):
        mask = surface_mask(p, surface); order = np.argsort(p[mask, 0])
        ax.plot(p[mask, 0][order], cp[mask][order], color=color, label=f'CFD {surface}')
        selected = [r for r in rows if r['surface'] == surface]
        ax.scatter([r['x_c'] for r in selected], [r['Cp_experiment'] for r in selected],
                   color=color, marker=marker, edgecolor='white', linewidth=.5, s=52,
                   label=f'Experiment {surface}', zorder=3)
    ax.scatter([0], [rows[0]['Cp_experiment']], marker='D', color='black', s=40, label='Common leading tap')
    ax.set(xlim=(-.015, 1.015), xlabel='x/c', ylabel='Cp', title='Clean Clark Y: experiment vs CFD | U=16.02 m/s, nominal alpha=5 deg')
    ax.invert_yaxis(); ax.grid(alpha=.2); ax.legend(ncol=2, fontsize=9)
    fig.text(.08, .02, 'Provisional: conflicting head-conversion signs in source slides 8/11; slide 8 used. No fitted corrections.', fontsize=9)
    fig.tight_layout(rect=(0, .04, 1, 1)); fig.savefig(out/'clean_cp_comparison.png', dpi=180); plt.close(fig)
    print(json.dumps(dict(output=str(out), metrics=metrics, common_leading_tap=rows[0]), indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path, default=ROOT/'.local/experiment')
    compare(parser.parse_args().input_dir)
