"""Smooth, equal-added-area geometric ice surrogates on a Clark Y section."""
from pathlib import Path
import hashlib
import urllib.request
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
URL = "https://m-selig.ae.illinois.edu/ads/coord/clarky.dat"
SOURCE_SHA256 = "bd1822f02d71bf66357774ec58279ff26f75f911414cded2fb34cafd15935f13"


def source_points():
    path = ROOT / "data/raw/clarky.dat"
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(urllib.request.urlopen(URL, timeout=60).read())
    if hashlib.sha256(path.read_bytes()).hexdigest() != SOURCE_SHA256:
        raise ValueError("Clark Y source checksum changed; review the source before using it")
    rows = [list(map(float, line.split())) for line in path.read_text().splitlines()[2:] if line.strip()]
    upper, lower = np.asarray(rows[:61]), np.asarray(rows[61:])
    for p in (upper, lower):
        if p.shape != (61, 2) or not np.all(np.diff(p[:, 0]) > 0):
            raise ValueError("Unexpected Lednicer coordinate layout")
    return upper, lower


def signed_area(p):
    return float(0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - p[:, 1] * np.roll(p[:, 0], -1)))


def validate_polygon(p):
    if p.ndim != 2 or p.shape[1] != 2 or not np.all(np.isfinite(p)) or signed_area(p) <= 0:
        raise ValueError("Expected a finite counterclockwise airfoil polygon")
    a, b = p, np.roll(p, -1, axis=0)
    if np.min(np.linalg.norm(b - a, axis=1)) < 1e-12:
        raise ValueError("Repeated neighboring vertices")
    cross = lambda x, y: x[..., 0] * y[..., 1] - x[..., 1] * y[..., 0]
    for i in range(len(p) - 2):
        js = np.arange(i + 2, len(p) - (i == 0))
        c, d = a[js], b[js]
        if np.any((cross(b[i] - a[i], c - a[i]) * cross(b[i] - a[i], d - a[i]) < -1e-20) &
                  (cross(d - c, a[i] - c) * cross(d - c, b[i] - c) < -1e-20)):
            raise ValueError("Self-intersecting airfoil polygon")


def spline(p):
    s = np.r_[0., np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))]
    return s, CubicSpline(s, p, axis=0)


def make_geometry(center_x=None, area=0.0002, halfwidth=0.025, n=401):
    if area <= 0 or halfwidth <= 0 or n < 40:
        raise ValueError("Positive area/width and at least 40 samples are required")
    up, lo = source_points()
    su, cu = spline(up)
    sl, cl = spline(lo)
    grid = su[-1] * (1 - np.cos(np.linspace(0, np.pi, n))) / 2
    center_s = None
    if center_x is not None:
        center_s = brentq(lambda s: cu(s)[0] - center_x, 0., su[-1])
        if not halfwidth < center_s < su[-1] - halfwidth:
            raise ValueError("Ice support crosses the leading or trailing edge")
        grid = np.unique(np.r_[grid, np.linspace(center_s - halfwidth, center_s + halfwidth, 81)])
    base = cu(grid)
    lower = cl(sl[-1] * (1 - np.cos(np.linspace(0, np.pi, n))) / 2)
    polygon = lambda upper: np.vstack([upper[::-1], lower[1:]])
    base_area = signed_area(polygon(base))
    height = 0.
    upper = base.copy()
    if center_s is not None:
        tangent = cu(grid, 1)
        normal = np.column_stack([-tangent[:, 1], tangent[:, 0]])
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        r = (grid - center_s) / halfwidth
        bump = np.maximum(1 - r**2, 0.)**3
        displaced = lambda h: base + h * bump[:, None] * normal
        height = brentq(lambda h: signed_area(polygon(displaced(h))) - base_area - area, 0., 0.05,
                        xtol=1e-14)
        upper = displaced(height)
    p = polygon(upper)
    validate_polygon(p)
    return upper, lower, {
        "center_x_c": center_x, "halfwidth_arc_c": halfwidth if center_s is not None else 0.,
        "peak_normal_height_c": height, "base_area_c2": base_area,
        "added_area_c2": signed_area(p) - base_area, "source_sha256": SOURCE_SHA256,
    }
