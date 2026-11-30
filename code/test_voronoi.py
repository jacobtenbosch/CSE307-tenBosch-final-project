#!/usr/bin/env python3
"""Hand-built checks of the Voronoi cell geometry in voronoi_cells.py (and, at the end, a smoke test of
the whole packing path on one small real complex).
Run: python code/test_voronoi.py"""
import sys
from pathlib import Path

import numpy as np
from scipy.spatial import ConvexHull, Voronoi

sys.path.insert(0, str(Path(__file__).resolve().parent))
import voronoi_cells as vc  # noqa: E402

rng = np.random.default_rng(20260512)


def central(xyz):
    """Index of the atom closest to the centroid."""
    return int(np.argmin(np.linalg.norm(xyz - xyz.mean(axis=0), axis=1)))


def one(xyz, radii, i, rule="bisector", schedule=(8.0, 16.0)):
    return vc.compute_cells(xyz, radii, [i], rule, schedule=schedule)[0]


# 1. simple cubic lattice: interior cell = a^3 (two spacings), identical for both rules at equal radii
for a in (3.8, 4.5):
    g = np.arange(-4, 5) * a
    xyz = np.array([(x, y, z) for x in g for y in g for z in g])
    r = np.full(len(xyz), 1.7)
    i = central(xyz)
    for rule in vc.RULES:
        c = one(xyz, r, i, rule)
        assert c.status == "ok" and abs(c.volume - a ** 3) < 1e-8 * a ** 3, (a, rule, c)
        assert c.n_faces == 6, c.n_faces          # diagonal neighbours touch only edges/corners: no face

# 2. FCC (a^3/4 per site, rhombic dodecahedron) and BCC (a^3/2, truncated octahedron)
def lattice(basis, a, n=6):
    pts = []
    for ix in range(n):
        for iy in range(n):
            for iz in range(n):
                for b in basis:
                    pts.append((np.array([ix, iy, iz]) + b) * a)
    return np.array(pts)


a = 4.0
fcc = lattice([(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)], a)
bcc = lattice([(0, 0, 0), (0.5, 0.5, 0.5)], a)
for name, xyz, v, nf in (("fcc", fcc, a ** 3 / 4, 12), ("bcc", bcc, a ** 3 / 2, 14)):
    r = np.full(len(xyz), 1.7)
    i = central(xyz)
    c = one(xyz, r, i, "bisector")
    assert c.status == "ok" and abs(c.volume - v) < 1e-8 * v, (name, c)
    assert c.n_faces == nf, (name, c.n_faces)

# 3. random points: every closed cell agrees with scipy's own Voronoi region, the closed-cell volumes
#    add up to less than the point hull's volume, and equal radii give identical bisector / radical cells.
g = np.arange(0, 12) * 1.8
pts = np.array([(x, y, z) for x in g for y in g for z in g]) + rng.uniform(-0.6, 0.6, (12 ** 3, 3))
r = np.full(len(pts), 1.7)
vor = Voronoi(pts)
inner = np.where(np.all((pts > 4) & (pts < pts.max() - 4), axis=1))[0]
cells_b = vc.compute_cells(pts, r, inner, "bisector", schedule=(8.0, 16.0))
cells_r = vc.compute_cells(pts, r, inner, "radical", schedule=(8.0, 16.0))
n_ok, tot = 0, 0.0
for i, cb, cr in zip(inner, cells_b, cells_r):
    reg = vor.regions[vor.point_region[i]]
    assert cb.status == cr.status, (i, cb.status, cr.status)
    if cb.status == "ok":
        n_ok += 1
        assert -1 not in reg
        ref = ConvexHull(vor.vertices[reg]).volume
        assert abs(cb.volume - ref) < 1e-8 * ref, (i, cb.volume, ref)
        assert abs(cb.volume - cr.volume) < 1e-9 * cb.volume, (i, cb.volume, cr.volume)
        tot += cb.volume
assert n_ok > 0.9 * len(inner), n_ok
assert tot < ConvexHull(pts).volume                        # closed cells lie within the point hull
# open cells: a lone surface atom on the outside of the cloud is open under both rules
out = np.vstack([pts, [pts.max() + 1.5, pts.mean(), pts.mean()]])
for rule in vc.RULES:
    assert one(out, np.full(len(out), 1.7), len(out) - 1, rule).status == "open"

# 4. two spheres of different radii: plane position = (d^2 + ri^2 - rj^2)/(2d); with a large box the
#    cell is a box cut by one plane, volume (rc + d_i)(2 rc)^2.
ri, rj, d, rc = 1.4, 1.87, 3.0, 6.0
di = (d * d + ri * ri - rj * rj) / (2 * d)
assert abs(vc.plane_distance(d, ri, rj, "radical") - di) < 1e-15 and abs(di - 1.24385) < 1e-4
assert abs(vc.plane_distance(d, ri, rj, "bisector") - 1.5) < 1e-15
for rule, dd in (("radical", di), ("bisector", d / 2)):
    c = vc.neighbour_cell(np.zeros(3), [[d, 0, 0]], [rj], ri, rule, rc, hull_check=True)
    hand = (rc + dd) * (2 * rc) ** 2
    assert c.status == "open" and abs(c.volume_clipped - hand) < 1e-9 * hand, (rule, c, hand)
    assert abs(c.hull_volume - hand) < 1e-9 * hand
# the radical plane is shifted toward the smaller atom (di < d/2 when ri < rj)
assert vc.plane_distance(d, ri, rj, "radical") < d / 2 < vc.plane_distance(d, rj, ri, "radical")

# 5. pyramid sum vs ConvexHull.volume on 1000 random cells (clipped cells included), both rules
worst, n_valid = 0.0, 0
for k in range(1000):
    m = int(rng.integers(8, 70))
    nb = rng.normal(size=(m, 3))
    nb = nb / np.linalg.norm(nb, axis=1)[:, None] * rng.uniform(2.4, 7.5, m)[:, None]
    # keep neighbours at least 1.8 A from each other, as atoms are
    keep = [0]
    for j in range(1, m):
        if np.all(np.linalg.norm(nb[keep] - nb[j], axis=1) > 1.8):
            keep.append(j)
    nb = nb[keep]
    rr = rng.uniform(1.4, 1.87, len(nb))
    rule = vc.RULES[k % 2]
    c = vc.neighbour_cell(np.zeros(3), nb, rr, rng.uniform(1.4, 1.87), rule, 9.0)
    if c.status == "invalid_nucleus":
        continue
    n_valid += 1
    assert c.hull_rel_err < 1e-9, (k, rule, c.hull_rel_err)
    worst = max(worst, c.hull_rel_err)
assert n_valid > 950, n_valid

# 6. cutoff sufficiency: closed ("ok") cells keep the same volume whatever the starting cutoff
g = np.arange(0, 14) * 1.6
cloud = np.array([(x, y, z) for x in g for y in g for z in g]) + rng.uniform(-0.45, 0.45, (14 ** 3, 3))
rad = rng.choice([1.4, 1.65, 1.76, 1.87, 1.85], len(cloud))
mid = np.where(np.all((cloud > 6) & (cloud < cloud.max() - 6), axis=1))[0][:60]
for rule in vc.RULES:
    ref = vc.compute_cells(cloud, rad, mid, rule, schedule=(32.0,))
    ref_ok = [c.status for c in ref].count("ok")
    for rc in (8.0, 12.0, 16.0, 24.0):
        cells = vc.compute_cells(cloud, rad, mid, rule, schedule=(rc,))
        for c0, c1 in zip(ref, cells):
            if c1.status == "ok":
                assert c0.status == "ok" and abs(c0.volume - c1.volume) < 1e-9 * c0.volume, (rule, rc)
    assert ref_ok > 40, (rule, ref_ok)
# a cutoff that is too small must not be called "ok" when atoms beyond it could still matter:
# bisector cell with a far neighbour at distance 2*rc_small*0.99 is not provably closed at rc_small
c = vc.neighbour_cell(np.zeros(3), [[3, 0, 0], [-3, 0, 0], [0, 3, 0], [0, -3, 0], [0, 0, 3], [0, 0, -3]],
                      [1.7] * 6, 1.7, "bisector", 3.2)
assert c.status == "open"                                  # rv = 2.6 >= rc/2 = 1.6: not proven

# 7. every face is planar, every face distance is positive, and an invalid radical nucleus is flagged
c = vc.neighbour_cell(np.zeros(3), np.array([[3, 0, 0], [-3, 0, 0], [0, 3, 0], [0, -3, 0], [0, 0, 3],
                                             [0, 0, -3]]), [1.7] * 6, 1.7, "radical", 8.0)
assert c.status == "ok" and c.d_min > 0 and c.max_planarity < 1e-9
for rule in vc.RULES:                                      # also over random cells (see test 5 settings)
    for _ in range(50):
        nb = rng.normal(size=(30, 3))
        nb = nb / np.linalg.norm(nb, axis=1)[:, None] * rng.uniform(2.5, 6, 30)[:, None]
        c = vc.neighbour_cell(np.zeros(3), nb, rng.uniform(1.4, 1.87, 30), 1.6, rule, 9.0)
        if c.status != "invalid_nucleus":
            assert c.d_min > 0 and c.max_planarity < 1e-7, (rule, c.d_min, c.max_planarity)
# ri = 1.4 next to rj = 1.87 at d = 1.0: d_i = (1 + 1.96 - 3.4969)/2 < 0 -> invalid, no volume
c = vc.neighbour_cell(np.zeros(3), [[1.0, 0, 0], [0, 3, 0]], [1.87, 1.7], 1.4, "radical", 8.0)
assert c.status == "invalid_nucleus" and np.isnan(c.volume) and c.d_min < 0
c = vc.neighbour_cell(np.zeros(3), [[1.0, 0, 0], [0, 3, 0]], [1.87, 1.7], 1.4, "bisector", 8.0)
assert c.status != "invalid_nucleus"                        # the bisector rule has no such failure

print("voronoi geometry checks passed (tests 1-7); worst pyramid-vs-hull rel. error "
      f"{worst:.2e} over {n_valid} cells")

# 8. smoke test of the whole path on one small real complex: added with voronoi_packing.py
try:
    import voronoi_packing as vp  # noqa: E402
except ImportError:
    print("test 8 (real-complex smoke test) skipped: voronoi_packing.py not written yet")
else:
    vp.smoke_test()
    print("smoke test passed")
