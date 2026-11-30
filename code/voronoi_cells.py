"""Voronoi / radical-plane cell volumes by pyramid decomposition (Richards 1974 style).

Pure geometry: no PDB knowledge. For atom i (nucleus = apex) the cell is the intersection of
half-spaces from neighbour atoms j, plus a bounding cube of half-width rc used only to detect open
cells. Each face contributes a pyramid of volume (1/3) * A_face * d_face, with d_face the
perpendicular distance from the nucleus to the face plane; V is the sum. scipy supplies only the
vertices (HalfspaceIntersection) and an independent volume cross-check (ConvexHull).

Rules
  bisector  plane at the midpoint of the i-j line (radii ignored):  d_i = d / 2
  radical   power/Laguerre plane, shifted toward the smaller atom:   d_i = (d^2 + ri^2 - rj^2) / (2 d)

A cell is
  invalid_nucleus  some d_i <= 0: the nucleus lies on/outside its own cell, the pyramid sum is not
                   valid (can happen for the radical rule); no volume is given
  open             a bounding-box face is active at every cutoff tried (unbounded or larger than the
                   largest cutoff), or the cell could not be proven independent of atoms beyond rc
  numerical        pyramid sum and ConvexHull volume differ by > HULL_ABORT_REL (bad input, e.g. coincident
                   atoms); excluded and counted
  ok               closed AND provably unaffected by atoms beyond the cutoff (see _sufficient)
"""
from dataclasses import dataclass

import numpy as np
from scipy.spatial import ConvexHull, HalfspaceIntersection, cKDTree

RULES = ("bisector", "radical")
RC_SCHEDULE = (8.0, 16.0, 32.0)    # neighbour cutoff / box half-width, tried in order (A)
D_EPS = 1e-9                       # plane distance <= this is "non-positive" (invalid nucleus)
VERTEX_TOL = 1e-6                  # vertex dedupe and face-membership tolerance (A)
BOX_TOL = 1e-6                     # vertex within this of the box = box face active
HULL_ABORT_REL = 1e-6              # pyramid vs hull disagreement that aborts a run


@dataclass
class Cell:
    status: str                    # ok | open | invalid_nucleus | degenerate | numerical
    volume: float = float("nan")   # pyramid volume; nan unless status == "ok"
    volume_clipped: float = float("nan")  # pyramid volume of cell clipped by the box (any valid cell)
    hull_volume: float = float("nan")     # ConvexHull volume of the same (clipped) cell
    hull_rel_err: float = float("nan")
    n_faces: int = 0               # real (non-box) faces with area
    max_vertex_dist: float = float("nan")
    d_min: float = float("nan")    # smallest face distance used (must be > 0)
    max_planarity: float = float("nan")   # largest out-of-plane residual of any face vertex (A)
    rc_used: float = float("nan")
    n_neighbours: int = 0


def plane_distance(d, r_i, r_j, rule):
    """Distance from atom i to the dividing plane with atom j (arrays or scalars)."""
    d = np.asarray(d, dtype=float)
    if rule == "bisector":
        return d / 2.0
    if rule == "radical":
        return (d * d + r_i * r_i - np.asarray(r_j, dtype=float) ** 2) / (2.0 * d)
    raise ValueError(f"unknown rule {rule!r}")


def _box_halfspaces(rc):
    hs = []
    for k in range(3):
        for s in (1.0, -1.0):
            n = np.zeros(3)
            n[k] = s
            hs.append(np.concatenate([n, [-rc]]))
    return np.array(hs)


def _face_area_and_order(pts, normal):
    """Area of a planar convex polygon from unordered vertices: order by angle in the plane, then
    A = 1/2 |sum_k v_k x v_{k+1}| (surveyor / shoelace, cross-product form)."""
    c = pts.mean(axis=0)
    ref = np.array([1.0, 0.0, 0.0]) if abs(normal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(normal, ref)
    u /= np.linalg.norm(u)
    w = np.cross(normal, u)
    q = pts - c
    order = np.argsort(np.arctan2(q @ w, q @ u))
    p = pts[order]
    s = np.cross(p, np.roll(p, -1, axis=0)).sum(axis=0)
    return 0.5 * float(np.linalg.norm(s))


def neighbour_cell(center, nbr_xyz, nbr_r, r_i, rule, rc, r_spread=0.0, hull_check=True):
    """Cell of one atom from the given neighbours (all assumed within rc) and a box of half-width rc.

    r_spread = rmax^2 - rmin^2 over the whole tessellation (radical sufficiency bound).
    The sufficiency of the cutoff is judged here: neighbours beyond rc have plane distance
    >= rc/2 - r_spread/(2 rc) (bisector: rc/2), and the cell lies within max_vertex_dist."""
    center = np.asarray(center, dtype=float)
    nbr_xyz = np.asarray(nbr_xyz, dtype=float).reshape(-1, 3)
    nbr_r = np.asarray(nbr_r, dtype=float)
    rel = nbr_xyz - center
    dist = np.linalg.norm(rel, axis=1)
    cell = Cell(status="degenerate", rc_used=rc, n_neighbours=len(dist))
    if np.any(dist < 1e-6):
        return cell                                    # coincident atoms
    dpl = plane_distance(dist, r_i, nbr_r, rule)
    if np.any(dpl <= D_EPS):
        cell.status = "invalid_nucleus"
        cell.d_min = float(dpl.min())
        return cell
    n = rel / dist[:, None]
    hs = np.vstack([np.hstack([n, -dpl[:, None]]), _box_halfspaces(rc)])
    try:
        hi = HalfspaceIntersection(hs, np.zeros(3))
    except Exception:                                  # Qhull failure: report, never guess
        return cell
    verts = hi.intersections
    verts = verts[np.all(np.isfinite(verts), axis=1)]
    key = np.round(verts / VERTEX_TOL).astype(np.int64)
    _, idx = np.unique(key, axis=0, return_index=True)
    verts = verts[np.sort(idx)]
    if len(verts) < 4:
        return cell

    normals = hs[:, :3]
    offs = -hs[:, 3]                                   # plane: normals . x = offs
    vol, n_faces, d_min, plan = 0.0, 0, np.inf, 0.0
    for k in range(len(hs)):
        resid = verts @ normals[k] - offs[k]
        on = np.abs(resid) < VERTEX_TOL
        if on.sum() < 3:
            continue
        pts = verts[on]
        area = _face_area_and_order(pts, normals[k])
        if area <= 1e-12:
            continue
        plan = max(plan, float(np.abs(resid[on]).max()))
        vol += area * offs[k] / 3.0
        d_min = min(d_min, offs[k])
        if k < len(n):
            n_faces += 1
    cell.volume_clipped = float(vol)
    cell.n_faces = n_faces
    cell.d_min = float(d_min)
    cell.max_planarity = plan
    cell.max_vertex_dist = float(np.linalg.norm(verts, axis=1).max())
    if hull_check:
        try:
            cell.hull_volume = float(ConvexHull(verts).volume)
            cell.hull_rel_err = abs(vol - cell.hull_volume) / cell.hull_volume
        except Exception:
            pass

    if cell.hull_rel_err == cell.hull_rel_err and cell.hull_rel_err > HULL_ABORT_REL:
        cell.status = "numerical"                      # pyramid sum and hull disagree: never used
        return cell
    box_active = bool(np.any(np.abs(verts).max(axis=1) >= rc - BOX_TOL))
    lb = rc / 2.0 if rule == "bisector" else rc / 2.0 - r_spread / (2.0 * rc)
    if box_active or cell.max_vertex_dist >= lb:
        cell.status = "open"                           # open, or not proven independent of beyond-rc atoms
    else:
        cell.status = "ok"
        cell.volume = cell.volume_clipped
    return cell


def compute_cells(xyz, radii, targets, rule, schedule=RC_SCHEDULE, tree=None, hull_check=True):
    """Cells for the atoms indexed by `targets` in a tessellation of all atoms (xyz, radii).
    The cutoff grows through `schedule` until the cell is ok; invalid_nucleus is final at once.
    Returns a list of Cell, in the order of `targets`."""
    xyz = np.asarray(xyz, dtype=float)
    radii = np.asarray(radii, dtype=float)
    tree = tree or cKDTree(xyz)
    spread = float(radii.max() ** 2 - radii.min() ** 2) if len(radii) else 0.0
    out = []
    for i in targets:
        cell = None
        for rc in schedule:
            idx = [j for j in tree.query_ball_point(xyz[i], rc) if j != i]
            cell = neighbour_cell(xyz[i], xyz[idx], radii[idx], radii[i], rule, rc, spread, hull_check)
            if cell.status in ("ok", "invalid_nucleus", "degenerate", "numerical"):
                break
        out.append(cell)
    return out
