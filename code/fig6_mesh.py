"""Geometry for the WebGL version of Figure 6 (numpy / scipy only; display code, no analysis result depends on it).

Used by code/make_fig6_viewer.py and code/fit_fig6_view.py:
  load_panel()      atoms, backbone traces and interface waters of one panel, from data/ (and outputs/results/)
  tube_mesh()       smooth tube through the C-alpha atoms of one chain
  sphere_mesh()     water molecules
  surface_mesh()    solvent-excluded surface of the back component, carved to the region near the front component
  project()         perspective projection of model coordinates with a PyMOL view (set_view numbers)

The surface is this project's own grid approximation (spacing GRID_A), not PyMOL's surface algorithm.
Not run directly.
"""
import csv
import json

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

import interface_waters as iw
from compute_interface_areas import read_assignments
from paths import DATA, RESULTS
from radii import RadiusTable
from structure_prep import prepare

PROBE_A = 1.4            # probe radius of the displayed surface
GRID_A = 0.55            # surface grid spacing
CA_BREAK_A = 4.5         # consecutive C-alpha atoms further apart than this start a new tube


def settings():
    return json.loads((DATA / "figure6_viewer" / "panels.json").read_text(encoding="utf-8"))


def load_panel(panel):
    """dict(code, back, front: atom lists; waters: (n, 3) array; n_waters)."""
    code = panel["code"]
    pdb = DATA / panel["structure"]
    assign = {c: (c1, c2) for c, c1, c2 in read_assignments(DATA / panel["chain_assignment"])}
    c1, c2 = assign[code]
    prep = prepare(code, pdb, c1, c2, RadiusTable())
    atoms = [a for a in prep.atoms if a.polymer]
    waters, _ = iw.read_waters(pdb)
    if panel["chain_assignment"] == "chain_assignments.csv":
        # the analysed complexes: exactly the interface waters this run wrote (interface_waters.py)
        path = RESULTS / "water_interface_waters.csv"
        with open(path, newline="") as f:
            keys = {(r["chain"], r["resid"]) for r in csv.DictReader(f) if r["pdb_code"] == code}
    else:
        # viewer-only structure (1jtg): the same rule, applied here
        keys = {(r["chain"], r["resid"]) for r in iw.interface_waters(waters, prep.atoms) if r["interface"]}
    chosen = [w.coord for w in waters if (w.chain, w.resid) in keys]
    if len(chosen) != len(keys) or not keys:
        raise ValueError(f"{code}: {len(chosen)} of {len(keys)} interface waters found in {pdb.name}")
    return {"code": code, "back": [a for a in atoms if a.component == 1],
            "front": [a for a in atoms if a.component == 2], "waters": np.array(chosen, dtype=float)}


# ------------------------------------------------------------------ backbone tubes

def ca_traces(atoms):
    """C-alpha coordinates, split at chain changes and chain breaks."""
    traces, cur, last = [], [], None
    for a in atoms:
        if a.name != "CA":
            continue
        p = np.array(a.coord, dtype=float)
        if last is not None and (a.chain != last[0] or np.linalg.norm(p - last[1]) > CA_BREAK_A):
            traces.append(np.array(cur))
            cur = []
        cur.append(p)
        last = (a.chain, p)
    if cur:
        traces.append(np.array(cur))
    return [t for t in traces if len(t) > 1]


def spline(points, steps=8):
    """Catmull-Rom spline through the points."""
    p = np.vstack([2 * points[0] - points[1], points, 2 * points[-1] - points[-2]])
    t = np.linspace(0, 1, steps, endpoint=False)[:, None]
    out = []
    for i in range(1, len(p) - 2):
        p0, p1, p2, p3 = p[i - 1], p[i], p[i + 1], p[i + 2]
        out.append(0.5 * (2 * p1 + (p2 - p0) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t ** 2
                          + (3 * p1 - p0 - 3 * p2 + p3) * t ** 3))
    out.append(points[-1][None, :])
    return np.vstack(out)


def tube_mesh(trace, radius, sides=10):
    """(vertices, normals, triangle indices) of a tube with rounded ends along a C-alpha trace."""
    c = spline(trace)
    tan = np.gradient(c, axis=0)
    tan /= np.linalg.norm(tan, axis=1)[:, None]
    ref = np.array([1.0, 0, 0]) if abs(tan[0][0]) < 0.9 else np.array([0, 1.0, 0])
    n = np.cross(tan[0], ref)
    n /= np.linalg.norm(n)
    ang = np.linspace(0, 2 * np.pi, sides, endpoint=False)
    verts, norms = [], []
    for p, t in zip(c, tan):
        n = n - t * np.dot(n, t)                      # parallel transport of the cross-section frame
        n /= np.linalg.norm(n)
        b = np.cross(t, n)
        ring = np.cos(ang)[:, None] * n + np.sin(ang)[:, None] * b
        norms.append(ring)
        verts.append(p + radius * ring)
    v, nr = np.vstack(verts), np.vstack(norms)
    i = np.arange(len(c) - 1)[:, None] * sides
    k = np.arange(sides)[None, :]
    a, b_ = i + k, i + (k + 1) % sides
    tri = np.concatenate([np.stack([a, b_, a + sides], -1), np.stack([b_, b_ + sides, a + sides], -1)])
    tri = tri.reshape(-1, 3)
    parts = [(v, nr, tri)]
    for end in (c[0], c[-1]):
        parts.append(sphere_mesh(end[None, :], radius, 8, 10))
    return merge(parts)


def sphere_mesh(centres, radius, n_lat=14, n_lon=20):
    lat = np.linspace(0, np.pi, n_lat + 1)
    lon = np.linspace(0, 2 * np.pi, n_lon, endpoint=False)
    unit = np.array([[np.sin(a) * np.cos(o), np.sin(a) * np.sin(o), np.cos(a)] for a in lat for o in lon])
    i = np.arange(n_lat)[:, None] * n_lon
    k = np.arange(n_lon)[None, :]
    a, b = i + k, i + (k + 1) % n_lon
    tri = np.concatenate([np.stack([a, a + n_lon, b], -1), np.stack([b, a + n_lon, b + n_lon], -1)]).reshape(-1, 3)
    return merge([(c + radius * unit, unit, tri) for c in centres])


def merge(parts):
    verts, norms, tris, off = [], [], [], 0
    for v, n, t in parts:
        verts.append(v)
        norms.append(n)
        tris.append(t + off)
        off += len(v)
    return np.vstack(verts), np.vstack(norms), np.vstack(tris)


# ------------------------------------------------------------------ surface

def surface_mesh(back, front, cutoff):
    """Solvent-excluded surface of the `back` atoms, keeping triangles within `cutoff` A of a `front` atom
    centre (PyMOL's surface_carve_selection / surface_carve_cutoff)."""
    xyz = np.array([a.coord for a in back], dtype=float)
    rad = np.array([a.radius for a in back], dtype=float)
    fx = np.array([a.coord for a in front], dtype=float)
    ftree = cKDTree(fx)
    # grid around the part of the back component that can be shown
    near = xyz[ftree.query(xyz)[0] < cutoff + 6.0]
    lo = np.floor(near.min(axis=0) - 5.0)
    hi = np.ceil(near.max(axis=0) + 5.0)
    shape = tuple(((hi - lo) / GRID_A).astype(int) + 1)
    axes = [lo[d] + GRID_A * np.arange(shape[d]) for d in range(3)]
    inside = np.zeros(shape, dtype=bool)              # inside the probe-expanded (accessible) volume
    for p, r in zip(xyz, rad):
        big = r + PROBE_A
        s = [slice(max(0, int((p[d] - big - lo[d]) / GRID_A)),
                   min(shape[d], int((p[d] + big - lo[d]) / GRID_A) + 2)) for d in range(3)]
        if any(x.start >= x.stop for x in s):
            continue
        d2 = ((axes[0][s[0]] - p[0])[:, None, None] ** 2 + (axes[1][s[1]] - p[1])[None, :, None] ** 2
              + (axes[2][s[2]] - p[2])[None, None, :] ** 2)
        inside[tuple(s)] |= d2 <= big * big
    # excluded volume: points further than the probe radius from every probe-accessible point
    field = ndimage.distance_transform_edt(inside) * GRID_A - PROBE_A
    field = ndimage.gaussian_filter(field, 0.7)
    verts, tris = surface_nets(field)
    grad = np.gradient(field)
    nrm = -np.stack([ndimage.map_coordinates(g, verts.T, order=1) for g in grad], axis=1)
    nrm /= np.linalg.norm(nrm, axis=1)[:, None] + 1e-12
    verts = lo + GRID_A * verts
    keep_v = ftree.query(verts)[0] <= cutoff
    tris = tris[keep_v[tris].all(axis=1)]
    used = np.unique(tris)
    index = np.full(len(verts), -1)
    index[used] = np.arange(len(used))
    return verts[used], nrm[used], index[tris]


def surface_nets(f):
    """Iso-surface f = 0: one vertex per sign-changing grid cell, one quad per sign-changing grid edge.
    Returns vertices in grid-index coordinates and triangles."""
    nx, ny, nz = f.shape
    pos = f > 0
    total = np.zeros((nx - 1, ny - 1, nz - 1, 3))
    count = np.zeros((nx - 1, ny - 1, nz - 1))
    edges = []
    for axis in range(3):
        a = [slice(None)] * 3
        b = [slice(None)] * 3
        a[axis], b[axis] = slice(0, -1), slice(1, None)
        cross = pos[tuple(a)] != pos[tuple(b)]
        idx = np.argwhere(cross)
        f0 = f[tuple(a)][cross]
        f1 = f[tuple(b)][cross]
        point = idx.astype(float)
        point[:, axis] += f0 / (f0 - f1)
        u, v = [d for d in range(3) if d != axis]
        for du in (0, 1):                             # the four cells that share this edge
            for dv in (0, 1):
                cell = idx.copy()
                cell[:, u] -= du
                cell[:, v] -= dv
                ok = ((cell >= 0) & (cell < np.array(count.shape))).all(axis=1)
                np.add.at(total, tuple(cell[ok].T), point[ok])
                np.add.at(count, tuple(cell[ok].T), 1)
        inner = (idx[:, u] > 0) & (idx[:, u] < f.shape[u] - 1) & (idx[:, v] > 0) & (idx[:, v] < f.shape[v] - 1)
        edges.append((axis, u, v, idx[inner], pos[tuple(a)][cross][inner]))
    have = count > 0
    vid = np.full(count.shape, -1)
    vid[have] = np.arange(have.sum())
    verts = total[have] / count[have][:, None]
    tris = []
    for axis, u, v, idx, starts_inside in edges:
        quad = []
        for du, dv in ((1, 1), (0, 1), (0, 0), (1, 0)):
            cell = idx.copy()
            cell[:, u] -= du
            cell[:, v] -= dv
            quad.append(vid[tuple(cell.T)])
        q = np.stack(quad, axis=1)
        flip = starts_inside ^ (axis == 1)            # consistent outward winding
        q[~flip] = q[~flip][:, ::-1]
        tris.append(q[:, [0, 1, 2]])
        tris.append(q[:, [0, 2, 3]])
    return verts, np.vstack(tris)


# ------------------------------------------------------------------ PyMOL view

def view_parts(view):
    """(rotation 3x3, camera position, origin, field of view in degrees) from the 18 numbers of a PyMOL view."""
    v = np.array(view, dtype=float)
    return v[0:9].reshape(3, 3).T, v[9:12], v[12:15], abs(v[17])


def project(points, view, size):
    """Pixel coordinates (x right, y down) of model points in a square image of `size` pixels."""
    rot, pos, origin, fov = view_parts(view)
    cam = (np.asarray(points) - origin) @ rot.T + pos
    f = (size / 2) / np.tan(np.radians(fov) / 2)
    return np.stack([size / 2 + f * cam[:, 0] / -cam[:, 2], size / 2 - f * cam[:, 1] / -cam[:, 2]], axis=1)
