#!/usr/bin/env python3
"""Estimate the viewing angle of a hand-made Figure 6 panel (one-off helper, not part of runProject.py).

The 1JTG panel (data/figure6_manual/Fig6_BLIP.png) was rotated by hand in PyMOL after the `orient` command of
code/fig6_1jtg.pml, and that view was not saved. This script searches for the rotation and camera position at which
the structure's backbones and interface waters best overlap the blue, green and red pixels of the PNG. The result
(18 numbers in PyMOL view order) was copied into data/figure6_viewer/panels.json so that the WebGL viewer opens
at a similar angle. It affects only the initial camera of the viewer.

Usage:
    python code/fit_fig6_view.py [--panel 1jtg] [--starts 6000] [--seed 1]
Writes outputs/figures/fig6_view_fit_<code>.json (data/ is not changed).
"""
import argparse
import json
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import numpy as np
from scipy import ndimage
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

import fig6_mesh as fm
from paths import DATA, FIGS, rel

FOV = 20.0          # PyMOL default field of view
CLIP = 40.0         # pixels; larger mismatches count the same


def colour_masks(png):
    img = mpimg.imread(png)[..., :3]
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    blue = (b > 0.35) & (r < 0.25) & (b > r + 0.25) & (g > 0.2)
    green = (g > 0.2) & (g > r + 0.1) & (g > b + 0.07) & (r < 0.45)
    red = (r > 0.45) & (r > g + 0.25) & (r > b + 0.25)
    lab, n = ndimage.label(red)
    blobs = np.array([c[::-1] for k, c in enumerate(ndimage.center_of_mass(red, lab, range(1, n + 1)), 1)
                      if (lab == k).sum() > 150])
    return img.shape[0], blue, green, red, blobs


def make_view(par, origin):
    rot = Rotation.from_rotvec(par[:3]).as_matrix()
    return list(rot.T.ravel()) + [par[3], par[4], -par[5]] + list(origin) + [par[5] - 60, par[5] + 60, -FOV]


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--panel", default="1jtg")
    ap.add_argument("--starts", type=int, default=6000)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()
    panel = {p["code"]: p for p in fm.settings()["panels"]}[a.panel]
    data = fm.load_panel(panel)
    size, blue, green, red, blobs = colour_masks(DATA / panel["manual_png"])
    traces = {k: np.vstack([fm.spline(t, 3) for t in fm.ca_traces(data[k])]) for k in ("front", "back")}
    waters = data["waters"]
    origin = np.vstack([traces["front"], traces["back"]]).mean(axis=0)
    # distance (pixels) from every pixel to the nearest pixel of a colour, and the pixels of each colour
    dist = {k: ndimage.distance_transform_edt(~m) for k, m in (("front", blue), ("back", green), ("water", red))}
    bpix = {k: np.argwhere(m)[:, ::-1][::37] for k, m in (("front", blue), ("back", green))}

    def cost(par):
        view = make_view(par, origin)
        total = 0.0
        for key, weight in (("front", 1.0), ("back", 0.5)):
            uv = fm.project(traces[key], view, size)
            d = ndimage.map_coordinates(dist[key], uv[:, ::-1].T, order=1, mode="constant", cval=CLIP)
            total += weight * np.minimum(d, CLIP).mean()                        # model -> picture
            back = cKDTree(uv).query(bpix[key])[0]
            total += weight * np.minimum(back, CLIP).mean()                     # picture -> model
        total += 2.0 * np.minimum(cKDTree(fm.project(waters, view, size)).query(blobs)[0], CLIP).mean()
        return total

    rng = np.random.default_rng(a.seed)
    # camera distance that makes the molecule span as many pixels as the coloured area of the picture
    pix = np.argwhere(blue | green)
    span_px = (pix.max(axis=0) - pix.min(axis=0)).max()
    pts = np.vstack([traces["front"], traces["back"]])
    span_a = np.percentile(np.linalg.norm(pts - origin, axis=1), 97) * 2
    cx, cy = pix[:, 1].mean(), pix[:, 0].mean()
    f = (size / 2) / np.tan(np.radians(FOV) / 2)
    d0 = f * span_a / span_px
    start = [d0 * (cx - size / 2) / f, -d0 * (cy - size / 2) / f, d0]
    print(f"{a.panel}: {len(waters)} waters, {len(blobs)} red areas in the picture; {a.starts} random orientations")
    trials = []
    for rv in Rotation.random(a.starts, random_state=rng).as_rotvec():
        p = np.array([*rv, *start])
        trials.append((cost(p), p))
    trials.sort(key=lambda t: t[0])
    best = None
    for _, p in trials[:25]:
        r = minimize(cost, p, method="Powell", options={"maxiter": 20000, "xtol": 1e-5, "ftol": 1e-8})
        if best is None or r.fun < best.fun:
            best = r
    view = [round(float(x), 6) for x in make_view(best.x, origin)]
    nearest = cKDTree(fm.project(waters, view, size)).query(blobs)[0]
    out = {"code": a.panel, "view": view, "cost": float(best.fun),
           "median_water_offset_pixels": float(np.median(nearest)), "image_size": int(size)}
    FIGS.mkdir(parents=True, exist_ok=True)
    path = FIGS / f"fig6_view_fit_{a.panel}.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print(f"cost {best.fun:.2f}; median offset between red areas and projected waters {np.median(nearest):.1f} "
          f"pixels (image {size} px)\nview: {view}\nwrote {rel(path)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
