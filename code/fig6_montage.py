#!/usr/bin/env python3
"""Figure 6 montage: the three PyMOL renderings (outputs/figures/fig6/<code>.png) in one matplotlib figure (1x3)."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

from fig_common import FIGS, SURFACE, INK, INK_2, save, read_csv, RESULTS, rel

PANELS = [("1cho", "1CHO  Chymotrypsin-ovomucoid"), ("1dvf", "1DVF  Fv D1.3 - Fv E5.2"),
          ("1got", "1GOT  Transducin Gtα - Gtβγ")]


def fig6():
    nw = {r["pdb_code"]: r["my_nwat"] for r in read_csv(RESULTS / "water_per_complex.csv")}
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.9), facecolor=SURFACE)
    for ax, (code, title) in zip(axes, PANELS):
        ax.imshow(mpimg.imread(FIGS / "fig6" / f"{code}.png"))
        ax.axis("off")
        ax.set_title(f"{title}\n{nw[code]} interface waters", color=INK, fontsize=11)
    fig.suptitle("Figure 6 (scripted PyMOL renderings). Three of the paper's four interfaces", x=0.01, ha="left", color=INK, fontsize=13)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.84, bottom=0.12, wspace=0.02)
    fig.text(0.01, 0.01,
             "Backbones of the two components are blue (front) and green (back). The grey surface is the part of the back (green) component "
             "within contact of the front component (carved around its interface atoms);\nred spheres are the interface waters "
             "(Phase 5b; 19, 15 and 35 waters). Rendered with PyMOL from this work's data (n = 3 of the 72 complexes). "
             "The paper's *3 (β-lactamase-BLIP) is not in the PDB and is not drawn here; the WebGL viewer shows 1JTG in its place.\n"
             "Back component = component 1 of chain_assignments.csv: chymotrypsin (1cho), Fv D1.3 (1dvf), Gtα (1got).",
             fontsize=8.5, color=INK_2, va="bottom")
    return save(fig, "fig6_interface_renderings")


if __name__ == "__main__":
    print(rel(fig6()))
