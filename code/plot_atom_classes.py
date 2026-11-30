#!/usr/bin/env python3
"""Figure 2 equivalent: fractions of interface atoms (and interface area) in types B, C, A.

Bars are the mean of the per-complex fractions in outputs/results/atom_class_per_complex.csv, for all
complexes and for each group. Not a reproduction of the paper's Figure 2a/b schematic.

Usage:
    python code/plot_atom_classes.py [--per-complex PATH] [--out PATH]
"""
import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from paths import RESULTS, FIGS, rel
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_IN = RESULTS / "atom_class_per_complex.csv"
DEFAULT_OUT = FIGS / "fig2_atom_class_fractions.png"

SURFACE, INK, INK_2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"
# (label, column suffix, color): validated categorical slots 7, 5, 4; distinct from Fig. 1 groups
CLASSES = [("B buried", "buried", "#4a3aa7"),
           ("C contact, not buried", "C", "#e87ba4"),
           ("A peripheral", "A", "#eda100")]
GROUP_LABELS = ["All", "Protease-\ninhibitor", "Antibody-\nantigen", "Others"]


def load(path):
    from plot_interface_areas import group_of
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    sel = [rows] + [[r for r in rows if r["group"] == g]
                    for g in ("Protease-inhibitor", "Antibody-antigen", "Others")]
    return sel


def mean_frac(rows, kind, suffix):
    return float(np.mean([float(r[f"frac_{kind}_{suffix}"]) for r in rows]))


def make_figure(path=DEFAULT_IN, out=DEFAULT_OUT):
    groups = load(path)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), facecolor=SURFACE, sharey=True)
    w = 0.26
    x = np.arange(len(groups))
    for ax, kind, title in ((axes[0], "n", "Fraction of interface atoms"),
                            (axes[1], "area", "Fraction of interface area")):
        ax.set_facecolor(SURFACE)
        for i, (label, suffix, color) in enumerate(CLASSES):
            vals = [mean_frac(g, kind, suffix) for g in groups]
            bars = ax.bar(x + (i - 1) * (w + 0.02), vals, width=w, color=color,
                          edgecolor=SURFACE, linewidth=1.5, label=label)
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v + 0.01, f"{v:.2f}", ha="center",
                        va="bottom", fontsize=8, color=INK_2)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{l}\n(n={len(g)})" for l, g in zip(GROUP_LABELS, groups)],
                           color=INK_2, fontsize=9)
        ax.set_title(title, color=INK, loc="left", fontsize=11)
        ax.tick_params(axis="y", colors=INK_2)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
    axes[0].set_ylim(0, 0.8)
    axes[0].set_ylabel("Mean of per-complex fraction", color=INK_2)
    leg = axes[0].legend(frameon=False, loc="upper left", fontsize=9)
    for t in leg.get_texts():
        t.set_color(INK_2)
    fig.suptitle("Interface atom classes (Phase 3, 72 complexes)", color=INK, x=0.01,
                 ha="left", fontsize=12)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return [len(g) for g in groups]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--per-complex", type=Path, default=DEFAULT_IN)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = p.parse_args()
    n = make_figure(a.per_complex, a.out)
    print(f"Plotted groups (all, PI, AA, other) n={n} -> {rel(a.out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
