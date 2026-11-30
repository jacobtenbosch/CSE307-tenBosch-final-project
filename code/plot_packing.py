#!/usr/bin/env python3
"""Figure 5 equivalent: histograms of V/Vo (a) and V'/Vo (b), both tessellation rules side by side.

Bars = this project (bin width 0.02). In (b) complexes with %B' > 60 are shaded black, as in the paper.
The paper's per-complex Table 6 values for the same complexes are drawn as a step outline, and the paper's
mean (1.01 for V/Vo, 1.00 for V'/Vo) as a dashed line; our mean as a dotted line.

Usage:
    python code/plot_packing.py [--per-complex PATH] [--out PATH]
"""
import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_interface_areas import COLORS, SURFACE, INK, INK_2, GRID

from paths import RESULTS, FIGS, rel
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_IN = RESULTS / "voronoi_per_complex_both_rules.csv"
DEFAULT_OUT = FIGS / "fig5_packing_density_both_rules.png"
BIN = 0.02
PAPER_MEAN = {"V_over_Vo": 1.01, "Vp_over_Vo": 1.00}
RULE_TITLE = {"bisector": "bisector (standard Voronoi)", "radical": "radical plane"}
BAR = COLORS["Others"]


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _vals(rows, col):
    return [(float(r[col]), r) for r in rows if r.get(col, "") not in ("", "nan")]


def make_figure(path=DEFAULT_IN, out=DEFAULT_OUT, rules=("bisector", "radical")):
    rows = load(path)
    rules = [r for r in rules if f"V_over_Vo_{r}" in rows[0]]
    fig, axes = plt.subplots(2, len(rules), figsize=(5.6 * len(rules), 7.2), facecolor=SURFACE, squeeze=False)
    for j, rule in enumerate(rules):
        for i, (q, label, panel) in enumerate((("V_over_Vo", "V/Vo", "a"), ("Vp_over_Vo", "V'/Vo", "b"))):
            ax = axes[i][j]
            ax.set_facecolor(SURFACE)
            v = _vals(rows, f"{q}_{rule}")
            x = np.array([a for a, _ in v])
            pv = [float(r[f"paper_{q}"]) for _, r in v if r.get(f"paper_{q}", "") != ""]
            lo = min(0.9, np.floor(min(x.min(), min(pv, default=1)) / BIN) * BIN)
            hi = max(1.14, np.ceil(max(x.max(), max(pv, default=1)) / BIN) * BIN)
            edges = np.arange(lo, hi + BIN, BIN)
            if q == "Vp_over_Vo":
                black = np.array([float(r[f"pctBp_{rule}"]) > 60 for _, r in v])
                c_all, _ = np.histogram(x[~black], bins=edges)
                c_blk, _ = np.histogram(x[black], bins=edges)
                ax.bar(edges[:-1], c_all, width=BIN, align="edge", color=BAR, edgecolor=SURFACE, linewidth=1,
                       label=f"%B' <= 60 ({int((~black).sum())})")
                ax.bar(edges[:-1], c_blk, bottom=c_all, width=BIN, align="edge", color=INK, edgecolor=SURFACE,
                       linewidth=1, label=f"%B' > 60 ({int(black.sum())}; paper 17)")
            else:
                c, _ = np.histogram(x, bins=edges)
                ax.bar(edges[:-1], c, width=BIN, align="edge", color=BAR, edgecolor=SURFACE, linewidth=1,
                       label=f"this work ({len(x)})")
            if pv:
                cp, _ = np.histogram(pv, bins=edges)
                ax.stairs(cp, edges, color=COLORS["Antibody-antigen"], linewidth=1.6,
                          label=f"paper, same complexes ({len(pv)})")
            ax.axvline(PAPER_MEAN[q], color=COLORS["Antibody-antigen"], linestyle="--", linewidth=1)
            ax.axvline(x.mean(), color=INK, linestyle=":", linewidth=1.2)
            ax.set_title(f"({panel}) {label}, {RULE_TITLE[rule]}: mean {x.mean():.3f} "
                         f"(paper {PAPER_MEAN[q]:.2f})", color=INK, loc="left", fontsize=10)
            ax.set_xlabel(label + "  (looser >1, tighter <1)", color=INK_2)
            ax.set_ylabel("Number of complexes", color=INK_2)
            ax.tick_params(colors=INK_2)
            ax.grid(axis="y", color=GRID, linewidth=0.8)
            ax.set_axisbelow(True)
            for s in ("top", "right", "left"):
                ax.spines[s].set_visible(False)
            ax.spines["bottom"].set_color(GRID)
            ax.yaxis.get_major_locator().set_params(integer=True)
            leg = ax.legend(frameon=False, fontsize=8)
            for t in leg.get_texts():
                t.set_color(INK_2)
    fig.suptitle("Atomic packing at interfaces (Figure 5 equivalent); bin width 0.02; dashed = paper mean, "
                 "dotted = mean here", color=INK, x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return len(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--per-complex", type=Path, default=DEFAULT_IN)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    a = p.parse_args()
    print(f"Plotted {make_figure(a.per_complex, a.out)} complexes -> {rel(a.out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
