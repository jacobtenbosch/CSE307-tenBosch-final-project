#!/usr/bin/env python3
"""Figure 3 equivalent: histograms of the chemical character of the interfaces.

Three panels (non-polar, neutral polar, charged), one value per complex = % of the complex's total
interface area, from outputs/results/chemical_character_per_complex.csv. Bars are stacked by group
(same colours as Figure 1). Non-protein groups are not part of any of the three types.

Usage:
    python code/plot_chemical_character.py [--per-complex PATH] [--out PATH] [--bin-width W]
"""
import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_interface_areas import GROUPS, COLORS, SURFACE, INK, INK_2, GRID

from paths import RESULTS, FIGS, rel
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_IN = RESULTS / "chemical_character_per_complex.csv"
DEFAULT_OUT = FIGS / "fig3_phase4_chemical_character.png"
BIN_WIDTH = 2.0   # percent of interface area
PANELS = [("nonpolar_pct", "Non-polar"), ("polar_pct", "Neutral polar"), ("charged_pct", "Charged")]


def load(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def make_figure(path=DEFAULT_IN, out=DEFAULT_OUT, bin_width=BIN_WIDTH):
    rows = load(path)
    top = float(np.ceil(max(float(r[c]) for r in rows for c, _ in PANELS) / bin_width) * bin_width)
    edges = np.arange(0, top + bin_width, bin_width)
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), facecolor=SURFACE, sharey=True)
    for ax, (col, title) in zip(axes, PANELS):
        ax.set_facecolor(SURFACE)
        bottom = np.zeros(len(edges) - 1)
        for g in GROUPS:
            v = [float(r[col]) for r in rows if r["group"] == g]
            c, _ = np.histogram(v, bins=edges)
            ax.bar(edges[:-1], c, bottom=bottom, width=bin_width, align="edge", color=COLORS[g],
                   edgecolor=SURFACE, linewidth=1.0, label=f"{g} ({len(v)})")
            bottom += c
        m = np.mean([float(r[col]) for r in rows])
        ax.axvline(m, color=INK, linewidth=1, linestyle=":")
        ax.set_title(f"{title} (mean {m:.1f}%)", color=INK, loc="left", fontsize=11)
        ax.set_xlabel("% of interface area", color=INK_2)
        ax.tick_params(colors=INK_2)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
    axes[0].set_ylabel("Number of complexes", color=INK_2)
    axes[0].yaxis.get_major_locator().set_params(integer=True)
    leg = axes[-1].legend(frameon=False)
    for t in leg.get_texts():
        t.set_color(INK_2)
    fig.suptitle(f"Chemical character of the interface area, {len(rows)} complexes "
                 f"(bin width {bin_width:g}%)", color=INK, x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return len(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--per-complex", type=Path, default=DEFAULT_IN)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--bin-width", type=float, default=BIN_WIDTH)
    a = p.parse_args()
    n = make_figure(a.per_complex, a.out, a.bin_width)
    print(f"Plotted {n} complexes -> {rel(a.out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
