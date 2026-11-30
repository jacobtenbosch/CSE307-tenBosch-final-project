#!/usr/bin/env python3
"""Figure 1 equivalent: histogram of interface area B, stacked by complex group.

Usage:
    python code/plot_interface_areas.py [--results PATH] [--assignments PATH]
                                           [--out PATH] [--bin-width A2] [--top A2]
"""
import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from paths import DATA, RESULTS, FIGS, rel
SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_RESULTS = RESULTS / "interface_areas.csv"
DEFAULT_ASSIGNMENTS = DATA / "chain_assignments.csv"
DEFAULT_OUT = FIGS / "fig1_phase2_interface_area.png"

BIN_WIDTH = 200.0     # A^2
OPEN_TOP = 3000.0     # A^2: last bin is ">= OPEN_TOP"

GROUPS = ["Protease-inhibitor", "Antibody-antigen", "Others"]
COLORS = {"Protease-inhibitor": "#2a78d6", "Antibody-antigen": "#eb6834", "Others": "#1baf7a"}
SURFACE, INK, INK_2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e4e3df"


def group_of(type_):
    if type_ in ("protease-inhibitor", "large"):
        return "Protease-inhibitor"
    if type_ == "antibody-antigen":
        return "Antibody-antigen"
    return "Others"


def load_groups(results_csv, assignments_csv):
    types = {}
    with open(assignments_csv, newline="") as f:
        for r in csv.DictReader(f):
            types[r["pdb_code"]] = r["type"]
    values = {g: [] for g in GROUPS}
    n_missing = 0
    with open(results_csv, newline="") as f:
        for r in csv.DictReader(f):
            if r["B"] == "":
                n_missing += 1
                continue
            values[group_of(types[r["pdb_code"]])].append(float(r["B"]))
    return values, n_missing


def make_figure(results_csv=DEFAULT_RESULTS, assignments_csv=DEFAULT_ASSIGNMENTS,
                out=DEFAULT_OUT, bin_width=BIN_WIDTH, top=OPEN_TOP):
    values, n_missing = load_groups(results_csv, assignments_csv)
    n_bins = int(round(top / bin_width)) + 1          # last bin is open-ended
    counts = {}
    for g in GROUPS:
        idx = np.minimum((np.array(values[g]) // bin_width).astype(int), n_bins - 1) \
            if values[g] else np.array([], dtype=int)
        counts[g] = np.bincount(idx, minlength=n_bins)

    fig, ax = plt.subplots(figsize=(8.5, 4.6), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    x = np.arange(n_bins)
    bottom = np.zeros(n_bins)
    for g in GROUPS:
        ax.bar(x, counts[g], bottom=bottom, width=1.0, align="edge", color=COLORS[g],
               edgecolor=SURFACE, linewidth=1.5,
               label=f"{g} ({len(values[g])})")
        bottom += counts[g]

    labels = [f"{int(i * bin_width)}" for i in range(n_bins)]
    labels[-1] = f"≥{int(top)}"
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=45, ha="right", color=INK_2, fontsize=8)
    ax.set_xlim(0, n_bins)
    ax.set_xlabel("Interface area B, bin start (Å²); last bin open-ended",
                  color=INK_2)
    ax.set_ylabel("Number of complexes", color=INK_2)
    ax.yaxis.get_major_locator().set_params(integer=True)
    ax.tick_params(axis="y", colors=INK_2)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    total = sum(len(v) for v in values.values())
    ax.set_title(f"Interface area B of {total} complexes (bin width {int(bin_width)} Å²)",
                 color=INK, loc="left", fontsize=11)
    leg = ax.legend(frameon=False, labelcolor=INK_2)
    for t in leg.get_texts():
        t.set_color(INK_2)
    fig.tight_layout()
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=200, facecolor=SURFACE)
    plt.close(fig)
    return total, n_missing, {g: len(values[g]) for g in GROUPS}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
    p.add_argument("--assignments", type=Path, default=DEFAULT_ASSIGNMENTS)
    p.add_argument("--out", type=Path, default=DEFAULT_OUT)
    p.add_argument("--bin-width", type=float, default=BIN_WIDTH)
    p.add_argument("--top", type=float, default=OPEN_TOP)
    a = p.parse_args()
    total, missing, per = make_figure(a.results, a.assignments, a.out, a.bin_width, a.top)
    print(f"Plotted {total} complexes {per} ({missing} without B skipped) -> {rel(a.out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
