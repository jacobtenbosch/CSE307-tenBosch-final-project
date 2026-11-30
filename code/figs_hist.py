"""Phase 7: Figures 1, 3 and 5 (stacked histograms in the paper's design, flat 2D bars)."""
import numpy as np
import matplotlib.pyplot as plt

from fig_common import *


def _fresh(figsize):
    fig, ax = plt.subplots(figsize=figsize, facecolor=SURFACE)
    style_axes(ax)
    return fig, ax


# ------------------------------------------------------------------ Figure 1
SMALL_MAX, LARGE_MIN = 1200.0, 2000.0     # A^2: small < 1200; standard 1200-2000; large > 2000


def fig1():
    grp = groups_by_code()
    vals = {g: [] for g in GROUPS}
    allB = {}
    for r in read_csv(RESULTS / "interface_areas.csv"):
        b = fnum(r["B"])
        if b is None:
            continue
        vals[grp[r["pdb_code"]]].append(b)
        allB[r["pdb_code"]] = b
    n = len(allB)
    bw, lo, top = 200.0, 1000.0, 4500.0
    edges = np.arange(lo, top + bw + 1, bw)               # last bin [4500, 4700) is open ended
    clipped = {g: np.clip(v, lo, top + 1) for g, v in vals.items()}
    fig, ax = _fresh((9.0, 5.0))
    stacked_hist(ax, clipped, edges)
    tk = list(edges[:-1][::2])
    ax.set_xticks(tk + [top])
    ax.set_xticklabels([f"{int(e)}" for e in tk] + ["≥4500"], color=INK_2, fontsize=8.5)
    ax.set_xlim(lo - bw / 2, edges[-1] + bw / 2)
    ax.set_xlabel("Interface area B (Å²); bins of 200 Å², labelled at the lower edge; last bin ≥ 4500", color=INK_2)
    ax.set_ylabel("Complexes", color=INK_2)
    legend_paper_order(ax, loc="upper right", fontsize=9)
    small = sum(v < SMALL_MAX for v in allB.values())
    large = sum(v > LARGE_MIN for v in allB.values())
    std = n - small - large
    ax.text(0.99, 0.62, f"This work (n = {n}): small {small} / standard {std} / large {large}\n"
            f"Paper (n = 75): small 3 / standard 52 / large 20\n"
            f"small < {SMALL_MAX:.0f}, standard {SMALL_MAX:.0f}-{LARGE_MIN:.0f}, large > {LARGE_MIN:.0f} Å²",
            transform=ax.transAxes, ha="right", va="top", fontsize=8.5, color=INK_2,
            bbox=dict(boxstyle="round,pad=0.4", fc="#f2f1ed", ec=GRID))
    ax.set_title("Figure 1. Histogram of interface areas B", loc="left", color=INK, fontsize=12)
    fig.subplots_adjust(bottom=0.2, top=0.92, left=0.08, right=0.97)
    caption(fig, f"Distribution of B (Å²) for the {n} complexes of this project (Phase 2, FreeSASA). Stacked by group; large "
            f"protease complexes are counted with protease-inhibitor, as in the paper. 3 gift complexes (*1-*3) are not in the PDB.\n"
            f"Paper bins are offset by 100 Å² (ticks 100, 500, ...); bins here start at multiples of 200.", y=0.01, size=8)
    return save(fig, "fig1_interface_area_histogram"), dict(n=n, small=small, standard=std, large=large)


# ------------------------------------------------------------------ Figure 3
PANELS = [("nonpolar_pct", "Non-polar interface (% area)", (40, 70)),
          ("polar_pct", "Neutral polar interface (% area)", (15, 45)),
          ("charged_pct", "Charged interface (% area)", (0, 30))]


def fig3(bin_width=5.0, name="fig3_chemical_character_histograms"):
    rows = read_csv(RESULTS / "chemical_character_per_complex.csv")
    grp = groups_by_code()
    n = len(rows)
    fig, axes = plt.subplots(3, 1, figsize=(8.0, 10.0), facecolor=SURFACE)
    for ax, (col, label, (plo, phi)) in zip(axes, PANELS):
        style_axes(ax)
        v = {g: [] for g in GROUPS}
        for r in rows:
            v[grp[r["pdb_code"]]].append(float(r[col]))
        allv = [x for g in GROUPS for x in v[g]]
        lo = min(plo, np.floor(min(allv) / bin_width) * bin_width)
        hi = max(phi + bin_width, np.floor(max(allv) / bin_width) * bin_width + bin_width)
        edges = np.arange(lo, hi + 1e-9, bin_width)
        stacked_hist(ax, v, edges)
        ax.set_xticks(edges[:-1])
        ax.set_xticklabels([f"{e:g}" for e in edges[:-1]], color=INK_2, fontsize=8.5 if bin_width >= 5 else 7)
        ax.set_xlabel(f"{label}; bin width {bin_width:g} %, labelled at the lower edge", color=INK_2)
        ax.set_ylabel("Complexes", color=INK_2)
        ax.set_xlim(edges[0], edges[-1])
        legend_paper_order(ax, loc="upper right", fontsize=8.5)
    letters = "abc"
    for ax, l in zip(axes, letters):
        ax.set_title(f"({l})", loc="left", color=INK, fontsize=11)
    fig.suptitle("Figure 3. Chemical character of protein-protein interfaces" + ("" if bin_width >= 5 else " (supplement: 2 % bins)"), x=0.01, ha="left", color=INK, fontsize=12)
    fig.tight_layout(rect=[0, 0.045, 1, 0.97])
    caption(fig, f"Non-polar (a), neutral polar (b) and charged (c) fractions of the interface area, n = {n} complexes "
            "(Table 6 values, this work). Stacked by group (24 / 17 / 31). Non-protein groups (<1 % of the area) are not shown.",
            size=8)
    return save(fig, name), n


# ------------------------------------------------------------------ Figure 5
def fig5(rule="radical", bw=0.01):
    rows = read_csv(RESULTS / "voronoi_per_complex.csv")
    grp = groups_by_code()
    a = {g: [] for g in GROUPS}
    for r in rows:
        v = fnum(r[f"V_over_Vo_{rule}"])
        if v is not None:
            a[grp[r["pdb_code"]]].append(v)
    # (b): complexes with interface waters (resolution <= 2.4 A subset, 1jhl has none in its file)
    low, high = [], []
    for r in rows:
        v, pb = fnum(r[f"Vp_over_Vo_{rule}"]), fnum(r[f"pctBp_{rule}"])
        if v is None or fnum(r["n_waters"], 0) == 0 or r["pdb_code"] == "1jhl":
            continue
        (high if pb > 60 else low).append(v)
    na, nb = sum(len(x) for x in a.values()), len(low) + len(high)
    edges = np.round(np.arange(0.93, 1.095, bw), 4)
    fig, axes = plt.subplots(2, 1, figsize=(8.0, 8.4), facecolor=SURFACE)
    ax = axes[0]
    style_axes(ax)
    stacked_hist(ax, a, edges)
    ax.set_ylim(0, ax.get_ylim()[1] * 1.3)
    ax.axvline(1.01, color="#444", ls="--", lw=1)
    ax.text(1.011, ax.get_ylim()[1] * 0.97, "paper mean 1.01", fontsize=8, color=INK_2, va="top")
    allv = [x for g in GROUPS for x in a[g]]
    ax.axvline(np.mean(allv), color=INK, ls=":", lw=1.3)
    ax.set_xlabel("V/Vo packing ratio  (bin width 0.01, labelled at the lower edge)", color=INK_2)
    ax.set_title(f"(a) Atoms fully buried at the interface, n = {na}; mean {np.mean(allv):.3f} (dotted)", loc="left",
                 color=INK, fontsize=10.5)
    legend_paper_order(ax, loc="upper left", fontsize=8.5)
    ax = axes[1]
    style_axes(ax)
    c1, _ = np.histogram(low, bins=edges)
    c2, _ = np.histogram(high, bins=edges)
    w = np.diff(edges)
    # as in the paper: %B' > 60 (black) at the bottom of each stack; the reversed legend lists green above black
    ax.bar(edges[:-1], c2, width=w, align="edge", color=INK, edgecolor=SURFACE, lw=1.0,
           label=f"%B' > 60 ({len(high)}; paper 17 of 36)")
    ax.bar(edges[:-1], c1, bottom=c2, width=w, align="edge", color=COLORS["Others"], edgecolor=SURFACE, lw=1.0,
           label=f"%B' ≤ 60 ({len(low)})")
    allp = low + high
    ax.set_ylim(0, ax.get_ylim()[1] * 1.35)
    ax.axvline(1.00, color="#444", ls="--", lw=1)
    ax.axvline(np.mean(allp), color=INK, ls=":", lw=1.3)
    ax.text(1.009, ax.get_ylim()[1] * 0.97, "paper mean 1.00", fontsize=8, color=INK_2, va="top")
    ax.set_xlabel("V'/Vo packing ratio, with solvent  (bin width 0.01, labelled at the lower edge)", color=INK_2)
    ax.set_title(f"(b) Interface atoms in the presence of waters, n = {nb}; mean {np.mean(allp):.3f} (dotted)",
                 loc="left", color=INK, fontsize=10.5)
    h, l = ax.get_legend_handles_labels()
    leg = ax.legend(h[::-1], l[::-1], frameon=False, loc="upper left", fontsize=8.5)
    for t in leg.get_texts():
        t.set_color(INK_2)
    for ax in axes:
        ax.set_xticks(edges[:-1])
        ax.set_xticklabels([f"{e:.2f}" for e in edges[:-1]], rotation=90, color=INK_2, fontsize=8)
        ax.set_xlim(edges[0], edges[-1])
        ax.set_ylabel("Complexes", color=INK_2)
    fig.suptitle("Figure 5. Histogram of packing densities for buried atoms (radical-plane Voronoi)", x=0.01, ha="left",
                 color=INK, fontsize=12)
    fig.tight_layout(rect=[0, 0.09, 1, 0.97])
    caption(fig, f"(a) V/Vo for atoms fully buried at the interfaces of {na} complexes, stacked by group.\n"
            f"(b) V'/Vo for the {nb} complexes with resolution ≤ 2.4 Å and interface waters in the file (1jhl has none; the paper\n"
            f"has 36 incl. gift complex *3, not in the PDB). Black: zero-accessibility atoms make up > 60 % of the interface area (%B').\n"
            f"Dashed = paper mean; dotted = mean of this work.", size=8)
    return save(fig, "fig5_packing_density"), dict(na=na, nb=nb, high=len(high))
