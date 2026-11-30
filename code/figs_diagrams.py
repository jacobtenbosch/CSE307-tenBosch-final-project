"""Phase 7: Figure 2 (original schematic), Figure 4 (composition-distance diagram) and a supplementary composition chart."""
import shutil
import statistics

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyBboxPatch, FancyArrowPatch, Ellipse

from fig_common import *

C_A, C_B, C_C, C_W = "#e9c46a", "#1f3a68", "#2a9d8f", "#d62828"
BLUE, GREEN = "#7fb2e5", "#8fd1a8"


def mean_counts():
    """Mean per-side counts of interface atoms of type A/B/C (mean over complexes, comp1 and comp2 averaged)."""
    rows = read_csv(RESULTS / "atom_class_per_complex.csv")
    out = {}
    for k in "ABC":
        out[k] = statistics.mean((float(r[f"n_{k}_comp1"]) + float(r[f"n_{k}_comp2"])) / 2 for r in rows)
    return out, len(rows)


def fig2_supp_copy():
    src = FIGS / "fig2_atom_class_fractions.png"
    dst = FIGS / "fig2_supp_atom_class_fractions.png"
    if src.exists():
        shutil.copyfile(src, dst)
    return dst


def hex_points(n):
    """The n hex-lattice points closest to the origin (ties broken by angle), as an (n, 2) array."""
    pts = []
    for i in range(-12, 13):
        for j in range(-12, 13):
            x, y = i + 0.5 * j, j * np.sqrt(3) / 2
            pts.append((np.hypot(x, y), np.round(np.arctan2(y, x), 6), x, y))
    pts.sort()
    return np.array([[p[2], p[3]] for p in pts[:n]])


def fig2():
    m, ncx = mean_counts()
    nB, nC, nA = (int(round(m[k])) for k in "BCA")
    fig = plt.figure(figsize=(11, 5.6), facecolor=SURFACE)
    # ---------------- (a) side view
    ax = fig.add_axes([0.02, 0.16, 0.48, 0.74])
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 8)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.add_patch(FancyBboxPatch((0.4, 4.35), 9.2, 3.1, boxstyle="round,pad=0.05,rounding_size=0.6", fc=BLUE, ec="none"))
    ax.add_patch(FancyBboxPatch((0.4, 0.55), 9.2, 3.1, boxstyle="round,pad=0.05,rounding_size=0.6", fc=GREEN, ec="none"))
    # atoms along the interface: x positions 1.2 .. 8.8
    xs_top = np.linspace(1.3, 8.7, 9)
    r = 0.42
    cls = ["A", "A", "C", "B", "B", "B", "C", "A", "A"]
    colors = {"A": C_A, "B": C_B, "C": C_C}
    for x, c in zip(xs_top, cls):
        ax.add_patch(Circle((x, 4.15), r, fc=colors[c], ec=INK, lw=0.7))
        ax.add_patch(Circle((x, 3.85), r, fc=colors[c], ec=INK, lw=0.7))
    # waters on the outside rim
    for x, y in [(0.35, 4.0), (9.65, 4.0), (0.25, 4.45), (9.75, 3.6)]:
        ax.add_patch(Circle((x, y), 0.2, fc=C_W, ec="none"))
    ax.text(5, 7.0, "component 1", ha="center", fontsize=10, color=INK)
    ax.text(5, 1.0, "component 2", ha="center", fontsize=10, color=INK)
    # labels
    for x, c, txt in [(1.3, "A", "A"), (3.0, "C", "C"), (5.0, "B", "B"), (8.7, "A", "A")]:
        ax.annotate(txt, (x, 4.6), xytext=(x, 5.7), ha="center", fontsize=11, fontweight="bold", color=INK,
                    arrowprops=dict(arrowstyle="-", color=INK_2, lw=0.8))
    ax.annotate("W", (9.75, 3.6), xytext=(9.5, 2.2), ha="center", fontsize=11, fontweight="bold", color=C_W,
                arrowprops=dict(arrowstyle="-", color=INK_2, lw=0.8))
    ax.set_title("(a) Side view of an interface (schematic)", loc="left", color=INK, fontsize=11)
    # ---------------- (b) top view
    ax2 = fig.add_axes([0.52, 0.16, 0.44, 0.74])
    n = nA + nB + nC
    pts = hex_points(n)
    d = np.hypot(pts[:, 0], pts[:, 1])
    order = np.argsort(d, kind="stable")
    cl = np.empty(n, dtype="<U1")
    cl[order[:nB]] = "B"
    cl[order[nB:nB + nC]] = "C"
    cl[order[nB + nC:]] = "A"
    for (x, y), c in zip(pts, cl):
        ax2.add_patch(Circle((x, y), 0.46, fc=colors[c], ec=INK, lw=0.6))
    ax2.set_xlim(-6.3, 6.3)
    ax2.set_ylim(-6.0, 6.0)
    ax2.set_aspect("equal")
    ax2.axis("off")
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker="o", ls="", markersize=11, mfc=colors[c], mec=INK) for c in "BCA"]
    ax2.legend(handles, [f"B buried: {nB}", f"C contact, not buried: {nC}", f"A peripheral: {nA}"], loc="lower center",
               bbox_to_anchor=(0.5, -0.08), ncol=3, frameon=False, fontsize=9, labelcolor=INK_2)
    ax2.set_title("(b) Top view of one component's interface atoms", loc="left", color=INK, fontsize=11)
    fig.suptitle("Figure 2. Classes of interface atoms (original schematic)", x=0.01, ha="left", color=INK, fontsize=12)
    fig.text(0.01, 0.01,
             "Interface atoms are those that lose accessible surface on complex formation. B: buried (zero accessible area in the complex);\n"
             "C: in contact (within r1 + r2 + 0.5 Å of the partner) but not buried; A: the remaining interface atoms (peripheral). W: interface water.\n"
             f"Drawn numbers = mean per-side counts of this work (n = {ncx} complexes; comp1 and comp2 averaged): B/C/A = {nB}/{nC}/{nA}, total {n} per side.\n"
             "The paper's illustration shows 29/22/28. Original drawing, not copied from the paper.", fontsize=8, color=INK_2, ha="left", va="bottom")
    return save(fig, "fig2_atom_classes_schematic"), (nB, nC, nA)


# ------------------------------------------------------------------ Figure 4
def fig4():
    d = {(r["pair_a"], r["pair_b"]): r for r in read_csv(RESULTS / "aa_distances.csv")}
    pap = {(r["surface_a"], r["surface_b"]): float(r["paper_distance_pct"]) for r in read_csv(REF / "paper_fig4_distances.csv")}
    fig, ax = plt.subplots(figsize=(9, 8.2), facecolor=SURFACE)
    ax.set_xlim(0, 10.6)
    ax.set_ylim(0, 10.6)
    ax.axis("off")
    boxes = {"complexes_surface": (2.0, 8.2), "complexes_interface": (2.0, 4.6),
             "oligomers_surface": (7.0, 9.0), "oligomers_interface": (7.0, 5.0), "oligomers_interior": (7.0, 1.2)}
    names = {"complexes_surface": "Surface", "complexes_interface": "Interface", "oligomers_surface": "Surface",
             "oligomers_interface": "Interface", "oligomers_interior": "Interior"}
    bw, bh = 1.9, 0.8
    for k, (x, y) in boxes.items():
        ax.add_patch(FancyBboxPatch((x - bw / 2, y - bh / 2), bw, bh, boxstyle="square,pad=0", fc="white", ec=INK, lw=1.4))
        ax.text(x, y, names[k], ha="center", va="center", fontsize=12, color=INK)
    ax.text(2.0, 10.0, "Complexes\n(this work, n = 72)", ha="center", fontsize=12, style="italic", color=INK)
    ax.text(7.0, 10.2, "Oligomers (Janin et al. 1988,\nTable 4 columns of the paper)", ha="center", fontsize=11, style="italic", color=INK)

    def edge(a, b, off=(0, 0), rad=0.0, lab_xy=None, ha="center", custom=None):
        (xa, ya), (xb, yb) = boxes[a], boxes[b]
        dx, dy = xb - xa, yb - ya
        L = np.hypot(dx, dy)
        ux, uy = dx / L, dy / L
        # clip start/end at box borders
        def clip(u, v):
            t = min((bw / 2) / abs(u) if abs(u) > 1e-9 else 1e9, (bh / 2) / abs(v) if abs(v) > 1e-9 else 1e9)
            return t + 0.08
        s = (xa + ux * clip(ux, uy), ya + uy * clip(ux, uy))
        e = (xb - ux * clip(ux, uy), yb - uy * clip(ux, uy))
        if custom:
            s, e = custom
        ax.add_patch(FancyArrowPatch(s, e, arrowstyle="<|-|>", mutation_scale=14, lw=1.6, color=INK,
                                     connectionstyle=f"arc3,rad={rad}"))
        r = d[(a, b)]
        ours = float(r["ours_distance"])
        pv = pap[(a, b)]
        mx, my = (s[0] + e[0]) / 2, (s[1] + e[1]) / 2
        if lab_xy:
            mx, my = lab_xy
        ax.text(mx, my, f"{ours:.2f}\n(paper {pv:g})", ha=ha, va="center", fontsize=11, color=INK,
                bbox=dict(boxstyle="round,pad=0.25", fc=SURFACE, ec="none"))

    edge("complexes_surface", "complexes_interface")
    edge("complexes_surface", "oligomers_surface", lab_xy=(4.9, 8.65))
    edge("complexes_interface", "oligomers_interface")
    edge("oligomers_surface", "oligomers_interface")
    edge("oligomers_interface", "oligomers_interior")
    edge("complexes_interface", "oligomers_interior", lab_xy=(4.0, 2.7))
    edge("oligomers_surface", "oligomers_interior", rad=-0.45, lab_xy=(9.7, 5.1), ha="center",
         custom=((7.0 + bw / 2 + 0.08, 9.0), (7.0 + bw / 2 + 0.08, 1.2)))
    ax.set_title("Figure 4. Distances between amino acid compositions", loc="left", color=INK, fontsize=12)
    fig.text(0.01, 0.01, "Distances in % surface area, Δf = sqrt((1/19) Σ (f_i − f_i')²) over the 20 residue types (Table 4); first line: this work "
             "(mean of complexes);\nsecond line: value printed in the paper. Oligomer columns are copied from the paper's Table 4 "
             "(distances among them are recomputed as a check).", fontsize=8, color=INK_2, va="bottom")
    fig.subplots_adjust(left=0.02, right=0.98, top=0.93, bottom=0.07)
    return save(fig, "fig4_amino_acid_distances")


def fig4_supp():
    rows = read_csv(RESULTS / "aa_composition_table4.csv")
    res = [r for r in rows if len(r["residue"]) == 3 and r["residue"].isupper()]
    names = [r["residue"].capitalize() for r in res]
    surf = [float(r["all_A_ours_mean"]) for r in res]
    intf = [float(r["all_B_ours_mean"]) for r in res]
    oi = [float(r["olig_interior"]) for r in res]
    fig, ax = plt.subplots(figsize=(11, 4.8), facecolor=SURFACE)
    style_axes(ax)
    ax.yaxis.get_major_locator().set_params(integer=False)
    x = np.arange(len(res))
    w = 0.27
    ax.bar(x - w, surf, w, color="#9aa5b1", label="Accessible surface of complexes (A)")
    ax.bar(x, intf, w, color=COLORS["Protease-inhibitor"], label="Interface of complexes (B)")
    ax.bar(x + w, oi, w, color=COLORS["Antibody-antigen"], label="Protein interior (oligomers, paper)")
    ax.set_xticks(x)
    ax.set_xticklabels(names, color=INK_2, fontsize=9)
    ax.set_ylabel("% of area", color=INK_2)
    ax.set_ylim(0, 14)
    leg = ax.legend(frameon=False, loc="upper right")
    for t in leg.get_texts():
        t.set_color(INK_2)
    ax.set_title("Figure 4 (supplement). Residue composition: interface vs surface vs interior", loc="left", color=INK, fontsize=12)
    fig.tight_layout(rect=[0, 0.09, 1, 1])
    fig.text(0.01, 0.01, "n = 72 complexes (mean of per-complex % areas); the interior column is the oligomer value copied from the paper's Table 4.\n"
             "The interface composition lies roughly half-way between surface and interior.", fontsize=8, color=INK_2)
    return save(fig, "fig4_supp_interface_vs_surface")
