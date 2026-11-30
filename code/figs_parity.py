"""Phase 7 supplementary: parity plots, this work vs the paper, per complex (paper values are comparison only)."""
import numpy as np
import matplotlib.pyplot as plt

from fig_common import *

NAMED = {"1mkw", "1a0o", "2jel", "1tco", "1cho", "1dan"}


def paper_B():
    out = {}
    for r in read_csv(REF / "paper_table1_B_transcribed.csv"):
        out[r["paper_code"]] = float(r["paper_B"])
    return out


def pairs():
    P = {}
    pb = paper_B()
    P["B"] = ([(r["pdb_code"], float(r["B"]), pb.get(PAPER_CODE.get(r["pdb_code"], r["pdb_code"])))
               for r in read_csv(RESULTS / "interface_areas.csv")], "Interface area B (Å²)", 0)
    P["nhb"] = ([(r["pdb_code"], fnum(r["my_nhb"]), fnum(r["paper_nhb"])) for r in read_csv(RESULTS / "hbond_per_complex.csv")],
                "Interface hydrogen bonds Nhb", 0)
    P["nwat"] = ([(r["pdb_code"], fnum(r["my_nwat"]), fnum(r["paper_nwat"])) for r in read_csv(RESULTS / "water_per_complex.csv")],
                 "Interface waters Nwat", 0)
    v = read_csv(RESULTS / "voronoi_per_complex.csv")
    P["V_over_Vo"] = ([(r["pdb_code"], fnum(r["V_over_Vo_radical"]), fnum(r["paper_V_over_Vo"])) for r in v], "V/Vo (radical plane)", 3)
    P["Vp_over_Vo"] = ([(r["pdb_code"], fnum(r["Vp_over_Vo_radical"]), fnum(r["paper_Vp_over_Vo"])) for r in v
                        if fnum(r["n_waters"], 0) > 0], "V'/Vo (radical plane)", 3)
    c = [r for r in read_csv(RESULTS / "chemical_character_table6.csv") if r["kind"] == "per_complex" and r["quantity"] == "nonpolar_pct"]
    P["nonpolar"] = ([(r["pdb_code"], fnum(r["ours"]), fnum(r["paper"])) for r in c], "Non-polar interface area (%)", 1)
    return P


def parity(key, data, label, nd):
    pts = [(c, m, p) for c, m, p in data if m is not None and p is not None]
    codes = [c for c, _, _ in pts]
    m = np.array([x[1] for x in pts])
    p = np.array([x[2] for x in pts])
    r = np.corrcoef(m, p)[0, 1]
    diff = m - p
    fig, ax = plt.subplots(figsize=(6.4, 6.2), facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    lo, hi = min(m.min(), p.min()), max(m.max(), p.max())
    pad = (hi - lo) * 0.06
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color=INK_2, lw=1, ls="--", label="identity")
    ax.scatter(p, m, s=26, color=COLORS["Protease-inhibitor"], edgecolor=SURFACE, lw=0.6, zorder=3)
    order = np.argsort(-np.abs(diff))
    lab = set(order[:5]) | {i for i, c in enumerate(codes) if c in NAMED}
    for i in lab:
        ax.annotate(codes[i] if codes[i] not in PAPER_CODE else f"{codes[i]} (paper {PAPER_CODE[codes[i]]})",
                    (p[i], m[i]), xytext=(5, 4), textcoords="offset points", fontsize=8, color=INK)
    ax.set_xlim(lo - pad, hi + pad)
    ax.set_ylim(lo - pad, hi + pad)
    ax.set_aspect("equal")
    ax.set_xlabel(f"Paper: {label}", color=INK_2)
    ax.set_ylabel(f"This work: {label}", color=INK_2)
    ax.tick_params(colors=INK_2)
    ax.grid(color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.set_title(f"{label}: n = {len(pts)}, r = {r:.3f}, mean difference {diff.mean():+.{max(nd,1)+1}f}", loc="left",
                 color=INK, fontsize=10.5)
    return save(fig, f"supp_parity_{key}"), dict(n=len(pts), r=r, mean_diff=diff.mean())


def all_parity():
    out = {}
    for k, (d, label, nd) in pairs().items():
        out[k] = parity(k, d, label, nd)[1]
    return out
