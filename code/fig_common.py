"""Shared helpers for Phase 7 (figures and tables). Reporting only: nothing here recomputes science.

Paper values are comparison overlays only; they never alter, filter or tune the project's numbers.
"""
import csv
import statistics
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from plot_interface_areas import COLORS, SURFACE, INK, INK_2, GRID, GROUPS, group_of
from paths import DATA, ROOT, RESULTS, REF, FIGS, TABLES, rel

SCRIPT_DIR = Path(__file__).resolve().parent

# repo code -> code used in the paper
PAPER_CODE = {"1a0o": "1a0b", "2jel": "1jel"}
PAPER_CODE_NOTE = "Repo 1a0o = paper 1a0b (CheA-CheY); repo 2jel = paper 1jel (Fab Jel42-HPr, superseded entry)."
GIFT = ["*1", "*2", "*3"]
NA = "n/a (not in PDB)"
GROUP_N = {"Protease-inhibitor": 24, "Antibody-antigen": 17, "Others": 31}  # sizes in this project's data


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fnum(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def types():
    return {r["pdb_code"]: r["type"] for r in read_csv(DATA / "chain_assignments.csv")}


def groups_by_code():
    return {c: group_of(t) for c, t in types().items()}


def save(fig, name, outdir=FIGS):
    """PNG at 300 dpi plus a PDF of the same figure."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    fig.savefig(outdir / f"{name}.png", dpi=300, facecolor=SURFACE)
    fig.savefig(outdir / f"{name}.pdf", facecolor=SURFACE)
    plt.close(fig)
    return outdir / f"{name}.png"


def style_axes(ax):
    ax.set_facecolor(SURFACE)
    ax.tick_params(colors=INK_2)
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.yaxis.get_major_locator().set_params(integer=True)


def stacked_hist(ax, values_by_group, edges, order=GROUPS):
    """Flat stacked bars; groups drawn bottom to top in `order` (paper: protease-inhibitor at the bottom)."""
    bottom = np.zeros(len(edges) - 1)
    width = np.diff(edges)
    for g in order:
        c, _ = np.histogram(values_by_group[g], bins=edges)
        ax.bar(edges[:-1], c, bottom=bottom, width=width, align="edge", color=COLORS[g],
               edgecolor=SURFACE, linewidth=1.0, label=f"{g} ({len(values_by_group[g])})")
        bottom += c
    return bottom


def legend_paper_order(ax, **kw):
    """Legend top-to-bottom: Others, Antibody-antigen, Protease-inhibitor (as in the paper's figures)."""
    h, l = ax.get_legend_handles_labels()
    leg = ax.legend(h[::-1], l[::-1], frameon=False, **kw)
    for t in leg.get_texts():
        t.set_color(INK_2)
    return leg


def caption(fig, text, y=0.01, size=8.5):
    fig.text(0.01, y, text, ha="left", va="bottom", fontsize=size, color=INK_2, wrap=True)


# ----------------------------------------------------------------------------- tables
def fmt(x, nd=0, blank=""):
    v = fnum(x)
    if v is None:
        return blank
    return f"{v:.{nd}f}"


def fmt_signed(x, nd=0, blank=""):
    v = fnum(x)
    if v is None:
        return blank
    return f"{v:+.{nd}f}"


def mean_sd(vals):
    vals = [v for v in vals if v is not None]
    if not vals:
        return None, None
    return statistics.mean(vals), (statistics.stdev(vals) if len(vals) > 1 else None)


def write_table_files(name, header, rows, title, footnotes, outdir=TABLES):
    """rows: list of (style, [cells]); style in normal|section|mean|na. Writes CSV and Markdown."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    with open(outdir / f"{name}.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for style, cells in rows:
            w.writerow(cells)
    md = [f"**{title}**", "", "| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for style, cells in rows:
        cells = [str(c).replace("|", "/") for c in cells]
        if style == "section":
            cells = [f"**{cells[0]}**"] + cells[1:]
        md.append("| " + " | ".join(cells) + " |")
    md.append("")
    md += [f"- {n}" for n in footnotes]
    (outdir / f"{name}.md").write_text("\n".join(md) + "\n", encoding="utf-8")


def render_table_png(name, header, rows, title, footnotes, widths=None, outdir=TABLES,
                     aligns=None, fontsize=9, row_h=0.27, fig_w=11.0, wrap_col=None, wrap_chars=60):
    """Render rows as a clean image (300 dpi). widths: relative column widths. Returns the PNG path."""
    import textwrap
    n = len(header)
    widths = widths or [1] * n
    aligns = aligns or ["left"] + ["right"] * (n - 1)
    tw = sum(widths)
    xs = np.cumsum([0] + widths) / tw
    # optional wrapping of one long text column
    prepared = []
    for style, cells in rows:
        cells = list(cells)
        nl = 1
        if wrap_col is not None and len(cells[wrap_col]) > wrap_chars:
            cells[wrap_col] = "\n".join(textwrap.wrap(cells[wrap_col], wrap_chars))
            nl = cells[wrap_col].count("\n") + 1
        prepared.append((style, cells, nl))
    foot = []
    for t in footnotes:
        foot += textwrap.wrap(t, int(fig_w * 11.5)) or [""]
    total_lines = sum(nl for _, _, nl in prepared) + 0.6 * len(prepared) * 0.0
    body_h = (total_lines + 0.35 * len(prepared)) * row_h
    head_h = row_h * 2.4
    title_h = row_h * 1.8
    foot_h = row_h * 0.85 * (len(foot) + 1)
    fig_h = title_h + head_h + body_h + foot_h
    fig = plt.figure(figsize=(fig_w, fig_h), facecolor=SURFACE)
    ax = fig.add_axes([0.015, 0, 0.97, 1])
    ax.set_xlim(0, 1)
    ax.set_ylim(0, fig_h)
    ax.axis("off")
    y = fig_h - title_h * 0.55
    ax.text(0, y, title, fontsize=fontsize + 2, fontweight="bold", color=INK, va="center")
    y = fig_h - title_h
    ax.plot([0, 1], [y, y], color=INK, lw=1.2)
    hh = head_h
    for j, h in enumerate(header):
        ha = aligns[j]
        x = xs[j] + (0.004 if ha == "left" else (xs[j + 1] - xs[j]) - 0.004 if ha == "right" else (xs[j + 1] - xs[j]) / 2)
        ax.text(x, y - hh / 2, h, fontsize=fontsize, fontweight="bold", color=INK, va="center", ha=ha,
                linespacing=1.15)
    y -= hh
    ax.plot([0, 1], [y, y], color=INK, lw=0.8)
    for style, cells, nl in prepared:
        h = (nl + 0.35) * row_h
        if style == "mean":
            ax.add_patch(plt.Rectangle((0, y - h), 1, h, color="#eeede9", lw=0))
        if style == "section":
            ax.add_patch(plt.Rectangle((0, y - h), 1, h, color="#e4eaf2", lw=0))
        for j, c in enumerate(cells):
            if c == "" and style == "section":
                continue
            ha = aligns[j] if style != "section" else "left"
            x = xs[j] + (0.004 if ha == "left" else (xs[j + 1] - xs[j]) - 0.004 if ha == "right" else (xs[j + 1] - xs[j]) / 2)
            col = INK
            if style == "na" or str(c).startswith("n/a"):
                col = "#8a8984"
            ax.text(x, y - h / 2, c, fontsize=fontsize, color=col, va="center", ha=ha,
                    fontweight="bold" if style in ("section", "mean") else "normal", linespacing=1.15)
        y -= h
    ax.plot([0, 1], [y, y], color=INK, lw=1.2)
    y -= row_h * 0.7
    for line in foot:
        ax.text(0, y, line, fontsize=fontsize - 1.5, color=INK_2, va="center")
        y -= row_h * 0.85
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    p = outdir / f"{name}.png"
    fig.savefig(p, dpi=300, facecolor=SURFACE)
    plt.close(fig)
    return p
