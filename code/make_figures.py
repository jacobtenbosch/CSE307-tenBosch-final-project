#!/usr/bin/env python3
"""Phase 7 orchestrator: all figures of Lo Conte et al. (1999) from this project's results (no science recomputed).

Usage: python code/make_figures.py [--only fig1 fig2 fig3 fig4 fig5 fig6 supp] [--render-fig6]
The scripted Figure 6 needs PyMOL (code/render_fig6.py) and is skipped without it; its PNGs are only re-rendered
with --render-fig6 or if missing. The WebGL version of Figure 6 is made by code/make_fig6_viewer.py.
"""
import argparse
import subprocess
import sys
from pathlib import Path

import figs_hist
import figs_diagrams
import figs_parity
import fig6_montage
import render_fig6
from fig_common import FIGS
from paths import CODE, rel


def do_fig1():
    return figs_hist.fig1()


def do_fig2():
    figs_diagrams.fig2_supp_copy()
    return figs_diagrams.fig2()


def do_fig3():
    main = figs_hist.fig3(5.0, "fig3_chemical_character_histograms")
    figs_hist.fig3(2.0, "fig3_supp_chemical_character_2pct")
    return main


def do_fig4():
    figs_diagrams.fig4_supp()
    return figs_diagrams.fig4()


def do_fig5():
    return figs_hist.fig5()


def do_fig6(render=False):
    """Scripted PyMOL renderings of 1cho, 1dvf and 1got. Optional: skipped, never fatal, without PyMOL."""
    need = [c for c in ("1cho", "1dvf", "1got") if not (FIGS / "fig6" / f"{c}.png").exists()]
    if render or need:
        pymol = render_fig6.find_pymol()
        if pymol is None:
            return "skipped: PyMOL not found (set PYMOL_EXE or put pymol on PATH); the WebGL viewer does not need it"
        r = subprocess.run([sys.executable, str(CODE / "render_fig6.py"), "--pymol", pymol])
        if r.returncode:
            return "skipped: PyMOL was found but rendering failed (see the messages above)"
    return fig6_montage.fig6()


def do_supp():
    return figs_parity.all_parity()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", nargs="*", default=["fig1", "fig2", "fig3", "fig4", "fig5", "fig6", "supp"])
    ap.add_argument("--render-fig6", action="store_true")
    a = ap.parse_args()
    fn = dict(fig1=do_fig1, fig2=do_fig2, fig3=do_fig3, fig4=do_fig4, fig5=do_fig5, supp=do_supp,
              fig6=lambda: do_fig6(a.render_fig6))
    for k in a.only:
        out = fn[k]()
        if isinstance(out, tuple):
            out = (rel(out[0]),) + out[1:]
        elif isinstance(out, Path):
            out = rel(out)
        print(f"[{k}]", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
