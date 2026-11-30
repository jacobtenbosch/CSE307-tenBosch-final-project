#!/usr/bin/env python3
"""Run the whole reproduction of

    Lo Conte, L., Chothia, C. & Janin, J. (1999). The atomic structure of protein-protein
    recognition sites. J. Mol. Biol. 285, 2177-2198.            (OriginalPaper.pdf)

from the folder that holds code/ and data/:

    python runProject.py

No arguments, no prompts, no network. Needed beforehand: the Python environment (requirements.txt or
environment.yml) and the licensed program HBPLUS (see readme.txt). Everything generated goes into outputs/,
which may be empty or missing; delete its contents and run again to regenerate it.

HOW data/ BECOMES THE PAPER'S RESULTS  (the scripts below are run in this order; each is in code/)
-------------------------------------------------------------------------------------------------
 0. Preflight (this file): Python packages, input files and HBPLUS are present.

 1. compute_interface_areas.py --sensitivity
        data/raw_pdb (72 complexes) + data/chain_assignments.csv + data/radii
        -> interface area B of every complex (Lee-Richards, FreeSASA); slice-number check.
        -> outputs/results/interface_areas.csv                          [Figure 1, Tables 1 and 2]
 2. classify_atoms.py
        Interface atoms split into peripheral (A), contact (C) and buried (B).
        -> outputs/results/atom_classes.csv, atom_class_table3.csv      [Figure 2, Table 3]
 3. chemical_composition.py              needs 1 and 2
        Non-polar / neutral polar / charged area, amino-acid composition and distances.
        -> chemical_character_*.csv, aa_composition_*.csv               [Figures 3, 4; Tables 4, 6]
 4. hbond_interface.py                   runs HBPLUS live
        Hydrogen bonds between the two components.
        -> hbond_per_complex.csv, hbond_table5.csv                      [Tables 1 and 5]
 5. interface_waters.py                  needs 1
        Interface water molecules for the complexes at <= 2.4 A resolution.
        -> water_per_complex.csv, water_interface_waters.csv            [Table 1, Figure 6]
 6. voronoi_vo.py
        data/vo_monomers (monomeric structures) -> reference atomic volumes Vo, both tessellation rules.
        -> vo_table_radical.csv, vo_table_bisector.csv
 7. voronoi_packing.py                   needs 1, 2, 6
        Packing ratios V/Vo and V'/Vo with the adopted radical-plane rule.
        -> voronoi_per_complex.csv, voronoi_group_stats.csv             [Figure 5, Table 6]
 8. voronoi_packing.py --rule both       needs 7
        The same with both rules side by side (justifies the choice of rule); files end in _both_rules.
 9. plot_atom_classes.py, plot_chemical_character.py
        Working plots of steps 2 and 3.
10. make_tables.py                       needs 1-7
        Tables 1-6 of the paper, this work beside the paper's values.   -> outputs/results/tables/
11. make_figures.py --render-fig6        needs 1-7 and 9
        THE GRAPHS THAT SHOW THE REPRODUCTION: Figures 1-5 redrawn from the new results, with the paper's
        values marked, and per-complex "this work vs paper" scatter plots.   -> outputs/figures/
        The extra PyMOL rendering of Figure 6 is made only if PyMOL is found; otherwise it is skipped.
12. make_fig6_viewer.py                  needs 5
        Figure 6 as an offline WebGL page for Google Chrome.   -> outputs/figures/fig6_viewer.html
13. test_*.py (seven files)
        Checks of the rules, of the geometry and of table cells against their source files.

Not run here (they are not needed to get from data/ to the results; see readme.txt):
    fetch_structures.py, voronoi_select.py   download from the internet (their results are already in data/)
    assign_chains.py                         drafts the chain assignment that was then reviewed and hand-edited
    ligand_rule_report.py                    compares with results in the development repository's git history
    fit_fig6_view.py                         one-off estimate of the 1JTG viewing angle stored in data/
    fig6_*.pml                               PyMOL commands used while making the hand-made Figure 6 panels
"""
import csv
import importlib
import os
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parent
CODE = ROOT / "code"
DATA = ROOT / "data"
OUT = ROOT / "outputs"
LOGS = OUT / "logs"
RESULTS = OUT / "results"
TABLES = RESULTS / "tables"
FIGS = OUT / "figures"

# (script, arguments, rough seconds on an Apple M1 Pro, files that must exist afterwards)
STAGES = [
    ("compute_interface_areas.py", ["--sensitivity"], 60,
     [RESULTS / "interface_areas.csv", RESULTS / "nslices_sensitivity.csv"]),
    ("classify_atoms.py", [], 20, [RESULTS / "atom_classes.csv", RESULTS / "atom_class_table3.csv"]),
    ("chemical_composition.py", [], 10, [RESULTS / "chemical_character_table6.csv", RESULTS / "aa_composition_table4.csv"]),
    ("hbond_interface.py", [], 15, [RESULTS / "hbond_per_complex.csv", RESULTS / "hbond_table5.csv"]),
    ("interface_waters.py", [], 10, [RESULTS / "water_per_complex.csv", RESULTS / "water_interface_waters.csv"]),
    ("voronoi_vo.py", [], 120, [RESULTS / "vo_table_radical.csv", RESULTS / "vo_table_bisector.csv"]),
    ("voronoi_packing.py", [], 20, [RESULTS / "voronoi_per_complex.csv", RESULTS / "voronoi_group_stats.csv"]),
    ("voronoi_packing.py", ["--rule", "both"], 10,
     [RESULTS / "voronoi_per_complex_both_rules.csv", FIGS / "fig5_packing_density_both_rules.png"]),
    ("plot_atom_classes.py", [], 3, [FIGS / "fig2_atom_class_fractions.png"]),
    ("plot_chemical_character.py", [], 3, [FIGS / "fig3_phase4_chemical_character.png"]),
    ("make_tables.py", [], 20, [TABLES / f"{n}.csv" for n in (
        "table1_complexes", "table2_conformation_change", "table3_atom_classes", "table4_aa_composition",
        "table5_polar_interactions", "table6_chemical_character_packing")]),
    ("make_figures.py", ["--render-fig6"], 60, [FIGS / f"{n}.png" for n in (
        "fig1_interface_area_histogram", "fig2_atom_classes_schematic", "fig3_chemical_character_histograms",
        "fig4_amino_acid_distances", "fig5_packing_density", "supp_parity_B")]),
    ("make_fig6_viewer.py", [], 15, [FIGS / "fig6_viewer.html"]),
] + [(f"test_{n}.py", [], 10, []) for n in (
    "atom_classification", "ligand_assignment", "hbond_classification", "chemical_composition",
    "interface_waters", "voronoi", "figures_tables")]

# per-complex tables in which every row must have succeeded
FAILURE_COLUMNS = {"compute_interface_areas.py": (RESULTS / "interface_areas.csv", "warnings"),
                   "classify_atoms.py": (RESULTS / "atom_class_per_complex.csv", "warnings"),
                   "hbond_interface.py": (RESULTS / "hbond_per_complex.csv", "status"),
                   "interface_waters.py": (RESULTS / "water_per_complex.csv", "status")}


def stop(message):
    print(f"\nSTOPPED: {message}", file=sys.stderr, flush=True)
    sys.exit(1)


def preflight():
    if sys.version_info < (3, 12):
        stop(f"Python {sys.version.split()[0]} is too old; use Python 3.14 as in environment.yml / requirements.txt.")
    missing = []
    for name in ("numpy", "pandas", "scipy", "matplotlib", "freesasa"):
        try:
            importlib.import_module(name)
        except ImportError as exc:
            missing.append(f"{name} ({exc})")
    if missing:
        stop("Python packages are missing from this environment:\n  " + "\n  ".join(missing)
             + f"\nInstall them with:  {Path(sys.executable).name} -m pip install -r requirements.txt")

    with open(DATA / "chain_assignments.csv", newline="", encoding="utf-8") as f:
        codes = [r["pdb_code"] for r in csv.DictReader(f)]
    with open(DATA / "reference" / "vo_monomers.csv", newline="", encoding="utf-8") as f:
        monomers = [r["entry"] for r in csv.DictReader(f)]
    absent = [p for p in [DATA / "raw_pdb" / f"{c}.pdb" for c in codes]
              + [DATA / "vo_monomers" / f"{m}.pdb.gz" for m in monomers] if not p.is_file()]
    if absent:
        stop(f"{len(absent)} input files are missing from data/, for example {absent[0].relative_to(ROOT)}")

    sys.path.insert(0, str(CODE))
    import hbplus_io
    try:
        exe = hbplus_io.find_executable()
    except hbplus_io.HbplusError:
        places = "\n".join(f"  {i}. {what}" for i, (what, _) in enumerate(hbplus_io.candidates(), 1))
        stop("HBPLUS was not found. It is required for the hydrogen-bond analysis and is licensed software,\n"
             "so it is not included here. Places searched, in order:\n" + places +
             "\nTo fix this, do one of the following and run this script again:\n"
             "  - set the environment variable HBPLUS_EXE to the full path of the hbplus executable\n"
             "    (macOS/Linux:  export HBPLUS_EXE=/path/to/hbplus    Windows:  set HBPLUS_EXE=C:\\path\\hbplus.exe)\n"
             "  - put hbplus (or hbplus.exe) in a folder listed on PATH\n"
             "  - put the executable at ~/hbplus_build/hbplus\n"
             "The results were produced with HBPLUS version 3.2.")
    print(f"preflight ok: Python {sys.version.split()[0]}, {len(codes)} complexes, {len(monomers)} listed "
          f"monomers, HBPLUS found ({exe.name})", flush=True)


def run_stage(number, script, args, outputs, env):
    log = LOGS / f"stage{number:02d}_{Path(script).stem}{'_both' if 'both' in args else ''}.log"
    start = time.time()
    with open(log, "w", encoding="utf-8") as f:
        f.write(f"$ python code/{script} {' '.join(args)}\n")
        f.flush()
        r = subprocess.run([sys.executable, str(CODE / script), *args], cwd=ROOT, env=env, stdout=f,
                           stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    # generated files never carry this computer's folder names
    text = log.read_text(encoding="utf-8", errors="replace")
    log.write_text(text.replace(str(ROOT) + os.sep, "").replace(str(ROOT), "."), encoding="utf-8")
    where = log.relative_to(ROOT).as_posix()
    tail = "\n".join(log.read_text(encoding="utf-8", errors="replace").splitlines()[-25:])
    if r.returncode != 0:
        stop(f"code/{script} failed (exit code {r.returncode}). Last lines of {where}:\n{tail}")
    gone = [p.relative_to(ROOT).as_posix() for p in outputs if not p.is_file()]
    if gone:
        stop(f"code/{script} finished but did not write: {', '.join(gone)}. See {where}:\n{tail}")
    if script in FAILURE_COLUMNS:
        table, column = FAILURE_COLUMNS[script]
        with open(table, newline="", encoding="utf-8") as f:
            bad = [row["pdb_code"] for row in csv.DictReader(f)
                   if row.get(column, "").startswith(("FAILED", "skipped"))]
        if bad:
            stop(f"code/{script} could not process: {', '.join(bad)}. See {where} and "
                 f"{table.relative_to(ROOT).as_posix()}.")
    if script == "make_figures.py":
        for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("[fig6]") and "skipped" in line:
                print(f"    note: {line[7:]}")
    return time.time() - start


def main():
    started = time.time()
    preflight()
    cache = OUT / "cache"
    for d in (OUT, LOGS, RESULTS, FIGS, cache / "mpl"):
        d.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, PYTHONUTF8="1", PYTHONDONTWRITEBYTECODE="1", PYTHONUNBUFFERED="1", PYTHONHASHSEED="0",
               MPLCONFIGDIR=str(cache / "mpl"), MPLBACKEND="Agg")
    total = sum(s[2] for s in STAGES)
    print(f"{len(STAGES)} stages; roughly {total // 60}-{total // 60 + 4} minutes on a recent laptop.\n", flush=True)
    for i, (script, args, seconds, outputs) in enumerate(STAGES, 1):
        print(f"[{i:2d}/{len(STAGES)}] code/{script} {' '.join(args)}  (about {seconds} s) ...", flush=True)
        took = run_stage(i, script, args, outputs, env)
        print(f"        done in {took:.0f} s   (elapsed {time.time() - started:.0f} s)", flush=True)
    print(f"\nFinished successfully in {(time.time() - started) / 60:.1f} minutes. All tests passed.\n"
          "Figures:       outputs/figures/            (Figure 6: open outputs/figures/fig6_viewer.html in Chrome)\n"
          "Tables 1-6:    outputs/results/tables/\n"
          "Run reports:   outputs/results/*.md\n"
          "How to read them against the paper: readme.txt")
    return 0


if __name__ == "__main__":
    sys.exit(main())
