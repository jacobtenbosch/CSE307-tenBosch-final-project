#!/usr/bin/env python3
"""Compute interface area B = ASA(c1) + ASA(c2) - ASA(complex) for every complex.

Reads data/chain_assignments.csv (columns pdb_code, component_1_chains,
component_2_chains) and data/raw_pdb/<code>.pdb. Lee-Richards, probe 1.4 A, the
paper's radii (data/radii/).

Usage:
    python code/compute_interface_areas.py [--input PATH] [--pdb-dir PATH]
        [--results-dir PATH] [--logs-dir PATH] [--n-slices N] [--only CODE ...]
        [--sensitivity] [--no-plot]
"""
import argparse
import csv
import math
import sys
import traceback
from pathlib import Path

from radii import RadiusTable
from structure_prep import prepare
from sasa import interface_areas, DEFAULT_N_SLICES
import plot_interface_areas
from paths import DATA, RESULTS, LOGS, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "chain_assignments.csv"
DEFAULT_PDB_DIR = DATA / "raw_pdb"
DEFAULT_RESULTS_DIR = RESULTS
DEFAULT_LOGS_DIR = LOGS
DEFAULT_FIGURE = plot_interface_areas.DEFAULT_OUT

SENSITIVITY_CODES = ["2ptc", "1tco", "2trc"]
SENSITIVITY_SLICES = [20, 50, 100, 200]
TOL = 1e-6

RESULT_FIELDS = [
    "pdb_code", "asa_component_1", "asa_component_2", "asa_complex", "B",
    "B_component_1", "B_component_2", "n_atoms_component_1", "n_atoms_component_2",
    "n_radius_fallbacks", "warnings",
]
FALLBACK_FIELDS = ["pdb_code", "chain", "residue", "resid", "atom", "element",
                   "radius_A", "reason"]
LIGAND_FIELDS = ["pdb_code", "chain", "resid", "residue", "chain_id_component", "contacts_comp1",
                 "contacts_comp2", "evidence", "assignment", "n_atoms", "LINK", "contacts", "flag",
                 "area_lost_A2"]
MODRES_FIELDS = ["pdb_code", "residue", "chain", "resid", "identified_by", "parent",
                 "outcome"]


def read_assignments(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        out.append((r["pdb_code"].strip().lower(),
                    [c.strip() for c in r["component_1_chains"].split(",") if c.strip()],
                    [c.strip() for c in r["component_2_chains"].split(",") if c.strip()]))
    return out


def run_one(code, c1, c2, pdb_dir, radii, n_slices):
    path = pdb_dir / f"{code}.pdb"
    if not path.exists():
        raise FileNotFoundError(f"missing structure file {path}")
    prep = prepare(code, path, c1, c2, radii)
    res = interface_areas(prep, n_slices)
    for row, _ in prep.ligand_groups:
        row["area_lost_A2"] = round(sum(a.area_alone - a.area_complex
                                        for a in row["_atoms"]), 2) if row.get("_atoms") else 0.0
    return prep, res


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def sanity_checks(result_rows, n_expected):
    problems = []
    if len(result_rows) != n_expected:
        problems.append(f"row count {len(result_rows)} != {n_expected} input complexes")
    for r in result_rows:
        if r["B"] == "":
            continue
        code = r["pdb_code"]
        b, b1, b2 = r["B"], r["B_component_1"], r["B_component_2"]
        for name, v in (("B", b), ("B_component_1", b1), ("B_component_2", b2)):
            if v < -TOL:
                problems.append(f"{code}: {name} = {v:.4f} < 0")
        if abs(b - (b1 + b2)) > 1e-4:
            problems.append(f"{code}: B != B_component_1 + B_component_2")
        if r["asa_complex"] > r["asa_component_1"] + r["asa_component_2"] + TOL:
            problems.append(f"{code}: ASA(complex) > ASA(c1) + ASA(c2)")
    return problems


def sensitivity(assign, pdb_dir, radii, out_path):
    lookup = {c: (c1, c2) for c, c1, c2 in assign}
    rows = []
    for code in SENSITIVITY_CODES:
        if code not in lookup:
            continue
        vals = {}
        for n in SENSITIVITY_SLICES:
            _, res = run_one(code, *lookup[code], pdb_dir, radii, n)
            vals[n] = res["B"]
            rows.append({"pdb_code": code, "n_slices": n, "B": round(res["B"], 3)})
        spread = max(vals.values()) - min(vals.values())
        print(f"  {code}: B at n-slices {SENSITIVITY_SLICES} = "
              f"{[round(vals[n], 1) for n in SENSITIVITY_SLICES]}  max|dB| = {spread:.2f} A^2 "
              f"({100 * spread / vals[100]:.3f}%)")
    write_csv(out_path, ["pdb_code", "n_slices", "B"], rows)
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    p.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    p.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    p.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR)
    p.add_argument("--n-slices", type=int, default=DEFAULT_N_SLICES)
    p.add_argument("--only", nargs="+", metavar="CODE",
                   help="run only these PDB codes (outputs get a .partial suffix)")
    p.add_argument("--sensitivity", action="store_true",
                   help="also write outputs/results/nslices_sensitivity.csv")
    p.add_argument("--no-plot", action="store_true")
    a = p.parse_args()

    assign = read_assignments(a.input)
    if a.only:
        wanted = {c.lower() for c in a.only}
        assign = [x for x in assign if x[0] in wanted]
    suffix = ".partial" if a.only else ""
    radii = RadiusTable()
    print(f"Lee-Richards, probe 1.4 A, n-slices {a.n_slices}; {len(assign)} complexes")

    results, fallbacks, ligands, modres, failures = [], [], [], [], []
    for i, (code, c1, c2) in enumerate(assign, 1):
        try:
            prep, res = run_one(code, c1, c2, a.pdb_dir, radii, a.n_slices)
        except Exception as exc:                      # a failing complex never stops the run
            msg = f"{type(exc).__name__}: {exc}"
            failures.append((code, msg))
            results.append({"pdb_code": code, "warnings": f"FAILED: {msg}"})
            print(f"[{i}/{len(assign)}] {code}: FAILED ({msg})")
            if not isinstance(exc, (ValueError, FileNotFoundError)):
                traceback.print_exc()
            continue
        results.append({
            "pdb_code": code, **{k: v for k, v in res.items()},
            "n_atoms_component_1": prep.n1, "n_atoms_component_2": prep.n2,
            "n_radius_fallbacks": len(prep.fallback_rows),
            "warnings": "; ".join(prep.warnings),
        })
        fallbacks += prep.fallback_rows
        ligands += prep.ligand_rows
        modres += prep.modres_rows
        print(f"[{i}/{len(assign)}] {code}: B = {res['B']:.1f} A^2 "
              f"(c1 {prep.n1} atoms, c2 {prep.n2} atoms, {len(prep.fallback_rows)} fallbacks)")
        if code == "1tco":
            fk = [r for r in prep.ligand_rows if r["residue"] == "FK5"]
            for r in fk:
                share = 100 * r["area_lost_A2"] / res["B_component_1"] if res["B_component_1"] else float("nan")
                print(f"    1tco FK506 (FK5, chain {r['chain']}): {r['assignment']} via "
                      f"{r['evidence']}; area lost {r['area_lost_A2']:.1f} A^2 = {share:.1f}% of "
                      f"B_component_1")

    rd, ld = a.results_dir, a.logs_dir
    write_csv(rd / f"interface_areas{suffix}.csv", RESULT_FIELDS,
              [{k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()}
               for r in results])
    write_csv(ld / f"radius_fallback_log{suffix}.csv", FALLBACK_FIELDS, fallbacks)
    write_csv(ld / f"ligand_assignment_log{suffix}.csv", LIGAND_FIELDS, ligands)
    write_csv(ld / f"modified_residue_log{suffix}.csv", MODRES_FIELDS, modres)

    if a.sensitivity:
        print("n-slices sensitivity:")
        sensitivity(read_assignments(a.input), a.pdb_dir, radii, rd / "nslices_sensitivity.csv")

    numeric = [dict(r, **{k: float(r[k]) for k in
                          ("B", "B_component_1", "B_component_2", "asa_component_1",
                           "asa_component_2", "asa_complex")}) if r.get("B") not in (None, "")
               else dict(r, B="") for r in results]
    problems = sanity_checks(numeric, len(assign))

    if not a.no_plot and not a.only:
        total, missing, per = plot_interface_areas.make_figure(
            rd / "interface_areas.csv", a.input, DEFAULT_FIGURE)
        print(f"Figure: {total} complexes {per} -> {rel(DEFAULT_FIGURE)}")

    print("\n=== Summary ===")
    print(f"Complexes: {len(assign)}, computed: {len(assign) - len(failures)}, "
          f"failed: {len(failures)}")
    print(f"Radius fallbacks logged: {len(fallbacks)} atoms -> {rel(ld / f'radius_fallback_log{suffix}.csv')}")
    print(f"Results: {rel(rd / f'interface_areas{suffix}.csv')}")
    for code, msg in failures:
        print(f"  FAILED {code}: {msg}")
    for pr in problems:
        print(f"  SANITY CHECK FAILED: {pr}")
    if not problems:
        print("Sanity checks passed.")
    return 1 if failures or problems else 0


if __name__ == "__main__":
    sys.exit(main())
