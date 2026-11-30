#!/usr/bin/env python3
"""Phase 5b: interface water molecules (Nwat, Table 1 of Lo Conte, Chothia & Janin 1999).

Paper: "Water molecules were assumed to be at the interface if they were within the sum of the van
der Waals radii, plus 1 A, of atoms of both proteins", restricted to structures at 2.4 A or better.

Rule implemented
  A water is an interface water if there is an atom of component 1 AND an atom of component 2 with
      d(water O, atom) <= R_WATER + r_atom + 1.0 A        (inclusive, 1e-9 tolerance)
  R_WATER = 1.40 A is an assumption (the paper does not state it). r_atom is the Phase 2 radius.
  Atoms, components, ligand assignment and radii come from structure_prep.prepare() unchanged.
  Waters are read separately here (structure_prep.parse_pdb is reused as is): oxygen of HOH/DOD only,
  occupancy 0.00 dropped, highest-occupancy altloc kept per (chain, resid, resname). Each water
  counts once. The water's own chain ID plays no role.
Subset: complexes whose paper Table 1 "Res" is <= 2.4 A (data/reference/paper_table1_nwat.csv). PDB
header resolutions are only audited. Paper Nwat values are used for comparison after the calculation.

Usage:
    python code/interface_waters.py [--only CODE ...] [--input PATH] [--pdb-dir PATH]
        [--results-dir PATH] [--logs-dir PATH] [--reference-dir PATH]
(--only writes outputs/results/*.partial.* and outputs/logs/*.partial.* and does not touch the full outputs.)
"""
import argparse
import csv
import re
import statistics
import sys
import traceback
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from radii import RadiusTable
from structure_prep import WATER, parse_pdb, prepare
from compute_interface_areas import read_assignments, write_csv
from paths import DATA, REF, RESULTS, LOGS, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "chain_assignments.csv"
DEFAULT_PDB_DIR = DATA / "raw_pdb"
DEFAULT_REF_DIR = REF
DEFAULT_RESULTS_DIR = RESULTS
DEFAULT_LOGS_DIR = LOGS

R_WATER_A = 1.40        # assumption: not stated in the paper
MARGIN_A = 1.0          # paper: sum of van der Waals radii plus 1 A
GAP_TOL = 1e-9          # inclusive boundary tolerance (as in classify_atoms.py)
RES_CUTOFF_A = 2.4      # paper: structures at 2.4 A or better (2.4 included)

PAPER_N, PAPER_MEAN, PAPER_SD, PAPER_MIN, PAPER_MAX = 36, 18.3, 11.1, 3, 50
PAPER_PI_MEAN, PAPER_PI_SD = 14.6, 4.7   # protease-inhibitor rows, Table 1 footer
PAPER_R, PAPER_PER_100 = 0.5, 1.0        # text: correlation with B, waters per 100 A^2

COMPLEX_FIELDS = ["pdb_code", "class", "resolution_paper", "status", "my_nwat", "paper_nwat",
                  "difference", "n_waters_in_file", "B", "flags", "warnings",
                  "n_ligand_dependent", "n_on_unselected_chain"]
WATER_FIELDS = ["pdb_code", "chain", "resid", "occupancy", "n_comp1_atoms", "n_comp2_atoms",
                "min_gap_comp1", "min_gap_comp2", "ligand_dependent", "on_unselected_chain"]


# ------------------------------------------------------------------ waters

def read_waters(path):
    """Oxygen atoms of HOH/DOD after the occupancy and altloc rules of structure_prep.prepare.
    Returns (waters, n_oxygen_in_file). Hydrogens/deuteriums are ignored."""
    raw, _links, _modres = parse_pdb(path)
    oxy = [a for a in raw if a.resname in WATER and a.element == "O"]
    kept = [a for a in oxy if a.occ != 0.0]
    by_res = defaultdict(list)
    for a in kept:
        by_res[a.res_key].append(a)
    chosen = {}
    for key, ras in by_res.items():
        occ, order = defaultdict(float), []
        for a in ras:
            if a.altloc != " ":
                if a.altloc not in occ:
                    order.append(a.altloc)
                occ[a.altloc] += a.occ
        if order:
            chosen[key] = max(order, key=lambda l: (occ[l], -order.index(l)))
    waters = [a for a in kept if a.altloc == " " or chosen.get(a.res_key) == a.altloc]
    return waters, len(oxy)


def water_contacts(water_xyz, atoms):
    """Per water: for each component, the number of atoms with d <= R_WATER + r + MARGIN and the
    minimum of (d - R_WATER - r - MARGIN) (<= GAP_TOL means in range). atoms need .coord, .radius,
    .component. Returns an (n_water, 4) array: n1, n2, gap1, gap2."""
    out = np.full((len(water_xyz), 4), np.nan)
    out[:, 0:2] = 0
    out[:, 2:4] = np.inf
    if not len(water_xyz) or not atoms:
        return out
    xyz = np.array([a.coord for a in atoms], dtype=float)
    rad = np.array([a.radius for a in atoms], dtype=float)
    comp = np.array([a.component for a in atoms])
    tree = cKDTree(xyz)
    reach = R_WATER_A + float(rad.max()) + MARGIN_A + 1e-6
    wxyz = np.asarray(water_xyz, dtype=float)
    for i, idx in enumerate(tree.query_ball_point(wxyz, reach)):
        if not idx:
            continue
        idx = np.asarray(idx)
        gap = np.linalg.norm(xyz[idx] - wxyz[i], axis=1) - R_WATER_A - rad[idx] - MARGIN_A
        for k, c in enumerate((1, 2)):
            g = gap[comp[idx] == c]
            if len(g):
                out[i, 2 + k] = g.min()
                out[i, k] = int((g <= GAP_TOL).sum())
    return out


def interface_waters(waters, atoms):
    """One dict per water: contacts with each component (all atoms and polymer atoms only)."""
    wxyz = [w.coord for w in waters]
    full = water_contacts(wxyz, atoms)
    poly = water_contacts(wxyz, [a for a in atoms if a.polymer])
    rows = []
    for w, f, p in zip(waters, full, poly):
        iface = f[0] > 0 and f[1] > 0
        iface_poly = p[0] > 0 and p[1] > 0
        rows.append({"chain": w.chain, "resid": w.resid, "occupancy": w.occ,
                     "n_comp1_atoms": int(f[0]), "n_comp2_atoms": int(f[1]),
                     "min_gap_comp1": f[2], "min_gap_comp2": f[3],
                     "interface": bool(iface), "ligand_dependent": bool(iface and not iface_poly)})
    return rows


# ------------------------------------------------------------------ reference / audit

def read_reference(ref_dir):
    rows = []
    with open(ref_dir / "paper_table1_nwat.csv", newline="") as f:
        for r in csv.DictReader(f):
            rows.append({"pdb_code": r["pdb_code"], "paper_code": r["paper_code"],
                         "resolution": float(r["resolution"]),
                         "paper_nwat": int(r["paper_nwat"]) if r["paper_nwat"] != "" else None,
                         "note": r["note"]})
    return rows


def verify_reference(rows, assign_types):
    """The transcription must reproduce the paper's printed summary; returns (lines, problems)."""
    vals = [r["paper_nwat"] for r in rows if r["paper_nwat"] is not None]
    pi = [r["paper_nwat"] for r in rows if r["paper_nwat"] is not None
          and assign_types.get(r["pdb_code"]) == "protease-inhibitor"]
    n_hi = sum(r["resolution"] <= RES_CUTOFF_A for r in rows)
    lines = [f"rows {len(rows)}, with Nwat {len(vals)} (paper {PAPER_N}), rows with Res <= {RES_CUTOFF_A}: {n_hi}",
             f"mean {statistics.mean(vals):.2f} (paper {PAPER_MEAN}), sd {statistics.stdev(vals):.2f} "
             f"(paper {PAPER_SD}), range {min(vals)}-{max(vals)} (paper {PAPER_MIN}-{PAPER_MAX})",
             f"protease-inhibitor n={len(pi)} mean {statistics.mean(pi):.2f} sd {statistics.stdev(pi):.2f} "
             f"(paper {PAPER_PI_MEAN} / {PAPER_PI_SD})"]
    bad = []
    if len(rows) != 75:
        bad.append("expected 75 rows")
    if len(vals) != PAPER_N:
        bad.append("number of Nwat values != 36")
    if abs(statistics.mean(vals) - PAPER_MEAN) > 0.05 or abs(statistics.stdev(vals) - PAPER_SD) > 0.05:
        bad.append("mean/sd differ from the paper")
    if (min(vals), max(vals)) != (PAPER_MIN, PAPER_MAX):
        bad.append("range differs from the paper")
    if abs(statistics.mean(pi) - PAPER_PI_MEAN) > 0.05 or abs(statistics.stdev(pi) - PAPER_PI_SD) > 0.05:
        bad.append("protease-inhibitor mean/sd differ from the paper")
    return lines, bad


def header_resolution(path):
    """REMARK 2 resolution in A, or None (NMR, no value)."""
    with open(path) as f:
        for line in f:
            if line.startswith("REMARK   2 RESOLUTION"):
                m = re.search(r"([\d.]+)\s+ANGSTROM", line)
                return float(m.group(1)) if m else None
            if line.startswith(("REMARK   3", "ATOM  ")):
                break
    return None


# ------------------------------------------------------------------ per complex

def run_one(code, c1, c2, pdb_dir, radii):
    path = pdb_dir / f"{code}.pdb"
    if not path.exists():
        raise FileNotFoundError(f"missing structure file {path}")
    prep = prepare(code, path, c1, c2, radii)
    waters, n_oxy = read_waters(path)
    rows = interface_waters(waters, prep.atoms)
    selected = set(c1) | set(c2)
    for r in rows:
        r["on_unselected_chain"] = r["chain"] not in selected
    return {"prep": prep, "waters": rows, "n_waters": len(waters), "n_oxygen_in_file": n_oxy,
            "n": sum(r["interface"] for r in rows),
            "n_ligand_dependent": sum(r["ligand_dependent"] for r in rows),
            "n_unselected": sum(r["interface"] and r["on_unselected_chain"] for r in rows)}


def read_B(results_dir):
    out = {}
    path = results_dir / "interface_areas.csv"
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r.get("B") not in (None, ""):
                out[r["pdb_code"]] = float(r["B"])
    return out


# ------------------------------------------------------------------ report

def _pearson(x, y):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def write_report(path, partial, ref, ref_lines, subset, rows, failures, audit, n_assign):
    done = [r for r in rows if r["status"] == "ok"]
    matched = [r for r in done if r["paper_nwat"] != ""]
    L = ["# Phase 5b run report: interface water molecules (Nwat)", ""]
    if partial:
        L += ["**Partial run (--only): results are not for the full dataset.**", ""]
    L += [f"Generated {datetime.now(timezone.utc).isoformat(timespec='seconds')}", "",
          "## Subset", "",
          f"- Rule: paper Table 1 Res <= {RES_CUTOFF_A} A (2.4 included), from "
          "`data/reference/paper_table1_nwat.csv`; PDB header resolutions are audited only.",
          f"- Paper rows with Res <= {RES_CUTOFF_A}: {sum(r['resolution'] <= RES_CUTOFF_A for r in ref)} "
          f"(including *3, which is not in the PDB and is not run). In the repo: {len(subset)}.",
          f"- Analysed: {len(done)} of {len(subset)}; failed: {len(failures)}. With a paper Nwat to compare "
          f"against: {len(matched)}.",
          "- Complexes in the subset without a paper Nwat: "
          + (", ".join(r["pdb_code"] for r in done if r["paper_nwat"] == "") or "none")
          + " (the paper prints none for them; they are left out of every paper comparison).",
          "- Substituted entries 1a0o (paper 1a0b) and 2jel (paper 1jel): paper Res "
          + ", ".join(f"{r['pdb_code']} {r['resolution']}" for r in ref if r["pdb_code"] in ("1a0o", "2jel"))
          + f", so both are outside the <= {RES_CUTOFF_A} A subset and are not analysed.",
          "- Gift complexes *1, *2 (Res 2.8) are outside the subset; *3 (Res 1.7, Nwat 31) is inside the "
          "paper's 36 but not in the PDB, so it is not run.", ""]
    for code, msg in failures:
        L.append(f"- FAILED {code}: {msg}")
    L += ["", "Reference transcription check (aborts the run on mismatch):", ""]
    L += [f"- {l}" for l in ref_lines]
    L += ["", "## Header resolution audit (audit only; never used to change the subset)", ""]
    odd = [a for a in audit if a["disagree"]]
    L += [f"- {a['pdb_code']}: paper Res {a['paper']}, PDB header {a['header']}: "
          f"{'paper subset' if a['paper'] <= RES_CUTOFF_A else 'outside paper subset'}, "
          f"header would say {'inside' if a['header'] <= RES_CUTOFF_A else 'outside'}" for a in odd]
    if not odd:
        L.append("- none")
    L.append(f"- Audited complexes: {len(audit)}.")
    L += ["", "## Nwat: mine vs paper", ""]
    if matched:
        mine = [r["my_nwat"] for r in matched]
        pap = [r["paper_nwat"] for r in matched]
        diff = [m - p for m, p in zip(mine, pap)]
        sd = lambda v: statistics.stdev(v) if len(v) > 1 else float("nan")
        L += ["| set | n | mine mean (s.d.) | paper mean (s.d.) | mine range | paper range |",
              "|---|---|---|---|---|---|",
              f"| matched rows (like for like) | {len(matched)} | {statistics.mean(mine):.2f} ({sd(mine):.2f}) "
              f"| {statistics.mean(pap):.2f} ({sd(pap):.2f}) | {min(mine)}-{max(mine)} | {min(pap)}-{max(pap)} |",
              f"| published (incl. *3) | {PAPER_N} | n/a | {PAPER_MEAN} ({PAPER_SD}) | n/a | {PAPER_MIN}-{PAPER_MAX} |",
              "", f"Mean difference (mine - paper): {statistics.mean(diff):+.2f}; mean absolute difference "
              f"{statistics.mean(abs(d) for d in diff):.2f}.",
              f"Exact match: {sum(d == 0 for d in diff)} of {len(diff)}; within +-1: "
              f"{sum(abs(d) <= 1 for d in diff)}; within +-3: {sum(abs(d) <= 3 for d in diff)}.",
              f"Pearson r (mine vs paper, per complex): {_pearson(mine, pap):.3f}.", "",
              "### Largest differences (|mine - paper|, ranked)", "",
              "| code | class | mine | paper | diff | waters in file | B (A^2) | flags |",
              "|---|---|---|---|---|---|---|---|"]
        for r in sorted(matched, key=lambda r: -abs(r["difference"]))[:15]:
            L.append(f"| {r['pdb_code']} | {r['class']} | {r['my_nwat']} | {r['paper_nwat']} | "
                     f"{r['difference']:+d} | {r['n_waters_in_file']} | {r['B']} | {r['flags']} |")
        withB = [r for r in matched if r["B"] != ""]
        L += ["", "## Relation to interface area", ""]
        if len(withB) > 2:
            B = [float(r["B"]) for r in withB]
            n = [r["my_nwat"] for r in withB]
            L += [f"- Pearson r (Nwat vs B), matched rows ({len(withB)}): {_pearson(B, n):.3f} "
                  f"(paper text: about {PAPER_R}).",
                  f"- Waters per 100 A^2 (sum Nwat / sum B x 100), matched rows: {100 * sum(n) / sum(B):.2f} "
                  f"(paper: about {PAPER_PER_100}); mean of per-complex ratios: "
                  f"{statistics.mean(100 * a / b for a, b in zip(n, B)):.2f}."]
            allB = [r for r in done if r["B"] != ""]
            if len(allB) != len(withB):
                Ba = [float(r["B"]) for r in allB]
                na = [r["my_nwat"] for r in allB]
                L.append(f"- All analysed rows ({len(allB)}, includes complexes without a paper value): "
                         f"r = {_pearson(Ba, na):.3f}, {100 * sum(na) / sum(Ba):.2f} waters per 100 A^2.")
    L += ["", "## Audit counts", ""]
    ld = [r for r in done if r["n_ligand_dependent"]]
    un = [r for r in done if r["n_on_unselected_chain"]]
    L += ["- Interface waters that pass only because ligand atoms are counted: "
          + (", ".join(f"{r['pdb_code']} ({r['n_ligand_dependent']})" for r in ld) or "none"),
          "- Interface waters whose own chain ID is an unselected chain (counted, per the rule): "
          + (", ".join(f"{r['pdb_code']} ({r['n_on_unselected_chain']})" for r in un) or "none")]
    L += ["", "## Assumptions and judgement calls (reported, nothing tuned)", "",
          f"- r_water = {R_WATER_A} A, fixed; the paper does not state it. No sensitivity analysis.",
          f"- Cutoff d(O, atom) <= {R_WATER_A} + r_atom + {MARGIN_A} A, inclusive with a {GAP_TOL} tolerance; "
          "r_atom is the Phase 2 radius (paper group radii; logged element fallbacks for other atoms).",
          "- Atoms tested are those of structure_prep.prepare(): selected chains only, modified residues "
          "as protein, ligands in the component the Phase 2 evidence rule gave them, dropped ligands absent.",
          "- A water near only an unselected copy of a complex fails; the water's own chain ID is ignored.",
          "- Waters: oxygen of HOH/DOD only; occupancy 0.00 dropped; highest-occupancy altloc per "
          "(chain, resid, resname); each water counts once regardless of occupancy or number of contacts.",
          "- Paper values are read only for the comparison after the calculation. The paper's mean/s.d. here "
          "are recomputed from the matched rows; the published 18.3 / 11.1 include *3 (31)."]
    Path(path).write_text("\n".join(L) + "\n")


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    ap.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    ap.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR)
    ap.add_argument("--reference-dir", type=Path, default=DEFAULT_REF_DIR)
    ap.add_argument("--only", nargs="+", metavar="CODE",
                    help="run only these PDB codes (outputs get a .partial suffix)")
    a = ap.parse_args()

    assign = read_assignments(a.input)
    types = {}
    with open(a.input, newline="") as f:
        for r in csv.DictReader(f):
            types[r["pdb_code"].strip().lower()] = r["type"]
    ref = read_reference(a.reference_dir)
    ref_lines, bad = verify_reference(ref, types)
    print("Reference data check (paper Table 1 Nwat):")
    for l in ref_lines:
        print("  " + l)
    if bad:
        sys.exit("reference data does not reproduce the paper's summary: " + "; ".join(bad))

    ref_by = {r["pdb_code"]: r for r in ref}
    codes = {c for c, _, _ in assign}
    missing = [c for c in codes if c not in ref_by]
    if missing:
        sys.exit(f"codes without a paper Table 1 row: {missing}")
    subset = [(c, c1, c2) for c, c1, c2 in assign if ref_by[c]["resolution"] <= RES_CUTOFF_A]
    audit = []
    for c, _, _ in assign:
        h = header_resolution(a.pdb_dir / f"{c}.pdb")
        if h is not None:
            p = ref_by[c]["resolution"]
            audit.append({"pdb_code": c, "paper": p, "header": h,
                          "disagree": (p <= RES_CUTOFF_A) != (h <= RES_CUTOFF_A)})
    header_of = {x["pdb_code"]: x for x in audit}
    print(f"Subset (paper Res <= {RES_CUTOFF_A}): {len(subset)} of {len(assign)} repo complexes")
    run = subset
    if a.only:
        want = {c.lower() for c in a.only}
        notin = sorted(want - {c for c, _, _ in subset})
        if notin:
            print(f"not in the subset (skipped): {', '.join(notin)}")
        run = [x for x in subset if x[0] in want]
    suffix = ".partial" if a.only else ""

    radii = RadiusTable()
    B = read_B(a.results_dir)
    rows, water_rows, failures = [], [], []
    for i, (code, c1, c2) in enumerate(run, 1):
        paper = ref_by[code]["paper_nwat"]
        row = {"pdb_code": code, "class": types.get(code, ""), "resolution_paper": ref_by[code]["resolution"],
               "paper_nwat": "" if paper is None else paper, "B": B.get(code, ""), "flags": "",
               "warnings": ""}
        try:
            res = run_one(code, c1, c2, a.pdb_dir, radii)
        except Exception as exc:                   # one failure must not stop the batch
            msg = f"{type(exc).__name__}: {exc}"
            failures.append((code, msg))
            row["status"] = f"skipped: {msg}"
            rows.append(row)
            print(f"[{i}/{len(run)}] {code}: FAILED ({msg})")
            if not isinstance(exc, (ValueError, FileNotFoundError)):
                traceback.print_exc()
            continue
        flags, warn = [], []
        row.update(status="ok", my_nwat=res["n"], n_waters_in_file=res["n_waters"],
                   n_ligand_dependent=res["n_ligand_dependent"], n_on_unselected_chain=res["n_unselected"])
        if paper is not None:
            row["difference"] = res["n"] - paper
        else:
            row["difference"] = ""
        if res["n_waters"] == 0:
            flags.append("NO_WATERS_IN_FILE")
        if paper is None:
            flags.append("NO_PAPER_NWAT")
        if row["B"] == "":
            warn.append("no B in interface_areas.csv")
        h = header_of.get(code)
        if h and h["disagree"]:
            flags.append("HEADER_RES_DISAGREES")
            warn.append(f"PDB header resolution {h['header']} vs paper {h['paper']} (audit only)")
        if res["n_oxygen_in_file"] != res["n_waters"]:
            warn.append(f"{res['n_oxygen_in_file'] - res['n_waters']} water O dropped (zero occupancy/altloc)")
        if res["n_ligand_dependent"]:
            warn.append(f"{res['n_ligand_dependent']} interface water(s) depend on ligand atoms")
        if res["n_unselected"]:
            warn.append(f"{res['n_unselected']} interface water(s) carry an unselected chain ID")
        row["flags"], row["warnings"] = ";".join(flags), "; ".join(warn)
        rows.append(row)
        for w in res["waters"]:
            if w["interface"]:
                water_rows.append({"pdb_code": code, **{k: (round(v, 3) if isinstance(v, float) else v)
                                                       for k, v in w.items()}})
        print(f"[{i}/{len(run)}] {code}: Nwat={res['n']:3d} paper={paper if paper is not None else '-'} "
              f"waters={res['n_waters']}" + (f"  [{row['flags']}]" if flags else ""))

    rd, ld = a.results_dir, a.logs_dir
    write_csv(rd / f"water_per_complex{suffix}.csv", COMPLEX_FIELDS, rows)
    write_csv(rd / f"water_interface_waters{suffix}.csv", WATER_FIELDS, water_rows)
    write_csv(ld / f"water_run_log{suffix}.csv", ["pdb_code", "status", "warnings"],
              [{"pdb_code": r["pdb_code"], "status": r["status"], "warnings": r["warnings"]} for r in rows])
    write_report(rd / f"water_run_report{suffix}.md", bool(a.only), ref, ref_lines,
                 subset, rows, failures, audit, len(assign))
    ok = [r for r in rows if r["status"] == "ok"]
    print(f"\nAnalysed {len(ok)} of {len(run)}; with a paper value: "
          f"{sum(r['paper_nwat'] != '' for r in ok)}; failed: {len(failures)}")
    print(f"Results: {rel(rd / f'water_per_complex{suffix}.csv')}; report water_run_report{suffix}.md")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
