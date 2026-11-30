#!/usr/bin/env python3
"""Phase 3: classify interface atoms as type A / B / C and compare with Table 3.

Definitions (Lo Conte, Chothia & Janin 1999, Recognition Sites / Figure 2):
  interface atom  loses accessible surface on complex formation (area_alone - area_complex > EPS)
  contact atom    within (r1 + r2 + 0.5 A) of an atom of the partner component
  type B (buried) accessible in the free component, zero accessible surface in the complex
  type C          contact, not buried
  type A          interface atom that is not a contact atom (peripheral)
The r1 + r2 + 2.8 A criterion is only a consistency check; violators are logged, never reclassified.
Per-atom areas, radii and chain assignments are exactly those of Phase 2 (sasa.py, radii.py).

Usage:
    python code/classify_atoms.py [--input PATH] [--pdb-dir PATH] [--results-dir PATH]
        [--logs-dir PATH] [--n-slices N] [--only CODE ...]
"""
import argparse
import csv
import sys
import traceback
from collections import defaultdict
from pathlib import Path

import numpy as np

from radii import RadiusTable
from sasa import DEFAULT_N_SLICES
from compute_interface_areas import read_assignments, run_one, write_csv
from plot_interface_areas import group_of
from paths import DATA, REF, RESULTS, LOGS, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "chain_assignments.csv"
DEFAULT_PDB_DIR = DATA / "raw_pdb"
DEFAULT_RESULTS_DIR = RESULTS
DEFAULT_LOGS_DIR = LOGS
REFERENCE = REF / "paper_table3.csv"

EPS = 1e-6              # A^2, float guard for "lost surface" / "zero accessible surface"
CONTACT_MARGIN_A = 0.5  # contact: d <= r1 + r2 + 0.5
INTERFACE_MARGIN_A = 2.8  # consistency check: d <= r1 + r2 + 2.8
GAP_TOL = 1e-9          # inclusive boundary tolerance on distance comparisons
MAIN_CHAIN = {"N", "CA", "C", "O", "OXT"}
GROUPS = ["all_interfaces", "protease_inhibitor", "antibody_antigen", "other_interfaces"]
GROUP_KEY = {"Protease-inhibitor": "protease_inhibitor", "Antibody-antigen": "antibody_antigen",
             "Others": "other_interfaces"}
SUBGROUPS = GROUPS[1:]

ATOM_FIELDS = ["pdb_code", "component", "chain", "resid", "residue", "atom", "element", "radius_A",
               "area_alone", "area_complex", "interface_area", "interface", "contact", "class",
               "atom_group", "min_gap_to_partner"]
ANOMALY_FIELDS = ["pdb_code", "kind", "chain", "resid", "residue", "atom", "detail"]
PER_COMPLEX_FIELDS = (
    ["pdb_code", "group", "n_atoms", "n_interface", "n_A", "n_B", "n_C", "n_contact",
     "n_contact_not_interface", "n_interface_comp1", "n_interface_comp2",
     "n_A_comp1", "n_B_comp1", "n_C_comp1", "n_A_comp2", "n_B_comp2", "n_C_comp2",
     "n_interface_residues", "interface_area_total", "B_from_phase2", "area_per_atom",
     "area_A", "area_B", "area_C", "frac_n_contact", "frac_n_buried", "frac_n_A", "frac_n_C",
     "frac_area_contact", "frac_area_buried", "frac_area_A", "frac_area_C",
     "n_main_chain", "n_side_chain", "n_non_protein",
     "frac_area_main_chain", "frac_area_side_chain", "frac_area_non_protein",
     "accessible_free_total", "accessible_free_main_chain", "accessible_free_side_chain",
     "accessible_free_non_protein",
     "accessible_complex_total", "accessible_complex_main_chain", "accessible_complex_side_chain",
     "accessible_complex_non_protein",
     "n_no_partner_within_2.8", "n_buried_fail_contact", "warnings"])


def atom_group(atom):
    """main_chain / side_chain / non_protein (assumption 3)."""
    if not atom.polymer:
        return "non_protein"
    return "main_chain" if atom.name in MAIN_CHAIN else "side_chain"


def partner_gaps(atoms):
    """Per atom: min over partner-component atoms of (distance - r_i - r_j). Atoms need
    .component (1/2), .radius and .coord."""
    xyz = np.array([a.coord for a in atoms], dtype=float)
    rad = np.array([a.radius for a in atoms], dtype=float)
    comp = np.array([a.component for a in atoms])
    gaps = np.full(len(atoms), np.inf)
    for c in (1, 2):
        mine, other = np.where(comp == c)[0], np.where(comp != c)[0]
        if not len(mine) or not len(other):
            continue
        for s in range(0, len(mine), 500):
            idx = mine[s:s + 500]
            d = np.linalg.norm(xyz[idx, None, :] - xyz[None, other, :], axis=2)
            gaps[idx] = (d - rad[idx, None] - rad[None, other]).min(axis=1)
    return gaps


def classify(atoms, gaps=None):
    """Return one dict per atom: interface_area, interface, contact, class ('A'/'B'/'C'/''),
    atom_group, min_gap, buried, no_partner_2_8."""
    if gaps is None:
        gaps = partner_gaps(atoms)
    out = []
    for a, g in zip(atoms, gaps):
        lost = a.area_alone - a.area_complex
        interface = lost > EPS
        contact = bool(g <= CONTACT_MARGIN_A + GAP_TOL)
        buried = a.area_alone > EPS and a.area_complex < EPS
        cls = ""
        if interface:
            cls = "A" if not contact else ("B" if buried else "C")
        out.append({"interface_area": lost, "interface": interface, "contact": contact,
                    "buried": buried, "class": cls, "atom_group": atom_group(a),
                    "min_gap": float(g),
                    "no_partner_2_8": bool(interface and g > INTERFACE_MARGIN_A + GAP_TOL)})
    return out


def _frac(num, den):
    return num / den if den else float("nan")


def summarize_complex(code, group, atoms, cls, B, warnings):
    """Per-complex counts and fractions from classified atoms."""
    row = {"pdb_code": code, "group": group, "n_atoms": len(atoms), "B_from_phase2": B,
           "warnings": "; ".join(warnings)}
    iface = [(a, c) for a, c in zip(atoms, cls) if c["interface"]]
    n = len(iface)
    cnt = {k: sum(c["class"] == k for _, c in iface) for k in "ABC"}
    area = {k: sum(c["interface_area"] for _, c in iface if c["class"] == k) for k in "ABC"}
    tot = sum(area.values())
    row.update(n_interface=n, n_A=cnt["A"], n_B=cnt["B"], n_C=cnt["C"],
               n_contact=cnt["B"] + cnt["C"],
               n_contact_not_interface=sum(c["contact"] and not c["interface"] for c in cls),
               n_interface_comp1=sum(a.component == 1 for a, _ in iface),
               n_interface_comp2=sum(a.component == 2 for a, _ in iface),
               n_interface_residues=len({(a.chain, a.resid, a.resname) for a, _ in iface if a.polymer}),
               interface_area_total=tot, area_per_atom=_frac(tot, n),
               area_A=area["A"], area_B=area["B"], area_C=area["C"],
               frac_n_contact=_frac(cnt["B"] + cnt["C"], n), frac_n_buried=_frac(cnt["B"], n),
               frac_n_A=_frac(cnt["A"], n), frac_n_C=_frac(cnt["C"], n),
               frac_area_contact=_frac(area["B"] + area["C"], tot),
               frac_area_buried=_frac(area["B"], tot), frac_area_A=_frac(area["A"], tot),
               frac_area_C=_frac(area["C"], tot))
    for comp in (1, 2):
        for k in "ABC":
            row[f"n_{k}_comp{comp}"] = sum(c["class"] == k for a, c in iface if a.component == comp)
    for g in ("main_chain", "side_chain", "non_protein"):
        sel = [(a, c) for a, c in iface if c["atom_group"] == g]
        row[f"n_{g}"] = len(sel)
        row[f"frac_area_{g}"] = _frac(sum(c["interface_area"] for _, c in sel), tot)
    for variant, attr in (("free", "area_alone"), ("complex", "area_complex")):
        total = sum(getattr(a, attr) for a in atoms)
        row[f"accessible_{variant}_total"] = total
        for g in ("main_chain", "side_chain", "non_protein"):
            row[f"accessible_{variant}_{g}"] = _frac(
                sum(getattr(a, attr) for a, c in zip(atoms, cls) if c["atom_group"] == g), total)
    row["n_no_partner_within_2.8"] = sum(c["no_partner_2_8"] for c in cls)
    row["n_buried_fail_contact"] = sum(c["interface"] and c["buried"] and not c["contact"] for c in cls)
    return row


def anomalies(code, atoms, cls, B):
    rows = []

    def add(kind, a, detail):
        rows.append({"pdb_code": code, "kind": kind, "chain": a.chain if a else "",
                     "resid": a.resid if a else "", "residue": a.resname if a else "",
                     "atom": a.name if a else "", "detail": detail})
    for a, c in zip(atoms, cls):
        if c["no_partner_2_8"]:
            add("interface_no_partner_within_r1+r2+2.8", a, f"min_gap={c['min_gap']:.3f}")
        if c["interface"] and c["buried"] and not c["contact"]:
            add("buried_fails_contact_0.5", a, f"min_gap={c['min_gap']:.3f}")
        if a.area_complex - a.area_alone > EPS:
            add("area_gain_on_complex_formation", a,
                f"alone={a.area_alone:.4f} complex={a.area_complex:.4f}")
    s = sum(c["interface_area"] for c in cls if c["interface"])
    if abs(s - B) > 1e-3:
        add("interface_area_sum_differs_from_B", None, f"sum={s:.4f} B={B:.4f}")
    return rows


def atom_rows(code, atoms, cls):
    return [{"pdb_code": code, "component": a.component, "chain": a.chain, "resid": a.resid,
             "residue": a.resname, "atom": a.name, "element": a.element,
             "radius_A": a.radius, "area_alone": round(a.area_alone, 4),
             "area_complex": round(a.area_complex, 4),
             "interface_area": round(c["interface_area"], 4),
             "interface": int(c["interface"]), "contact": int(c["contact"]), "class": c["class"],
             "atom_group": c["atom_group"], "min_gap_to_partner": round(c["min_gap"], 3)}
            for a, c in zip(atoms, cls)]


# ---- aggregation and Table 3 ------------------------------------------------------------

def _nums(rows, key):
    return [float(r[key]) for r in rows if r.get(key) not in (None, "") and float(r[key]) == float(r[key])]


def _mean(v):
    return sum(v) / len(v) if v else float("nan")


def our_values(rows):
    """{(section, category): (mean_of_per_complex, pooled)} for a list of per-complex rows."""
    out = {}

    def ratio_cell(key, num, den):
        out[key] = (_mean([_frac(float(r[num]), float(r[den])) for r in rows if float(r[den])]),
                    _frac(sum(float(r[num]) for r in rows), sum(float(r[den]) for r in rows)))
    m = _mean(_nums(rows, "n_interface"))
    out[("average_number", "atoms_per_interface")] = (m, m)
    for cat, num in (("contact", "n_contact"), ("buried", "n_B")):
        ratio_cell(("A_number_fraction", cat), num, "n_interface")
    for r in rows:
        r["_area_contact"] = float(r["area_B"]) + float(r["area_C"])
    ratio_cell(("B_area_fraction", "contact"), "_area_contact", "interface_area_total")
    ratio_cell(("B_area_fraction", "buried"), "area_B", "interface_area_total")
    for g in ("main_chain", "side_chain", "non_protein"):
        out[("B_area_fraction", g)] = (
            _mean(_nums(rows, f"frac_area_{g}")),
            _frac(sum(float(r[f"frac_area_{g}"]) * float(r["interface_area_total"])
                      for r in rows if float(r["interface_area_total"])),
                  sum(float(r["interface_area_total"]) for r in rows)))
        for v in ("free", "complex"):
            out[(f"accessible_{v}", g)] = (
                _mean(_nums(rows, f"accessible_{v}_{g}")),
                _frac(sum(float(r[f"accessible_{v}_{g}"]) * float(r[f"accessible_{v}_total"])
                          for r in rows),
                      sum(float(r[f"accessible_{v}_total"]) for r in rows)))
    # extra reference rows (not in the paper's table)
    ratio_cell(("A_number_fraction", "C_only"), "n_C", "n_interface")
    ratio_cell(("A_number_fraction", "peripheral_A"), "n_A", "n_interface")
    ratio_cell(("B_area_fraction", "C_only"), "area_C", "interface_area_total")
    ratio_cell(("B_area_fraction", "peripheral_A"), "area_A", "interface_area_total")
    out[("reference_text", "area_per_interface_atom")] = (
        _mean(_nums(rows, "area_per_atom")),
        _frac(sum(float(r["interface_area_total"]) for r in rows), sum(float(r["n_interface"]) for r in rows)))
    out[("reference_text", "residues_per_interface")] = (
        _mean(_nums(rows, "n_interface_residues")), _mean(_nums(rows, "n_interface_residues")))
    for k in "BCA":      # per side: mean over complexes and components
        v = [float(r[f"n_{k}_comp{c}"]) for r in rows for c in (1, 2)]
        out[("reference_text", f"atoms_per_side_{k}")] = (_mean(v), _mean(v))
    return out


def read_paper(path=REFERENCE):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def build_table3(per_complex_rows, paper_rows):
    by_group = {"all_interfaces": per_complex_rows}
    for g in SUBGROUPS:
        by_group[g] = [r for r in per_complex_rows if GROUP_KEY[r["group"]] == g]
    ours = {g: our_values(rs) for g, rs in by_group.items() if rs}
    n_per = {g: len(rs) for g, rs in by_group.items()}
    rows = []

    def emit(section, category, g, quantity, key, paper, status):
        o = ours.get(g, {}).get(key)
        row = {"section": section, "category": category, "quantity": quantity, "group": g,
               "n_complexes": n_per[g], "status": status,
               "ours_mean_of_complexes": "", "ours_pooled": "", "paper": paper,
               "diff_mean": "", "rel_diff_mean": "", "diff_pooled": "", "rel_diff_pooled": ""}
        if o is not None and status != "deferred":
            row["ours_mean_of_complexes"], row["ours_pooled"] = round(o[0], 4), round(o[1], 4)
            if paper not in ("", None):
                p = float(paper)
                for tag, v in (("mean", o[0]), ("pooled", o[1])):
                    row[f"diff_{tag}"] = round(v - p, 4)
                    row[f"rel_diff_{tag}"] = round((v - p) / p, 4) if p else ""
        rows.append(row)

    for pr in paper_rows:
        sec, cat, status = pr["section"], pr["category"], pr["phase3_status"]
        for g in GROUPS:
            emit(sec, cat, g, "interface", (sec, cat), pr[g], status)
        if pr["accessible_surface"] != "":
            for v in ("free", "complex"):
                emit(sec, cat, "all_interfaces", f"accessible_{v}", (f"accessible_{v}", cat),
                     pr["accessible_surface"], "compare")
    for cat in ("C_only", "peripheral_A"):
        for sec in ("A_number_fraction", "B_area_fraction"):
            for g in GROUPS:
                emit(sec, cat, g, "interface", (sec, cat), "", "reference_only")
    text_ref = {"area_per_interface_atom": 9.2, "residues_per_interface": 52,
                "atoms_per_side_B": 29, "atoms_per_side_C": 22, "atoms_per_side_A": 28}
    for cat, p in text_ref.items():
        emit("reference_text", cat, "all_interfaces", "interface", ("reference_text", cat), p,
             "text_value_rough_check")
    return rows


TABLE3_FIELDS = ["section", "category", "quantity", "group", "n_complexes", "status",
                 "ours_mean_of_complexes", "ours_pooled", "paper", "diff_mean", "rel_diff_mean",
                 "diff_pooled", "rel_diff_pooled"]


def write_report(path, table, per_rows, failures, anomaly_rows, n_assign, partial):
    kinds = defaultdict(int)
    for r in anomaly_rows:
        kinds[r["kind"]] += 1
    L = ["# Phase 3 run report — atom classification (A/B/C) and Table 3", ""]
    if partial:
        L += ["**Partial run (--only): results are not for the full dataset.**", ""]
    L += [f"Complexes: {n_assign}, classified: {len(per_rows)}, failed: {len(failures)}.",
          "Radii, preparation and per-atom areas are those of Phase 2; nothing is tuned.",
          f"Float guard: lost surface > {EPS} A^2; buried = alone > {EPS} and complex < {EPS}; "
          f"contact d <= r1+r2+{CONTACT_MARGIN_A}.", ""]
    for code, msg in failures:
        L.append(f"- FAILED {code}: {msg}")
    L += ["", "## Table 3 (ours vs paper; headline = mean of per-complex values, pooled beside it)", "",
          "| section | category | quantity | group | n | ours (mean) | ours (pooled) | paper | diff (mean) | rel diff (mean) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in table:
        if r["group"] != "all_interfaces" and r["section"] != "average_number":
            continue
        L.append("| " + " | ".join(str(r[k]) for k in (
            "section", "category", "quantity", "group", "n_complexes", "ours_mean_of_complexes",
            "ours_pooled", "paper", "diff_mean", "rel_diff_mean")) + " |")
    L += ["", "Subgroup columns, the pooled differences, and the 'buried with water' rows "
          "(deferred to the water phase, left blank) are in `atom_class_table3.csv`.",
          "'contact' = types B+C, 'buried' = type B; C-only and peripheral A rows are extra reference. "
          "Accessible-surface headline is `accessible_free`; `accessible_complex` is listed beside it.",
          "", "## Anomalies (listed in `outputs/logs/atom_class_anomalies.csv`, never forced into a class)", ""]
    for k, v in sorted(kinds.items()):
        L.append(f"- {k}: {v}")
    if not kinds:
        L.append("- none")
    nci = sum(int(r["n_contact_not_interface"]) for r in per_rows)
    L.append(f"- contact atoms without ASA loss (not interface atoms, not classed): {nci}")
    odd = [r for r in per_rows if int(r["n_no_partner_within_2.8"]) or int(r["n_buried_fail_contact"])]
    if odd:
        L += ["", f"{len(odd)} of {len(per_rows)} complexes have at least one consistency-check "
              "violation (per-complex counts in `atom_class_per_complex.csv`, atoms in the anomaly log)."]
    Path(path).write_text("\n".join(L) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    p.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    p.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    p.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR)
    p.add_argument("--n-slices", type=int, default=DEFAULT_N_SLICES)
    p.add_argument("--only", nargs="+", metavar="CODE",
                   help="run only these PDB codes (outputs get a .partial suffix)")
    a = p.parse_args()

    assign = read_assignments(a.input)
    types = {}
    with open(a.input, newline="") as f:
        for r in csv.DictReader(f):
            types[r["pdb_code"].strip().lower()] = r["type"]
    if a.only:
        wanted = {c.lower() for c in a.only}
        assign = [x for x in assign if x[0] in wanted]
    suffix = ".partial" if a.only else ""
    radii = RadiusTable()
    print(f"Atom classification; Lee-Richards n-slices {a.n_slices}; {len(assign)} complexes")

    rd, ld = a.results_dir, a.logs_dir
    rd.mkdir(parents=True, exist_ok=True)
    per_rows, anomaly_rows, failures = [], [], []
    atoms_path = rd / f"atom_classes{suffix}.csv"
    with open(atoms_path, "w", newline="") as fa:
        wa = csv.DictWriter(fa, fieldnames=ATOM_FIELDS)
        wa.writeheader()
        for i, (code, c1, c2) in enumerate(assign, 1):
            try:
                prep, res = run_one(code, c1, c2, a.pdb_dir, radii, a.n_slices)
                cls = classify(prep.atoms)
            except Exception as exc:
                msg = f"{type(exc).__name__}: {exc}"
                failures.append((code, msg))
                print(f"[{i}/{len(assign)}] {code}: FAILED ({msg})")
                if not isinstance(exc, (ValueError, FileNotFoundError)):
                    traceback.print_exc()
                continue
            group = group_of(types.get(code, ""))
            row = summarize_complex(code, group, prep.atoms, cls, res["B"], prep.warnings)
            per_rows.append(row)
            anomaly_rows += anomalies(code, prep.atoms, cls, res["B"])
            wa.writerows(atom_rows(code, prep.atoms, cls))
            print(f"[{i}/{len(assign)}] {code}: {row['n_interface']} interface atoms "
                  f"(A {row['n_A']}, B {row['n_B']}, C {row['n_C']}), "
                  f"area {row['interface_area_total']:.1f} vs B {res['B']:.1f}")

    write_csv(rd / f"atom_class_per_complex{suffix}.csv", PER_COMPLEX_FIELDS,
              [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}
               for r in per_rows])
    write_csv(ld / f"atom_class_anomalies{suffix}.csv", ANOMALY_FIELDS, anomaly_rows)
    table = build_table3(per_rows, read_paper()) if per_rows else []
    write_csv(rd / f"atom_class_table3{suffix}.csv", TABLE3_FIELDS, table)
    write_report(rd / f"atom_class_run_report{suffix}.md", table, per_rows, failures,
                 anomaly_rows, len(assign), bool(a.only))

    print("\n=== Summary ===")
    print(f"Complexes: {len(assign)}, classified: {len(per_rows)}, failed: {len(failures)}")
    print(f"Anomalies logged: {len(anomaly_rows)} -> {rel(ld / f'atom_class_anomalies{suffix}.csv')}")
    print(f"Results: {rel(rd / f'atom_class_table3{suffix}.csv')}")
    for code, msg in failures:
        print(f"  FAILED {code}: {msg}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
