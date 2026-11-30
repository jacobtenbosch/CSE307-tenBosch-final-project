#!/usr/bin/env python3
"""Before/after report for the ligand-assignment rule change (outputs/results/ligand_rule_change_report.md).

'Before' is the version of the results/logs committed at --before-ref (default HEAD), 'after' is the
working tree. Paper values are not used.

Usage:
    python code/ligand_rule_report.py [--before-ref REF]
"""
import argparse
import io
import subprocess
import sys
from pathlib import Path

import pandas as pd

from paths import ROOT, OUT, RESULTS, rel

PROJECT_ROOT = ROOT
FILES = {"areas": "results/interface_areas.csv", "per": "results/atom_class_per_complex.csv",
         "t3": "results/atom_class_table3.csv", "lig": "logs/ligand_assignment_log.csv"}
TOL = 1e-4


def before(ref, name):
    try:
        txt = subprocess.run(["git", "show", f"{ref}:{name}"], cwd=PROJECT_ROOT, capture_output=True,
                             text=True, check=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        sys.exit(f"error: cannot read {name} at git ref '{ref}'. This report compares the current outputs with "
                 "result files committed in the development repository before the ligand-rule change. That git "
                 "history is not part of this submission repository, so there is nothing to compare against here.")
    return pd.read_csv(io.StringIO(txt), dtype=str, keep_default_na=False)


def after(name):
    return pd.read_csv(OUT / name, dtype=str, keep_default_na=False)


def md(df):
    if df.empty:
        return "_none_\n"
    cols = list(df.columns)
    L = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        L.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(L) + "\n"


def atoms_by_assignment(lig):
    d = lig.assign(n=lig.n_atoms.astype(int))
    return d.groupby(["pdb_code", "assignment"]).n.sum()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--before-ref", default="HEAD")
    a = ap.parse_args()
    B = {k: before(a.before_ref, v) for k, v in FILES.items()}
    A = {k: after(v) for k, v in FILES.items()}

    ob, nb = atoms_by_assignment(B["lig"]), atoms_by_assignment(A["lig"])
    tot = pd.concat([ob.rename("atoms_before"), nb.rename("atoms_after")], axis=1).fillna(0).astype(int)
    changed_codes = sorted({c for (c, _), r in tot.iterrows() if r.atoms_before != r.atoms_after})

    L = ["# Ligand-assignment rule change: before / after", "",
         f"Before = results/logs committed at `{a.before_ref}`; after = working tree. No paper values "
         "are used here. The rule: a LINK to one component decides; otherwise the component with more "
         "contacts (polymer atoms within 4.5 A); the chain ID is only a tiebreak; every disagreement "
         "is flagged. Ligands on unlisted polymer chains are still dropped (audit only).", "",
         f"Ligand log rows: {len(B['lig'])} before, {len(A['lig'])} after (LINK-bonded residues are "
         "now one cluster per row). Compared at the level of atoms assigned per component per complex.",
         "", "## 1. Ligand groups whose assignment changed", ""]
    if not changed_codes:
        L.append("_none_\n")
    for code in changed_codes:
        L += [f"### {code}", "", "Before:", ""]
        cols = ["chain", "resid", "residue", "assignment", "n_atoms"]
        L += [md(B["lig"][B["lig"].pdb_code == code][cols]), "After:", ""]
        cols2 = ["chain", "resid", "residue", "chain_id_component", "contacts_comp1",
                 "contacts_comp2", "evidence", "assignment", "n_atoms", "flag"]
        L += [md(A["lig"][A["lig"].pdb_code == code][cols2])]
    L += ["Complexes whose per-component ligand atom totals changed: " +
          (", ".join(changed_codes) or "none") + ".", ""]

    # areas
    m = B["areas"].merge(A["areas"], on="pdb_code", suffixes=("_before", "_after"))
    changed_B = m[(m.B_before.astype(float) - m.B_after.astype(float)).abs() > TOL].pdb_code.tolist()
    affected = sorted(set(changed_codes) | set(changed_B))
    L += ["## 2. Changes in interface area B and non-protein fraction", "",
          "Complexes with any change in B (> 1e-4 A^2): " + (", ".join(changed_B) or "none"), ""]
    rows = []
    pm = B["per"].merge(A["per"], on="pdb_code", suffixes=("_b", "_a"))
    for code in affected:
        r = m[m.pdb_code == code].iloc[0]
        p = pm[pm.pdb_code == code].iloc[0]
        rows.append({"pdb_code": code,
                     "B before": r.B_before, "B after": r.B_after,
                     "comp1 atoms b/a": f"{r.n_atoms_component_1_before}/{r.n_atoms_component_1_after}",
                     "comp2 atoms b/a": f"{r.n_atoms_component_2_before}/{r.n_atoms_component_2_after}",
                     "non-protein area frac before": p.frac_area_non_protein_b,
                     "non-protein area frac after": p.frac_area_non_protein_a,
                     "interface atoms b/a": f"{p.n_interface_b}/{p.n_interface_a}",
                     "A/B/C before": f"{p.n_A_b}/{p.n_B_b}/{p.n_C_b}",
                     "A/B/C after": f"{p.n_A_a}/{p.n_B_a}/{p.n_C_a}"})
    L += [md(pd.DataFrame(rows))]
    # any other complex whose Phase 3 numbers moved
    other = []
    for _, p in pm.iterrows():
        if p.pdb_code in affected:
            continue
        for c in ("n_interface", "n_A", "n_B", "n_C", "interface_area_total"):
            if abs(float(p[c + "_b"]) - float(p[c + "_a"])) > TOL:
                other.append(f"{p.pdb_code}:{c}")
    L += ["Other complexes whose Phase 3 counts/areas changed: " + (", ".join(other) or "none"), ""]

    # table 3
    t = B["t3"].merge(A["t3"], on=["section", "category", "quantity", "group"], suffixes=("_b", "_a"))
    mv = []
    for _, r in t.iterrows():
        for col in ("ours_mean_of_complexes", "ours_pooled"):
            x, y = r[col + "_b"], r[col + "_a"]
            if x == "" or y == "":
                continue
            if abs(float(x) - float(y)) > TOL:
                mv.append({"section": r.section, "category": r.category, "quantity": r.quantity,
                           "group": r.group, "column": col, "before": x, "after": y,
                           "paper": r.paper_a, "diff vs paper before": r.diff_mean_b if col.endswith("complexes") else r.diff_pooled_b,
                           "diff vs paper after": r.diff_mean_a if col.endswith("complexes") else r.diff_pooled_a})
    L += ["## 3. Phase 3 Table 3 cells that changed", "",
          "(The paper column and differences are shown for information only; nothing was adjusted.)", "",
          md(pd.DataFrame(mv))]

    # flags
    lig = A["lig"]
    fl = lig[lig.flag.str.contains("disagrees|overrides|dropped ligand contacts", regex=True)]
    L += ["## 4. Every ligand flagged for chain-ID disagreement, LINK override or rule-2 audit hit", "",
          md(fl[["pdb_code", "chain", "resid", "residue", "chain_id_component", "contacts_comp1",
                 "contacts_comp2", "evidence", "assignment", "flag"]]),
          "Rule 2 (ligand on an unlisted polymer chain) was not changed. Rows above containing "
          "'dropped ligand contacts component N' are dropped ligands that touch a kept component; "
          "this is reported for your decision.", "",
          "## 5. Phase 5a (HBPLUS)", "",
          "`hbplus_io.write_clean_pdb` keeps a HETATM atom only if its residue is a modified residue "
          "treated as protein (MODRES / peptide bond); every other HETATM group is skipped. Ligand "
          "assignment therefore does not reach HBPLUS and the Phase 5a results are unaffected; "
          "HBPLUS was not re-run.", ""]
    out = RESULTS / "ligand_rule_change_report.md"
    out.write_text("\n".join(L))
    print(f"wrote {rel(out)}; changed ligand groups in: {', '.join(changed_codes) or 'none'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
