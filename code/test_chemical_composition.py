#!/usr/bin/env python3
"""Checks of the chemical-type rules, residue mapping, composition distances, and of the real
Phase 4 outputs (run python code/chemical_composition.py first).
Run: python code/test_chemical_composition.py"""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from chemical_composition import (atom_type, parent_of, residue_type, composition_distance,  # noqa: E402
                                  AA20, NONPOLAR, POLAR, CHARGED, NONPROTEIN)

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "outputs" / "results"


def t(parent, atom, element=None):
    return atom_type(parent, atom, element or atom[0])[0]


# --- atom rules: charged
for a in ("NE", "NH1", "NH2", "CZ"):
    assert t("ARG", a) == CHARGED, a
assert t("LYS", "NZ") == CHARGED
for a in ("CG", "OD1", "OD2"):
    assert t("ASP", a) == CHARGED, a
for a in ("CD", "OE1", "OE2"):
    assert t("GLU", a) == CHARGED, a
# Arg/Lys/Asp/Glu carbons outside the charged group stay non-polar
for p, a in (("ARG", "CB"), ("ARG", "CG"), ("ARG", "CD"), ("LYS", "CE"), ("ASP", "CB"), ("GLU", "CG")):
    assert t(p, a) == NONPOLAR, (p, a)
# --- neutral polar
for a in ("N", "O", "OXT", "C"):
    assert t("ALA", a) == POLAR, a
assert t("ASN", "CG") == POLAR and t("GLN", "CD") == POLAR
assert t("ASN", "OD1") == POLAR and t("ASN", "ND2") == POLAR
assert t("MET", "SD") == POLAR and t("CYS", "SG") == POLAR
assert t("SER", "OG") == POLAR and t("THR", "OG1") == POLAR and t("TYR", "OH") == POLAR
assert t("HIS", "ND1") == POLAR and t("HIS", "NE2") == POLAR and t("TRP", "NE1") == POLAR
# --- non-polar
for p, a in (("ALA", "CA"), ("ALA", "CB"), ("PHE", "CZ"), ("TYR", "CE1"), ("TRP", "CH2"),
             ("HIS", "CE1"), ("HIS", "CD2"), ("LEU", "CD1"), ("MET", "CE"), ("PRO", "CD")):
    assert t(p, a) == NONPOLAR, (p, a)
assert t("GLY", "CA") == NONPOLAR
# non-protein groups
assert atom_type(None, "FE", "FE", protein=False) == (NONPROTEIN, None)
# --- every side-chain atom of the 20 residues gets a type without fallback
from chemical_composition import SIDE_ATOMS  # noqa: E402
for p, atoms in SIDE_ATOMS.items():
    for a in atoms:
        ty, rule = atom_type(p, a, a[0])
        assert rule is None and ty in (NONPOLAR, POLAR, CHARGED), (p, a)

# --- modified residues and fallbacks
assert parent_of("MSE", "MET") == "MET" and parent_of("ALA") == "ALA"
assert parent_of("MSE", None) is None and parent_of("UNK") == "UNK" and parent_of("GLX") == "GLX"
assert t("MET", "SD") == POLAR
assert atom_type("MET", "SE", "SE") == (POLAR, "atom not in parent MET: element rule (SE)")
assert atom_type("GLU", "CD2", "C")[0] == NONPOLAR and atom_type("GLU", "OE3", "O")[0] == POLAR
assert atom_type("GLU", "OE1", "O")[0] == CHARGED              # parent rule used when name exists
assert atom_type("SER", "P", "P")[0] == POLAR and atom_type("HIS", "CZ", "C")[0] == NONPOLAR
assert atom_type("UNK", "CA", "C") == (NONPOLAR, None) and atom_type("UNK", "C", "C") == (POLAR, None)
assert atom_type("UNK", "CB", "C")[0] == NONPOLAR and atom_type("UNK", "CB", "C")[1]
for a, exp in (("CB", NONPOLAR), ("CG", NONPOLAR), ("CD", POLAR), ("XE1", POLAR), ("XE2", POLAR)):
    assert atom_type("GLX", a, "C" if a[0] == "C" else "X")[0] == exp, a
for r in ("MSE", "CGU", "UNK", "GLX", "HOH", "NAG"):
    assert residue_type(parent_of(r, None)) == "Others", r
assert residue_type(parent_of("MSE", "MET")) == "MET"

# --- distance formula against the paper's oligomer-only distances
p4 = pd.read_csv(ROOT / "data" / "reference" / "paper_table4.csv").set_index("residue").loc[AA20]
for a, b, exp in (("olig_surface", "olig_interface", 3.7), ("olig_surface", "olig_interior", 3.9),
                  ("olig_interface", "olig_interior", 1.3)):
    d = composition_distance(p4[a], p4[b])
    assert abs(d - exp) <= 0.05, (a, b, d, exp)
assert composition_distance([1.0] * 20, [1.0] * 20) == 0.0
assert abs(composition_distance([0.0] * 19 + [19 ** 0.5], [0.0] * 20) - 1.0) < 1e-12

# --- real outputs
need = [RES / "chemical_character_per_complex.csv", RES / "aa_composition_per_complex.csv",
        RES / "aa_composition_table4.csv", RES / "interface_areas.csv"]
missing = [p for p in need if not p.exists()]
if missing:
    sys.exit(f"missing outputs (run python code/chemical_composition.py): {missing}")
ch = pd.read_csv(RES / "chemical_character_per_complex.csv")
assert len(ch) == 72, len(ch)
sums = ch.nonpolar_pct + ch.polar_pct + ch.charged_pct + ch.non_protein_pct
assert ((sums - 100).abs() < 1e-3).all(), sums[(sums - 100).abs() >= 1e-3]
B = pd.read_csv(RES / "interface_areas.csv").set_index("pdb_code").B
m = ch.set_index("pdb_code")
assert ((m.interface_area_total - B.loc[m.index]).abs() < 0.01).all()
comp = pd.read_csv(RES / "aa_composition_per_complex.csv")
for col in ("A_pct", "B_pct"):
    s = comp.groupby("pdb_code")[col].sum()
    assert ((s - 100).abs() < 1e-3).all(), (col, s[(s - 100).abs() >= 1e-3])
assert comp.groupby("pdb_code").residue_type.nunique().eq(21).all()
t4 = pd.read_csv(RES / "aa_composition_table4.csv").set_index("residue")
rows = AA20 + ["Others"]
for g in ("all", "pi", "ab", "oth"):
    for c in "AB":
        for stat in ("ours_mean", "ours_pooled"):
            s = t4.loc[rows, f"{g}_{c}_{stat}"].sum()
            assert abs(s - 100) < 1e-3, (g, c, stat, s)
print("all chemical composition tests passed")
