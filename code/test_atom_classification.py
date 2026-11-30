#!/usr/bin/env python3
"""Hand-built checks of the A/B/C atom classification used in classify_atoms.py, plus
area-sum checks on a few real complexes.
Run: python code/test_atom_classification.py"""
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from classify_atoms import atom_group, classify, partner_gaps, EPS  # noqa: E402
from structure_prep import Atom  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def at(comp, x, alone, cplx, name="CA", polymer=True, r=1.0, resname="ALA"):
    return Atom(record="ATOM" if polymer else "HETATM", name=name, altloc=" ", resname=resname,
                chain="A" if comp == 1 else "B", resid="1", x=x, y=0.0, z=0.0, occ=1.0,
                element="C", component=comp, polymer=polymer, radius=r,
                area_alone=alone, area_complex=cplx)


def run(atoms):
    return classify(atoms)


# --- A/B/C logic: partner atom at distance d, radii 1.0 + 1.0 -> gap = d - 2.0
# contact cutoff is r1 + r2 + 0.5 = 2.5 (inclusive)
c = run([at(1, 0.0, 10.0, 0.0), at(2, 2.5, 5.0, 5.0)])           # exactly at cutoff, buried
assert c[0]["contact"] and c[0]["class"] == "B", c[0]
c = run([at(1, 0.0, 10.0, 4.0), at(2, 2.5, 5.0, 5.0)])           # exactly at cutoff, not buried
assert c[0]["contact"] and c[0]["class"] == "C", c[0]
c = run([at(1, 0.0, 10.0, 4.0), at(2, 2.5001, 5.0, 5.0)])        # just outside cutoff
assert not c[0]["contact"] and c[0]["class"] == "A", c[0]
# buried atom failing the contact test is still reported as buried, not forced into a class
c = run([at(1, 0.0, 10.0, 0.0), at(2, 3.0, 5.0, 5.0)])
assert c[0]["buried"] and not c[0]["contact"] and c[0]["class"] == "A" and c[0]["interface"]
assert not c[0]["no_partner_2_8"]                                  # gap 1.0 <= 2.8
# 2.8 consistency check: partner beyond r1+r2+2.8 = 4.8
c = run([at(1, 0.0, 10.0, 9.0), at(2, 4.9, 5.0, 5.0)])
assert c[0]["class"] == "A" and c[0]["no_partner_2_8"]
c = run([at(1, 0.0, 10.0, 9.0), at(2, 4.8, 5.0, 5.0)])           # boundary is inclusive
assert not c[0]["no_partner_2_8"]
# no area loss -> not an interface atom, even in contact; atom already buried in the free
# component is not type B
c = run([at(1, 0.0, 3.0, 3.0), at(2, 2.0, 5.0, 5.0)])
assert c[0]["contact"] and not c[0]["interface"] and c[0]["class"] == ""
c = run([at(1, 0.0, 0.0, 0.0), at(2, 2.0, 5.0, 5.0)])
assert not c[0]["buried"] and c[0]["class"] == ""
# float guard
c = run([at(1, 0.0, 3.0, 3.0 - EPS / 2), at(2, 2.0, 5.0, 5.0)])
assert not c[0]["interface"]
# different radii: r1 + r2 + 0.5 = 1.4 + 1.8 + 0.5 = 3.7
g = partner_gaps([at(1, 0.0, 1, 1, r=1.4), at(2, 3.7, 1, 1, r=1.8)])
assert abs(g[0] - 0.5) < 1e-9 and abs(g[1] - 0.5) < 1e-9
# partner is the other component only: same-component neighbours are ignored
c = run([at(1, 0.0, 10.0, 4.0), at(1, 1.0, 5.0, 5.0), at(2, 10.0, 5.0, 5.0)])
assert not c[0]["contact"]

# --- partition: A + B + C == interface atoms
atoms = [at(1, 0.0, 10.0, 0.0), at(1, 5.0, 8.0, 2.0), at(1, 9.0, 4.0, 4.0),
         at(2, 2.5, 5.0, 5.0), at(2, 7.0, 6.0, 1.0), at(2, 20.0, 6.0, 6.0)]
cl = run(atoms)
by = {k: sum(x["class"] == k for x in cl) for k in "ABC"}
assert sum(by.values()) == sum(x["interface"] for x in cl)
assert all(x["class"] == "" for x in cl if not x["interface"])

# --- main chain / side chain / non-protein
for n in ("N", "CA", "C", "O", "OXT"):
    assert atom_group(at(1, 0, 1, 1, name=n)) == "main_chain", n
for n in ("CB", "CG", "OG1", "NZ", "OD1"):
    assert atom_group(at(1, 0, 1, 1, name=n)) == "side_chain", n
assert atom_group(at(1, 0, 1, 1, name="O", polymer=False, resname="NAG")) == "non_protein"
assert atom_group(at(1, 0, 1, 1, name="CA", polymer=False, resname="CA")) == "non_protein"

# --- real complexes: interface-atom areas sum to B of Phase 2, A+B+C partition
from compute_interface_areas import read_assignments, run_one  # noqa: E402
from radii import RadiusTable  # noqa: E402

b_ref = {}
with open(ROOT / "outputs" / "results" / "interface_areas.csv", newline="") as f:
    for r in csv.DictReader(f):
        if r["B"]:
            b_ref[r["pdb_code"]] = float(r["B"])
assign = {c: (c1, c2) for c, c1, c2 in read_assignments(ROOT / "data" / "chain_assignments.csv")}
radii = RadiusTable()
for code in ("2ptc", "1avw", "1tco"):
    prep, res = run_one(code, *assign[code], ROOT / "data" / "raw_pdb", radii, 100)
    cl = classify(prep.atoms)
    s = sum(x["interface_area"] for x in cl if x["interface"])
    assert abs(s - res["B"]) < 1e-3 and abs(s - b_ref[code]) < 1e-2, (code, s, res["B"], b_ref[code])
    n = sum(x["interface"] for x in cl)
    assert n == sum(x["class"] in "ABC" and x["class"] != "" for x in cl)
    assert all(x["contact"] for x in cl if x["class"] == "C")
    assert all(x["buried"] for x in cl if x["class"] == "B")
print("all classification checks passed")
