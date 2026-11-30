#!/usr/bin/env python3
"""Hand-built checks of the interface-water rule in interface_waters.py, on tiny synthetic structures.
Run: python code/test_interface_waters.py"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from radii import RadiusTable  # noqa: E402
from structure_prep import prepare  # noqa: E402
import interface_waters as iw  # noqa: E402

RADII = RadiusTable()
_serial = [0]


def line(rec, name, resname, chain, resid, xyz, occ=1.0, alt=" ", el="C"):
    _serial[0] += 1
    nm = f" {name:<3}" if len(name) < 4 else name
    return (f"{rec:<6}{_serial[0]:>5} {nm}{alt}{resname:>3} {chain}{resid:>4}    "
            f"{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{occ:6.2f}{1.0:6.2f}          {el:>2}\n")


def atom(chain, resid, xyz, name="CB", resname="ALA", **kw):
    return line("ATOM", name, resname, chain, resid, xyz, **kw)


def water(resid, xyz, chain="W", **kw):
    return line("HETATM", kw.pop("name", "O"), kw.pop("resname", "HOH"), chain, resid, xyz,
                el=kw.pop("el", "O"), **kw)


def analyse(text, c1=("A",), c2=("B",)):
    """Write the synthetic PDB, run prepare + the water test. Returns (prep, rows)."""
    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "t.pdb"
        p.write_text(text + "END\n")
        prep = prepare("test", p, list(c1), list(c2), RADII)
        waters, _ = iw.read_waters(p)
        return prep, iw.interface_waters(waters, prep.atoms)


def n_iface(rows):
    return sum(r["interface"] for r in rows)


A0 = atom("A", 1, (0, 0, 0))                    # component 1 atom at the origin
r_ala = None


def cutoff():
    """1.40 + r + 1.0 for the test atom (the Phase 2 radius of ALA CB)."""
    prep, _ = analyse(A0 + atom("B", 1, (50, 0, 0)))
    r = prep.atoms[0].radius
    return iw.R_WATER_A + r + iw.MARGIN_A, r


CUT, R = cutoff()
assert abs(CUT - (1.40 + R + 1.0)) < 1e-12 and R > 1.0

# 1. within the cutoff of both components -> interface water
_, rows = analyse(A0 + atom("B", 1, (6, 0, 0)) + water(1, (3, 0, 0)))
assert n_iface(rows) == 1 and rows[0]["n_comp1_atoms"] == 1 and rows[0]["n_comp2_atoms"] == 1

# 2. within the cutoff of one component only -> not an interface water (either side)
_, rows = analyse(A0 + atom("B", 1, (30, 0, 0)) + water(1, (3, 0, 0)))
assert n_iface(rows) == 0 and rows[0]["n_comp1_atoms"] == 1 and rows[0]["n_comp2_atoms"] == 0
_, rows = analyse(A0 + atom("B", 1, (6, 0, 0)) + water(1, (30, 0, 0)) + water(2, (9.2, 0, 0)))
assert n_iface(rows) == 0                       # 30: none; 9.2: comp 2 only (3.2 away), comp 1 9.2 away

# 3. exact boundary: d = CUT passes, just inside passes, just outside fails (water 3 A from the
#    partner atom, which is well inside its own cutoff)
for d, expect in ((CUT - 0.01, 1), (CUT, 1), (CUT + 0.01, 0)):
    _, rows = analyse(A0 + atom("B", 1, (d + 3, 0, 0)) + water(1, (d, 0, 0)))
    assert n_iface(rows) == expect, (d, expect, rows)
    gap = rows[0]["min_gap_comp1"]
    assert (gap <= iw.GAP_TOL) == bool(expect), (d, gap)

# 4. occupancy-0.00 water is ignored (also leaves n_waters unchanged)
text = A0 + atom("B", 1, (6, 0, 0)) + water(1, (3, 0, 0), occ=0.0)
with tempfile.TemporaryDirectory() as dd:
    pp = Path(dd) / "t.pdb"
    pp.write_text(text)
    ws, n_oxy = iw.read_waters(pp)
    assert ws == [] and n_oxy == 1
_, rows = analyse(text)
assert rows == []
_, rows = analyse(A0 + atom("B", 1, (6, 0, 0)) + water(1, (3, 0, 0), occ=0.5))
assert n_iface(rows) == 1                        # partial occupancy still counts once

# 5. a water near only an unselected chain (chain C is listed in neither component) fails
text = (A0 + atom("B", 1, (50, 0, 0)) + atom("C", 1, (6, 0, 0)) + water(1, (3, 0, 0)))
_, rows = analyse(text)
assert n_iface(rows) == 0 and rows[0]["n_comp2_atoms"] == 0
# ... and the water's own chain ID is irrelevant: labelled with the unselected chain it still counts
_, rows = analyse(A0 + atom("B", 1, (6, 0, 0)) + atom("C", 1, (80, 0, 0)) + water(1, (3, 0, 0), chain="C"))
assert n_iface(rows) == 1

# 6. a ligand assigned to a component counts toward that side. Water 3 A from the comp-1 atom and
#    3 A from a ZN that sits 2 A from the only comp-2 polymer atom (so ZN goes to component 2 by
#    contacts); the comp-2 polymer atom itself is out of the water's range.
zn = line("HETATM", "ZN", "ZN", "B", 2, (6, 0, 0), el="ZN")
text = A0 + atom("B", 1, (8, 0, 0)) + zn + water(1, (3, 0, 0))
prep, rows = analyse(text)
zatoms = [a for a in prep.atoms if a.resname == "ZN"]
assert len(zatoms) == 1 and zatoms[0].component == 2 and not zatoms[0].polymer
assert n_iface(rows) == 1 and rows[0]["ligand_dependent"]
# without the ligand the same water fails
_, rows = analyse(A0 + atom("B", 1, (8, 0, 0)) + water(1, (3, 0, 0)))
assert n_iface(rows) == 0

# 7. altlocs: the highest-occupancy label per water is kept; a blank-altloc water is always kept
text = (atom("A", 1, (0, 0, 0)) + atom("B", 1, (6, 0, 0))
        + water(1, (3, 0, 0), alt="A", occ=0.3) + water(1, (20, 0, 0), alt="B", occ=0.7)
        + water(2, (3, 1, 0)))
with tempfile.TemporaryDirectory() as dd:
    pp = Path(dd) / "t.pdb"
    pp.write_text(text)
    ws, n_oxy = iw.read_waters(pp)
    assert n_oxy == 3 and len(ws) == 2
    assert {(w.resid, w.altloc) for w in ws} == {("1", "B"), ("2", " ")}
_, rows = analyse(text)
assert len(rows) == 2 and n_iface(rows) == 1     # altloc B (far away) kept; the blank-altloc water passes

# 8. hydrogens / deuteriums of a water are ignored, DOD is read as a water
text = (A0 + atom("B", 1, (6, 0, 0)) + water(1, (3, 0, 0), name="H1", el="H")
        + water(1, (3, 0.9, 0), name="H2", el="H") + water(2, (3, 0, 0.5), resname="DOD"))
_, rows = analyse(text)
assert len(rows) == 1 and rows[0]["resid"] == "2" and n_iface(rows) == 1

# 9. a water touching many atoms on both sides is counted once
text = (A0 + atom("A", 2, (0, 1.5, 0)) + atom("A", 3, (0, -1.5, 0))
        + atom("B", 1, (6, 0, 0)) + atom("B", 2, (6, 1.5, 0)) + water(1, (3, 0, 0)))
_, rows = analyse(text)
assert len(rows) == 1 and n_iface(rows) == 1
assert rows[0]["n_comp1_atoms"] == 3 and rows[0]["n_comp2_atoms"] == 2

print("all interface-water checks passed")
