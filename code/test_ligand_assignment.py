#!/usr/bin/env python3
"""Hand-built checks of the ligand -> component rule in structure_prep.py (LINK, then contacts,
then chain-ID tiebreak). Run: python code/test_ligand_assignment.py"""
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from radii import RadiusTable  # noqa: E402
from structure_prep import AmbiguousLigand, _decide_cluster, prepare  # noqa: E402

COMP_OF = {"A": 1, "B": 2}


def decide(linked=None, contacts=None, chain_comp=None, unlisted=False):
    return _decide_cluster("X", linked or {}, contacts or {}, COMP_OF, chain_comp, unlisted)


# --- pure decision logic
# the 1got case: chain letter says component 2, all contacts are with component 1
c, ev, fl = decide(contacts={"A": 91}, chain_comp=2)
assert (c, ev) == (1, "contacts") and "chain ID component 2 disagrees" in fl, (c, ev, fl)
# contact majority, chain ID agrees: no disagreement flag
c, ev, fl = decide(contacts={"A": 5, "B": 17}, chain_comp=2)
assert (c, ev) == (2, "contacts") and "disagrees" not in fl
# LINK to one component wins even against a contact majority for the other component
c, ev, fl = decide(linked={"A": 1}, contacts={"A": 4, "B": 40}, chain_comp=2)
assert (c, ev) == (1, "LINK") and "LINK overrides contact majority (4 vs 40)" in fl, (c, ev, fl)
c, ev, fl = decide(linked={"A": 1}, contacts={"A": 40, "B": 4})
assert (c, ev) == (1, "LINK") and "overrides" not in fl
# LINK to both components falls back to the larger contact count; equal raises
c, ev, fl = decide(linked={"A": 1, "B": 1}, contacts={"A": 4, "B": 16})
assert (c, ev) == (2, "LINK to both, larger contacts")
try:
    decide(linked={"A": 1, "B": 1}, contacts={"A": 4, "B": 4})
    raise SystemExit("tie with LINK to both did not raise")
except AmbiguousLigand:
    pass
# true tie without a chain-ID tiebreak raises; with one, the chain ID decides and is logged
try:
    decide(contacts={"A": 3, "B": 3})
    raise SystemExit("tie did not raise")
except AmbiguousLigand:
    pass
c, ev, fl = decide(contacts={"A": 3, "B": 3}, chain_comp=2)
assert (c, ev) == (2, "chain-ID tiebreak (tied contacts)")
# no contacts: chain ID decides if there is one, otherwise the ligand is dropped
assert decide(chain_comp=1)[:2] == (1, "chain-ID tiebreak (no contacts)")
assert decide()[:2] == (None, "no contact")
# contacts only with an unlisted chain count for neither component
assert decide(contacts={"Q": 50}, chain_comp=1)[:2] == (1, "chain-ID tiebreak (no contacts)")
# ligand on an unlisted polymer chain stays dropped; contacts with kept components are flagged
c, ev, fl = decide(contacts={"A": 55}, unlisted=True)
assert c is None and "contacts component 1 (55 atoms)" in fl
c, ev, fl = decide(contacts={}, unlisted=True)
assert c is None and fl == ""


# --- end to end through prepare() with synthetic coordinates
def pdb_line(rec, serial, name, res, chain, resid, x, el="C"):
    return (f"{rec:<6}{serial:>5} {name:<4} {res:>3} {chain}{resid:>4}    "
            f"{x:8.3f}{0.0:8.3f}{0.0:8.3f}{1.00:6.2f}{0.00:6.2f}          {el:>2}")


def link_line(chain_a, resid_a, chain_b, resid_b):
    ln = list(" " * 80)
    ln[0:4] = "LINK"
    ln[21] = chain_a
    ln[22:27] = f"{resid_a:>5}"
    ln[51] = chain_b
    ln[52:57] = f"{resid_b:>5}"
    return "".join(ln)


def run(protein, ligands, links=(), c1=("A",), c2=("B",)):
    """protein: [(chain, resid, x)] CA atoms; ligands: [(chain, resid, x)] one-atom ligands."""
    lines, n = [], 0
    for ch, rid, x in protein:
        n += 1
        lines.append(pdb_line("ATOM", n, "CA", "ALA", ch, rid, x))
    for ch, rid, x in ligands:
        n += 1
        lines.append(pdb_line("HETATM", n, "C1", "LIG", ch, rid, x))
    lines += [link_line(*lk) for lk in links]
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "synthetic.pdb"
        path.write_text("\n".join(lines) + "\nEND\n")
        return prepare("test", path, list(c1), list(c2), RadiusTable())


def comp_of_ligand(prep):
    return [r["assignment"] for r in prep.ligand_rows]


base = [("A", 1, 0.0), ("A", 2, 3.8), ("B", 1, 30.0), ("B", 2, 33.8)]
# (a) 1got-like: the ligand carries chain letter B but sits against chain A only
p = run(base, [("B", 100, 1.5)])
assert comp_of_ligand(p) == ["component 1"], p.ligand_rows
r = p.ligand_rows[0]
assert r["chain_id_component"] == 2 and r["contacts_comp1"] > 0 and r["contacts_comp2"] == 0
assert "chain ID component 2 disagrees" in r["flag"] and r["evidence"] == "contacts"
assert [a.component for a in p.atoms if not a.polymer] == [1]
# ligand whose chain letter agrees with where it sits
assert comp_of_ligand(run(base, [("A", 100, 1.5)])) == ["component 1"]
# (b) LINK to chain A, but surrounded by more chain B atoms: the LINK wins, flagged
prot = [("A", 1, 0.0), ("B", 1, 6.0), ("B", 2, 6.5), ("B", 3, 7.0), ("B", 4, 7.5)]
p = run(prot, [("Z", 100, 4.0)], links=[("Z", 100, "A", 1)])
r = p.ligand_rows[0]
assert r["assignment"] == "component 1" and r["evidence"] == "LINK", r
assert "LINK overrides contact majority" in r["flag"], r
# (c) contact majority for a ligand-only chain, no LINK
p = run(prot, [("Z", 100, 8.5)])
assert comp_of_ligand(p) == ["component 2"] and p.ligand_rows[0]["evidence"] == "contacts"
# (d) true tie on a ligand-only chain raises
try:
    run([("A", 1, -3.0), ("B", 1, 3.0)], [("Z", 100, 0.0)])
    raise SystemExit("true tie did not raise")
except AmbiguousLigand:
    pass
# no contacts at all: chain-ID tiebreak, logged; a ligand-only chain with no contacts is dropped
p = run(base, [("B", 100, 100.0), ("Z", 101, 200.0)])
assert comp_of_ligand(p) == ["component 2", "dropped"], p.ligand_rows
assert p.ligand_rows[0]["evidence"] == "chain-ID tiebreak (no contacts)"
# (e) ligand on an unlisted polymer chain stays dropped; contacts with a kept component flagged
p = run(base + [("C", 1, 60.0)], [("C", 100, 1.5)])
r = p.ligand_rows[0]
assert r["assignment"] == "dropped" and "dropped ligand contacts component 1" in r["flag"], r
# LINK-bonded residues are decided together as one cluster
p = run(base, [("Z", 100, 1.5), ("Z", 101, 2.5)], links=[("Z", 100, "Z", 101)])
assert len(p.ligand_rows) == 1 and p.ligand_rows[0]["n_atoms"] == 2
print("all ligand assignment checks passed")
