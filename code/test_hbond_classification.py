#!/usr/bin/env python3
"""Hand-built checks of the bond classification used in hbond_interface.py.
Run: python code/test_hbond_classification.py"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from hbond_interface import classify_bond, summarize  # noqa: E402


def bond(dres, datom, ares, aatom, cats):
    return {"donor": {"chain": "A", "resnum": "1", "ins": "", "resname": dres, "atom": datom},
            "acceptor": {"chain": "B", "resnum": "2", "ins": "", "resname": ares, "atom": aatom},
            "hb_cats": cats, "dist_DA": 3.0, "donor_component": 1, "acceptor_component": 2}


def check(b, **exp):
    got = classify_bond(b)
    for k, v in exp.items():
        assert got[k] == v, (k, got[k], v, b)


# main chain / main chain, neutral
check(bond("GLY", "N", "ALA", "O", "MM"), type="MM", charged=False, salt_bridge=False,
      donor_group="mc N", acceptor_group="mc O", cat_mismatch=False)
# Arg NH2 -> Asp OD1 : SS, charged, salt bridge
check(bond("ARG", "NH2", "ASP", "OD1", "SS"), type="SS", charged=True, salt_bridge=True,
      donor_group="N+", acceptor_group="O-")
# Lys NZ -> main chain O : MS, charged, no salt bridge
check(bond("LYS", "NZ", "VAL", "O", "SM"), type="MS", charged=True, salt_bridge=False)
# Ser OG -> Glu OE2 : charged (one charged group), not a salt bridge
check(bond("SER", "OG", "GLU", "OE2", "SS"), type="SS", charged=True, salt_bridge=False,
      donor_group="OH")
# His is neutral; Asn amide; Trp / Cys 'other'
check(bond("HIS", "NE2", "ASN", "OD1", "SS"), charged=False, donor_group="other",
      acceptor_group="amide")
check(bond("TRP", "NE1", "CYS", "SG", "SS"), donor_group="other", acceptor_group="other")
# HBPLUS flag disagreement is surfaced
check(bond("GLY", "N", "ALA", "O", "SM"), cat_mismatch=True)
# unknown atom is reported, not forced into a category
check(bond("MET", "SD", "ALA", "O", "SM"), donor_group="unclassified")

s = summarize([classify_bond(bond("ARG", "NH1", "ASP", "OD1", "SS")),
               classify_bond(bond("ARG", "NH1", "ASP", "OD2", "SS"))])
assert s["n"] == 2 and s["n_distinct"] == 3 and s["salt"] == 2
assert s["distinct"]["N+"] == 1 and s["slots"]["N+"] == 2
print("all classification checks passed")
