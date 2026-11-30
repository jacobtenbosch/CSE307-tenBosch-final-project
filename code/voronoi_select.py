#!/usr/bin/env python3
"""Select and fetch the monomeric X-ray structures used to build the Vo reference tables (Phase 6).

Criteria (approved plan, section 4): X-ray; resolution <= RES_MAX; R-free <= RFREE_MAX; exactly one
polymer entity, one protein chain in the asymmetric unit, no nucleic acid; 80-500 residues; <= 3
non-polymer instances; first biological assembly has a single copy (REMARK 350, checked after
download); one entry per 30 % sequence-identity cluster (best resolution wins); no entry whose cluster
matches a component of the 72 complexes, and none of the 72 codes.

Usage:
    python code/voronoi_select.py query      # RCSB queries only -> outputs/vo_selection/vo_candidates.csv
    python code/voronoi_select.py fetch      # download selected entries not yet present -> outputs/vo_selection/vo_monomers/
    python code/voronoi_select.py finalize   # REMARK 350 check -> outputs/vo_selection/vo_monomers.csv

query and fetch need network access. Nothing in data/ is changed: fetch and finalize use newer files from
outputs/vo_selection/ when present and otherwise the committed data/reference/vo_candidates.csv and
data/vo_monomers/*.pdb.gz. Not part of runProject.py (RCSB search results change over time).
"""
import csv
import gzip
import sys
import time
from pathlib import Path

import requests

from paths import DATA, REF, OUT, rel
from structure_prep import open_structure

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
# inputs (committed, never overwritten)
REF_DIR = REF
MONO_DIR = DATA / "vo_monomers"
CODES_CSV = DATA / "pdb_codes.csv"
CAND_CSV = REF_DIR / "vo_candidates.csv"
# everything this script writes
SEL_DIR = OUT / "vo_selection"
CAND_OUT = SEL_DIR / "vo_candidates.csv"
FINAL_OUT = SEL_DIR / "vo_monomers.csv"
MONO_OUT = SEL_DIR / "vo_monomers"


def monomer_path(entry):
    """A newly downloaded copy if there is one, else the committed file, else None."""
    for d in (MONO_OUT, MONO_DIR):
        p = d / f"{entry}.pdb.gz"
        if p.exists() and p.stat().st_size > 0:
            return p
    return None

RES_MAX = 1.6
RFREE_MAX = 0.22
LEN_MIN, LEN_MAX = 80, 500
MAX_NONPOLYMER = 3
MAX_UNOBSERVED_FRAC = 0.05
SUPERSEDED = ["1yqv", "5bxq"]
MAX_CHAINS = 450                      # cap, best resolution first (plan: 300-500)

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"


def _terminal(attr, op, value):
    return {"type": "terminal", "service": "text",
            "parameters": {"attribute": attr, "operator": op, "value": value}}


def search_entries():
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        _terminal("exptl.method", "exact_match", "X-RAY DIFFRACTION"),
        _terminal("rcsb_entry_info.resolution_combined", "less_or_equal", RES_MAX),
        _terminal("refine.ls_R_factor_R_free", "less_or_equal", RFREE_MAX),
        _terminal("rcsb_entry_info.polymer_entity_count", "equals", 1),
        _terminal("rcsb_entry_info.polymer_entity_count_protein", "equals", 1),
        _terminal("rcsb_entry_info.deposited_polymer_entity_instance_count", "equals", 1),
        _terminal("rcsb_entry_info.deposited_polymer_monomer_count", "range", {
            "from": LEN_MIN, "to": LEN_MAX, "include_lower": True, "include_upper": True}),
        _terminal("rcsb_entry_info.deposited_nonpolymer_entity_instance_count", "less_or_equal", MAX_NONPOLYMER),
    ]}, "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 10000},
                            "sort": [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"}]}}
    r = requests.post(SEARCH, json=q, timeout=120)
    r.raise_for_status()
    js = r.json()
    return [x["identifier"].lower() for x in js.get("result_set", [])], js.get("total_count")


def graphql(query, variables):
    r = requests.post(GRAPHQL, json={"query": query, "variables": variables}, timeout=120)
    r.raise_for_status()
    js = r.json()
    if js.get("errors"):
        # partial results are expected for obsolete entries; the caller handles missing data
        pass
    return js.get("data") or {}


ENTRY_Q = """query($ids:[String!]!){ entries(entry_ids:$ids){ rcsb_id
  rcsb_entry_info{ resolution_combined deposited_polymer_monomer_count deposited_modeled_polymer_monomer_count }
  refine{ ls_R_factor_R_free }
  polymer_entities{ rcsb_id
    rcsb_polymer_entity_group_membership{ aggregation_method similarity_cutoff group_id }
    entity_poly{ pdbx_seq_one_letter_code_can rcsb_entity_polymer_type } } } }"""


def entry_info(ids, batch=100):
    out = {}
    for s in range(0, len(ids), batch):
        d = graphql(ENTRY_Q, {"ids": [i.upper() for i in ids[s:s + batch]]})
        for e in d.get("entries") or []:
            if e:
                out[e["rcsb_id"].lower()] = e
        time.sleep(0.2)
    return out


def cluster30(entry):
    """30 % sequence-identity cluster ids of an entry's polymer entities."""
    ids = set()
    for ent in entry.get("polymer_entities") or []:
        for g in ent.get("rcsb_polymer_entity_group_membership") or []:
            if g["aggregation_method"] == "sequence_identity" and g["similarity_cutoff"] == 30:
                ids.add(g["group_id"])
    return ids


def our_codes():
    with open(CODES_CSV, newline="") as f:
        return sorted({r["PDB Code"].strip().lower() for r in csv.DictReader(f)})


def query():
    ids, total = search_entries()
    print(f"RCSB entries matching the entry-level criteria: {total} (returned {len(ids)})")
    ours = our_codes()
    info = entry_info(ours + SUPERSEDED)   # obsolete 1a2k, 3hfl: their replacements' clusters are excluded too
    excl_clusters = set()
    missing = [c for c in ours + SUPERSEDED if c not in info]
    for c in ours + SUPERSEDED:
        if c in info:
            excl_clusters |= cluster30(info[c])
    print(f"72 complexes: {len(info)} found in RCSB GraphQL, missing {missing}; "
          f"{len(excl_clusters)} 30% clusters excluded")
    cand = entry_info(ids)
    rows = []
    for i in ids:
        e = cand.get(i)
        if not e:
            continue
        ent = (e.get("polymer_entities") or [{}])[0]
        cl = sorted(cluster30(e))
        nobs = e["rcsb_entry_info"].get("deposited_modeled_polymer_monomer_count") or 0
        ntot = e["rcsb_entry_info"].get("deposited_polymer_monomer_count") or 0
        rows.append({"entry": i, "resolution": e["rcsb_entry_info"]["resolution_combined"][0],
                     "r_free": (e.get("refine") or [{}])[0].get("ls_R_factor_R_free"),
                     "length": ntot, "modeled": nobs, "cluster30": cl[0] if cl else "",
                     "n_clusters": len(cl),
                     "in_our_complexes": int(i in ours or bool(set(cl) & excl_clusters))})
    SEL_DIR.mkdir(parents=True, exist_ok=True)
    with open(CAND_OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    n_ok = sum(1 for r in rows if not r["in_our_complexes"])
    cl_ok = {r["cluster30"] for r in rows if not r["in_our_complexes"] and r["cluster30"]}
    print(f"candidates {len(rows)}; not in our complexes' clusters {n_ok}; distinct 30% clusters {len(cl_ok)}")
    print(f"wrote {rel(CAND_OUT)}")


def select_rows():
    src = CAND_OUT if CAND_OUT.exists() else CAND_CSV
    rows = list(csv.DictReader(open(src, newline="")))
    seen, sel = set(), []
    for r in sorted(rows, key=lambda r: (float(r["resolution"]), float(r["r_free"] or 1))):
        if int(r["in_our_complexes"]) or not r["cluster30"] or r["cluster30"] in seen:
            continue
        if int(r["length"]) and (int(r["length"]) - int(r["modeled"])) / int(r["length"]) > MAX_UNOBSERVED_FRAC:
            continue
        seen.add(r["cluster30"])
        sel.append(r)
    return sel[:MAX_CHAINS]


def fetch():
    sel = select_rows()
    MONO_OUT.mkdir(parents=True, exist_ok=True)
    have = sum(monomer_path(r["entry"]) is not None for r in sel)
    print(f"{len(sel)} selected entries, {have} already present; fetching the rest into {rel(MONO_OUT)}")
    for k, r in enumerate(sel, 1):
        if monomer_path(r["entry"]) is not None:
            continue
        p = MONO_OUT / f"{r['entry']}.pdb.gz"
        for attempt in range(3):
            try:
                resp = requests.get(f"https://files.rcsb.org/download/{r['entry'].upper()}.pdb", timeout=60)
                if resp.status_code == 200:
                    with open(p, "wb") as raw, gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as g:
                        g.write(resp.text.encode())
                    break
            except requests.RequestException:
                pass
            time.sleep(2)
        else:
            print(f"  FAILED {r['entry']}")
        time.sleep(0.1)
        if k % 50 == 0:
            print(f"  {k}/{len(sel)}")


def biomt_copies(path):
    """Number of BIOMT transformations of the first biological assembly (REMARK 350), 0 if absent."""
    n, in_first = 0, False
    with open_structure(path) as f:
        for line in f:
            if line.startswith("REMARK 350 BIOMOLECULE:"):
                if in_first:
                    break
                in_first = True
            elif in_first and line.startswith("REMARK 350") and "BIOMT1" in line:
                n += 1
            elif line.startswith("ATOM"):
                break
    return n


def finalize():
    sel = select_rows()
    out, dropped = [], []
    for r in sel:
        p = monomer_path(r["entry"])
        if p is None:
            dropped.append((r["entry"], "not downloaded"))
            continue
        n = biomt_copies(p)
        if n > 1:
            dropped.append((r["entry"], f"first biological assembly has {n} copies"))
            continue
        chain = None
        with open_structure(p) as f:
            for line in f:
                if line.startswith("ATOM"):
                    chain = line[21]
                    break
        r = dict(r, chain=chain, biomt_copies=n)
        out.append(r)
    SEL_DIR.mkdir(parents=True, exist_ok=True)
    with open(FINAL_OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    print(f"final monomer set: {len(out)} entries -> {rel(FINAL_OUT)}; dropped {len(dropped)}")
    for d in dropped:
        print("  dropped", *d)


if __name__ == "__main__":
    {"query": query, "fetch": fetch, "finalize": finalize}[sys.argv[1]]()
