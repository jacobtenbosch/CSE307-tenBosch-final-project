#!/usr/bin/env python3
"""Phase 6: reference volumes Vo from monomeric protein structures.

Vo(residue, atom) = mean Voronoi (or radical) cell volume of that atom type when it is buried inside a
monomer: zero accessible area in the isolated monomer (FreeSASA, Phase 2 settings and radii) AND a closed,
cutoff-sufficient cell (see voronoi_cells.py). The tessellation holds the monomer's protein atoms only
(no waters, no ligands). Each rule gets its own table.

Residues excluded from Vo: the first and last TERMINAL_DROP residues of the chain, the residues on either
side of a chain break (C-N > 2.0 A), and any residue lacking an expected heavy atom (OXT excepted).

Usage:
    python code/voronoi_vo.py [--force] [--workers N]
Outputs: outputs/cache/vo/<entry>.json, outputs/results/vo_table_<rule>.csv, outputs/results/vo_diagnostics.csv,
         outputs/results/vo_diagnostics.md, outputs/logs/vo_run_log.csv
"""
import argparse
import csv
import hashlib
import json
import math
import sys
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import voronoi_cells as vc
from radii import RadiusTable, STANDARD_RESIDUES, RADII_DIR
from sasa import _calc, DEFAULT_N_SLICES
from structure_prep import parse_pdb, PEPTIDE_BOND_A
from compute_interface_areas import write_csv
from paths import DATA, REF, RESULTS, LOGS, CACHE

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
MONO_DIR = DATA / "vo_monomers"          # one gzip-compressed PDB file per monomer
MONO_LIST = REF / "vo_monomers.csv"
CACHE_DIR = CACHE / "vo"
RESULTS_DIR = RESULTS
LOGS_DIR = LOGS

TERMINAL_DROP = 2          # residues dropped at each chain end
EPS = 1e-6                 # zero accessible area guard (as classify_atoms.EPS)
N_LOW = 100                # flag (residue, atom) entries with fewer interior atoms
N_UNUSABLE = 30            # fewer than this: no usable Vo
CODE_FILES = ("voronoi_cells.py", "voronoi_vo.py")


def code_hash():
    h = hashlib.md5()
    for n in CODE_FILES:
        h.update((SCRIPT_DIR / n).read_bytes())
    for f in sorted(RADII_DIR.glob("*.csv")):
        h.update(f.read_bytes())
    h.update(f"{TERMINAL_DROP}{EPS}{DEFAULT_N_SLICES}{vc.RC_SCHEDULE}".encode())
    return h.hexdigest()[:12]


# ------------------------------------------------------------------ monomer preparation

def prepare_monomer(path, radii):
    """Protein atoms of the first chain: ATOM records plus MODRES residues (parent rule), without
    waters, hydrogens, occupancy-0.00 atoms or ligands; highest-occupancy altloc per residue (the
    structure_prep.prepare rules). Returns (atoms, residue_order, info)."""
    raw, _links, modres = parse_pdb(path)
    first = next(a.chain for a in raw if a.record == "ATOM")
    atoms = []
    for a in raw:
        if a.chain != first or a.element in ("H", "D") or a.occ == 0.0:
            continue
        if a.record == "ATOM" or (a.chain, a.resid) in modres:
            atoms.append(a)
    # altloc label chosen per (chain, resid), not per residue name: microheterogeneity / alternate
    # modified residues (e.g. 2ci1 KOR/K1R) otherwise leave coincident atoms in the tessellation
    by_res = defaultdict(list)
    for a in atoms:
        by_res[(a.chain, a.resid)].append(a)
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
    atoms = [a for a in atoms if a.altloc == " " or chosen.get((a.chain, a.resid)) == a.altloc]
    res_order = []
    for a in atoms:
        if not res_order or res_order[-1] != a.res_key:
            if a.res_key not in res_order:
                res_order.append(a.res_key)
    first_res = res_order[0]
    n_fallback = 0
    for a in atoms:
        if a.resname in STANDARD_RESIDUES:
            a.parent = a.resname
        else:
            a.parent = modres.get((a.chain, a.resid), ("", ""))[1]
            a.parent = a.parent if a.parent in STANDARD_RESIDUES else None
        a.polymer = True
        a.n_terminal = (a.name == "N" and a.res_key == first_res)
        a.radius, a.radius_source, a.radius_reason = radii.lookup(
            a.parent, a.name, a.element, True, a.n_terminal, a.resname)
        n_fallback += a.radius_source in ("fallback", "override")
    return atoms, res_order, {"chain": first, "n_fallback": n_fallback}


def expected_atoms(radii):
    """Heavy atoms expected per standard residue (backbone rows + residue rows, OXT excepted)."""
    back = {a for (r, a) in radii.atom_class if r == "*" and a != "OXT"}
    out = {}
    for res in STANDARD_RESIDUES:
        side = {a for (r, a) in radii.atom_class if r == res}
        out[res] = back | side
    return out


def usable_residues(atoms, res_order, expect):
    """Residue keys allowed to contribute interior atoms."""
    by_res = defaultdict(dict)
    for a in atoms:
        by_res[a.res_key][a.name] = a
    ok = set(res_order)
    ok -= set(res_order[:TERMINAL_DROP]) | set(res_order[-TERMINAL_DROP:])
    for i in range(len(res_order) - 1):
        a, b = by_res[res_order[i]], by_res[res_order[i + 1]]
        if "C" not in a or "N" not in b or \
                np.linalg.norm(np.subtract(a["C"].coord, b["N"].coord)) > PEPTIDE_BOND_A:
            ok.discard(res_order[i])
            ok.discard(res_order[i + 1])
    for key in list(ok):
        resname = key[2]
        if resname not in STANDARD_RESIDUES or resname == "UNK" or \
                not expect[resname] <= set(by_res[key]):
            ok.discard(key)
    return ok


# ------------------------------------------------------------------ per-monomer calculation

def process_monomer(entry, force=False):
    cache = CACHE_DIR / f"{entry}.json"
    ver = code_hash()
    if cache.exists() and not force:
        d = json.loads(cache.read_text())
        if d.get("version") == ver:
            return d
    radii = RadiusTable()
    atoms, res_order, info = prepare_monomer(MONO_DIR / f"{entry}.pdb.gz", radii)
    _tot, areas = _calc(atoms, DEFAULT_N_SLICES)
    ok_res = usable_residues(atoms, res_order, expected_atoms(radii))
    xyz = np.array([a.coord for a in atoms])
    rad = np.array([a.radius for a in atoms])
    tree = cKDTree(xyz)
    buried = [i for i, a in enumerate(atoms) if areas[i] < EPS]
    targets = [i for i in buried if atoms[i].res_key in ok_res]
    out = {"entry": entry, "version": ver, "n_atoms": len(atoms), "n_buried": len(buried),
           "n_candidates": len(targets), "n_fallback": info["n_fallback"], "rules": {}}
    for rule in vc.RULES:
        cells = vc.compute_cells(xyz, rad, targets, rule, tree=tree)
        recs, counts, herr = [], defaultdict(int), 0.0
        for i, c in zip(targets, cells):
            counts[c.status] += 1
            if c.hull_rel_err == c.hull_rel_err:
                herr = max(herr, c.hull_rel_err)
            if c.status == "ok":
                recs.append([atoms[i].resname, atoms[i].name, c.volume])
        out["rules"][rule] = {"records": recs, "counts": dict(counts), "max_hull_rel_err": herr}
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out))
    return out


def _worker(args):
    try:
        return process_monomer(*args)
    except Exception as exc:          # one bad entry must not stop the batch; it is logged and reported
        return {"entry": args[0], "skipped": f"{type(exc).__name__}: {exc}"}


# ------------------------------------------------------------------ Vo tables and diagnostics

def vo_table(results, rule):
    """{(residue, atom): dict(n, mean, sd, cv, flag, usable)} from a list of per-monomer results."""
    vals = defaultdict(list)
    for r in results:
        for res, atom, v in r["rules"][rule]["records"]:
            vals[(res, atom)].append(v)
    table = {}
    for k, v in vals.items():
        n = len(v)
        m = float(np.mean(v))
        sd = float(np.std(v, ddof=1)) if n > 1 else float("nan")
        table[k] = {"n": n, "mean": m, "sd": sd, "cv": sd / m if n > 1 else float("nan"),
                    "flag": "LOW_N" if n < N_LOW else "", "usable": n >= N_UNUSABLE}
    return table


def split_half(results, rule, n_splits=200, seed=20260512):
    """Median and 95th percentile (over random half-splits of the monomer set) of the relative
    difference of the (residue, atom) means between the two halves, over entries with n >= N_UNUSABLE
    in both halves; also the mean over splits of the per-entry mean |relative difference|."""
    rng = np.random.default_rng(seed)
    per_split = []
    all_rel = []
    for _ in range(n_splits):
        perm = rng.permutation(len(results))
        h = len(results) // 2
        a = vo_table([results[i] for i in perm[:h]], rule)
        b = vo_table([results[i] for i in perm[h:2 * h]], rule)
        rel = [abs(a[k]["mean"] - b[k]["mean"]) / ((a[k]["mean"] + b[k]["mean"]) / 2)
               for k in a if k in b and a[k]["n"] >= N_UNUSABLE and b[k]["n"] >= N_UNUSABLE]
        per_split.append(np.mean(rel))
        all_rel += rel
    return {"mean_abs_rel_diff": float(np.mean(per_split)),
            "median_rel_diff": float(np.median(all_rel)),
            "p95_rel_diff": float(np.percentile(all_rel, 95)), "n_splits": n_splits}


def resolution_sensitivity(results, res_of, rule, cuts=(1.0, 1.1, 1.2)):
    full = vo_table(results, rule)
    out = []
    for cut in cuts:
        sub = [r for r in results if res_of[r["entry"]] <= cut]
        t = vo_table(sub, rule)
        rel = [abs(t[k]["mean"] - full[k]["mean"]) / full[k]["mean"] for k in t
               if k in full and t[k]["n"] >= N_UNUSABLE and full[k]["n"] >= N_UNUSABLE]
        out.append({"cut": cut, "n_monomers": len(sub), "n_entries": len(rel),
                    "mean_abs_rel_change": float(np.mean(rel)) if rel else float("nan"),
                    "max_abs_rel_change": float(np.max(rel)) if rel else float("nan")})
    return out


def build(force=False, workers=None):
    rows = list(csv.DictReader(open(MONO_LIST, newline="")))
    entries = [r["entry"] for r in rows]
    res_of = {r["entry"]: float(r["resolution"]) for r in rows}
    with ProcessPoolExecutor(max_workers=workers) as ex:
        results, skipped = [], []
        for k, r in enumerate(ex.map(_worker, [(e, force) for e in entries], chunksize=2), 1):
            if "skipped" in r:
                print(f"  SKIPPED {r['entry']}: {r['skipped']}", flush=True)
                skipped.append(r)
            else:
                results.append(r)
            if k % 25 == 0 or k == len(entries):
                print(f"  monomers {k}/{len(entries)}", flush=True)
    return results, res_of, skipped


def write_outputs(results, res_of, skipped=(), results_dir=RESULTS_DIR, logs_dir=LOGS_DIR):
    diag, tables = [], {}
    md = ["# Vo reference tables: diagnostics", "",
          f"Monomers: {len(results)} (list `data/reference/vo_monomers.csv`); interior atom = zero accessible "
          f"area in the monomer and an ok cell; first/last {TERMINAL_DROP} residues, chain-break neighbours and "
          f"residues with missing atoms dropped. Flag LOW_N: n < {N_LOW}; unusable: n < {N_UNUSABLE}.",
          "Skipped entries (not used): " + ("; ".join(f"{x['entry']} ({x['skipped']})" for x in skipped) or "none"), ""]
    for rule in vc.RULES:
        t = vo_table(results, rule)
        tables[rule] = t
        write_csv(results_dir / f"vo_table_{rule}.csv",
                  ["residue", "atom", "n", "mean", "sd", "cv", "flag", "usable"],
                  [{"residue": k[0], "atom": k[1], **{f: (round(v[f], 5) if isinstance(v[f], float) else v[f])
                                                      for f in ("n", "mean", "sd", "cv", "flag", "usable")}}
                   for k, v in sorted(t.items())])
        cnt = defaultdict(int)
        for r in results:
            for s, n in r["rules"][rule]["counts"].items():
                cnt[s] += n
        cand = sum(cnt.values())
        herr = max(r["rules"][rule]["max_hull_rel_err"] for r in results)
        usable = [v for v in t.values() if v["usable"]]
        cvs = [v["cv"] for v in usable]
        sh = split_half(results, rule)
        rs = resolution_sensitivity(results, res_of, rule)
        md += [f"## {rule}", "",
               f"- interior-candidate atoms (zero SASA, usable residue): {cand}; cell status: "
               + ", ".join(f"{s} {n}" for s, n in sorted(cnt.items())),
               f"- open or invalid: {100 * (cand - cnt['ok']) / cand:.2f} % of candidates",
               f"- max pyramid-vs-hull relative error over all cells: {herr:.2e}",
               f"- (residue, atom) entries: {len(t)}; usable (n >= {N_UNUSABLE}): {len(usable)}; "
               f"LOW_N flagged: {sum(v['flag'] == 'LOW_N' for v in t.values())}",
               f"- CV of interior volumes over usable entries: mean {np.mean(cvs):.4f}, median "
               f"{np.median(cvs):.4f}, max {np.max(cvs):.4f}; mean sd {np.mean([v['sd'] for v in usable]):.4f} A^3",
               f"- split-half (200 random halves): mean |rel. diff| of Vo {sh['mean_abs_rel_diff']:.5f}, "
               f"median {sh['median_rel_diff']:.5f}, 95th pct {sh['p95_rel_diff']:.5f}",
               "- resolution sensitivity (Vo from monomers with resolution <= cut vs all): "
               + "; ".join(f"<= {x['cut']} A (n={x['n_monomers']}): mean {x['mean_abs_rel_change']:.5f}, "
                           f"max {x['max_abs_rel_change']:.5f}" for x in rs), ""]
        diag.append({"rule": rule, "candidates": cand, "ok": cnt["ok"], "open": cnt["open"],
                     "invalid_nucleus": cnt["invalid_nucleus"], "degenerate": cnt["degenerate"],
                     "max_hull_rel_err": herr, "n_entries": len(t), "n_usable": len(usable),
                     "cv_mean": float(np.mean(cvs)), "cv_median": float(np.median(cvs)),
                     "split_half_mean_abs_rel_diff": sh["mean_abs_rel_diff"],
                     "split_half_p95": sh["p95_rel_diff"],
                     **{f"resolution_{x['cut']}_mean_abs_rel_change": x["mean_abs_rel_change"] for x in rs}})
    write_csv(results_dir / "vo_diagnostics.csv", list(diag[0]), diag)
    (results_dir / "vo_diagnostics.md").write_text("\n".join(md) + "\n")
    write_csv(logs_dir / "vo_run_log.csv", ["entry", "n_atoms", "n_buried", "n_candidates", "n_fallback"],
              [{k: r[k] for k in ("entry", "n_atoms", "n_buried", "n_candidates", "n_fallback")}
               for r in results])
    return tables, diag


def load_tables(rules=vc.RULES):
    """{rule: {(residue, atom): (mean, n)}} for usable entries, read from outputs/results/vo_table_<rule>.csv."""
    out = {}
    for rule in rules:
        t = {}
        with open(RESULTS_DIR / f"vo_table_{rule}.csv", newline="") as f:
            for r in csv.DictReader(f):
                if r["usable"] == "True":
                    t[(r["residue"], r["atom"])] = (float(r["mean"]), int(r["n"]))
        out[rule] = t
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--force", action="store_true", help="recompute cached monomers")
    ap.add_argument("--workers", type=int, default=None)
    a = ap.parse_args()
    results, res_of, skipped = build(a.force, a.workers)
    _tables, diag = write_outputs(results, res_of, skipped)
    for d in diag:
        print(d)
    return 0


if __name__ == "__main__":
    sys.exit(main())
