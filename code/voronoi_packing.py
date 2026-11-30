#!/usr/bin/env python3
"""Phase 6: Voronoi packing density, V/Vo and V'/Vo (Table 6 volume columns, Figure 5).

Lo Conte, Chothia & Janin (1999), "Atomic packing at interfaces": the volume V of the Voronoi cells of the
fully buried interface atoms is compared with Vo, the mean cell volume of the same atom type buried inside
proteins. V/Vo uses type-B atoms (Phase 3, zero accessible area in the complex). V'/Vo adds the reported
crystallographic waters as neighbours (structures with paper Res <= 2.4 A): interface atoms with zero
accessible area in complex + waters, a superset of B; no volume is computed for waters.

Two tessellation rules, each with its own Vo built from monomers (code/voronoi_vo.py): bisector (standard
Voronoi, radii ignored) and radical plane (power diagram with the Phase 2 radii; water O 1.40 A).
Nothing is tuned toward the paper; paper values are read only after the calculation.

Usage:
    python code/voronoi_packing.py [--only CODE ...] [--rule radical|bisector|both] [--force] [--workers N]
(--only writes *.partial.* files only.  --rule both writes its outputs with a _both_rules suffix, including the
two-rule figure outputs/figures/fig5_packing_density_both_rules.png, and leaves the radical-rule files alone.)
Needs outputs/results/vo_table_<rule>.csv (python code/voronoi_vo.py).
"""
import argparse
import csv
import statistics
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import voronoi_cells as vc
import voronoi_vo
import voronoi_complex as vx
from radii import RadiusTable
from compute_interface_areas import read_assignments, write_csv
from chemical_composition import SECTION_OF_TYPE, SECTION_NAMES, paper_code_map
from interface_waters import read_reference, verify_reference, RES_CUTOFF_A, read_B
from paths import DATA, REF, RESULTS, LOGS, FIGS, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "chain_assignments.csv"
DEFAULT_PDB_DIR = DATA / "raw_pdb"
REF_DIR = REF
RESULTS_DIR = RESULTS
LOGS_DIR = LOGS
FIG_PATH = FIGS / "fig5_packing_density_both_rules.png"     # two-rule comparison only; Figure 5 is make_figures.py
CLASS_CSV = RESULTS_DIR / "atom_classes.csv"

PAPER_TEXT = {"V_mean": 1.01, "V_sd_table": 0.02, "V_sd_text": 0.06, "pctB": 26.0,
              "Vp_mean": 1.00, "Vp_sd": 0.02, "pctBp": 59.0, "n_Vp": 36, "n_hi_B": 17,
              "res_le_2.0_mean": 1.004, "res_ge_2.5_mean": 1.016, "n_le_2.0": 22, "n_ge_2.5": 38}
QUANT = [("V_over_Vo", "V/Vo", "V_over_Vo"), ("pctB", "%B", "pctB"),
         ("Vp_over_Vo", "V'/Vo", "Vprime_over_Vo"), ("pctBp", "%B'", "pctB_water")]
RECOMMENDATION = None      # set below after the full run; see write_report


# ------------------------------------------------------------------ aggregation

def aggregate(rec, vo, rule, key):
    """Per-complex sums for one rule over the 'v' (type B) or 'vp' (V' set) atom records."""
    cnt = Counter()
    V = Vo = area = 0.0
    used = []
    for a in rec[key]:
        cell = a[rule]
        if cell["status"] != "ok":
            cnt[cell["status"]] += 1
            continue
        e = vo.get((a["parent"], a["atom"]))
        if e is None:
            cnt["no_vo"] += 1
            continue
        V += cell["volume"]
        Vo += e[0]
        area += a["interface_area"]
        used.append((a, e[0], cell["volume"]))
    return {"n_targets": len(rec[key]), "n_used": len(used), "counts": cnt, "V": V, "Vo": Vo,
            "area": area, "ratio": V / Vo if Vo else float("nan"), "used": used}


def complex_row(rec, vo, rules, meta):
    B = rec["B"]
    row = {"pdb_code": rec["pdb_code"], "type": meta["type"], "group": SECTION_NAMES[SECTION_OF_TYPE[meta["type"]]],
           "section": SECTION_OF_TYPE[meta["type"]], "resolution_paper": meta["resolution"],
           "paper_code": meta["paper_code"], "B": round(B, 2), "n_atoms": rec["n_atoms"],
           "n_interface": rec["n_interface"], "n_buried": rec["n_B"], "n_buried_nonprotein": rec["n_B_nonprotein"],
           "pctB_all_typeB": 100 * rec["interface_area_B_class"] / B, "water_subset": int(rec["do_water"]),
           "n_waters": rec.get("n_waters", ""), "flags": ";".join(meta["flags"])}
    for q, _l, pc in QUANT:
        row[f"paper_{q}"] = meta["paper"].get(pc, "")
    for rule in rules:
        g = aggregate(rec, vo[rule], rule, "v")
        c = g["counts"]
        row.update({f"n_used_{rule}": g["n_used"], f"n_open_{rule}": c["open"],
                    f"n_invalid_{rule}": c["invalid_nucleus"],
                    f"n_cell_other_{rule}": c["degenerate"] + c["numerical"],
                    f"n_no_vo_{rule}": c["no_vo"],
                    f"n_excluded_{rule}": rec["n_B"] - g["n_used"],
                    f"V_{rule}": g["V"], f"Vo_{rule}": g["Vo"], f"area_used_{rule}": g["area"],
                    f"V_over_Vo_{rule}": g["ratio"] if g["n_used"] else float("nan"),
                    f"pctB_{rule}": 100 * g["area"] / B})
        if rec["do_water"]:
            h = aggregate(rec, vo[rule], rule, "vp")
            c = h["counts"]
            row.update({f"n_Vp_set_{rule}": rec["n_Vp_atoms"], f"n_Vp_used_{rule}": h["n_used"],
                        f"n_Vp_open_{rule}": c["open"], f"n_Vp_invalid_{rule}": c["invalid_nucleus"],
                        f"n_Vp_cell_other_{rule}": c["degenerate"] + c["numerical"],
                        f"n_Vp_no_vo_{rule}": c["no_vo"],
                        f"Vp_{rule}": h["V"], f"Vpo_{rule}": h["Vo"], f"areap_used_{rule}": h["area"],
                        f"Vp_over_Vo_{rule}": h["ratio"] if h["n_used"] else float("nan"),
                        f"pctBp_{rule}": 100 * rec["interface_area_Vp_set"] / B,
                        f"pctBp_used_{rule}": 100 * h["area"] / B})
    return row


def _num(rows, key):
    out = []
    for r in rows:
        v = r.get(key, "")
        if v != "" and v is not None and float(v) == float(v):
            out.append(float(v))
    return out


def _sd(v):
    return statistics.stdev(v) if len(v) > 1 else float("nan")


def _mean(v):
    return statistics.mean(v) if v else float("nan")


def _pearson(x, y):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def pooled(rows, rule, q):
    if q == "V_over_Vo":
        n, d = sum(float(r[f"V_{rule}"]) for r in rows), sum(float(r[f"Vo_{rule}"]) for r in rows)
    elif q == "Vp_over_Vo":
        rr = [r for r in rows if r.get(f"Vp_{rule}", "") != ""]
        n, d = sum(float(r[f"Vp_{rule}"]) for r in rr), sum(float(r[f"Vpo_{rule}"]) for r in rr)
    elif q == "pctB":
        n, d = sum(float(r[f"area_used_{rule}"]) for r in rows), sum(float(r["B"]) for r in rows)
        return 100 * n / d if d else float("nan")
    else:
        rr = [r for r in rows if r.get(f"pctBp_{rule}", "") != ""]
        n = sum(float(r[f"pctBp_{rule}"]) * float(r["B"]) / 100 for r in rr)
        d = sum(float(r["B"]) for r in rr)
        return 100 * n / d if d else float("nan")
    return n / d if d else float("nan")


def group_stats(rows, rules):
    """One row per (section, rule, quantity): mean of per-complex values (headline), pooled, sample sd,
    and the paper's mean/sd over the same matched rows (computed here from Table 6)."""
    out = []
    groups = [(s, SECTION_NAMES[s], [r for r in rows if r["section"] == s]) for s in "ABCDEF"]
    groups.append(("all", "all complexes", rows))
    for s, name, sel in groups:
        if not sel:
            continue
        for rule in rules:
            for q, label, _pc in QUANT:
                col = f"{q}_{rule}"
                vals = [(float(r[col]), r) for r in sel if r.get(col, "") != "" and float(r[col]) == float(r[col])]
                v = [x for x, _ in vals]
                pv = [float(r[f"paper_{q}"]) for _, r in vals if r.get(f"paper_{q}", "") != ""]
                ov = [x for x, r in vals if r.get(f"paper_{q}", "") != ""]
                out.append({"section": s, "group": name, "rule": rule, "quantity": label, "n": len(v),
                            "ours_mean": _mean(v), "ours_pooled": pooled(sel, rule, q), "ours_sd": _sd(v),
                            "n_matched": len(pv), "ours_mean_matched": _mean(ov),
                            "paper_mean": _mean(pv), "paper_sd": _sd(pv),
                            "diff_mean": _mean(ov) - _mean(pv) if pv else float("nan")})
    return out


def comparison(rows, rules, tot):
    """Rule-comparison metrics, in the priority order of the plan."""
    out = []

    def add(tier, metric, vals, note=""):
        out.append({"tier": tier, "metric": metric, **{r: vals.get(r, "") for r in rules}, "note": note})
    for k, label in (("v", "V (type B atoms)"), ("vp", "V' (V' set atoms)")):
        t = tot[k]
        add("1 validity", f"{label}: protein atoms tessellated", {r: t[r]["n"] for r in rules})
        for st in ("ok", "open", "invalid_nucleus", "degenerate", "numerical"):
            add("1 validity", f"{label}: cells {st}", {r: t[r][st] for r in rules})
        add("1 validity", f"{label}: fraction not ok",
            {r: (t[r]["n"] - t[r]["ok"]) / t[r]["n"] if t[r]["n"] else float("nan") for r in rules})
        add("1 validity", f"{label}: max pyramid-vs-hull rel. error", {r: t[r]["herr"] for r in rules})
    for q, label in (("V_over_Vo", "V/Vo"), ("Vp_over_Vo", "V'/Vo"), ("pctB", "%B"), ("pctBp", "%B'")):
        v = {r: _num(rows, f"{q}_{r}") for r in rules}
        add("3 paper agreement", f"{label}: n complexes", {r: len(v[r]) for r in rules})
        add("3 paper agreement", f"{label}: mean (mean of complexes)", {r: _mean(v[r]) for r in rules})
        add("3 paper agreement", f"{label}: sd (sample)", {r: _sd(v[r]) for r in rules})
        pm = {}
        for r in rules:
            m = [x for x in rows if x.get(f"{q}_{r}", "") != "" and x.get(f"paper_{q}", "") != ""
                 and float(x[f"{q}_{r}"]) == float(x[f"{q}_{r}"])]
            pm[r] = m
        add("3 paper agreement", f"{label}: paper mean over the same matched rows",
            {r: _mean([float(x[f"paper_{q}"]) for x in pm[r]]) for r in rules})
        add("3 paper agreement", f"{label}: mean difference (ours - paper)",
            {r: _mean([float(x[f"{q}_{r}"]) - float(x[f"paper_{q}"]) for x in pm[r]]) for r in rules})
        add("3 paper agreement", f"{label}: per-complex Pearson r with paper",
            {r: _pearson([float(x[f"{q}_{r}"]) for x in pm[r]], [float(x[f"paper_{q}"]) for x in pm[r]])
             for r in rules}, "matched rows")
    if len(rules) == 2:
        a, b = rules
        ok = [r for r in rows if r.get(f"V_over_Vo_{a}", "") != "" and r.get(f"V_over_Vo_{b}", "") != ""]
        add("3 paper agreement", "V/Vo: Pearson r between the two rules (per complex)",
            {a: _pearson([float(r[f"V_over_Vo_{a}"]) for r in ok], [float(r[f"V_over_Vo_{b}"]) for r in ok])})
    for q, label in (("V_over_Vo", "V/Vo"), ("Vp_over_Vo", "V'/Vo")):
        lo = {r: [float(x[f"{q}_{r}"]) for x in rows if x.get(f"{q}_{r}", "") != ""
                  and float(x["resolution_paper"]) <= 2.0] for r in rules}
        hi = {r: [float(x[f"{q}_{r}"]) for x in rows if x.get(f"{q}_{r}", "") != ""
                  and float(x["resolution_paper"]) >= 2.5] for r in rules}
        add("4 resolution", f"{label}: mean at paper Res <= 2.0 A (n)",
            {r: f"{_mean(lo[r]):.4f} ({len(lo[r])})" for r in rules},
            "paper 1.004 (22 structures)" if q == "V_over_Vo" else "")
        add("4 resolution", f"{label}: mean at paper Res >= 2.5 A (n)",
            {r: f"{_mean(hi[r]):.4f} ({len(hi[r])})" for r in rules},
            "paper 1.016 (38 structures)" if q == "V_over_Vo" else "")
        add("4 resolution", f"{label}: Pearson r with paper Res",
            {r: _pearson([float(x["resolution_paper"]) for x in rows if x.get(f"{q}_{r}", "") != ""],
                         [float(x[f"{q}_{r}"]) for x in rows if x.get(f"{q}_{r}", "") != ""]) for r in rules})
    return out


# ------------------------------------------------------------------ per-atom table, validity totals

def atom_rows(recs, vo, rules):
    out = []
    for rec in recs:
        for key, label in (("v", "B"), ("vp", "Vprime")):
            for a in rec.get(key, []):
                row = {"pdb_code": rec["pdb_code"], "set": label, "chain": a["chain"], "resid": a["resid"],
                       "residue": a["residue"], "parent": a["parent"], "atom": a["atom"],
                       "interface_area": round(a["interface_area"], 4), "class": a["class"]}
                for rule in rules:
                    cell = a[rule]
                    e = vo[rule].get((a["parent"], a["atom"]))
                    row.update({f"status_{rule}": cell["status"],
                                f"volume_{rule}": "" if cell["volume"] is None else round(cell["volume"], 4),
                                f"vo_{rule}": "" if e is None else round(e[0], 4)})
                out.append(row)
    return out


def validity_totals(recs, rules):
    tot = {k: {r: {"n": 0, "ok": 0, "open": 0, "invalid_nucleus": 0, "degenerate": 0, "numerical": 0,
                   "herr": 0.0, "dmin": float("inf")} for r in rules} for k in ("v", "vp")}
    for rec in recs:
        for k in ("v", "vp"):
            for a in rec.get(k, []):
                for r in rules:
                    t = tot[k][r]
                    t["n"] += 1
                    t[a[r]["status"]] += 1
                    if a[r]["hull_rel_err"] is not None:
                        t["herr"] = max(t["herr"], a[r]["hull_rel_err"])
    return tot


# ------------------------------------------------------------------ worker

def _work(args):
    code = args[0]
    t0 = time.time()
    try:
        return code, vx.process_complex(*args), None, time.time() - t0
    except Exception as exc:                     # one failure must not stop the batch
        return code, None, f"{type(exc).__name__}: {exc}", time.time() - t0


# ------------------------------------------------------------------ report

def f3(x, nd=3):
    if x != x:
        return "nan"
    return f"{x:.2e}" if (x != 0 and abs(x) < 1e-3) else f"{x:.{nd}f}"


def write_report(path, partial, rules, rows, gstats, comp, tot, failures, extra):
    L = ["# Phase 6 run report: Voronoi packing density (V/Vo, V'/Vo)", ""]
    if partial:
        L += ["**Partial run (--only): results are not for the full dataset.**", ""]
    L += [f"Generated {datetime.now(timezone.utc).isoformat(timespec='seconds')}", "",
          f"Complexes analysed: {len(rows)}; failed: {len(failures)}. Rules: {', '.join(rules)}. "
          f"Vo from the monomer set listed in `data/reference/vo_monomers.csv` ({extra['n_monomers']} entries; "
          "entries skipped by the builder are named in section 2), separate Vo per rule.", ""]
    for code, msg in failures:
        L.append(f"- FAILED {code}: {msg}")
    L += ["", "Definitions (assumptions stated, nothing tuned):",
          "- V: sum of cell volumes of type-B protein atoms (Phase 3 class B) with a closed cell and a usable Vo "
          f"(n >= {voronoi_vo.N_UNUSABLE} interior atoms in the monomer set); Vo_total = sum of the matching Vo; "
          "ligand atoms are excluded from both. %B = interface area of those atoms / B.",
          "- V': V' atom set = interface atoms (no-water interface per Phase 3) with zero accessible area in "
          "complex + all reported waters (same water reading as Phase 5b, r = 1.40 A); waters are neighbours "
          "only. Ratio over the protein atoms of that set with ok cells and a Vo. %B' = no-water interface area "
          "of the whole V' set / B (`pctBp`); `pctBp_used` restricts to atoms entering the ratio.",
          "- Subset: paper Table 1 Res <= 2.4 A (as Phase 5b); 1jhl has no waters (V' = V, flagged).", ""]
    # 1 validity
    L += ["## 1. Geometric validity", "", "| metric | " + " | ".join(rules) + " | note |",
          "|---|" + "---|" * (len(rules) + 1)]
    for r in comp:
        if r["tier"].startswith("1"):
            L.append(f"| {r['metric']} | " + " | ".join(
                f3(r[x]) if isinstance(r[x], float) else str(r[x]) for x in rules) + f" | {r['note']} |")
    L += ["", "Unit tests (`code/test_voronoi.py`): see readme.txt. Open cells are never given a volume; "
          "'invalid_nucleus' (radical rule, a plane distance <= 0) and 'numerical' (pyramid vs hull > 1e-6) cells "
          "are excluded and counted, not repaired.", ""]
    # 2 Vo
    L += ["## 2. Internal consistency of Vo", "", extra["vo_md"], ""]
    # 3 paper
    L += ["## 3. Agreement with paper Table 6", "", "| metric | " + " | ".join(rules) + " | note |",
          "|---|" + "---|" * (len(rules) + 1)]
    for r in comp:
        if r["tier"].startswith("3"):
            L.append(f"| {r['metric']} | " + " | ".join(
                f3(r[x]) if isinstance(r[x], float) else str(r[x]) for x in rules) + f" | {r['note']} |")
    L += ["", f"Paper (Table 6 / text): V/Vo mean {PAPER_TEXT['V_mean']} (s.d. {PAPER_TEXT['V_sd_table']} table, "
          f"{PAPER_TEXT['V_sd_text']} text), %B {PAPER_TEXT['pctB']}; V'/Vo mean {PAPER_TEXT['Vp_mean']} "
          f"(s.d. {PAPER_TEXT['Vp_sd']}), %B' {PAPER_TEXT['pctBp']}.", "",
          "Group means (mean of per-complex values headline, pooled beside it, sample s.d.; paper mean/s.d. over "
          f"the same matched rows). Complete table: `outputs/results/voronoi_group_stats{extra['suffix']}.csv`.", "",
          "| group | rule | quantity | n | ours mean | pooled | s.d. | paper mean (matched) | diff |",
          "|---|---|---|---|---|---|---|---|---|"]
    for g in gstats:
        if g["quantity"] in ("V/Vo", "V'/Vo"):
            L.append(f"| {g['group']} | {g['rule']} | {g['quantity']} | {g['n']} | {f3(g['ours_mean'])} | "
                     f"{f3(g['ours_pooled'])} | {f3(g['ours_sd'])} | {f3(g['paper_mean'])} | {f3(g['diff_mean'])} |")
    L += ["", "Mean %B and %B' by rule:", ""]
    for g in gstats:
        if g["section"] == "all" and g["quantity"] in ("%B", "%B'"):
            L.append(f"- {g['rule']} {g['quantity']}: mean {f3(g['ours_mean'], 1)}, pooled {f3(g['ours_pooled'], 1)}, "
                     f"paper (matched) {f3(g['paper_mean'], 1)}")
    for r in rules:
        hi = [x for x in rows if x.get(f"pctBp_{r}", "") != "" and float(x[f"pctBp_{r}"]) > 60]
        L.append(f"- {r}: complexes with %B' > 60 (shaded black in Figure 5b): {len(hi)} of "
                 f"{len(_num(rows, f'pctBp_{r}'))} (paper: {PAPER_TEXT['n_hi_B']} of {PAPER_TEXT['n_Vp']})")
    # 4 resolution
    L += ["", "## 4. Resolution-bias trend", "", "| metric | " + " | ".join(rules) + " | note |",
          "|---|" + "---|" * (len(rules) + 1)]
    for r in comp:
        if r["tier"].startswith("4"):
            L.append(f"| {r['metric']} | " + " | ".join(
                f3(r[x]) if isinstance(r[x], float) else str(r[x]) for x in rules) + f" | {r['note']} |")
    L += ["", "V'/Vo has no structures at Res >= 2.5 A by construction (water subset is Res <= 2.4 A), so the "
          "second V'/Vo resolution row is empty (nan)."]
    n_le = sum(float(r["resolution_paper"]) <= 2.0 for r in rows)
    n_ge = sum(float(r["resolution_paper"]) >= 2.5 for r in rows)
    L += ["", f"Repo complexes with paper Res <= 2.0 A: {n_le} (paper 22 incl. gift complexes); >= 2.5 A: {n_ge} "
          "(paper 38).", ""]
    # per complex extremes
    L += ["## Noisy ratios: few buried atoms", ""]
    for r in rules:
        small = sorted(rows, key=lambda x: int(x[f"n_used_{r}"]))[:8]
        L.append(f"- {r}, fewest atoms entering V/Vo: " + ", ".join(
            f"{x['pdb_code']} (n={x[f'n_used_{r}']}, V/Vo {f3(float(x[f'V_over_Vo_{r}']))})" for x in small))
    L += ["", "## Excluded atoms", ""]
    for r in rules:
        L.append(f"- {r}: type-B atoms {sum(int(x['n_buried']) for x in rows)}; entering V/Vo "
                 f"{sum(int(x[f'n_used_{r}']) for x in rows)}; non-protein (ligand) "
                 f"{sum(int(x['n_buried_nonprotein']) for x in rows)}; open {sum(int(x[f'n_open_{r}']) for x in rows)}; "
                 f"invalid nucleus {sum(int(x[f'n_invalid_{r}']) for x in rows)}; other cell failures "
                 f"{sum(int(x[f'n_cell_other_{r}']) for x in rows)}; no usable Vo {sum(int(x[f'n_no_vo_{r}']) for x in rows)}")
    L += ["", "## Caveats", "",
          "- Phase 3 found a buried-atom fraction of 0.23 vs the paper's 0.35, so fewer/different atoms enter V/Vo "
          "than in the paper. Reported, not adjusted.",
          "- Vo is built from monomers here, not from the unpublished Harpaz/Tsai tables, so a systematic offset in "
          "V/Vo is expected.",
          "- Complexes with few buried atoms give noisy ratios; n is listed next to every ratio in "
          f"`voronoi_per_complex{extra['suffix']}.csv`.",
          "- V'/Vo: 35 matched comparisons (the paper's 36 include *3, not in the PDB); waters take volume from "
          "cells in V' while Vo is built without waters (a bias toward smaller V' not corrected).",
          "- Both rules share the Phase 2 radii; the radical rule's Vo uses the same radii.", ""]
    L += ["## Recommendation", "", extra.get("recommendation") or "_(not yet written)_", ""]
    Path(path).write_text("\n".join(L) + "\n")


# ------------------------------------------------------------------ main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    ap.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    ap.add_argument("--logs-dir", type=Path, default=LOGS_DIR)
    ap.add_argument("--only", nargs="+", metavar="CODE", help="run only these codes (*.partial.* outputs)")
    ap.add_argument("--rule", choices=["bisector", "radical", "both"], default="radical",
                    help="tessellation rule(s); default radical (the adopted rule)")
    ap.add_argument("--force", action="store_true", help="recompute cached complexes")
    ap.add_argument("--workers", type=int, default=None)
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()
    rules = list(vc.RULES) if a.rule == "both" else [a.rule]
    # the two-rule comparison has its own file names, so it never overwrites the radical-plane outputs
    suffix = ("_both_rules" if a.rule == "both" else "") + (".partial" if a.only else "")

    assign = read_assignments(a.input)
    types = {}
    with open(a.input, newline="") as f:
        for r in csv.DictReader(f):
            types[r["pdb_code"].strip().lower()] = r["type"]
    ref = read_reference(REF_DIR)
    ref_lines, bad = verify_reference(ref, types)
    if bad:
        sys.exit("reference data does not reproduce the paper's summary: " + "; ".join(bad))
    ref_by = {r["pdb_code"]: r for r in ref}
    missing = [c for c, _, _ in assign if c not in ref_by]
    if missing:
        sys.exit(f"codes without a paper Table 1 row: {missing}")
    run = assign
    if a.only:
        want = {c.lower() for c in a.only}
        run = [x for x in assign if x[0] in want]
    codes = [c for c, _, _ in run]
    for rule in rules:
        if not (RESULTS_DIR / f"vo_table_{rule}.csv").exists():
            sys.exit(f"missing outputs/results/vo_table_{rule}.csv: run python code/voronoi_vo.py first")
    vo = voronoi_vo.load_tables(rules)
    Bcsv = read_B(a.results_dir)
    class_rows = vx.load_class_rows(CLASS_CSV, codes)
    codemap = paper_code_map()
    paper = pd.read_csv(REF_DIR / "paper_table6.csv", dtype={"paper_file": str})
    paper["paper_file"] = paper.paper_file.str.lower()
    pidx = paper.set_index("paper_file")

    print(f"Phase 6 Voronoi packing; rules {rules}; {len(run)} complexes "
          f"({sum(ref_by[c]['resolution'] <= RES_CUTOFF_A for c in codes)} with waters, paper Res <= {RES_CUTOFF_A})")
    jobs = [(c, c1, c2, class_rows[c], Bcsv[c], ref_by[c]["resolution"] <= RES_CUTOFF_A, a.pdb_dir, a.force)
            for c, c1, c2 in run]
    recs, failures, log = {}, [], []
    with ProcessPoolExecutor(max_workers=a.workers) as ex:
        for k, (code, rec, err, secs) in enumerate(ex.map(_work, jobs, chunksize=1), 1):
            if err:
                failures.append((code, err))
                log.append({"pdb_code": code, "status": f"FAILED: {err}", "seconds": round(secs, 1), "warnings": ""})
                print(f"[{k}/{len(run)}] {code}: FAILED ({err})")
                continue
            recs[code] = rec
            log.append({"pdb_code": code, "status": "ok", "seconds": round(secs, 1),
                        "warnings": "; ".join(rec["warnings"])})
            print(f"[{k}/{len(run)}] {code}: B-atoms {rec['n_B']}, tessellated {len(rec['v'])}"
                  + (f", V' set {rec['n_Vp_atoms']}, waters {rec['n_waters']}" if rec["do_water"] else "")
                  + f"  ({secs:.0f}s)", flush=True)

    rows = []
    for code, _c1, _c2 in run:
        if code not in recs:
            continue
        rec = recs[code]
        pc = codemap.get(code, code)
        prow = pidx.loc[pc].to_dict() if pc in pidx.index else {}
        flags = []
        if pc != code:
            flags.append(f"paper entry {pc}")
        if rec["do_water"] and rec["n_waters"] == 0:
            flags.append("NO_WATERS_IN_FILE")
        if not prow:
            flags.append("NO_PAPER_ROW")
        rows.append(complex_row(rec, vo, rules, {"type": types[code], "resolution": ref_by[code]["resolution"],
                                                 "paper_code": pc if pc != code else "", "paper": prow,
                                                 "flags": flags}))
    for r in rows:     # blank paper V' for complexes outside the water subset
        for q, _l, pc in QUANT:
            v = r[f"paper_{q}"]
            r[f"paper_{q}"] = "" if v == "" or v != v else v

    gstats = group_stats(rows, rules)
    tot = validity_totals(list(recs.values()), rules)
    comp = comparison(rows, rules, tot)

    rd, ld = a.results_dir, a.logs_dir
    fields = list(rows[0].keys()) if rows else []
    allfields = []
    for r in rows:
        for k in r:
            if k not in allfields:
                allfields.append(k)
    write_csv(rd / f"voronoi_per_complex{suffix}.csv", allfields,
              [{k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()} for r in rows])
    write_csv(rd / f"voronoi_group_stats{suffix}.csv", list(gstats[0].keys()) if gstats else [],
              [{k: (round(v, 5) if isinstance(v, float) else v) for k, v in g.items()} for g in gstats])
    write_csv(rd / f"voronoi_rule_comparison{suffix}.csv", ["tier", "metric"] + rules + ["note"],
              [{k: (round(v, 6) if isinstance(v, float) else v) for k, v in c.items()} for c in comp])
    ar = atom_rows(list(recs.values()), vo, rules)
    afields = ["pdb_code", "set", "chain", "resid", "residue", "parent", "atom", "interface_area", "class"] + \
        [f"{p}_{r}" for r in rules for p in ("status", "volume", "vo")]
    write_csv(rd / f"voronoi_atoms{suffix}.csv", afields, ar)
    write_csv(ld / f"voronoi_run_log{suffix}.csv", ["pdb_code", "status", "seconds", "warnings"], log)
    vo_md = (rd / "vo_diagnostics.md").read_text() if (rd / "vo_diagnostics.md").exists() else "_(run voronoi_vo.py)_"
    n_mono = len(list(csv.DictReader(open(voronoi_vo.MONO_LIST)))) if voronoi_vo.MONO_LIST.exists() else 0
    rec_text = RECOMMENDATION_FILE.read_text() if RECOMMENDATION_FILE.exists() and not a.only else None
    write_report(rd / f"voronoi_run_report{suffix}.md", bool(a.only), rules, rows, gstats, comp, tot, failures,
                 {"n_monomers": n_mono, "vo_md": vo_md.replace("# ", "### "), "recommendation": rec_text, "suffix": suffix})
    if a.rule == "both" and not a.only and not a.no_plot and rows:
        import plot_packing
        plot_packing.make_figure(rd / f"voronoi_per_complex{suffix}.csv", FIG_PATH, rules)

    ok = len(rows)
    print(f"\nAnalysed {ok} of {len(run)}; failed {len(failures)}")
    for r in rules:
        v = _num(rows, f"V_over_Vo_{r}")
        vp = _num(rows, f"Vp_over_Vo_{r}")
        print(f"  {r}: V/Vo mean {_mean(v):.4f} (sd {_sd(v):.4f}, n {len(v)}); "
              f"V'/Vo mean {_mean(vp):.4f} (sd {_sd(vp):.4f}, n {len(vp)})")
    print(f"Report: {rel(rd / f'voronoi_run_report{suffix}.md')}")
    return 1 if failures else 0


RECOMMENDATION_FILE = REF / "voronoi_recommendation.md"     # hand-written input


def smoke_test(code="2ptc"):
    """Test 8: the whole path on one small real complex (2ptc, in the water subset), both rules."""
    radii_dir_ok = all((RESULTS_DIR / f"vo_table_{r}.csv").exists() for r in vc.RULES)
    assert radii_dir_ok, "run code/voronoi_vo.py first"
    assign = {c: (c1, c2) for c, c1, c2 in read_assignments(DEFAULT_INPUT)}
    c1, c2 = assign[code]
    rows = vx.load_class_rows(CLASS_CSV, [code])[code]
    n_B_csv = sum(r["class"] == "B" for r in rows)
    rec = vx.process_complex(code, c1, c2, rows, read_B(RESULTS_DIR)[code], True, DEFAULT_PDB_DIR, force=True)
    assert rec["n_B"] == n_B_csv and rec["n_atoms"] == len(rows)
    assert len(rec["vp"]) >= len(rec["v"]) - rec["n_B_nonprotein"] >= 0
    vo = voronoi_vo.load_tables()
    for rule in vc.RULES:
        g = aggregate(rec, vo[rule], rule, "v")
        h = aggregate(rec, vo[rule], rule, "vp")
        assert g["n_used"] > 20 and h["n_used"] >= g["n_used"]
        assert 0.8 < g["ratio"] < 1.3 and 0.8 < h["ratio"] < 1.3, (rule, g["ratio"], h["ratio"])
        assert all(a[rule]["hull_rel_err"] is None or a[rule]["hull_rel_err"] < 1e-6 for a in rec["v"] + rec["vp"])
        print(f"  {code} {rule}: V/Vo {g['ratio']:.3f} (n {g['n_used']} of {rec['n_B']}), "
              f"V'/Vo {h['ratio']:.3f} (n {h['n_used']})")


if __name__ == "__main__":
    sys.exit(main())
