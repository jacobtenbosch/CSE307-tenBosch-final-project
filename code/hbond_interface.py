#!/usr/bin/env python3
"""Interface hydrogen bonds with HBPLUS: Nhb per complex (Table 1) and Tables 5A / 5B.

Reads data/chain_assignments.csv (pdb_code, component_1_chains, component_2_chains) and
data/raw_pdb/<code>.pdb, runs HBPLUS (see hbplus_io.py for the criteria; defaults are not
changed), keeps bonds whose donor and acceptor lie in different components, and classifies them.

Counting rules
  * protein-protein bonds only (waters, cofactors and other HETATM are removed before HBPLUS runs;
    e.g. 1tco's FK506 contribution is excluded);
  * charged group = side-chain Arg NE/NH1/NH2, Lys NZ, Asp OD1/OD2, Glu OE1/OE2 (His is neutral);
    a bond is "charged" if either partner is one; salt bridge = N+ group with O- group
    (a subset of charged);
  * Table 5B groups, with each category = polar atoms of that kind. Primary fraction:
    each distinct polar atom taking part in >=1 interface bond (as donor and/or acceptor) is
    counted once per complex, then pooled over all complexes. Secondary columns: per-complex
    mean of the same fractions, and a per-bond-slot variant (each bond = 1 donor + 1 acceptor).
  * No parameter is tuned toward the paper; paper values are read from data/reference/ only
    for comparison.

Usage:
    python code/hbond_interface.py [--only CODE ...] [--hbplus PATH] [--input PATH]
        [--pdb-dir PATH] [--results-dir PATH] [--logs-dir PATH] [--reference-dir PATH]
"""
import argparse
import csv
import statistics
import sys
import traceback
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import hbplus_io as hio
from paths import DATA, REF, RESULTS, LOGS, CACHE, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "chain_assignments.csv"
DEFAULT_PDB_DIR = DATA / "raw_pdb"
DEFAULT_REF_DIR = REF
DEFAULT_RESULTS_DIR = RESULTS
DEFAULT_LOGS_DIR = LOGS

SKIPPED_NOT_IN_PDB = ["*1", "*2", "*3"]   # gift complexes: coordinates not deposited

# ------------------------------------------------------------------ classification

MAIN_CHAIN_ATOMS = {"N", "O", "OXT"}
SIDE_CHAIN_GROUPS = {
    ("ARG", "NE"): "N+", ("ARG", "NH1"): "N+", ("ARG", "NH2"): "N+", ("LYS", "NZ"): "N+",
    ("ASP", "OD1"): "O-", ("ASP", "OD2"): "O-", ("GLU", "OE1"): "O-", ("GLU", "OE2"): "O-",
    ("ASN", "OD1"): "amide", ("ASN", "ND2"): "amide", ("GLN", "OE1"): "amide",
    ("GLN", "NE2"): "amide",
    ("SER", "OG"): "OH", ("THR", "OG1"): "OH", ("TYR", "OH"): "OH",
    ("HIS", "ND1"): "other", ("HIS", "NE2"): "other", ("TRP", "NE1"): "other",
    ("CYS", "SG"): "other",
}
CATEGORIES_5B = ["mc N", "mc O", "N+", "O-", "amide", "OH", "other", "unclassified"]
LABEL_5B = {"mc N": "main-chain N", "mc O": "main-chain O",
            "N+": "side-chain N+ (Arg, Lys)", "O-": "side-chain O- (Asp, Glu)",
            "amide": "amide (Asn, Gln)", "OH": "OH (Ser, Thr, Tyr)",
            "other": "others (His, Trp, Cys)", "unclassified": "unclassified (not in paper categories)"}


def classify_atom(resname, atom):
    """-> (is_main_chain, group_5B)."""
    if atom in MAIN_CHAIN_ATOMS:
        return True, "mc N" if atom == "N" else "mc O"
    return False, SIDE_CHAIN_GROUPS.get((resname, atom), "unclassified")


def classify_bond(b):
    d, a = b["donor"], b["acceptor"]
    d_mc, d_grp = classify_atom(d["resname"], d["atom"])
    a_mc, a_grp = classify_atom(a["resname"], a["atom"])
    if d_mc and a_mc:
        btype = "MM"
    elif d_mc or a_mc:
        btype = "MS"
    else:
        btype = "SS"
    charged_groups = {"N+", "O-"}
    b.update({
        "donor_mc": d_mc, "acceptor_mc": a_mc, "donor_group": d_grp, "acceptor_group": a_grp,
        "type": btype,
        "charged": d_grp in charged_groups or a_grp in charged_groups,
        "salt_bridge": {d_grp, a_grp} == charged_groups,
        "donor_charged": d_grp in charged_groups, "acceptor_charged": a_grp in charged_groups,
    })
    # compare with HBPLUS's own main-/side-chain flags (H = hetatm: should not occur)
    hd, ha = b["hb_cats"]
    b["cat_mismatch"] = (hd != ("M" if d_mc else "S")) or (ha != ("M" if a_mc else "S"))
    return b


def atom_key(chain, at):
    return (chain, at["resnum"], at["ins"], at["resname"], at["atom"])


# ------------------------------------------------------------------ input / reference

def read_assignments(path):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    out = []
    for r in rows:
        out.append((r["pdb_code"].strip().lower(),
                    [c.strip() for c in r["component_1_chains"].split(",") if c.strip()],
                    [c.strip() for c in r["component_2_chains"].split(",") if c.strip()]))
    return out


def read_reference(ref_dir):
    paper_nhb, cls = {}, {}
    with open(ref_dir / "paper_table1_nhb.csv", newline="") as f:
        for r in csv.DictReader(f):
            paper_nhb[r["pdb_code"]] = int(r["paper_nhb"])
            cls[r["pdb_code"]] = r["class"]
    means = {}
    with open(ref_dir / "paper_class_means.csv", newline="") as f:
        for r in csv.DictReader(f):
            means[r["class"]] = r
    table5 = {}
    with open(ref_dir / "paper_table5.csv", newline="") as f:
        for r in csv.DictReader(f):
            table5[(r["table"], r["category"])] = float(r["paper_fraction"])
    return paper_nhb, cls, means, table5


def verify_reference(paper_nhb, cls, means):
    """Recompute class means of the reference data; exact classes must match the paper to rounding."""
    lines, bad = [], []
    for c, r in means.items():
        if c == "all":
            vals = list(paper_nhb.values())
        else:
            vals = [v for k, v in paper_nhb.items() if cls[k] == c]
        m = sum(vals) / len(vals)
        ok = abs(m - float(r["paper_mean"])) <= 0.05 + 1e-9
        tag = "match" if ok else ("differs (gift complexes excluded)" if r["exact_check"] == "no"
                                  else "MISMATCH")
        if r["exact_check"] == "yes" and not ok:
            bad.append(c)
        lines.append((c, len(vals), m, float(r["paper_mean"]), tag))
    return lines, bad


def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------ per complex

def run_one(code, c1, c2, pdb_dir, exe, raw_dir):
    path = pdb_dir / f"{code}.pdb"
    if not path.exists():
        raise FileNotFoundError(f"missing structure file {path}")
    if not c1 or not c2:
        raise ValueError("empty component in chain assignment")
    if set(c1) & set(c2):
        raise ValueError("a chain appears in both components")
    comp_of = {ch: 1 for ch in c1}
    comp_of.update({ch: 2 for ch in c2})

    work = raw_dir / code
    work.mkdir(parents=True, exist_ok=True)
    name = f"{code}.pdb"
    info = hio.write_clean_pdb(path, comp_of, work / name)
    stdout, _stderr, hb2 = hio.run_hbplus(exe, name, work)
    version, criteria = hio.parse_banner(stdout)
    all_bonds = hio.parse_hb2(hb2)

    bonds, warnings = [], []
    n_het = 0
    for b in all_bonds:
        cd, ca = comp_of.get(b["donor"]["chain"]), comp_of.get(b["acceptor"]["chain"])
        if cd is None or ca is None:
            warnings.append(f"bond with unlisted chain {b['donor']['chain']}/{b['acceptor']['chain']}")
            continue
        if "H" in b["hb_cats"]:
            n_het += 1
            continue
        if cd == ca:
            continue
        b["donor_component"], b["acceptor_component"] = cd, ca
        bonds.append(classify_bond(b))
    if n_het:
        warnings.append(f"{n_het} bond(s) with HETATM partner ignored")
    n_mis = sum(b["cat_mismatch"] for b in bonds)
    if n_mis:
        warnings.append(f"{n_mis} bond(s) where HBPLUS M/S flag disagrees with atom-name rule")
    n_unc = sum((b["donor_group"] == "unclassified") + (b["acceptor_group"] == "unclassified")
                for b in bonds)
    if n_unc:
        warnings.append(f"{n_unc} polar group(s) outside the paper's 5B categories")
    if info["modified_residues"]:
        warnings.append("modified residues treated as protein: "
                        + ",".join(f"{r[2]}{r[1]}->{r[3]}" for r in info["modified_residues"]))
    return {"bonds": bonds, "n_total_hbplus": len(all_bonds), "version": version,
            "criteria": criteria, "warnings": warnings, "n_atoms": info["n_atoms"]}


def summarize(bonds):
    n = len(bonds)
    c = Counter(b["type"] for b in bonds)
    groups = set()
    for b in bonds:
        groups.add((b["donor_component"], b["donor"]["chain"], atom_key(b["donor"]["chain"], b["donor"]),
                    b["donor_group"]))
        groups.add((b["acceptor_component"], b["acceptor"]["chain"],
                    atom_key(b["acceptor"]["chain"], b["acceptor"]), b["acceptor_group"]))
    distinct = Counter(g[3] for g in groups)
    slots = Counter()
    for b in bonds:
        slots[b["donor_group"]] += 1
        slots[b["acceptor_group"]] += 1
    return {
        "n": n, "MM": c["MM"], "MS": c["MS"], "SS": c["SS"],
        "charged": sum(b["charged"] for b in bonds),
        "salt": sum(b["salt_bridge"] for b in bonds),
        "distinct": distinct, "n_distinct": len(groups), "slots": slots,
        "n_side_chain_bonds": c["MS"] + c["SS"],
    }


# ------------------------------------------------------------------ tables

def table5_rows(summ, table5):
    codes = [k for k, s in summ.items() if s["n"] > 0]
    tot = sum(summ[k]["n"] for k in codes)

    def pooled(f):
        return sum(f(summ[k]) for k in codes) / tot if tot else float("nan")

    def per_cx(f):
        v = [f(summ[k]) / summ[k]["n"] for k in codes]
        return sum(v) / len(v) if v else float("nan")

    rows = []
    defs = [("main-chain/main-chain", lambda s: s["MM"]),
            ("main-chain/side-chain", lambda s: s["MS"]),
            ("side-chain/side-chain", lambda s: s["SS"]),
            ("neutral", lambda s: s["n"] - s["charged"]),
            ("charged", lambda s: s["charged"]),
            ("salt bridge", lambda s: s["salt"])]
    for label, f in defs:
        rows.append({"table": "5A", "category": label,
                     "paper_fraction": table5[("5A", label)],
                     "pooled_fraction": round(pooled(f), 3),
                     "per_complex_mean": round(per_cx(f), 3),
                     "pooled_count": sum(f(summ[k]) for k in codes),
                     "pooled_denominator": tot, "n_complexes": len(codes),
                     "basis": "bonds"})

    for variant, key_n, key_c in (("distinct polar atoms", "n_distinct", "distinct"),
                                  ("bond slots (1 donor + 1 acceptor per bond)", None, "slots")):
        den = lambda s: s["n_distinct"] if key_n else 2 * s["n"]
        pooled_den = sum(den(summ[k]) for k in codes)
        for cat in CATEGORIES_5B:
            if cat == "unclassified":
                label = LABEL_5B[cat]
                paper = ""
            else:
                label = LABEL_5B[cat]
                paper = table5[("5B", label)] if ("5B", label) in table5 else ""
            cnt = sum(summ[k][key_c][cat] for k in codes)
            pc = [summ[k][key_c][cat] / den(summ[k]) for k in codes]
            rows.append({"table": "5B", "category": label, "paper_fraction": paper,
                         "pooled_fraction": round(cnt / pooled_den, 3) if pooled_den else "",
                         "per_complex_mean": round(sum(pc) / len(pc), 3) if pc else "",
                         "pooled_count": cnt, "pooled_denominator": pooled_den,
                         "n_complexes": len(codes), "basis": variant})
    return rows


# ------------------------------------------------------------------ main

BOND_FIELDS = [
    "pdb_code", "donor_component", "donor_chain", "donor_resnum", "donor_ins", "donor_resname",
    "donor_atom", "acceptor_component", "acceptor_chain", "acceptor_resnum", "acceptor_ins",
    "acceptor_resname", "acceptor_atom", "dist_DA", "angle_DHA", "dist_HA", "donor_mc",
    "acceptor_mc", "type", "donor_group", "acceptor_group", "charged", "salt_bridge",
    "hbplus_cats", "cat_mismatch", "seq_gap"]
COMPLEX_FIELDS = ["pdb_code", "class", "status", "my_nhb", "paper_nhb", "difference",
                  "n_MM", "n_MS", "n_SS", "n_charged", "n_salt_bridge", "flags", "warnings"]


def bond_row(code, b):
    row = {"pdb_code": code, "dist_DA": b["dist_DA"], "angle_DHA": b["angle_DHA"],
           "dist_HA": b["dist_HA"], "donor_mc": b["donor_mc"], "acceptor_mc": b["acceptor_mc"],
           "type": b["type"], "donor_group": b["donor_group"],
           "acceptor_group": b["acceptor_group"], "charged": b["charged"],
           "salt_bridge": b["salt_bridge"], "hbplus_cats": b["hb_cats"],
           "cat_mismatch": b["cat_mismatch"], "seq_gap": b["gap"],
           "donor_component": b["donor_component"],
           "acceptor_component": b["acceptor_component"]}
    for side in ("donor", "acceptor"):
        for k in ("chain", "resnum", "ins", "resname", "atom"):
            row[f"{side}_{k}"] = b[side][k]
    return row


SPOT_CHECKS = {
    "1cho": "peptide (main-chain) groups contribute more bonds than side chains; one charged bond",
    "1dvf": "side chains contribute most; six charged bonds, no salt bridge",
    "1got": "18 bonds, all but one involve side chains; nine charged, five salt bridges",
}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    ap.add_argument("--pdb-dir", type=Path, default=DEFAULT_PDB_DIR)
    ap.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    ap.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR)
    ap.add_argument("--reference-dir", type=Path, default=DEFAULT_REF_DIR)
    ap.add_argument("--hbplus", help=f"HBPLUS executable or folder (else ${hio.ENV_VAR}, then defaults)")
    ap.add_argument("--only", nargs="+", metavar="CODE")
    args = ap.parse_args()

    paper_nhb, cls, means, table5 = read_reference(args.reference_dir)
    ref_lines, bad = verify_reference(paper_nhb, cls, means)
    print("Reference data check (class mean of the 72 vs paper):")
    for c, n, m, pm, tag in ref_lines:
        print(f"  {c:20s} n={n:2d}  mine={m:5.2f}  paper={pm:5.1f}  {tag}")
    if bad:
        sys.exit(f"reference data does not reproduce paper means for: {', '.join(bad)}")

    try:
        exe = hio.find_executable(args.hbplus)
    except hio.HbplusError as e:
        sys.exit(f"error: {e}")
    probe_dir = CACHE / "hbplus_probe"      # HBPLUS writes hbdebug.dat into its working folder
    probe_dir.mkdir(parents=True, exist_ok=True)
    rc, help_text = hio.probe(exe, probe_dir)
    prob = hio.gatekeeper_problem(help_text, rc)
    print(f"HBPLUS: {exe.name}\n--- help/usage output (exit {rc}) ---\n{help_text.strip()[:1500]}\n---")
    if prob:
        sys.exit(f"error: possible macOS permission/Gatekeeper problem ({prob}); not working around it")

    assign = read_assignments(args.input)
    if args.only:
        want = {c.lower() for c in args.only}
        assign = [a for a in assign if a[0] in want]
    raw_dir = args.results_dir / "hbplus_raw"

    complex_rows, bond_rows, summ, issues = [], [], {}, []
    version = criteria = ""
    for code, c1, c2 in assign:
        row = {"pdb_code": code, "class": cls.get(code, ""), "paper_nhb": paper_nhb.get(code, ""),
               "status": "ok", "flags": "", "warnings": ""}
        try:
            res = run_one(code, c1, c2, args.pdb_dir, exe, raw_dir)
        except Exception as e:                       # one failure must not stop the batch
            row["status"] = f"skipped: {e}"
            issues.append((code, f"{type(e).__name__}: {e}"))
            traceback.print_exc(limit=0)
            complex_rows.append(row)
            print(f"{code}: SKIPPED ({e})")
            continue
        version = version or res["version"]
        criteria = criteria or res["criteria"]
        s = summarize(res["bonds"])
        summ[code] = s
        row.update({"my_nhb": s["n"], "n_MM": s["MM"], "n_MS": s["MS"], "n_SS": s["SS"],
                    "n_charged": s["charged"], "n_salt_bridge": s["salt"],
                    "warnings": "; ".join(res["warnings"])})
        flags = []
        if code in paper_nhb:
            row["difference"] = s["n"] - paper_nhb[code]
            if s["n"] == 0:
                flags.append("NHB_ZERO")
            if abs(row["difference"]) > max(5, 0.5 * paper_nhb[code]):
                flags.append("FAR_FROM_PAPER")
        row["flags"] = ";".join(flags)
        complex_rows.append(row)
        bond_rows += [bond_row(code, b) for b in res["bonds"]]
        print(f"{code}: Nhb={s['n']:3d} paper={paper_nhb.get(code, '?')} "
              f"MM/MS/SS={s['MM']}/{s['MS']}/{s['SS']} charged={s['charged']} salt={s['salt']}"
              + (f"  [{row['flags']}]" if flags else ""))

    res_dir = args.results_dir
    write_csv(res_dir / "hbond_per_complex.csv", COMPLEX_FIELDS, complex_rows)
    write_csv(res_dir / "hbond_bonds.csv", BOND_FIELDS, bond_rows)
    t5 = table5_rows(summ, table5) if summ else []
    write_csv(res_dir / "hbond_table5.csv",
              ["table", "category", "paper_fraction", "pooled_fraction", "per_complex_mean",
               "pooled_count", "pooled_denominator", "n_complexes", "basis"], t5)
    write_csv(args.logs_dir / "hbond_run_log.csv", ["pdb_code", "status", "warnings"],
              [{"pdb_code": r["pdb_code"], "status": r["status"], "warnings": r["warnings"]}
               for r in complex_rows])
    write_report(res_dir / "hbond_run_report.md", exe, version, criteria, help_text, complex_rows,
                 summ, ref_lines, paper_nhb, cls, issues, t5, len(assign))
    print(f"\nWrote results to {rel(res_dir)}")
    return 0


def write_report(path, exe, version, criteria, help_text, rows, summ, ref_lines, paper_nhb, cls,
                 issues, t5, n_assign):
    L = []
    L.append("# HBPLUS interface hydrogen bonds: run report\n")
    L.append(f"Generated {datetime.now(timezone.utc).isoformat(timespec='seconds')}\n")
    L.append(f"- HBPLUS executable: `{exe.name}` (found at run time)\n- HBPLUS version: {version or 'unknown'}\n"
             f"- Criteria (defaults, unchanged): {criteria or 'not parsed'}\n"
             "- Hydrogens added by HBPLUS at Pauling positions; protein-protein bonds only; "
             "waters/HETATM removed before the run (1tco: FK506 contribution excluded).\n"
             f"- Complexes processed: {len(summ)} of {n_assign}. Not in PDB and skipped by design: "
             + ", ".join(SKIPPED_NOT_IN_PDB) + " (gift complexes).\n")
    L.append("\n## Skipped / failed\n")
    L.append("\n".join(f"- {c}: {m}" for c, m in issues) if issues else "None.")
    L.append("\n\n## Flags\n")
    fl = [r for r in rows if r.get("flags")]
    L.append("\n".join(f"- {r['pdb_code']}: {r['flags']} (mine {r.get('my_nhb')}, paper {r['paper_nhb']})"
                       for r in fl) if fl else "None.")
    wr = [r for r in rows if r.get("warnings")]
    if wr:
        L.append("\n\n## Warnings\n")
        L.append("\n".join(f"- {r['pdb_code']}: {r['warnings']}" for r in wr))
    L.append("\n\n## Class means of Nhb (mine vs paper, the 72 complexes only)\n")
    L.append("| class | n | mine mean (sd) | reference-72 mean | paper mean (75) |\n|---|---|---|---|---|")
    ref = {c: (m, pm) for c, n, m, pm, tag in ref_lines}
    for c in list(ref):
        vals = [r["my_nhb"] for r in rows if r.get("my_nhb") != "" and r.get("my_nhb") is not None
                and (c == "all" or r["class"] == c)]
        if vals:
            sd = statistics.stdev(vals) if len(vals) > 1 else 0.0
            L.append(f"| {c} | {len(vals)} | {sum(vals)/len(vals):.2f} ({sd:.1f}) | {ref[c][0]:.2f} | {ref[c][1]} |")
    L.append("\n\n## Spot checks from the paper's text\n")
    for code, txt in SPOT_CHECKS.items():
        s = summ.get(code)
        if s:
            L.append(f"- {code}: paper: {txt}. Mine: Nhb={s['n']}, MM/MS/SS={s['MM']}/{s['MS']}/{s['SS']}, "
                     f"charged={s['charged']}, salt bridges={s['salt']}, bonds involving a side chain="
                     f"{s['n_side_chain_bonds']}")
    if t5:
        L.append("\n\n## Tables 5A / 5B (pooled is the headline value; see hbond_table5.csv)\n")
        L.append("| table | category | paper | pooled | per-complex mean | basis |\n|---|---|---|---|---|---|")
        for r in t5:
            L.append(f"| {r['table']} | {r['category']} | {r['paper_fraction']} | {r['pooled_fraction']} | "
                     f"{r['per_complex_mean']} | {r['basis']} |")
    L.append("\n\n## HBPLUS usage output (no arguments)\n\n```\n" + help_text.strip()[:2000] + "\n```\n")
    path.write_text("\n".join(L))


if __name__ == "__main__":
    sys.exit(main())
