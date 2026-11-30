#!/usr/bin/env python3
"""Phase 4: chemical character of the interfaces (Table 6, left columns) and amino acid
composition (Table 4, plus the Figure 4 composition distances).

Reads the Phase 3 per-atom table outputs/results/atom_classes.csv (area_alone, area_complex,
interface_area = area_alone - area_complex; nothing is recomputed) and checks that it is current
(per-complex interface-area totals must equal B in outputs/results/interface_areas.csv).

Atom types (non-polar / neutral polar / charged) follow the rules in atom_type() below; the paper
allots chemical groups, not atoms, so the atom-level rules are this project's choice.
Non-protein groups are a separate fourth column; percentages are shares of the TOTAL interface area.
Headline average = mean of per-complex values, pooled value (sum of areas) beside it; SD is ddof=1.

Usage:
    python code/chemical_composition.py [--only CODE ...] [--input PATH] [--results-dir PATH]
        [--logs-dir PATH]
(--only writes outputs/results/*.partial.* and outputs/logs/*.partial.* and does not touch the full outputs.)
"""
import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr

from plot_interface_areas import group_of
from paths import DATA, REF, RESULTS, LOGS, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = RESULTS / "atom_classes.csv"
DEFAULT_RESULTS_DIR = RESULTS
DEFAULT_LOGS_DIR = LOGS
ASSIGNMENTS = DATA / "chain_assignments.csv"
MODRES_LOG = LOGS / "modified_residue_log.csv"
INTERFACE_AREAS = RESULTS / "interface_areas.csv"

B_TOLERANCE = 0.01      # A^2: max |sum(interface_area) - B| per complex before failing loudly

AA20 = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET",
        "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]
OTHERS = "Others"
TYPES = ["nonpolar", "polar", "charged"]
NONPOLAR, POLAR, CHARGED, NONPROTEIN = "nonpolar", "polar", "charged", "non_protein"

SECTION_OF_TYPE = {"protease-inhibitor": "A", "large": "B", "antibody-antigen": "C",
                   "enzyme complexes": "D", "G-proteins": "E", "misc": "F"}
SECTION_NAMES = {"A": "protease-inhibitor", "B": "large", "C": "antibody-antigen",
                 "D": "enzyme complexes", "E": "G-proteins", "F": "misc"}
GROUP_KEYS = {"all": None, "pi": "Protease-inhibitor", "ab": "Antibody-antigen", "oth": "Others"}

# ---- atom-level chemical type ---------------------------------------------------------------
BACKBONE = {"N": POLAR, "O": POLAR, "OXT": POLAR, "C": POLAR, "CA": NONPOLAR}
CHARGED_ATOMS = {"ARG": {"NE", "NH1", "NH2", "CZ"}, "LYS": {"NZ"},
                 "ASP": {"CG", "OD1", "OD2"}, "GLU": {"CD", "OE1", "OE2"}}
POLAR_CARBONS = {("ASN", "CG"), ("GLN", "CD")}
POSITIVE = {"ARG", "LYS"}
NEGATIVE = {"ASP", "GLU"}
SIDE_ATOMS = {  # side-chain atom names that exist in the standard residue
    "ALA": {"CB"}, "ARG": {"CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"}, "ASN": {"CB", "CG", "OD1", "ND2"},
    "ASP": {"CB", "CG", "OD1", "OD2"}, "CYS": {"CB", "SG"}, "GLN": {"CB", "CG", "CD", "OE1", "NE2"},
    "GLU": {"CB", "CG", "CD", "OE1", "OE2"}, "GLY": set(), "HIS": {"CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"}, "LEU": {"CB", "CG", "CD1", "CD2"},
    "LYS": {"CB", "CG", "CD", "CE", "NZ"}, "MET": {"CB", "CG", "SD", "CE"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "PRO": {"CB", "CG", "CD"},
    "SER": {"CB", "OG"}, "THR": {"CB", "OG1", "CG2"},
    "TRP": {"CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"}, "VAL": {"CB", "CG1", "CG2"}}
GLX_RULES = {"CB": NONPOLAR, "CG": NONPOLAR, "CD": POLAR, "XE1": POLAR, "XE2": POLAR}
ELEMENT_RULE = {"C": NONPOLAR, "N": POLAR, "O": POLAR, "S": POLAR, "P": POLAR, "SE": POLAR}


def parent_of(resname, modres_parent=None):
    """Residue type used for chemistry and composition: AA20 name, 'UNK', 'GLX' or None
    (modres_parent = parent from outputs/logs/modified_residue_log.csv)."""
    if resname in AA20 or resname in ("UNK", "GLX"):
        return resname
    return modres_parent if modres_parent in AA20 else None


def atom_type(parent, atom, element, protein=True):
    """Return (type, fallback_rule). fallback_rule is None when the atom is covered by a named
    rule of its (parent) residue, else a short description of the rule used."""
    if not protein:
        return NONPROTEIN, None
    if parent is None:
        raise ValueError(f"protein atom {atom} without residue type")
    if atom in BACKBONE:
        # backbone atoms carry the same type in every residue (C = carbonyl carbon, neutral polar)
        return BACKBONE[atom], None
    if parent == "GLX" and atom in GLX_RULES:
        return GLX_RULES[atom], "GLX explicit rule"
    if parent in CHARGED_ATOMS and atom in CHARGED_ATOMS[parent]:
        return CHARGED, None
    if (parent, atom) in POLAR_CARBONS:
        return POLAR, None
    if parent in SIDE_ATOMS and atom in SIDE_ATOMS[parent]:
        return ELEMENT_RULE[element.upper()], None
    el = element.upper()
    if el not in ELEMENT_RULE:
        raise ValueError(f"no element rule for {parent} {atom} (element {element!r})")
    why = "UNK: element rule" if parent == "UNK" else f"atom not in parent {parent}: element rule"
    return ELEMENT_RULE[el], f"{why} ({el})"


def residue_type(parent):
    """Composition row for a residue: AA20 name or Others (UNK, GLX, non-protein)."""
    return parent if parent in AA20 else OTHERS


# ---- helpers --------------------------------------------------------------------------------
def write_csv(path, fields, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow({k: _fmt(r.get(k, "")) for k in fields})


def _fmt(v):
    if isinstance(v, (float, np.floating)):
        return "" if np.isnan(v) else f"{v:.4f}"
    return v


def pct(num, den):
    return 100.0 * num / den if den else float("nan")


def sd(v):
    v = np.asarray(v, float)
    return float(np.std(v, ddof=1)) if len(v) > 1 else float("nan")


def mean(v):
    return float(np.mean(v)) if len(v) else float("nan")


def composition_distance(fa, fb):
    """f = sqrt((1/19) sum_i (f_i - f_i')^2) over the 20 amino acid types (percent)."""
    fa, fb = np.asarray(fa, float), np.asarray(fb, float)
    return float(np.sqrt(np.sum((fa - fb) ** 2) / 19.0))


def load_modres():
    d = {}
    with open(MODRES_LOG, newline="") as f:
        for r in csv.DictReader(f):
            d[(r["pdb_code"], r["chain"], r["resid"])] = r["parent"]
    return d


def load_types():
    with open(ASSIGNMENTS, newline="") as f:
        return {r["pdb_code"].strip().lower(): r["type"] for r in csv.DictReader(f)}


def load_atoms(path, only=None):
    d = pd.read_csv(path, dtype={"resid": str, "chain": str, "pdb_code": str, "atom": str,
                                 "residue": str, "element": str}, keep_default_na=False)
    if only:
        d = d[d.pdb_code.isin(only)]
    return d


# ---- per-atom typing ------------------------------------------------------------------------
def type_atoms(d, modres):
    """Add columns: parent, restype, atype; return (df, fallback_log_rows)."""
    parents, restypes, atypes, fallback = [], [], [], []
    cache = {}
    for rec in d[["pdb_code", "chain", "resid", "residue", "atom", "element", "atom_group",
                  "interface_area"]].itertuples(index=False):
        code, chain, resid, res, atom, el, grp, ia = rec
        protein = grp != "non_protein"
        if protein:
            parent = parent_of(res, modres.get((code, chain, resid)))
            if parent is None:
                raise ValueError(f"{code} {chain} {resid} {res}: modified residue without parent "
                                 f"in {MODRES_LOG.name}")
        else:
            parent = None
        key = (parent, atom, el, protein)
        if key not in cache:
            cache[key] = atom_type(parent, atom, el, protein)
        t, rule = cache[key]
        if rule:
            fallback.append({"pdb_code": code, "chain": chain, "resid": resid, "residue": res,
                             "parent": parent or "", "atom": atom, "element": el, "type": t,
                             "rule": rule, "interface_area": ia})
        parents.append(parent)
        restypes.append(residue_type(parent))
        atypes.append(t)
    d = d.assign(parent=parents, restype=restypes, atype=atypes)
    return d, fallback


# ---- per-complex chemical character -----------------------------------------------------------
PCT_NAMES = ["nonpolar_pct", "polar_pct", "charged_pct", "non_protein_pct",
             "nonpolar_atoms_pct_interface",
             "nonpolar_area_pct_contact", "nonpolar_atoms_pct_contact",
             "nonpolar_area_pct_buried", "nonpolar_atoms_pct_buried",
             "positive_pct_interface", "negative_pct_interface",
             "surf_nonpolar_pct", "surf_polar_pct", "surf_charged_pct", "surf_non_protein_pct",
             "surf_positive_pct", "surf_negative_pct"]
CHEM_FIELDS = (["pdb_code", "group", "type", "interface_atoms", "interface_area_total", "B_phase2"]
               + PCT_NAMES[:4] + ["row_sum"] + PCT_NAMES[4:] + ["accessible_complex_total"])


def chem_row(code, d, group, type_, B):
    """Chemical character of one complex. Percentages are shares of the TOTAL interface area
    (or, for surf_*, of the total accessible area in the complex); '_n_x'/'_d_x' keep the
    numerator/denominator of each percentage for pooling."""
    it = d[d.interface == 1]
    tot = it.interface_area.sum()
    stot = d.area_complex.sum()
    row = {"pdb_code": code, "group": group, "type": type_, "interface_atoms": len(it),
           "interface_area_total": tot, "B_phase2": B, "accessible_complex_total": stot}

    def put(name, num, den):
        row[name], row["_n_" + name], row["_d_" + name] = pct(num, den), num, den

    for k, name in ((NONPOLAR, "nonpolar_pct"), (POLAR, "polar_pct"), (CHARGED, "charged_pct"),
                    (NONPROTEIN, "non_protein_pct")):
        put(name, it.loc[it.atype == k, "interface_area"].sum(), tot)
    row["row_sum"] = sum(row[n] for n in PCT_NAMES[:4])
    put("nonpolar_atoms_pct_interface", (it.atype == NONPOLAR).sum(), len(it))
    for label, sel in (("contact", it[it["class"].isin(["B", "C"])]), ("buried", it[it["class"] == "B"])):
        put(f"nonpolar_area_pct_{label}", sel.loc[sel.atype == NONPOLAR, "interface_area"].sum(),
            sel.interface_area.sum())
        put(f"nonpolar_atoms_pct_{label}", (sel.atype == NONPOLAR).sum(), len(sel))
    # charged-group areas of Arg/Lys (positive) and Asp/Glu (negative)
    put("positive_pct_interface",
        it.loc[it.parent.isin(POSITIVE) & (it.atype == CHARGED), "interface_area"].sum(), tot)
    put("negative_pct_interface",
        it.loc[it.parent.isin(NEGATIVE) & (it.atype == CHARGED), "interface_area"].sum(), tot)
    for k, name in ((NONPOLAR, "surf_nonpolar_pct"), (POLAR, "surf_polar_pct"),
                    (CHARGED, "surf_charged_pct"), (NONPROTEIN, "surf_non_protein_pct")):
        put(name, d.loc[d.atype == k, "area_complex"].sum(), stot)
    put("surf_positive_pct",
        d.loc[d.parent.isin(POSITIVE) & (d.atype == CHARGED), "area_complex"].sum(), stot)
    put("surf_negative_pct",
        d.loc[d.parent.isin(NEGATIVE) & (d.atype == CHARGED), "area_complex"].sum(), stot)
    return row


def pooled_pct(rows, name):
    num = sum(r["_n_" + name] for r in rows)
    den = sum(r["_d_" + name] for r in rows)
    return pct(num, den)


# ---- Table 6 -------------------------------------------------------------------------------
T6_FIELDS = ["kind", "section", "group", "pdb_code", "paper_code", "quantity", "n", "ours",
             "ours_sd", "ours_pooled", "paper", "paper_sd", "diff", "pearson_r", "pearson_p", "note"]
T6_QUANT = [("nonpolar_pct", "nonpolar_pct"), ("polar_pct", "polar_pct"),
            ("charged_pct", "charged_pct"), ("interface_atoms", "interface_atoms")]


def paper_code_map():
    m = {}
    with open(REF / "paper_table1_nhb.csv", newline="") as f:
        for r in csv.DictReader(f):
            m[r["pdb_code"].strip().lower()] = r["paper_code"].strip().lower()
    return m


def build_table6(chem, codemap):
    paper = pd.read_csv(REF / "paper_table6.csv", dtype={"paper_file": str})
    paper["paper_file"] = paper.paper_file.str.lower()
    pidx = paper.set_index("paper_file")
    rows, unmatched = [], []
    for r in chem:
        r["_section"] = SECTION_OF_TYPE[r["type"]]
        r["_paper_code"] = codemap.get(r["pdb_code"], r["pdb_code"])
        if r["_paper_code"] not in pidx.index:
            unmatched.append(r["pdb_code"])
    order = {c: i for i, c in enumerate(paper.paper_file)}
    chem = sorted(chem, key=lambda r: (r["_section"], order.get(r["_paper_code"], 10 ** 6)))
    for r in chem:
        pc = r["_paper_code"]
        r["_paper"] = pidx.loc[pc] if pc in pidx.index else None
        for q, col in T6_QUANT:
            pv = float(r["_paper"][col]) if r["_paper"] is not None else float("nan")
            rows.append({"kind": "per_complex", "section": r["_section"], "group": r["type"],
                         "pdb_code": r["pdb_code"], "paper_code": pc if pc != r["pdb_code"] else "",
                         "quantity": q, "n": 1, "ours": r[col], "paper": pv, "diff": r[col] - pv,
                         "note": "" if r["_paper"] is not None else "no paper value"})

    def agg(sel, section, group):
        for q, col in T6_QUANT:
            ov = [r[col] for r in sel]
            pv = [float(r["_paper"][col]) for r in sel if r["_paper"] is not None]
            pooled = pooled_pct(sel, col) if col != "interface_atoms" else float("nan")
            rows.append({"kind": "group_mean", "section": section, "group": group, "quantity": q,
                         "n": len(ov), "ours": mean(ov), "ours_sd": sd(ov), "ours_pooled": pooled,
                         "paper": mean(pv), "paper_sd": sd(pv), "diff": mean(ov) - mean(pv),
                         "note": f"paper mean/SD over {len(pv)} matched Table 6 rows (computed here)"})

    for s in "ABCDEF":
        agg([r for r in chem if r["_section"] == s], s, SECTION_NAMES[s])
    agg(chem, "all", "all complexes")
    m = [r for r in chem if r["_paper"] is not None]
    for q, col in T6_QUANT:
        o = [r[col] for r in m]
        p = [float(r["_paper"][col]) for r in m]
        rr, pp = pearsonr(o, p) if len(m) >= 3 else (float("nan"), float("nan"))
        rows.append({"kind": "pearson", "section": "all", "group": "all complexes", "quantity": q,
                     "n": len(m), "pearson_r": rr, "pearson_p": pp,
                     "note": "per-complex ours vs paper (summary only, no threshold)"})
    # reference rows from the paper's text (paper values as printed; ours = mean of complexes)
    allr = chem
    refs = [
        ("interface non-polar share of area (text 56%)", "nonpolar_pct", 56),
        ("interface neutral polar share of area (text 29%)", "polar_pct", 29),
        ("interface charged share of area (text 15%)", "charged_pct", 15),
        ("contact atoms (B+C) non-polar, share of their area (text 58%)", "nonpolar_area_pct_contact", 58),
        ("contact atoms (B+C) non-polar, share of atom count (text 58%)", "nonpolar_atoms_pct_contact", 58),
        ("buried atoms (B) non-polar, share of their area (text 63%)", "nonpolar_area_pct_buried", 63),
        ("buried atoms (B) non-polar, share of atom count (text 63%)", "nonpolar_atoms_pct_buried", 63),
        ("interface negative (Asp,Glu) charged groups, % of interface area (text 6.7%)",
         "negative_pct_interface", 6.7),
        ("accessible surface negative (Asp,Glu) charged groups, % (text 9.1%)", "surf_negative_pct", 9.1),
        ("accessible surface of complexes non-polar (text 53%)", "surf_nonpolar_pct", 53),
        ("small globular proteins reference non-polar (text 57)", "surf_nonpolar_pct", 57),
        ("small globular proteins reference neutral polar (text 24)", "surf_polar_pct", 24),
        ("small globular proteins reference charged (text 19)", "surf_charged_pct", 19),
        ("interface positive (Arg,Lys) charged groups, % of area (no paper value)",
         "positive_pct_interface", float("nan")),
        ("accessible surface positive (Arg,Lys) charged groups, % (no paper value)",
         "surf_positive_pct", float("nan")),
        ("accessible surface neutral polar (no paper value for the complexes)", "surf_polar_pct",
         float("nan")),
        ("accessible surface charged (no paper value for the complexes)", "surf_charged_pct",
         float("nan")),
    ]
    for label, col, pv in refs:
        ov = [r[col] for r in allr]
        note = "reference row"
        if label.startswith("small globular"):
            note = "reference row: small globular proteins, not the complexes; ours = accessible surface of the complexes"
        rows.append({"kind": "text_reference", "section": "all", "group": "all complexes",
                     "quantity": label, "n": len(ov), "ours": mean(ov), "ours_sd": sd(ov),
                     "ours_pooled": pooled_pct(allr, col), "paper": pv, "diff": mean(ov) - pv,
                     "note": note})
    return rows, unmatched


# ---- amino acid composition --------------------------------------------------------------------
GROUP_COLS = {"all": ("all_A_surface", "all_B_interface"), "pi": ("pi_A", "pi_B"),
              "ab": ("ab_A", "ab_B"), "oth": ("oth_A", "oth_B")}
HYDROPHOBIC = ["ILE", "LEU", "VAL", "PHE", "MET"]
CHARGED_AA = ["ARG", "LYS", "ASP", "GLU"]
EXTRA_SUMS = [("aromatic(H+Y+F+W)", ["HIS", "TYR", "PHE", "TRP"], (8.0, 21.0)),
              ("aliphatic(L+I+V+M)", ["LEU", "ILE", "VAL", "MET"], (11.0, 17.0)),
              ("charged(R+K+D+E)", CHARGED_AA, (float("nan"), float("nan")))]


def composition_long(code, d, group):
    """21 rows (20 amino acids + Others) for one complex: area_complex / interface_area per type."""
    a = d.groupby("restype").area_complex.sum().reindex(AA20 + [OTHERS], fill_value=0.0)
    b = d.groupby("restype").interface_area.sum().reindex(AA20 + [OTHERS], fill_value=0.0)
    ta, tb = a.sum(), b.sum()
    return [{"pdb_code": code, "group": group, "residue_type": r, "area_complex": a[r],
             "interface_area": b[r], "A_pct": pct(a[r], ta), "B_pct": pct(b[r], tb)}
            for r in AA20 + [OTHERS]]


COMP_FIELDS = ["pdb_code", "group", "residue_type", "area_complex", "interface_area", "A_pct", "B_pct"]


def ratio(v):
    """(Arg+Lys+Asp+Glu) / (Ile+Leu+Val+Phe+Met), ratio of sums of column values."""
    return sum(v[r] for r in CHARGED_AA) / sum(v[r] for r in HYDROPHOBIC)


def build_table4(comp):
    paper = pd.read_csv(REF / "paper_table4.csv").set_index("residue")
    paper.index = [("Others" if i.startswith("Others") else "Ratio" if i.startswith("Ratio") else i)
                   for i in paper.index]
    stats = {}   # (group, col) -> dict(mean, pooled, sd) Series by residue type
    for gk, gname in GROUP_KEYS.items():
        g = comp if gname is None else comp[comp.group == gname]
        for col, area in (("A", "area_complex"), ("B", "interface_area")):
            by = g.groupby("residue_type")
            ix = AA20 + [OTHERS]   # an empty group (possible with --only) gives NaN columns
            stats[(gk, col)] = {
                "mean": by[f"{col}_pct"].mean().reindex(ix), "sd": by[f"{col}_pct"].std(ddof=1).reindex(ix),
                "pooled": (100.0 * by[area].sum() / g[area].sum()).reindex(ix), "n": g.pdb_code.nunique()}
    fields = ["residue"]
    for gk in GROUP_COLS:
        for col in "AB":
            fields += [f"{gk}_{col}_{s}" for s in ("ours_mean", "ours_pooled", "ours_sd", "paper", "diff")]
    fields += ["olig_surface", "olig_interior", "olig_interface"]
    rows = []

    def paper_val(res, gk, col):
        pc = GROUP_COLS[gk][0 if col == "A" else 1]
        return float(paper.loc[res, pc]) if res in paper.index else float("nan")

    for res in AA20 + [OTHERS]:
        row = {"residue": res}
        for gk in GROUP_COLS:
            for col in "AB":
                s = stats[(gk, col)]
                pv = paper_val(res, gk, col)
                row.update({f"{gk}_{col}_ours_mean": s["mean"][res], f"{gk}_{col}_ours_pooled": s["pooled"][res],
                            f"{gk}_{col}_ours_sd": s["sd"][res], f"{gk}_{col}_paper": pv,
                            f"{gk}_{col}_diff": s["mean"][res] - pv})
        for oc in ("olig_surface", "olig_interior", "olig_interface"):
            row[oc] = float(paper.loc[res if res != OTHERS else "Others", oc])
        rows.append(row)
    # Ratio row: ratio of the sums of the column values
    rr = {"residue": "Ratio(charged/hydrophobic)"}
    for gk in GROUP_COLS:
        for col in "AB":
            s = stats[(gk, col)]
            pv = paper_val("Ratio", gk, col)
            rr.update({f"{gk}_{col}_ours_mean": ratio(s["mean"]), f"{gk}_{col}_ours_pooled": ratio(s["pooled"]),
                       f"{gk}_{col}_paper": pv, f"{gk}_{col}_diff": ratio(s["mean"]) - pv})
    for oc in ("olig_surface", "olig_interior", "olig_interface"):
        rr[oc] = float(paper.loc["Ratio", oc])
    rows.append(rr)
    # extra rows: group sums used in the paper's text (paper values only for all complexes)
    for label, members, pvals in EXTRA_SUMS:
        row = {"residue": label}
        for gk, gname in GROUP_KEYS.items():
            g = comp if gname is None else comp[comp.group == gname]
            for ci, (col, area) in enumerate((("A", "area_complex"), ("B", "interface_area"))):
                sub = g[g.residue_type.isin(members)]
                per = sub.groupby("pdb_code")[f"{col}_pct"].sum()
                pv = pvals[ci] if gk == "all" else float("nan")
                row.update({f"{gk}_{col}_ours_mean": per.mean(), f"{gk}_{col}_ours_sd": per.std(ddof=1),
                            f"{gk}_{col}_ours_pooled": 100.0 * sub[area].sum() / g[area].sum(),
                            f"{gk}_{col}_paper": pv, f"{gk}_{col}_diff": per.mean() - pv})
        rows.append(row)
    return fields, rows, stats


# ---- distances (Figure 4) ----------------------------------------------------------------------
DIST_FIELDS = ["pair_a", "pair_b", "ours_distance", "ours_distance_pooled", "paper_distance", "diff",
               "recomputed_from_paper_columns", "inputs"]


def build_distances(stats):
    paper4 = pd.read_csv(REF / "paper_table4.csv").set_index("residue").loc[AA20]
    ours = {"complexes_surface": stats[("all", "A")]["mean"].loc[AA20].values,
            "complexes_interface": stats[("all", "B")]["mean"].loc[AA20].values}
    pooled = {"complexes_surface": stats[("all", "A")]["pooled"].loc[AA20].values,
              "complexes_interface": stats[("all", "B")]["pooled"].loc[AA20].values}
    pcols = {"complexes_surface": "all_A_surface", "complexes_interface": "all_B_interface",
             "oligomers_surface": "olig_surface", "oligomers_interior": "olig_interior",
             "oligomers_interface": "olig_interface"}
    oligo = {k: paper4[v].values for k, v in pcols.items() if k.startswith("oligomers")}
    rows = []
    with open(REF / "paper_fig4_distances.csv", newline="") as f:
        for r in csv.DictReader(f):
            a, b = r["surface_a"], r["surface_b"]
            va, vb = ours.get(a, oligo.get(a)), ours.get(b, oligo.get(b))
            pa, pb = pooled.get(a, oligo.get(a)), pooled.get(b, oligo.get(b))
            only_olig = a.startswith("oligomers") and b.startswith("oligomers")
            srcs = [("our complexes (mean of complexes)" if k in ours else "paper oligomer column")
                    for k in (a, b)]
            d = composition_distance(va, vb)
            rows.append({"pair_a": a, "pair_b": b, "ours_distance": d,
                         "ours_distance_pooled": float("nan") if only_olig else composition_distance(pa, pb),
                         "paper_distance": float(r["paper_distance_pct"]),
                         "diff": d - float(r["paper_distance_pct"]),
                         "recomputed_from_paper_columns": composition_distance(
                             paper4[pcols[a]].values, paper4[pcols[b]].values),
                         "inputs": f"{a}: {srcs[0]}; {b}: {srcs[1]}"})
    return rows


# ---- report ------------------------------------------------------------------------------------
def f2(v, nd=1):
    return "" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.{nd}f}"


def write_report(path, t6, t4_rows, dist_rows, fallback, chem, comp, unmatched, failures, partial):
    L = ["# Phase 4 run report — chemical character (Table 6) and amino acid composition (Table 4)", ""]
    if partial:
        L += ["**Partial run (--only): results are not for the full dataset.**", ""]
    L += [f"Complexes processed: {len(chem)}; failed: {len(failures)}."]
    L += [f"- FAILED {c}: {m}" for c, m in failures]
    L += ["Per-atom areas are the Phase 2/3 values in outputs/results/atom_classes.csv (nothing recomputed). "
          "Percentages are shares of the TOTAL interface area; non-protein groups are a fourth "
          "column, so the three types sum to 100 minus non_protein_pct. Headline = mean of per-complex "
          "values, pooled beside it; SD is the sample SD (ddof=1; the paper does not say which it used). "
          "Atom-level type rules are this project's choice (the paper allots chemical groups, not atoms).", ""]
    if unmatched:
        L += [f"Complexes without a paper Table 6 row: {', '.join(unmatched)}", ""]
    L += ["## Table 6 (left columns): mean of per-complex values, ours vs paper",
          "(paper mean/SD computed here from the matched rows of paper_table6.csv; gift complexes excluded)", "",
          "| section | group | n | quantity | ours mean | ours SD | ours pooled | paper mean | paper SD | diff |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for r in t6:
        if r["kind"] == "group_mean":
            L.append(f"| {r['section']} | {r['group']} | {r['n']} | {r['quantity']} | {f2(r['ours'])} | "
                     f"{f2(r['ours_sd'])} | {f2(r.get('ours_pooled', float('nan')))} | {f2(r['paper'])} | "
                     f"{f2(r['paper_sd'])} | {f2(r['diff'])} |")
    L += ["", "Per-complex Pearson correlation, ours vs paper (summary only):", "",
          "| quantity | n | r | p |", "|---|---|---|---|"]
    for r in t6:
        if r["kind"] == "pearson":
            L.append(f"| {r['quantity']} | {r['n']} | {f2(r['pearson_r'], 3)} | {f2(r['pearson_p'], 4)} |")
    L += ["", "Reference rows from the paper's text (ours = mean of complexes):", "",
          "| quantity | ours mean | ours pooled | paper | diff |", "|---|---|---|---|---|"]
    for r in t6:
        if r["kind"] == "text_reference":
            L.append(f"| {r['quantity']} | {f2(r['ours'])} | {f2(r['ours_pooled'])} | {f2(r['paper'])} | "
                     f"{f2(r['diff'])} |")
    L += ["", "## Table 4 (all complexes, then groups): ours (mean of complexes) vs paper", "",
          "A = % of accessible surface in the complexes, B = % of interface area.", "",
          "| residue | A ours | A pooled | A paper | B ours | B pooled | B paper | "
          "PI A/B ours | AB A/B ours | Oth A/B ours |", "|---|---|---|---|---|---|---|---|---|---|"]
    for r in t4_rows:
        L.append(f"| {r['residue']} | {f2(r['all_A_ours_mean'])} | {f2(r['all_A_ours_pooled'])} | "
                 f"{f2(r['all_A_paper'])} | {f2(r['all_B_ours_mean'])} | {f2(r['all_B_ours_pooled'])} | "
                 f"{f2(r['all_B_paper'])} | {f2(r['pi_A_ours_mean'])}/{f2(r['pi_B_ours_mean'])} | "
                 f"{f2(r['ab_A_ours_mean'])}/{f2(r['ab_B_ours_mean'])} | "
                 f"{f2(r['oth_A_ours_mean'])}/{f2(r['oth_B_ours_mean'])} |")
    aa_rows = [r for r in t4_rows if r["residue"] in AA20]
    top = max(aa_rows, key=lambda r: r["all_B_ours_mean"])
    L += ["", f"Largest single interface contribution (all complexes, mean): {top['residue']} "
          f"{f2(top['all_B_ours_mean'])}% (paper: ARG 10.1%).", "",
          "## Figure 4 composition distances f = sqrt((1/19) sum (f_i - f_i')^2), 20 types, percent", "",
          "| pair | ours | ours (pooled) | paper | diff | from paper columns |", "|---|---|---|---|---|---|"]
    for r in dist_rows:
        L.append(f"| {r['pair_a']} - {r['pair_b']} | {f2(r['ours_distance'], 2)} | "
                 f"{f2(r['ours_distance_pooled'], 2)} | {f2(r['paper_distance'], 1)} | {f2(r['diff'], 2)} | "
                 f"{f2(r['recomputed_from_paper_columns'], 2)} |")
    kinds = defaultdict(int)
    for r in fallback:
        kinds[(r["residue"], r["rule"])] += 1
    L += ["", f"## Fallback-rule atoms ({len(fallback)}; per-atom list in outputs/logs/chemical_fallback_log.csv)", ""]
    L += [f"- {res}: {rule}: {n} atoms" for (res, rule), n in sorted(kinds.items())] or ["- none"]
    L += ["", "Notes: modified residues use their parent's rules when the atom name exists there "
          "(e.g. PCA with parent GLU gets the Glu carboxylate rule for CD); Asp/Glu/Arg/Lys charged "
          "groups only, His is not charged; chain termini are not treated as charged."]
    Path(path).write_text("\n".join(L) + "\n")


# ---- main ----------------------------------------------------------------------------------------
def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    p.add_argument("--results-dir", type=Path, default=DEFAULT_RESULTS_DIR)
    p.add_argument("--logs-dir", type=Path, default=DEFAULT_LOGS_DIR)
    p.add_argument("--only", nargs="+", metavar="CODE",
                   help="run only these PDB codes (outputs get a .partial suffix)")
    a = p.parse_args()
    only = {c.lower() for c in a.only} if a.only else None
    suffix = ".partial" if only else ""

    if not a.input.exists():
        sys.exit(f"error: {rel(a.input)} not found (run python code/classify_atoms.py first)")
    types, modres = load_types(), load_modres()
    atoms = load_atoms(a.input, only)
    codes = sorted(atoms.pdb_code.unique())
    if only and set(codes) != only:
        sys.exit(f"error: codes not in {a.input.name}: {sorted(only - set(codes))}")

    # input must be current: interface-area totals equal B of Phase 2
    B = pd.read_csv(INTERFACE_AREAS, dtype={"pdb_code": str}).set_index("pdb_code").B
    tot = atoms.groupby("pdb_code").interface_area.sum()
    bad = [(c, tot[c], B[c]) for c in codes if abs(tot[c] - B[c]) > B_TOLERANCE]
    if bad:
        sys.exit("error: atom_classes.csv is not current (interface-area total != B in "
                 "interface_areas.csv); rerun python code/classify_atoms.py. " + "; ".join(
                     f"{c}: {t:.3f} vs {b:.3f}" for c, t, b in bad))
    pc_path = a.results_dir / "atom_class_per_complex.csv"
    if pc_path.exists():
        n3 = pd.read_csv(pc_path, dtype={"pdb_code": str}).set_index("pdb_code").n_interface
        nn = atoms[atoms.interface == 1].groupby("pdb_code").size()
        bad = [c for c in codes if c in n3.index and nn.get(c, 0) != n3[c]]
        if bad:
            sys.exit(f"error: interface atom counts differ from atom_class_per_complex.csv: {bad}")

    atoms, fallback = type_atoms(atoms, modres)
    print(f"Chemical composition; {len(codes)} complexes, {len(atoms)} atoms, "
          f"{len(fallback)} fallback-rule atoms")

    chem, comp, failures = [], [], []
    for code in codes:
        d = atoms[atoms.pdb_code == code]
        t = types.get(code)
        if t not in SECTION_OF_TYPE:
            failures.append((code, f"unknown type {t!r} in chain_assignments.csv"))
            continue
        chem.append(chem_row(code, d, group_of(t), t, float(B[code])))
        comp += composition_long(code, d, group_of(t))
        r = chem[-1]
        print(f"{code}: nonpolar {r['nonpolar_pct']:.1f} polar {r['polar_pct']:.1f} "
              f"charged {r['charged_pct']:.1f} non-protein {r['non_protein_pct']:.1f} "
              f"({r['interface_atoms']} atoms)")
    if not chem:
        sys.exit("error: nothing to do")
    comp_df = pd.DataFrame(comp)

    rd, ld = a.results_dir, a.logs_dir
    t6, unmatched = build_table6(chem, paper_code_map())
    t4_fields, t4_rows, stats = build_table4(comp_df)
    dist_rows = build_distances(stats)
    write_csv(rd / f"chemical_character_per_complex{suffix}.csv", CHEM_FIELDS, chem)
    write_csv(rd / f"chemical_character_table6{suffix}.csv", T6_FIELDS, t6)
    write_csv(rd / f"aa_composition_per_complex{suffix}.csv", COMP_FIELDS, comp)
    write_csv(rd / f"aa_composition_table4{suffix}.csv", t4_fields, t4_rows)
    write_csv(rd / f"aa_distances{suffix}.csv", DIST_FIELDS, dist_rows)
    write_csv(ld / f"chemical_fallback_log{suffix}.csv",
              ["pdb_code", "chain", "resid", "residue", "parent", "atom", "element", "type", "rule",
               "interface_area"], fallback)
    write_report(rd / f"chemical_run_report{suffix}.md", t6, t4_rows, dist_rows, fallback, chem,
                 comp_df, unmatched, failures, bool(only))
    print(f"\nResults: {rel(rd)}/chemical_character_table6{suffix}.csv, aa_composition_table4{suffix}.csv, "
          f"aa_distances{suffix}.csv; report chemical_run_report{suffix}.md")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
