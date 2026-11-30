#!/usr/bin/env python3
"""Draft the chain -> component assignment for each complex in data/pdb_codes.csv.

The interface area B = ASA(comp 1) + ASA(comp 2) - ASA(complex) needs each PDB
file split into its two interacting components. The paper does not tabulate
this, so this script drafts it from each file's COMPND records (MOL_ID /
MOLECULE / CHAIN) plus the `description` column of pdb_codes.csv.

The output is a DRAFT for hand review, not a pipeline input. It flags rather
than guesses: components made of more than one chain, molecule names that
don't match the description, uneven stoichiometry, and chains that belong to
neither component. When the asymmetric unit holds several copies of the
complex, the BEST-ORDERED copy (lowest mean B-factor; ties -> first listed) is
kept, with partner chains chosen by most heavy-atom contacts, and the rest are
listed in `chains_not_selected`. Decisions made during review are recorded in OVERRIDES. Run it only when you want a fresh draft;
nothing else calls it.

The draft is written to outputs/chain_assignments.draft.csv, so it can be compared with the reviewed,
hand-edited data/chain_assignments.csv, which this script does not change.

Usage:
    python code/assign_chains.py [--input PATH] [--pdbdir PATH] [--out PATH]
                                    [--codes CODE [CODE ...]]
"""
import argparse
import csv
import itertools
import os
import re
import sys
from collections import OrderedDict, defaultdict
from pathlib import Path

from paths import DATA, OUT, rel

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
DEFAULT_INPUT = DATA / "pdb_codes.csv"
DEFAULT_PDBDIR = DATA / "raw_pdb"
# the reviewed, hand-edited input is data/chain_assignments.csv; a new draft never goes into data/
DEFAULT_OUT = OUT / "chain_assignments.draft.csv"

OUT_FIELDS = [
    "pdb_code",
    "component_1_chains",
    "component_2_chains",
    "component_1_name",
    "component_2_name",
    "confidence",
    "notes",
    "flags",
    "copies_detected",
    "chains_not_selected",
    "contacting_chain_pairs",
    "description",
    "type",
    "reviewed",
]

CONTACT_DIST = 4.5          # heavy-atom distance for a chain-chain contact, A
MIN_CONTACT_ATOMPAIRS = 10  # ignore chain pairs touching by fewer atom pairs
MIN_ASSIGN_SCORE = 0.3      # molecule/description similarity needed to assign
WEAK_SCORE = 0.4            # assigned, but flagged as a weak name match
AMBIGUITY_GAP = 0.25        # best vs. runner-up assignment objective

# Chain assignments fixed by hand during review (they cannot be derived from the
# COMPND records). c1/c2 are chain lists; c2_from lists candidate chains of which
# the one with most contacts to c1 is taken (used when the choice is a copy).
OVERRIDES = {
    "1ao7": {"c1": ["D", "E"], "c2": ["A", "B", "C"],
             "reason": "beta-2-microglobulin (B) and the Tax peptide (C) belong with HLA-A2 (A)."},
    "1seb": {"c1": ["A", "B", "C"], "c2_from": ["D", "H"],
             "reason": "The peptides belong with HLA-DR1: copy 1 is A,B,C (peptide C); the enterotoxin "
                       "partner is the chain with most contacts to them."},
    "1hwg": {"c1": ["B", "C"], "c2": ["A"],
             "reason": "One hormone bound to two receptors (the receptor dimerizes); not two copies."},
    "1dkg": {"c1": ["A", "B"], "c2": ["D"],
             "reason": "One DnaK bound to a GrpE dimer; not two copies."},
    "1ebp": {"c1": ["A", "B"], "c2": ["C", "D"],
             "reason": "Not simple copies: each peptide contacts both receptors. Of all chain subsets, "
                       "A,B|C,D gives B=1965 A^2 (FreeSASA), closest to Table 1 (1940); next best is "
                       "A,B|C at 1073."},
    "1a2k": {"c1": ["C"], "c2": ["B"], "confidence": "needs_review", "flag": "NEAR_TIE",
             "reason": "NTF2 is an A-B homodimer with a Ran on each side. Of all chain subsets, "
                       "Ran C | NTF2 B gives B=1586 A^2 (FreeSASA), closest to Table 1 (1590); "
                       "C | A,B gives 1613 and D | A 1661. The top two differ by only 27 A^2 (inside "
                       "the FreeSASA vs Chothia-1975 radii difference), so which NTF2 chains to include "
                       "needs your judgement."},
}

# Extra notes for specific rows (checked by hand).
EXTRA_NOTES = {
    "1dan": "Checked residue numbering: T = 6-80 (TF 37-116) and U = 91-210 (TF 122-242) do not overlap "
            "and together span the soluble tissue factor domain, so they are one molecule split in two "
            "chains, not two copies.",
}

# Rows where the selected chains' interface area B (FreeSASA, checked once by hand)
# is far from the paper's Table 1 value; keeps them out of "high" confidence.
BCHECK_NOTES = {
    "1aip": "B check vs Table 1 (2940 A^2): the selected best-ordered copy (E|G) gives 1916 A^2, but one "
            "EF-Tu with the EF-Ts dimer (B | C,D) gives 2962, so the paper's interface seems to involve both "
            "EF-Ts chains (a dimer partner, not a plain copy). Decide which chains to keep.",
    "4cpa": "B check vs Table 1 (1360 A^2): the selected pair (A|I) gives 1190 (-12%); A|I,J gives 1546. "
            "Neither matches closely (radii/method differences likely); A|I kept as the enzyme with its own "
            "inhibitor (J mostly touches B).",
}

# Words that carry no identity for matching molecule names to descriptions.
NOISE = {
    "protein", "chain", "light", "heavy", "igg", "igg1", "igg2", "igg2a",
    "kappa", "subunit", "small", "large", "fragment", "domain", "third",
    "variant", "mutant", "complex", "the", "of", "and", "from", "gi", "gt",
    "chimera", "precursor", "engineered", "factor",
}

# (pattern, replacement) applied to both description sides and molecule names.
SUBSTITUTIONS = [
    (r"\bt[- ]cell\b", "tcell"),
    (r"\btcr\b", "tcell receptor"),
    (r"antigen receptor", "receptor"),
    (r"\bb?pti\b", "trypsin inhibitor"),
    (r"\bef[- ]?t([us])\b", r"elongation factor t\1"),
    (r"g(alpha|beta|gamma)(?:[it])?\d*", r" \1 "),
    (r"\b(alpha|beta|gamma)\d+", r"\1"),
    (r"\bhgh\b", "growth hormone"),
    (r"\bepo\b", "erythropoietin"),
    (r"\brnase\b", "ribonuclease"),
    (r"\bstaph\.?\b", "staphylococcal"),
    (r"\bdnase\b", "deoxyribonuclease"),
    (r"\bpsti\b", "pancreatic secretory trypsin inhibitor"),
    (r"\bci2\b", "chymotrypsin inhibitor 2"),
    (r"\bcdk2\b", "cyclin dependent kinase 2"),
    (r"\bfkbp12\b", "fk506 binding"),
    (r"\bcalcineurin\b", "serine threonine phosphatase"),
    (r"\bntf2\b", "nuclear transport 2"),
    (r"\bc-?raf", "raf"),
    (r"\bproteinase\b", "protease"),
    (r"growth hormone binding protein", "growth hormone receptor"),
    (r"\bospa\b", "outer surface protein a"),
    (r"\bhpr\b", "histidine containing"),
    (r"\bprotein ([ag])\b", r"protein\1"),
]


# ---------------------------------------------------------------------------
# PDB parsing
# ---------------------------------------------------------------------------

def parse_compnd(lines: list[str]) -> list[dict]:
    """Return [{mol_id, name, chains}] from COMPND records.

    Continuation lines ("COMPND   2 ...") are joined with a single space, the
    text is split on ';' into KEY: value tokens, and each MOL_ID starts a new
    block. Empty MOLECULE values (e.g. 1jel) are kept as "".
    """
    text = " ".join(l[10:].strip() for l in lines if l.startswith("COMPND"))
    blocks: list[dict] = []
    for token in text.split(";"):
        if ":" not in token:
            continue
        key, _, value = token.partition(":")
        key, value = key.strip().upper(), value.strip()
        if key == "MOL_ID":
            blocks.append({"mol_id": value, "name": "", "chains": []})
        elif blocks and key == "MOLECULE":
            blocks[-1]["name"] = value
        elif blocks and key == "CHAIN":
            blocks[-1]["chains"] = [c.strip() for c in value.split(",") if c.strip()]
    return blocks


def parse_atoms(lines: list[str]):
    """Return (chain order, heavy-atom coords per chain) from ATOM records."""
    order: list[str] = []
    coords: dict[str, list[tuple]] = defaultdict(list)
    for l in lines:
        if not l.startswith("ATOM") or len(l) < 54:
            continue
        if l[16] not in " A":
            continue
        element = l[76:78].strip() if len(l) >= 78 else ""
        if (element or l[12:16].strip()[:1]).upper() in ("H", "D"):
            continue
        chain = l[21]
        if chain not in coords:
            order.append(chain)
        try:
            coords[chain].append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
        except ValueError:
            continue
    return order, coords


def chain_bfactors(lines: list[str]) -> dict[str, tuple[float, int]]:
    """chain -> (sum of B-factors, atom count) over ATOM records."""
    tot: dict[str, list] = defaultdict(lambda: [0.0, 0])
    for l in lines:
        if l.startswith("ATOM") and len(l) >= 66:
            try:
                tot[l[21]][0] += float(l[60:66])
                tot[l[21]][1] += 1
            except ValueError:
                pass
    return {c: (v[0], v[1]) for c, v in tot.items()}


def obsolete_info(lines: list[str]):
    """(date, replacement ids) from an OBSLTE header record, else None."""
    for l in lines:
        if l.startswith("OBSLTE"):
            parts = l[6:].split()
            if len(parts) >= 3:
                return parts[0], parts[2:]
    return None


def chain_contacts(coords: dict[str, list[tuple]]) -> dict[tuple, int]:
    """Count heavy-atom pairs within CONTACT_DIST between each pair of chains."""
    cell = CONTACT_DIST
    grid: dict[tuple, list[tuple]] = defaultdict(list)
    for chain, pts in coords.items():
        for (x, y, z) in pts:
            grid[(int(x // cell), int(y // cell), int(z // cell))].append((chain, x, y, z))
    limit = CONTACT_DIST ** 2
    counts: dict[tuple, int] = defaultdict(int)
    for (cx, cy, cz), atoms in grid.items():
        neighbours = []
        for dx, dy, dz in itertools.product((-1, 0, 1), repeat=3):
            neighbours.extend(grid.get((cx + dx, cy + dy, cz + dz), ()))
        for (c1, x1, y1, z1) in atoms:
            for (c2, x2, y2, z2) in neighbours:
                if c1 < c2 and (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 <= limit:
                    counts[(c1, c2)] += 1
    return counts


# ---------------------------------------------------------------------------
# Name matching
# ---------------------------------------------------------------------------

def tokens(text: str, drop_parens: bool = False) -> frozenset:
    t = text.lower()
    if drop_parens:
        t = re.sub(r"\(.*?\)", " ", t)
    for pat, rep in SUBSTITUTIONS:
        t = re.sub(pat, rep, t)
    out = set()
    for tok in re.findall(r"[a-z0-9]+(?:\.[0-9]+)*", t):  # keep clone ids like 730.1.4
        if len(tok) >= 2 and not tok.isdigit() and tok not in NOISE:
            out.add(tok)
    return frozenset(out)


def tok_match(a: str, b: str) -> float:
    if a == b:
        return 1.0
    short, long_ = sorted((a, b), key=len)
    if len(short) >= 3 and long_.startswith(short):
        return 0.6
    if "." in short and long_.endswith(short) and len(long_) - len(short) <= 1:
        return 0.6  # clone id with a letter prefix (F9.13.7 vs 9.13.7)
    common = len(os.path.commonprefix([a, b]))  # tolerates spelling variants (hirustatin/hirustasin)
    return 0.6 if common >= 6 and common >= 0.7 * len(short) else 0.0


def similarity(side: frozenset, mol: frozenset) -> float:
    """0.75*coverage of the description side + 0.25*precision of the molecule name."""
    if not side or not mol:
        return 0.0
    cov = sum(max(tok_match(s, m) for m in mol) for s in side) / len(side)
    prec = sum(max(tok_match(s, m) for s in side) for m in mol) / len(mol)
    return 0.75 * cov + 0.25 * prec


def description_splits(description: str) -> list[tuple[str, str]]:
    """Every way to cut the description at a '-' (names contain hyphens too)."""
    desc = re.sub(r"\(.*?\)", " ", description)
    return [(desc[:i].strip(), desc[i + 1:].strip())
            for i, ch in enumerate(desc) if ch == "-" and desc[:i].strip() and desc[i + 1:].strip()]


def best_assignment(group_tokens: list[frozenset], splits: list[tuple[str, str]]):
    """Search all splits x group->{none,side1,side2}; return (best, gap, scores).

    best = (objective, split, assignment) with assignment[i] in {0, 1, 2}
    (0 = unassigned). Objective = summed similarity + 1.0 per side covered.
    gap = objective lead of the best assignment over the best *different*
    assignment (small gap => ambiguous).
    """
    results: dict[tuple, tuple] = {}
    for split in splits:
        sides = (tokens(split[0]), tokens(split[1]))
        sims = [[similarity(s, g) for s in sides] for g in group_tokens]
        for assign in itertools.product((0, 1, 2), repeat=len(group_tokens)):
            if any(a and sims[i][a - 1] < MIN_ASSIGN_SCORE for i, a in enumerate(assign)):
                continue
            obj = sum(sims[i][a - 1] for i, a in enumerate(assign) if a)
            obj += (1 in assign) + (2 in assign)
            if assign not in results or obj > results[assign][0]:
                results[assign] = (obj, split, [sims[i] for i in range(len(sims))])
    if not results:
        return None, None
    ranked = sorted(results.items(), key=lambda kv: -kv[1][0])
    obj, split, sims = ranked[0][1]
    gap = obj - ranked[1][1][0] if len(ranked) > 1 else float("inf")
    return (obj, split, ranked[0][0], sims), gap


# ---------------------------------------------------------------------------
# Per-structure assignment
# ---------------------------------------------------------------------------

def blank_row(code, description, type_):
    return {f: "" for f in OUT_FIELDS} | {"pdb_code": code, "description": description, "type": type_}


def contact_count(contacts: dict, a: str, b: str) -> int:
    return contacts.get((a, b) if a < b else (b, a), 0)


def best_partner(candidates: list[str], chosen: set, contacts: dict) -> tuple[str, int]:
    """Candidate chain with most atom-pair contacts to the chosen chains (ties: first listed)."""
    scored = [(sum(contact_count(contacts, c, x) for x in chosen), -i, c) for i, c in enumerate(candidates)]
    n, _, c = max(scored)
    return c, n


def build_copy(anchor: str, all_blocks: list[dict], contacts: dict):
    """One copy of the complex: start at `anchor`, repeatedly add the block/chain
    with the strongest contact to what is already chosen. Returns (chains, weakest)."""
    chosen = [anchor]
    remaining = list(all_blocks[1:])
    weakest = None
    while remaining:
        (pick, score), i = max(((best_partner(b["chains"], set(chosen), contacts), i)
                                for i, b in enumerate(remaining)), key=lambda t: (t[0][1], -t[1]))
        chosen.append(pick)
        weakest = score if weakest is None else min(weakest, score)
        remaining.pop(i)
    return chosen, weakest


def override_row(row, code, blocks, chain_order, contacts, notes, pre_flags):
    """Build a row from a hand-reviewed OVERRIDES entry."""
    spec = OVERRIDES[code]
    name_of = {c: b["name"] or "(unnamed in COMPND)" for b in blocks for c in b["chains"]}
    c1 = list(spec["c1"])
    c2 = list(spec["c2"]) if "c2" in spec else [best_partner(spec["c2_from"], set(c1), contacts)[0]]
    used = set(c1) | set(c2)
    for s, ch in ((1, c1), (2, c2)):
        row[f"component_{s}_chains"] = ",".join(ch)
        row[f"component_{s}_name"] = " + ".join(dict.fromkeys(name_of[c] for c in ch))
    leftover = [c for c in chain_order if c not in used]
    row["chains_not_selected"] = ",".join(leftover)
    row["copies_detected"] = ""
    pairs = sorted(((a, b), n) for (a, b), n in contacts.items() if n >= MIN_CONTACT_ATOMPAIRS)
    row["contacting_chain_pairs"] = ";".join(f"{a}-{b}:{n}" for (a, b), n in pairs)
    flags = list(pre_flags) + ["USER_OVERRIDE"] + ([spec["flag"]] if "flag" in spec else [])
    if not any(contact_count(contacts, x, y) >= MIN_CONTACT_ATOMPAIRS for x in c1 for y in c2):
        flags.append("NO_INTERFACE_CONTACT")
    row["flags"] = ";".join(flags)
    row["confidence"] = spec.get("confidence", "high")
    row["notes"] = " ".join(notes) + (" " if notes else "") + "Set during review: " + spec["reason"] + (
        f" Chains not selected: {','.join(leftover)}." if leftover else "")
    return row


def assign_structure(code: str, description: str, type_: str, pdb_path: Path) -> dict:
    row = blank_row(code, description, type_)
    flags: list[str] = []
    notes: list[str] = []

    def finish(confidence: str) -> dict:
        row["confidence"] = confidence
        row["flags"] = ";".join(dict.fromkeys(flags))
        row["notes"] = " ".join(notes)
        return row

    if not pdb_path.exists():
        flags.append("FILE_MISSING")
        notes.append(f"{pdb_path.name} not found in {pdb_path.parent}.")
        return finish("low")

    lines = pdb_path.read_text(encoding="utf-8", errors="replace").splitlines()
    blocks = parse_compnd(lines)
    chain_order, coords = parse_atoms(lines)
    contacts = chain_contacts(coords)
    bfac = chain_bfactors(lines)
    obsolete = obsolete_info(lines)
    if obsolete:
        flags.append("ENTRY_OBSOLETE")
        notes.append(f"Entry obsolete at RCSB since {obsolete[0]}; replaced by {', '.join(obsolete[1])} "
                     "(kept as cited in the paper).")

    if not blocks:
        flags.append("NO_COMPND")
        notes.append("No parsable COMPND/MOL_ID records.")
        return finish("low")

    # Reconcile COMPND chains with the chains actually present in ATOM records.
    for b in blocks:
        missing = [c for c in b["chains"] if c not in coords]
        if missing:
            notes.append(f"COMPND lists chain(s) {','.join(missing)} ({b['name'] or 'unnamed'}) "
                         "with no ATOM records; ignored.")
        b["chains"] = [c for c in b["chains"] if c in coords]
    blocks = [b for b in blocks if b["chains"]]
    if code.lower() in OVERRIDES:
        return override_row(row, code.lower(), blocks, chain_order, contacts, notes, flags)
    listed = {c for b in blocks for c in b["chains"]}
    orphan_chains = [c for c in chain_order if c not in listed]
    if orphan_chains:
        flags.append("UNASSIGNED_CHAIN")
        notes.append(f"ATOM chain(s) {','.join(orphan_chains)} are not in any COMPND molecule.")

    if any(not b["name"] for b in blocks):
        flags.append("NO_MOLECULE_NAME")
        notes.append("COMPND has empty MOLECULE name(s); names cannot be matched to the description.")

    # Merge blocks whose normalized names are identical (e.g. Fv light/heavy are
    # kept as separate blocks inside one group; they are still counted below).
    groups: "OrderedDict[object, dict]" = OrderedDict()
    for b in blocks:
        tk = tokens(b["name"])
        key = tk if tk else ("block", b["mol_id"])
        g = groups.setdefault(key, {"tokens": tk, "blocks": []})
        g["blocks"].append(b)
    group_list = list(groups.values())

    splits = description_splits(description)
    if not splits:
        flags.append("NO_SPLIT")
        notes.append(f"Description '{description}' has no '-' separating the two components.")
        return finish("low")

    found, gap = best_assignment([g["tokens"] for g in group_list], splits)
    if found is None:
        flags += ["NAME_MISMATCH"]
        notes.append("No molecule name matched either side of the description.")
        side_of = [0] * len(group_list)
        split = splits[0]
        sims = [[0.0, 0.0] for _ in group_list]
    else:
        _, split, side_of, sims = found
        side_of = list(side_of)

    notes.append(f"Description read as '{split[0]}' | '{split[1]}'.")
    if found is not None and gap < AMBIGUITY_GAP:
        flags.append("NAME_MISMATCH")
        notes.append(f"Ambiguous: a different molecule-to-side assignment scores almost as well (gap {gap:.2f}).")

    # Elimination: if exactly one side matched nothing, unmatched molecules go there.
    empty_sides = [s for s in (1, 2) if s not in side_of]
    unmatched = [i for i, s in enumerate(side_of) if s == 0]
    if len(empty_sides) == 1 and unmatched:
        s = empty_sides[0]
        for i in unmatched:
            side_of[i] = s
        names = "; ".join(sorted({b["name"] or "unnamed" for i in unmatched for b in group_list[i]["blocks"]}))
        flags.append("NAME_MISMATCH")
        notes.append(f"Nothing matched '{split[s - 1]}'; assigned unmatched molecule(s) [{names}] to it by "
                     "elimination only. Verify.")
        unmatched = []

    comps = {1: [], 2: []}
    for i, s in enumerate(side_of):
        if s:
            comps[s].append(group_list[i])
    for s in (1, 2):
        for i, g in enumerate(group_list):
            if side_of[i] == s and sims[i][s - 1] < WEAK_SCORE and "by elimination" not in " ".join(notes):
                flags.append("NAME_MISMATCH")
                notes.append(f"Weak name match for {g['blocks'][0]['name'] or 'unnamed'} "
                             f"vs '{split[s - 1]}' (score {sims[i][s - 1]:.2f}).")

    if unmatched:
        chains = sorted({c for i in unmatched for b in group_list[i]["blocks"] for c in b["chains"]},
                        key=chain_order.index)
        names = "; ".join(sorted({b["name"] or "unnamed" for i in unmatched for b in group_list[i]["blocks"]}))
        flags.append("UNASSIGNED_CHAIN")
        notes.append(f"Chain(s) {','.join(chains)} [{names}] do not clearly belong to either component.")

    # Build component summaries.
    comp_chains, comp_names, comp_blocks = {}, {}, {}
    for s in (1, 2):
        bl = [b for g in comps[s] for b in g["blocks"]]
        comp_blocks[s] = bl
        comp_chains[s] = sorted({c for b in bl for c in b["chains"]}, key=chain_order.index)
        comp_names[s] = " + ".join(dict.fromkeys(b["name"] or "(unnamed in COMPND)" for b in bl))
        row[f"component_{s}_chains"] = ",".join(comp_chains[s])
        row[f"component_{s}_name"] = comp_names[s] or f"(nothing matched '{split[s - 1]}')"

    if not comp_blocks[1] or not comp_blocks[2]:
        flags.append("SINGLE_COMPONENT")
        notes.append("Could not resolve two components (one or both sides have no molecules).")
        if len(blocks) == 1:
            flags.append("PDB_DESCRIPTION_CONFLICT")
            row["component_1_chains"] = ",".join(blocks[0]["chains"])
            row["component_1_name"] = blocks[0]["name"] or "(unnamed in COMPND)"
            notes.append(f"The file contains only one molecule ({blocks[0]['name']}, chain(s) "
                         f"{','.join(blocks[0]['chains'])}), which matches neither side of the description. "
                         "The PDB file takes precedence over the description, so no two-component split "
                         "is possible; the description or the PDB code is probably wrong.")
        return finish("low")

    # Multi-chain components, copies and stoichiometry.
    for s in (1, 2):
        if len(comp_blocks[s]) > 1:
            flags.append("MULTI_CHAIN_COMPONENT")
            notes.append(f"Component {s} is made of {len(comp_blocks[s])} molecules "
                         f"({'; '.join(b['name'] or 'unnamed' for b in comp_blocks[s])}; chains "
                         f"{','.join(comp_chains[s])}). Confirm they belong together as one component.")
    sizes = [len(b["chains"]) for s in (1, 2) for b in comp_blocks[s]]
    if len(set(sizes)) > 1:
        flags.append("UNEVEN_STOICHIOMETRY")
        notes.append(f"Molecules have uneven chain counts {sizes}, so this is not a simple number of "
                     "copies of one complex (e.g. one molecule bound by a dimer). All chains are listed; "
                     "choose the intended subset by hand.")
    elif sizes[0] > 1:
        n = sizes[0]
        # One candidate copy per chain of the first block; keep the best-ordered one
        # (lowest mean B-factor). Candidates must be disjoint to be trustworthy.
        all_blocks = [b for s in (1, 2) for b in comp_blocks[s]]
        cands = [build_copy(a, all_blocks, contacts) for a in all_blocks[0]["chains"]]
        used = [c for ch, _ in cands for c in ch]
        disjoint = len(used) == len(set(used))

        def mean_b(chs):
            tot = sum(bfac.get(c, (0.0, 0))[0] for c in chs)
            cnt = sum(bfac.get(c, (0.0, 0))[1] for c in chs)
            return tot / cnt if cnt else float("inf")

        if disjoint:
            scores = [mean_b(ch) for ch, _ in cands]
            k = min(range(len(cands)), key=lambda i: (round(scores[i], 1), i))
        else:
            scores, k = [], 0
        chosen, weakest = cands[k]
        leftover = [c for s in (1, 2) for b in comp_blocks[s] for c in b["chains"] if c not in chosen]
        for s in (1, 2):
            comp_chains[s] = [c for c in comp_chains[s] if c in chosen]
            row[f"component_{s}_chains"] = ",".join(comp_chains[s])
        row["chains_not_selected"] = ",".join(leftover)
        row["copies_detected"] = n
        flags.append("COPY_SELECTED")
        if disjoint:
            how = ("Kept the best-ordered copy (lowest mean B-factor: "
                   + "; ".join(f"{','.join(ch)} = {sc:.1f}" for (ch, _), sc in zip(cands, scores)) + ")")
        else:
            how = "Candidate copies overlap, so kept the first listed chain's copy"
            flags.append("COPY_PARTNER_UNCERTAIN")
        notes.append(f"{n} copies of the complex are in the asymmetric unit. {how}; partner chains chosen by "
                     f"most contacts. Not selected: {','.join(leftover)}.")
        if weakest is not None and weakest < MIN_CONTACT_ATOMPAIRS:
            flags.append("COPY_PARTNER_UNCERTAIN")
            notes.append("A partner chain in the selected copy has few contacts to the rest; check the pairing.")
    else:
        row["copies_detected"] = 1
    if code.lower() in EXTRA_NOTES:
        notes.append(EXTRA_NOTES[code.lower()])
    if code.lower() in BCHECK_NOTES:
        flags.append("B_MISMATCH_TABLE1")
        notes.append(BCHECK_NOTES[code.lower()])

    pairs = sorted(((a, b), n) for (a, b), n in contacts.items() if n >= MIN_CONTACT_ATOMPAIRS)
    row["contacting_chain_pairs"] = ";".join(f"{a}-{b}:{n}" for (a, b), n in pairs)
    cross = [p for p in pairs
             if (p[0][0] in comp_chains[1] and p[0][1] in comp_chains[2])
             or (p[0][0] in comp_chains[2] and p[0][1] in comp_chains[1])]
    if not cross:
        flags.append("NO_INTERFACE_CONTACT")
        notes.append("No chain of component 1 contacts a chain of component 2 within the asymmetric unit.")

    informational = {"COPY_SELECTED", "USER_OVERRIDE", "ENTRY_OBSOLETE"}
    return finish("needs_review" if set(flags) - informational else "high")


# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--pdbdir", type=Path, default=DEFAULT_PDBDIR)
    parser.add_argument("--out", type=Path, default=DEFAULT_OUT)
    parser.add_argument("--codes", nargs="+", help="Only process these PDB codes (for testing)")
    args = parser.parse_args()

    with args.input.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    if args.codes:
        wanted = {c.lower() for c in args.codes}
        rows = [r for r in rows if r["PDB Code"].strip().lower() in wanted]
    if not rows:
        print(f"No matching rows in {rel(args.input)}")
        return 1

    out = args.out
    if out.exists() and not out.name.endswith(".draft.csv"):
        out = out.with_name(out.stem + ".draft.csv")
        print(f"WARNING: {rel(args.out)} already exists and will not be overwritten. "
              f"Writing the new draft to {rel(out)} instead.")

    results = []
    for r in rows:
        code = r["PDB Code"].strip()
        results.append(assign_structure(code, r.get("description", "").strip(),
                                        r.get("type", "").strip(),
                                        args.pdbdir / f"{code.lower()}.pdb"))

    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=OUT_FIELDS)
        writer.writeheader()
        writer.writerows(results)

    print("\n=== Summary ===")
    print(f"Total complexes: {len(results)}")
    for level in ("high", "needs_review", "low"):
        hits = [x for x in results if x["confidence"] == level]
        print(f"{level + ':':14s} {len(hits)}")
        if level != "high" and hits:
            for x in hits:
                print(f"    {x['pdb_code']}  [{x['flags']}]")
    print(f"Draft written to: {rel(out)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
