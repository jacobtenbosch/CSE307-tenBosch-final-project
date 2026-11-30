"""Thin wrapper around the HBPLUS executable (McDonald & Thornton 1994; licensed, not in this repo).

HBPLUS is run via subprocess (argument list, so paths with spaces / U+2019 are safe) on a
cleaned copy of the structure and its fixed-column .hb2 output is parsed.

Criteria applied (HBPLUS defaults, banner of v3.2 as run here; recorded in the run report):
    min angles D-H-A, H-A-AA, D-A-AA = 90.0 deg;  max D-A = 3.9 A, max H-A = 2.5 A;
    S-S 3.0 A;  min covalent separation 3 bonds;  aromatic acceptors off;
    hydrogens added internally at Pauling positions.  No option is changed from default.

Preprocessing written to <raw_dir>/<code>_in.pdb:
    only ATOM records of the listed chains (plus modified residues, written as ATOM),
    no waters, no other HETATM, no hydrogens, no occupancy-0.00 atoms, altlocs reduced to the
    highest-occupancy label per residue (same rule as structure_prep.py), atoms renumbered.
"""
import os
import re
import shutil
import subprocess
from collections import defaultdict
from pathlib import Path

from structure_prep import WATER, PEPTIDE_BOND_A, _has_peptide_bond, parse_pdb
from radii import STANDARD_RESIDUES

ENV_VAR = "HBPLUS_EXE"
HOME_CANDIDATE = "~/hbplus_build/hbplus"


class HbplusError(Exception):
    pass


def candidates(explicit=None):
    """[(description of the place searched, path or None)] in search order."""
    if explicit:
        return [(f"--hbplus {explicit}", explicit)]
    env = os.environ.get(ENV_VAR)
    return [(f"environment variable {ENV_VAR} ({env or 'not set'})", env),
            ("'hbplus' on PATH", shutil.which("hbplus")),
            ("'hbplus.exe' on PATH", shutil.which("hbplus.exe")),
            (HOME_CANDIDATE, str(Path.home() / "hbplus_build" / "hbplus")),
            (HOME_CANDIDATE + ".exe", str(Path.home() / "hbplus_build" / "hbplus.exe"))]


def find_executable(explicit=None):
    """--hbplus (alone, when given), else $HBPLUS_EXE > hbplus / hbplus.exe on PATH > ~/hbplus_build/hbplus.
    A folder is searched for a file named hbplus or hbplus.exe."""
    searched = []
    for what, c in candidates(explicit):
        searched.append(what)
        if not c:
            continue
        p = Path(c).expanduser()
        for q in ([p / "hbplus", p / "hbplus.exe"] if p.is_dir() else [p]):
            if q.is_file() and os.access(q, os.X_OK):
                return q.resolve()
    raise HbplusError("no executable HBPLUS found; searched: " + "; ".join(searched))


def probe(exe, workdir):
    """Run with no arguments once (inside workdir) and return (returncode, combined output) for the report."""
    try:
        r = subprocess.run([str(exe)], capture_output=True, text=True, timeout=15, cwd=str(workdir),
                           errors="replace", stdin=subprocess.DEVNULL)
    except subprocess.TimeoutExpired:
        return -1, "(no output: hbplus with no arguments did not return within 15 s)"
    return r.returncode, (r.stdout + r.stderr) or "(hbplus with no arguments printed nothing)"


GATEKEEPER_HINTS = ("not permitted", "cannot be opened", "damaged", "quarantine",
                    "killed", "Bad CPU type", "Permission denied")


def gatekeeper_problem(text, returncode):
    if returncode in (-9, -4, -11, 126, 137):
        return f"exit status {returncode}"
    for h in GATEKEEPER_HINTS:
        if h.lower() in text.lower():
            return h
    return None


# ---------------------------------------------------------------- preparation

def write_clean_pdb(src, chains, dest):
    """Write the HBPLUS input file. Returns dict of counts/notes. Raises ValueError if a chain is absent."""
    atoms, _links, modres = parse_pdb(src)
    # parse_pdb drops line text, so re-read the lines in the same order
    lines = []
    with open(src) as f:
        for ln in f:
            rec = ln[:6].strip()
            if rec == "ENDMDL":
                break
            if rec in ("ATOM", "HETATM"):
                lines.append(ln.rstrip("\n").ljust(80))
    assert len(lines) == len(atoms)
    chains = set(chains)
    present = {a.chain for a in atoms if a.record == "ATOM"}
    missing = sorted(chains - present)
    if missing:
        raise ValueError("listed chain(s) with no ATOM records: " + ",".join(missing))

    keep = [(a, ln) for a, ln in zip(atoms, lines)
            if a.resname not in WATER and a.element not in ("H", "D") and a.occ != 0.0]
    by_res = defaultdict(list)
    for a, ln in keep:
        by_res[a.res_key].append(a)
    best = {}
    for key, ras in by_res.items():
        occ, order = defaultdict(float), []
        for a in ras:
            if a.altloc != " ":
                if a.altloc not in occ:
                    order.append(a.altloc)
                occ[a.altloc] += a.occ
        if order:
            best[key] = max(order, key=lambda l: (occ[l], -order.index(l)))
    keep = [(a, ln) for a, ln in keep
            if a.altloc == " " or best.get(a.res_key) == a.altloc]

    chain_atoms = defaultdict(list)
    for a, _ in keep:
        chain_atoms[a.chain].append(a)

    out, n, modified = [], 0, set()
    het_res = defaultdict(list)
    for a, ln in keep:
        if a.record == "HETATM" and a.chain in chains:
            het_res[a.res_key].append(a)
    mod_parent = {}
    for key, ras in het_res.items():
        chain, resid, resname = key
        if (chain, resid) in modres:
            parent = modres[(chain, resid)][1]
        elif _has_peptide_bond(ras, chain_atoms[chain], key):
            parent = resname
        else:
            continue
        mod_parent[key] = parent if parent in STANDARD_RESIDUES else resname
        modified.add((chain, resid, resname, mod_parent[key]))

    n_atoms = defaultdict(int)
    for a, ln in keep:
        if a.chain not in chains:
            continue
        if a.record == "HETATM":
            if a.res_key not in mod_parent:
                continue
            resname = mod_parent[a.res_key]
        else:
            resname = a.resname
        n += 1
        n_atoms[a.chain] += 1
        out.append(f"ATOM  {n % 100000:5d}{ln[11:16]} {resname:>3s}{ln[20:]}"[:80].rstrip())
    Path(dest).write_text("\n".join(out) + "\nEND\n")
    return {"n_atoms": n, "chains": dict(n_atoms),
            "modified_residues": sorted(modified)}


# ---------------------------------------------------------------- run + parse

def run_hbplus(exe, pdb_name, workdir, timeout=300):
    """Run HBPLUS on workdir/pdb_name with cwd=workdir. Returns (stdout, stderr, hb2_path)."""
    r = subprocess.run([str(exe), pdb_name], cwd=str(workdir), capture_output=True,
                       text=True, timeout=timeout, errors="replace",
                       stdin=subprocess.DEVNULL)
    (Path(workdir) / "hbplus_stdout.txt").write_text(r.stdout)
    (Path(workdir) / "hbplus_stderr.txt").write_text(r.stderr)
    prob = gatekeeper_problem(r.stdout + r.stderr, r.returncode)
    if r.returncode != 0:
        raise HbplusError(f"hbplus exited {r.returncode}"
                          + (f" ({prob})" if prob else "") + f": {r.stderr.strip()[:200]}")
    hb2 = Path(workdir) / (Path(pdb_name).stem + ".hb2")
    if not hb2.exists():
        raise HbplusError("hbplus produced no .hb2 file")
    return r.stdout, r.stderr, hb2


def parse_banner(stdout):
    version = ""
    m = re.search(r"HBPLUS .*? v\s*([\d.]+)", stdout)
    if m:
        version = m.group(1)
    crit = ""
    m = re.search(r"Criteria\s*\n(.*?)\n\s*\n", stdout, re.S)
    if m:
        crit = " | ".join(l.strip() for l in m.group(1).splitlines() if l.strip())
    return version, crit


def _parse_atom(s):
    """cols 1-13 of an .hb2 row: chain(1) resnum(4) ins(1) resname(3) atom(4)."""
    return {"chain": s[0], "resnum": s[1:5].strip(),
            "ins": "" if s[5] in "-" else s[5],
            "resname": s[6:9].strip(), "atom": s[9:13].strip()}


def parse_hb2(path):
    bonds = []
    with open(path) as f:
        for ln in f:
            ln = ln.rstrip("\n")
            if len(ln) < 57:
                continue
            cats = ln[33:35]
            if not (cats[0] in "MSH" and cats[1] in "MSH"):
                continue
            try:
                dist = float(ln[27:32])
            except ValueError:
                continue
            d, a = _parse_atom(ln[0:13]), _parse_atom(ln[14:27])
            bonds.append({
                "donor": d, "acceptor": a, "dist_DA": dist,
                "hb_cats": cats,
                "gap": ln[36:39].strip(),
                "angle_DHA": _num(ln[46:51]), "dist_HA": _num(ln[52:57]),
            })
    return bonds


def _num(s):
    try:
        return float(s)
    except ValueError:
        return None
