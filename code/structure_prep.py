"""Structure preparation: PDB file + chain lists -> atoms of component 1 / component 2.

Rules (see readme.txt):
  * waters (HOH/DOD), hydrogens and occupancy-0.00 atoms are removed;
  * alternate conformations: per residue keep the altloc label with the highest
    total occupancy (ties -> first in file);
  * ATOM records on listed chains form the components; unlisted polymer chains are dropped;
  * modified residues (HETATM inside a listed chain, identified by MODRES or by
    peptide bonds) are protein of that chain;
  * every other HETATM is a ligand, assigned to a component by evidence: LINK records first,
    then the larger number of contacting atoms, then the chain ID as tie-break
    (see _decide_cluster); ligands on an unlisted polymer chain are dropped.
"""
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from radii import RadiusTable, STANDARD_RESIDUES

WATER = {"HOH", "DOD"}
PEPTIDE_BOND_A = 2.0     # C(i)-N(i+1) distance accepted as a peptide bond
CONTACT_CUTOFF_A = 4.5   # heavy-atom pair distance for ligand-to-chain contacts (rule 3)


class AmbiguousLigand(Exception):
    """A rule-3 ligand cluster ties between targets; the user must decide."""


@dataclass
class Atom:
    record: str
    name: str
    altloc: str
    resname: str
    chain: str
    resid: str            # residue number + insertion code, stripped
    x: float
    y: float
    z: float
    occ: float
    element: str
    # set during preparation
    component: int = 0
    polymer: bool = False
    parent: str = None
    n_terminal: bool = False
    radius: float = 0.0
    radius_source: str = ""
    radius_reason: str = None
    area_alone: float = 0.0
    area_complex: float = 0.0

    @property
    def res_key(self):
        return (self.chain, self.resid, self.resname)

    @property
    def coord(self):
        return (self.x, self.y, self.z)


@dataclass
class Prepared:
    code: str
    atoms: list = field(default_factory=list)      # component 1 atoms, then component 2
    n1: int = 0
    n2: int = 0
    ligand_rows: list = field(default_factory=list)
    modres_rows: list = field(default_factory=list)
    fallback_rows: list = field(default_factory=list)
    warnings: list = field(default_factory=list)
    ligand_groups: list = field(default_factory=list)   # (row, [Atom]) for area reporting


def _element(line):
    el = line[76:78].strip().upper()
    if el:
        return el
    name = line[12:16].strip().lstrip("0123456789")
    return name[:1].upper()


def open_structure(path):
    """Open a PDB file as text; files ending in .gz are decompressed on the fly."""
    path = Path(path)
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def parse_pdb(path: Path):
    atoms, links, modres = [], [], {}
    with open_structure(path) as f:
        for line in f:
            rec = line[:6].strip()
            if rec == "ENDMDL":
                break
            if rec in ("ATOM", "HETATM"):
                atoms.append(Atom(
                    record=rec, name=line[12:16].strip(), altloc=line[16],
                    resname=line[17:20].strip(), chain=line[21],
                    resid=line[22:27].strip(),
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    occ=float(line[54:60]) if line[54:60].strip() else 1.0,
                    element=_element(line)))
            elif rec == "LINK":
                a = (line[21], line[22:27].strip())
                b = (line[51], line[52:57].strip())
                links.append((a, b))
            elif rec == "MODRES":
                modres[(line[16], (line[18:22] + line[22]).strip())] = (
                    line[12:15].strip(), line[24:27].strip())
    return atoms, links, modres


def _has_peptide_bond(res_atoms, chain_atoms, res_key):
    names = {a.name: a for a in res_atoms}
    if not all(n in names for n in ("N", "CA", "C")):
        return False
    c, n = names["C"], names["N"]
    for o in chain_atoms:
        if (o.chain, o.resid) == (res_key[0], res_key[1]):
            continue
        if o.name == "N" and np.linalg.norm(np.subtract(c.coord, o.coord)) <= PEPTIDE_BOND_A:
            return True
        if o.name == "C" and np.linalg.norm(np.subtract(n.coord, o.coord)) <= PEPTIDE_BOND_A:
            return True
    return False


def prepare(code, pdb_path, comp1_chains, comp2_chains, radii: RadiusTable):
    out = Prepared(code=code)
    comp_of = {ch: 1 for ch in comp1_chains}
    comp_of.update({ch: 2 for ch in comp2_chains})
    if set(comp1_chains) & set(comp2_chains):
        raise ValueError("a chain appears in both components")

    raw, links, modres = parse_pdb(pdb_path)
    polymer_chains = {a.chain for a in raw if a.record == "ATOM"}
    missing = [ch for ch in comp_of if ch not in polymer_chains]
    if missing:
        raise ValueError(f"listed chain(s) with no ATOM records in file: {','.join(missing)}")

    # 1-3: waters, hydrogens, zero occupancy, altlocs
    n_water = sum(a.resname in WATER for a in raw)
    atoms = [a for a in raw if a.resname not in WATER]
    n_h = sum(a.element in ("H", "D") for a in atoms)
    atoms = [a for a in atoms if a.element not in ("H", "D")]
    n_zero = sum(a.occ == 0.0 for a in atoms)
    atoms = [a for a in atoms if a.occ != 0.0]

    by_res = defaultdict(list)
    for a in atoms:
        by_res[a.res_key].append(a)
    n_alt = 0
    chosen = {}
    for key, ras in by_res.items():
        labels = [a.altloc for a in ras if a.altloc != " "]
        if not labels:
            continue
        occ = defaultdict(float)
        order = []
        for a in ras:
            if a.altloc != " ":
                if a.altloc not in occ:
                    order.append(a.altloc)
                occ[a.altloc] += a.occ
        best = max(order, key=lambda l: (occ[l], -order.index(l)))
        chosen[key] = best
        n_alt += 1
    atoms = [a for a in atoms
             if a.altloc == " " or chosen.get(a.res_key) == a.altloc]

    # terminal residue per chain: first ATOM residue in file order
    first_res = {}
    for a in raw:
        if a.record == "ATOM" and a.chain not in first_res:
            first_res[a.chain] = (a.chain, a.resid)

    chain_atoms = defaultdict(list)
    for a in atoms:
        chain_atoms[a.chain].append(a)

    kept = []
    # ATOM records
    for a in atoms:
        if a.record == "ATOM" and a.chain in comp_of:
            a.component, a.polymer = comp_of[a.chain], True
            a.parent = a.resname if a.resname in STANDARD_RESIDUES else None
            kept.append(a)

    # HETATM residues
    het = defaultdict(list)
    for a in atoms:
        if a.record == "HETATM":
            het[a.res_key].append(a)

    ligand_residues = {}   # key -> atoms (after modified-residue split)
    for key, ras in het.items():
        chain, resid, resname = key
        if chain not in comp_of:
            ligand_residues[key] = ras
            continue
        how, parent = None, None
        if (chain, resid) in modres:
            how = "MODRES"
            parent = modres[(chain, resid)][1]
        elif _has_peptide_bond(ras, chain_atoms[chain], key):
            how = "peptide-bond"
            parent = resname if resname in STANDARD_RESIDUES else None
        if how is None:
            ligand_residues[key] = ras
            continue
        if parent not in STANDARD_RESIDUES:
            parent = None
        for a in ras:
            a.component, a.polymer, a.parent = comp_of[chain], True, parent
            kept.append(a)
        out.modres_rows.append({
            "pdb_code": code, "residue": resname, "chain": chain, "resid": resid,
            "identified_by": how, "parent": parent or "",
            "outcome": f"polymer residue of component {comp_of[chain]}"})

    # ligands: one evidence-based assignment per LINK-connected cluster of ligand residues
    # (LINK to a polymer residue, then contacts, then the chain letter as tiebreak; see
    # _decide_cluster). The chain ID on the HETATM record is never ownership by itself.
    polymer_atoms = [a for a in atoms if a.record == "ATOM"]
    modres_keys = {(r["chain"], r["resid"]) for r in out.modres_rows}
    modres_atoms = [a for a in kept if a.record == "HETATM" and a.polymer]
    contact_atoms = polymer_atoms + modres_atoms
    poly_xyz = np.array([a.coord for a in contact_atoms]) if contact_atoms else np.zeros((0, 3))
    poly_chain = np.array([a.chain for a in contact_atoms])

    # connectivity is taken from every HETATM residue in the file (not only the survivors of the
    # occupancy filter), so a residue removed by it (e.g. the NAG bonded to the Asn) still
    # carries its LINK to the polymer.
    keys = sorted({a.res_key for a in raw if a.record == "HETATM" and a.resname not in WATER
                   and (a.chain, a.resid) not in modres_keys})
    parent_of = {k: k for k in keys}

    def find(k):
        while parent_of[k] != k:
            parent_of[k] = parent_of[parent_of[k]]
            k = parent_of[k]
        return k
    resid_to_key = {(k[0], k[1]): k for k in keys}
    for a, b in links:
        if a in resid_to_key and b in resid_to_key:
            parent_of[find(resid_to_key[a])] = find(resid_to_key[b])
    clusters = defaultdict(list)
    for k in keys:
        clusters[find(k)].append(k)

    for ckeys in clusters.values():
        latoms = [a for k in ckeys for a in ligand_residues.get(k, [])]
        if not latoms:
            continue
        ckeys = [k for k in ckeys if k in ligand_residues]
        res_ids = {(k[0], k[1]) for k in ckeys}
        linked = Counter()
        for a, b in links:
            for x, y in ((a, b), (b, a)):
                if x in res_ids and y not in resid_to_key and y[0] in polymer_chains:
                    linked[y[0]] += 1
        contacts = Counter()
        if len(poly_xyz):
            lx = np.array([a.coord for a in latoms])
            d = np.linalg.norm(lx[:, None, :] - poly_xyz[None, :, :], axis=2)
            hit = (d < CONTACT_CUTOFF_A).sum(axis=0)
            for ch in set(poly_chain):
                n = int(hit[poly_chain == ch].sum())
                if n:
                    contacts[str(ch)] = n
        chains = {k[0] for k in ckeys}
        chain_comps = {comp_of.get(ch) for ch in chains}
        chain_comp = chain_comps.pop() if len(chain_comps) == 1 else None
        unlisted = all(ch in polymer_chains and ch not in comp_of for ch in chains)
        comp, evidence, flag = _decide_cluster(
            ",".join(sorted(chains)), linked, contacts, comp_of, chain_comp, unlisted)
        if comp:
            for a in latoms:
                a.component = comp
                kept.append(a)
        names = "+".join(sorted({k[2] for k in ckeys}))
        _log_ligand(out, code, (",".join(sorted(chains)),
                                ",".join(sorted(k[1] for k in ckeys)), names),
                    evidence, f"component {comp}" if comp else "dropped",
                    {"LINK": dict(linked), "contacts": dict(contacts)}, latoms, flag,
                    chain_comp, _by_component(contacts, comp_of))

    # radii + ordering
    for a in kept:
        n_term = False
        if a.polymer and a.resname in STANDARD_RESIDUES and a.name == "N" \
                and first_res.get(a.chain) == (a.chain, a.resid):
            n_term = not any(
                o.name == "C" and (o.chain, o.resid) != (a.chain, a.resid)
                and np.linalg.norm(np.subtract(a.coord, o.coord)) <= PEPTIDE_BOND_A
                for o in chain_atoms[a.chain])
        a.n_terminal = n_term
        a.radius, a.radius_source, a.radius_reason = radii.lookup(
            a.parent, a.name, a.element, a.polymer, n_term, a.resname)
        if a.radius_source in ("fallback", "override"):
            out.fallback_rows.append({
                "pdb_code": code, "chain": a.chain, "residue": a.resname, "resid": a.resid,
                "atom": a.name, "element": a.element, "radius_A": a.radius,
                "reason": a.radius_reason})

    c1 = [a for a in kept if a.component == 1]
    c2 = [a for a in kept if a.component == 2]
    if not c1 or not c2:
        raise ValueError(f"empty component (c1={len(c1)}, c2={len(c2)})")
    out.atoms = c1 + c2
    out.n1, out.n2 = len(c1), len(c2)

    # tie ligand rows to the kept atoms for area reporting
    for row, latoms in out.ligand_groups:
        row["_atoms"] = [a for a in latoms if a.component]

    w = out.warnings
    if n_h:
        w.append(f"{n_h} H removed")
    if n_zero:
        w.append(f"{n_zero} zero-occupancy atoms dropped")
    if n_alt:
        w.append(f"{n_alt} residue(s) with altlocs resolved")
    if n_water:
        w.append(f"{n_water} water atoms removed")
    unlisted = sorted(polymer_chains - set(comp_of))
    if unlisted:
        w.append(f"unlisted chains excluded: {','.join(unlisted)}")
    if out.modres_rows:
        w.append(f"{len(out.modres_rows)} modified residue(s) treated as protein")
    kept_lig = [r for r in out.ligand_rows if r["assignment"] != "dropped"]
    drop_lig = [r for r in out.ligand_rows if r["assignment"] == "dropped"]
    if kept_lig:
        w.append("ligands kept: " + ",".join(sorted({r["residue"] for r in kept_lig})))
    if drop_lig:
        w.append("ligands dropped: " + ",".join(sorted({r["residue"] for r in drop_lig})))
    flagged = [r for r in out.ligand_rows if r.get("flag")]
    if flagged:
        w.append("ligand flag: " + "; ".join(sorted({r["flag"] for r in flagged})))
    nterm = sum(a.n_terminal for a in out.atoms)
    if nterm:
        w.append(f"{nterm} N-terminal N set tetrahedral")
    return out


def _by_component(contacts, comp_of):
    return {c: sum(n for ch, n in contacts.items() if comp_of.get(ch) == c) for c in (1, 2)}


def _log_ligand(out, code, key, evidence, assignment, ev, latoms, flag="", chain_comp=None,
                comp_contacts=None):
    comp_contacts = comp_contacts or {1: 0, 2: 0}
    row = {"pdb_code": code, "chain": key[0], "resid": key[1], "residue": key[2],
           "chain_id_component": chain_comp or "", "contacts_comp1": comp_contacts[1],
           "contacts_comp2": comp_contacts[2], "evidence": evidence, "assignment": assignment,
           "n_atoms": len(latoms), "LINK": ev.get("LINK", ""), "contacts": ev.get("contacts", ""),
           "flag": flag}
    out.ligand_rows.append(row)
    out.ligand_groups.append((row, latoms))


def _decide_cluster(chain, linked, contacts, comp_of, chain_comp=None, unlisted=False):
    """Assign one ligand cluster. Returns (component or None, evidence text, flag text).

    Evidence order: (1) a LINK to a polymer residue of exactly one component always wins, even
    over a contact majority for the other component (flagged); LINKs to both components fall back
    to the larger contact count; (2) otherwise the component with more contacts; (3) otherwise the
    chain ID's component as tiebreak; (4) a non-zero tie with no tiebreak raises AmbiguousLigand;
    no contacts and no tiebreak is dropped. A ligand on an unlisted polymer chain stays dropped
    (rule 2, audit only: contacts to kept components are flagged). Every disagreement between the
    chain ID and the decision is flagged."""
    c = _by_component(contacts, comp_of)
    flags = []
    if c[1] and c[2]:
        flags.append("contacts both components")
    if unlisted:
        for comp in (1, 2):
            if c[comp]:
                flags.append(f"dropped ligand contacts component {comp} ({c[comp]} atoms)")
        return None, "unlisted polymer chain (dropped, audit only)", "; ".join(flags)

    def done(comp, evidence):
        if chain_comp and chain_comp != comp:
            flags.append(f"chain ID component {chain_comp} disagrees")
        return comp, evidence, "; ".join(flags)

    if linked:
        comps = {comp_of[ch] for ch in linked if ch in comp_of}
        if len(comps) == 1:
            comp = comps.pop()
            if c[3 - comp] > c[comp]:
                flags.append(f"LINK overrides contact majority ({c[comp]} vs {c[3 - comp]})")
            return done(comp, "LINK")
        if not comps:
            return None, "LINK to unlisted chain", "; ".join(flags)
        if c[1] == c[2]:
            raise AmbiguousLigand(f"ligand chain {chain}: LINK to both components, equal contacts")
        flags.append("linked to both components")
        return done(max(c, key=c.get), "LINK to both, larger contacts")
    if c[1] != c[2]:
        return done(max(c, key=c.get), "contacts")
    if chain_comp:
        return done(chain_comp, "chain-ID tiebreak (no contacts)" if not c[1]
                    else "chain-ID tiebreak (tied contacts)")
    if not c[1]:
        return None, "no contact", "; ".join(flags)
    raise AmbiguousLigand(f"ligand chain {chain}: tied contacts {c[1]} vs {c[2]}, no chain-ID tiebreak")
