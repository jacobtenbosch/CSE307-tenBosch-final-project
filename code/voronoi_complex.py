"""Phase 6: cell volumes of the buried interface atoms of one complex (both rules), cached per complex.

For one complex this module
  1. re-prepares the atoms with the unchanged Phase 2 code (compute_interface_areas.run_one) and re-runs the
     Phase 3 classification (classify_atoms.classify);
  2. checks them against the stored Phase 3 / Phase 2 outputs (outputs/results/atom_classes.csv, interface_areas.csv):
     atom count, atom identity, class, interface area and B must agree, otherwise it raises (no recovery);
  3. computes the cells of the type-B protein atoms in the tessellation of the complex atoms (V);
  4. for resolution <= 2.4 A complexes: re-runs FreeSASA on complex + all reported waters, takes interface
     atoms with zero accessible area as the V' atom set (a superset of B, asserted), and computes their cells
     in the tessellation of complex atoms + waters (no volume is ever computed for a water).
It never reads Vo or paper values: the cache holds geometry only.
"""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

import voronoi_cells as vc
from radii import RadiusTable, RADII_DIR
from sasa import _calc, DEFAULT_N_SLICES
from compute_interface_areas import run_one
from classify_atoms import classify
from interface_waters import read_waters, R_WATER_A
from paths import DATA, CACHE

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
CACHE_DIR = CACHE / "voronoi"
EPS = 1e-6                 # zero accessible area guard (classify_atoms.EPS)
AREA_TOL = 1e-3            # A^2: agreement with the 4-decimal stored per-atom areas
B_TOL = 1e-2               # A^2: agreement with the 3-decimal stored B
HASHED = ("voronoi_cells.py", "voronoi_complex.py", "structure_prep.py", "sasa.py", "radii.py",
          "classify_atoms.py", "interface_waters.py", "compute_interface_areas.py")


def code_hash():
    h = hashlib.md5()
    for n in HASHED:
        h.update((SCRIPT_DIR / n).read_bytes())
    for f in sorted(RADII_DIR.glob("*.csv")):
        h.update(f.read_bytes())
    h.update((DATA / "chain_assignments.csv").read_bytes())
    h.update(f"{vc.RC_SCHEDULE}{R_WATER_A}{DEFAULT_N_SLICES}".encode())
    return h.hexdigest()[:12]


def load_class_rows(path, codes):
    """Phase 3 per-atom rows of the wanted codes: {code: [row, ...]} in file order."""
    want, out = set(codes), {c: [] for c in codes}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            if r["pdb_code"] in want:
                out[r["pdb_code"]].append(r)
    return out


def _check_against_phase3(code, atoms, cls, rows, B, B_csv):
    if len(rows) != len(atoms):
        raise ValueError(f"atom count {len(atoms)} != atom_classes.csv {len(rows)}")
    for k, (a, c, r) in enumerate(zip(atoms, cls, rows)):
        if (a.chain, a.resid, a.resname, a.name) != (r["chain"], r["resid"], r["residue"], r["atom"]):
            raise ValueError(f"atom {k} identity differs from atom_classes.csv: "
                             f"{(a.chain, a.resid, a.resname, a.name)} vs "
                             f"{(r['chain'], r['resid'], r['residue'], r['atom'])}")
        if c["class"] != r["class"]:
            raise ValueError(f"atom {k} class {c['class']!r} != atom_classes.csv {r['class']!r}")
        if abs(c["interface_area"] - float(r["interface_area"])) > AREA_TOL:
            raise ValueError(f"atom {k} interface area differs from atom_classes.csv")
    s = sum(c["interface_area"] for c in cls if c["interface"])
    if abs(s - B) > B_TOL or abs(B - B_csv) > B_TOL:
        raise ValueError(f"B mismatch: sum of atom areas {s:.4f}, recomputed {B:.4f}, stored {B_csv:.4f}")


def _cells(xyz, rad, targets, tree):
    out = {}
    for rule in vc.RULES:
        out[rule] = vc.compute_cells(xyz, rad, targets, rule, tree=tree)
    return out


def _records(atoms, cls, targets, cells, extra=None):
    recs = []
    for k, i in enumerate(targets):
        a, c = atoms[i], cls[i]
        rec = {"i": i, "chain": a.chain, "resid": a.resid, "residue": a.resname,
               "parent": a.parent or "", "atom": a.name, "interface_area": c["interface_area"],
               "class": c["class"]}
        if extra is not None:
            rec["area_with_water"] = extra[i]
        for rule in cells:
            cell = cells[rule][k]
            rec[rule] = {"status": cell.status,
                         "volume": None if cell.status != "ok" else cell.volume,
                         "rc": cell.rc_used, "n_faces": cell.n_faces,
                         "hull_rel_err": None if cell.hull_rel_err != cell.hull_rel_err else cell.hull_rel_err}
        recs.append(rec)
    return recs


def process_complex(code, c1, c2, rows, B_csv, do_water, pdb_dir, force=False):
    cache = CACHE_DIR / f"{code}.json"
    ver = code_hash()
    if cache.exists() and not force:
        d = json.loads(cache.read_text())
        if d.get("version") == ver and d.get("do_water") == do_water:
            return d
    radii = RadiusTable()
    prep, res = run_one(code, c1, c2, pdb_dir, radii, DEFAULT_N_SLICES)
    atoms = prep.atoms
    cls = classify(atoms)
    _check_against_phase3(code, atoms, cls, rows, res["B"], B_csv)

    xyz = np.array([a.coord for a in atoms])
    rad = np.array([a.radius for a in atoms])
    class_b = [i for i, c in enumerate(cls) if c["class"] == "B"]
    b_poly = [i for i in class_b if atoms[i].polymer]
    out = {"pdb_code": code, "version": ver, "do_water": do_water, "B": res["B"],
           "n_atoms": len(atoms), "n_interface": sum(c["interface"] for c in cls),
           "n_B": len(class_b), "n_B_nonprotein": len(class_b) - len(b_poly),
           "warnings": prep.warnings, "interface_area_B_class": sum(cls[i]["interface_area"] for i in class_b),
           "v": _records(atoms, cls, b_poly, _cells(xyz, rad, b_poly, cKDTree(xyz)))}

    if do_water:
        path = Path(pdb_dir) / f"{code}.pdb"
        waters, _n_oxy = read_waters(path)
        for w in waters:
            w.radius = R_WATER_A
        n = len(atoms)
        _tot, areas = _calc(atoms + waters, DEFAULT_N_SLICES)
        aw = areas[:n]
        vp = [i for i, c in enumerate(cls) if c["interface"] and aw[i] < EPS]
        missing = [i for i in class_b if i not in set(vp)]
        if missing:
            raise ValueError(f"{len(missing)} type-B atoms are not in the V' set (water can only bury more)")
        vp_poly = [i for i in vp if atoms[i].polymer]
        wxyz = np.array([w.coord for w in waters]).reshape(-1, 3)
        xyz_w = np.vstack([xyz, wxyz]) if len(waters) else xyz
        rad_w = np.concatenate([rad, np.full(len(waters), R_WATER_A)]) if len(waters) else rad
        out.update(
            n_waters=len(waters), n_Vp_atoms=len(vp), n_Vp_nonprotein=len(vp) - len(vp_poly),
            interface_area_Vp_set=sum(cls[i]["interface_area"] for i in vp),
            vp=_records(atoms, cls, vp_poly, _cells(xyz_w, rad_w, vp_poly, cKDTree(xyz_w)), extra=aw))
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(out))
    return out
