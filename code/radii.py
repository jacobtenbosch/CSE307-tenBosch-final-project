"""Radius assignment for interface-area calculations.

Radii come from the paper's six atom classes (data/radii/class_radii.csv). The
residue-name + atom-name -> class lookup is data/radii/atom_classes.csv; atoms with
no entry take an element-based radius from data/radii/element_fallback.csv. The
caller is responsible for logging every fallback (lookup() reports it).
"""
import csv
from pathlib import Path

from paths import DATA

SCRIPT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_DIR.parent
RADII_DIR = DATA / "radii"

STANDARD_RESIDUES = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "UNK",
}


class RadiusTable:
    def __init__(self, radii_dir: Path = RADII_DIR):
        self.class_radius = {}
        with (radii_dir / "class_radii.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                self.class_radius[row["class"]] = float(row["radius_A"])

        self.atom_class = {}
        with (radii_dir / "atom_classes.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                self.atom_class[(row["residue"], row["atom"])] = row["class"]

        self.override = {}
        with (radii_dir / "atom_overrides.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                self.override[(row["residue"], row["atom"])] = (row["class"], row["reason"])

        self.element_radius = {}
        with (radii_dir / "element_fallback.csv").open(newline="") as f:
            for row in csv.DictReader(f):
                self.element_radius[row["element"].upper()] = float(row["radius_A"])

    def lookup(self, parent_residue, atom_name, element, polymer, n_terminal=False,
               resname=None):
        """Return (radius, source, reason).

        source is "table" for a classified atom, "override" for an explicit per-atom
        override (data/radii/atom_overrides.csv) or "fallback" for an element default;
        reason says why (None for table hits). Overrides and fallbacks are both logged.
        parent_residue: standard residue whose rows apply (None for ligands or
        modified residues with no parent). polymer: atom belongs to a polymer residue
        (standard or modified), so the backbone rows apply.
        """
        if (resname, atom_name) in self.override:
            cls, why = self.override[(resname, atom_name)]
            return self.class_radius[cls], "override", why
        if polymer:
            if n_terminal and atom_name == "N" and parent_residue in STANDARD_RESIDUES:
                return self.class_radius["N_tet"], "table", None
            cls = None
            if parent_residue is not None:
                cls = self.atom_class.get((parent_residue, atom_name))
            if cls is None:
                cls = self.atom_class.get(("*", atom_name))
            if cls is not None:
                return self.class_radius[cls], "table", None
            reason = ("atom has no parent-residue equivalent" if parent_residue is None
                      or parent_residue not in STANDARD_RESIDUES
                      else f"atom not in {parent_residue} table")
        else:
            reason = "ligand atom"
        el = element.upper()
        if el not in self.element_radius:
            raise ValueError(f"no element fallback radius for element '{element}' "
                             f"(atom {atom_name})")
        return self.element_radius[el], "fallback", reason
