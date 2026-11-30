"""Shared folder layout of the repository. Every script takes its default paths from here.

    <repository>/code/      this file and all other scripts
    <repository>/data/      inputs (never written by any script)
    <repository>/outputs/   everything the scripts generate

Not run directly; imported by the other scripts.
"""
from pathlib import Path

CODE = Path(__file__).resolve().parent
ROOT = CODE.parent
DATA = ROOT / "data"
REF = DATA / "reference"
OUT = ROOT / "outputs"
RESULTS = OUT / "results"
TABLES = RESULTS / "tables"
FIGS = OUT / "figures"
LOGS = OUT / "logs"
CACHE = OUT / "cache"


def rel(path):
    """Path as text for messages and generated files: relative to the repository root when inside it."""
    p = Path(path)
    try:
        return p.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return p.name
