#!/usr/bin/env python3
"""Phase 7 orchestrator: Tables 1-6 (CSV + Markdown + PNG in outputs/results/tables/), this work vs the paper.

Usage: python code/make_tables.py [--only table1 ... table6]
"""
import argparse
import sys
from pathlib import Path

import tables_p7 as t
from paths import rel


def readable(out):
    """The returned file paths as repository-relative text."""
    if isinstance(out, (list, tuple)):
        return [readable(x) for x in out]
    return rel(out) if isinstance(out, Path) else out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    names = ["table1", "table2", "table3", "table4", "table5", "table6"]
    ap.add_argument("--only", nargs="*", default=names)
    a = ap.parse_args()
    for k in a.only:
        out = getattr(t, k)()
        out = out[-1] if isinstance(out, tuple) and k == "table2" else out
        print(f"[{k}]", readable(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
