#!/usr/bin/env python3
"""Download the PDB structures listed in data/pdb_codes.csv from RCSB.

Usage:
    python code/fetch_structures.py [--input PATH] [--outdir PATH]
                                    [--force] [--sleep SECONDS] [--retries N]

Needs network access. Writes outputs/fetched_pdb/<code>.pdb and outputs/logs/fetch_log.csv.
Not part of runProject.py: the structures used by the analysis are committed in data/raw_pdb/.
"""
import argparse
import csv
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

from paths import DATA, OUT, LOGS, rel

RCSB_URL = "https://files.rcsb.org/download/{code}.pdb"
USER_AGENT = "pdb-structure-fetch/1.0 (research)"     # generic client name, no contact details

# downloads and the log go to outputs/; the committed structures in data/raw_pdb/ are never overwritten
DEFAULT_INPUT = DATA / "pdb_codes.csv"
DEFAULT_OUTDIR = OUT / "fetched_pdb"
DEFAULT_LOG = LOGS / "fetch_log.csv"

LOG_FIELDS = [
    "pdb_code",
    "description",
    "type",
    "status",
    "http_status",
    "bytes",
    "timestamp",
    "error_message",
]


def read_codes(input_path: Path) -> list[dict]:
    with input_path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        rows = [row for row in reader]
    if not rows:
        raise ValueError(f"No rows found in {input_path}")
    return rows


def looks_like_pdb(text: bytes) -> bool:
    """Reject RCSB error pages / empty responses saved with a .pdb extension."""
    head = text[:2000].upper()
    return b"ATOM" in head or b"HETATM" in head or b"HEADER" in head


def fetch_one(session: requests.Session, code: str, outdir: Path, retries: int) -> dict:
    url = RCSB_URL.format(code=code.upper())
    dest = outdir / f"{code.lower()}.pdb"
    last_error = ""
    last_status = None

    for attempt in range(1, retries + 1):
        try:
            resp = session.get(url, timeout=30)
            last_status = resp.status_code
            if resp.status_code == 200 and looks_like_pdb(resp.content):
                dest.write_bytes(resp.content)
                return {
                    "status": "success",
                    "http_status": resp.status_code,
                    "bytes": len(resp.content),
                    "error_message": "",
                }
            if resp.status_code == 200:
                last_error = "200 OK but content did not look like a PDB file"
            else:
                last_error = f"HTTP {resp.status_code}"
        except requests.RequestException as exc:
            last_error = str(exc)

        if attempt < retries:
            time.sleep(1.5 * attempt)  # backoff

    return {
        "status": "failed",
        "http_status": last_status,
        "bytes": 0,
        "error_message": last_error,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--log", type=Path, default=DEFAULT_LOG)
    parser.add_argument("--force", action="store_true", help="Re-download even if a valid file already exists")
    parser.add_argument("--sleep", type=float, default=0.5, help="Delay between requests, seconds")
    parser.add_argument("--retries", type=int, default=3)
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    args.log.parent.mkdir(parents=True, exist_ok=True)

    rows = read_codes(args.input)

    session = requests.Session()
    session.headers.update({"User-Agent": USER_AGENT})

    log_rows = []
    counts = {"success": 0, "failed": 0, "skipped": 0}
    failed_codes = []

    for i, row in enumerate(rows, start=1):
        code = row["PDB Code"].strip()
        description = row.get("description", "").strip()
        type_ = row.get("type", "").strip()
        dest = args.outdir / f"{code.lower()}.pdb"

        if dest.exists() and not args.force and looks_like_pdb(dest.read_bytes()):
            print(f"[{i}/{len(rows)}] {code}: skipped (already present)")
            counts["skipped"] += 1
            log_rows.append({
                "pdb_code": code,
                "description": description,
                "type": type_,
                "status": "skipped",
                "http_status": "",
                "bytes": dest.stat().st_size,
                "timestamp": datetime.now(timezone.utc).isoformat(),
                "error_message": "",
            })
            continue

        result = fetch_one(session, code, args.outdir, args.retries)
        counts[result["status"]] += 1
        if result["status"] == "failed":
            failed_codes.append(code)
        print(f"[{i}/{len(rows)}] {code}: {result['status']} "
              f"(http={result['http_status']}, bytes={result['bytes']})"
              + (f" -- {result['error_message']}" if result["error_message"] else ""))

        log_rows.append({
            "pdb_code": code,
            "description": description,
            "type": type_,
            "status": result["status"],
            "http_status": result["http_status"],
            "bytes": result["bytes"],
            "timestamp": datetime.now(timezone.utc).isoformat(),
            "error_message": result["error_message"],
        })

        time.sleep(args.sleep)

    with args.log.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=LOG_FIELDS)
        writer.writeheader()
        writer.writerows(log_rows)

    print("\n=== Summary ===")
    print(f"Total codes:  {len(rows)}")
    print(f"Success:      {counts['success']}")
    print(f"Skipped:      {counts['skipped']}")
    print(f"Failed:       {counts['failed']}")
    if failed_codes:
        print(f"Failed codes: {', '.join(failed_codes)}")
    print(f"Log written to: {rel(args.log)}")

    return 1 if failed_codes else 0


if __name__ == "__main__":
    sys.exit(main())
