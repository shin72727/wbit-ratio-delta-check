#!/usr/bin/env python
"""Integrity check for the A7 (cross-site) and A8c (enriched NN) analyses.

  * every file listed in the locked outputs/validation/sha256_manifest.csv is re-hashed and
    compared with the recorded sha256 and byte size;
  * no file or directory in the locked workspace or band_dose has a modification time
    at or after 2026-10-21 00:00 (local time), i.e. the equivalent of
    find -newermt '2026-10-21 00:00'.
Read-only on both workspaces. Appends one summary row per check to the CSV given by --out
(under AW/results) and prints any mismatch.

Usage: python 40_integrity_check.py --label before_A7 --out <csv>
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import os
import sys
from pathlib import Path

LOCKED = Path("<analysis root>")
BAND = Path("<rank-band folder>")
AW = Path("<additional-analysis folder>")
CUTOFF = dt.datetime(2026, 10, 21, 0, 0, 0).timestamp()  # local time, as find -newermt


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def newer_than_cutoff(root: Path) -> list[str]:
    hits: list[str] = []
    for dirpath, dirnames, filenames in os.walk(root):
        for name in dirnames + filenames:
            p = Path(dirpath) / name
            try:
                if p.stat().st_mtime >= CUTOFF:
                    hits.append(p.as_posix())
            except OSError as exc:  # unreadable entry is reported, not ignored
                hits.append(f"STAT_ERROR {p.as_posix()}: {exc}")
    try:
        if root.stat().st_mtime >= CUTOFF:
            hits.append(root.as_posix() + " (root directory)")
    except OSError as exc:
        hits.append(f"STAT_ERROR {root.as_posix()}: {exc}")
    return hits


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    out = Path(args.out)
    if AW.resolve() not in out.resolve().parents:
        raise SystemExit("--out must be under the additional-analysis workspace (AW)")
    now = dt.datetime.now().isoformat(timespec="seconds")

    rows = []
    manifest = LOCKED / "outputs" / "validation" / "sha256_manifest.csv"
    with manifest.open(encoding="utf-8") as fh:
        entries = list(csv.DictReader(fh))
    bad = []
    for e in entries:
        p = LOCKED / e["relative_path"]
        if not p.is_file():
            bad.append(f"MISSING {e['relative_path']}")
            continue
        if p.stat().st_size != int(e["bytes"]):
            bad.append(f"SIZE {e['relative_path']}")
        if sha256(p) != e["sha256"]:
            bad.append(f"SHA256 {e['relative_path']}")
    rows.append({"label": args.label, "checked_at": now, "check": "locked_sha256_manifest",
                 "n_checked": len(entries), "n_problems": len(bad),
                 "passed": not bad, "detail": "; ".join(bad[:20])})
    for name, root in (("locked_no_new_files_since_2026-10-21", LOCKED),
                       ("band_dose_no_new_files_since_2026-10-21", BAND)):
        hits = newer_than_cutoff(root)
        rows.append({"label": args.label, "checked_at": now, "check": name,
                     "n_checked": sum(len(f) + len(d) for _, d, f in os.walk(root)),
                     "n_problems": len(hits), "passed": not hits,
                     "detail": "; ".join(hits[:20])})

    new_file = not out.exists()
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("a", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        if new_file:
            w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(f"[{r['label']}] {r['check']}: n={r['n_checked']} problems={r['n_problems']} "
              f"-> {'PASS' if r['passed'] else 'FAIL'} {r['detail']}")
    return 0 if all(r["passed"] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
