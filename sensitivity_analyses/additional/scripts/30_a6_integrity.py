#!/usr/bin/env python
"""A6 (training-seed variability) integrity check.

Usage: python 30_a6_integrity.py pre|post

* Re-hashes every file listed in the locked outputs/validation/sha256_manifest.csv and compares
  bytes and sha256 with the manifest.
* Lists files modified on or after 2026-10-21 00:00 (local time) under the locked workspace
  the locked workspace and under band_dose (both must be empty).
Writes (additional_analyses only):
  logs/30_a6_integrity_{phase}_files.csv     one row per manifest file
  results/seeds_integrity.csv         one summary row per phase (appended / replaced)
Nothing is written to the locked or band_dose folders.
"""
from __future__ import annotations

import csv
import datetime as dt
import hashlib
import os
import sys
from pathlib import Path

LOCKED = Path("<analysis root>")
BD = Path("<rank-band folder>")
AW = Path("<additional-analysis folder>")
CUTOFF = dt.datetime(2026, 10, 21, 0, 0, 0).timestamp()

phase = sys.argv[1] if len(sys.argv) > 1 else "pre"
if phase not in ("pre", "post"):
    raise SystemExit("phase must be pre or post")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


rows = []
with (LOCKED / "outputs" / "validation" / "sha256_manifest.csv").open(encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        p = LOCKED / r["relative_path"]
        exists = p.is_file()
        obs_bytes = p.stat().st_size if exists else -1
        obs_sha = sha256_file(p) if exists else ""
        rows.append({"relative_path": r["relative_path"], "category": r["category"],
                     "manifest_bytes": r["bytes"], "observed_bytes": obs_bytes,
                     "manifest_sha256": r["sha256"], "observed_sha256": obs_sha,
                     "match": exists and str(obs_bytes) == r["bytes"] and obs_sha == r["sha256"]})

(AW / "logs").mkdir(exist_ok=True)
with (AW / "logs" / f"30_a6_integrity_{phase}_files.csv").open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)


def newer(root: Path) -> list[str]:
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        for name in dirnames + filenames:
            q = Path(dirpath) / name
            try:
                if q.stat().st_mtime >= CUTOFF:
                    out.append(q.as_posix())
            except OSError:
                pass
    return out


new_locked = newer(LOCKED)
new_bd = newer(BD)
n_match = sum(1 for r in rows if r["match"])
summary = {
    "phase": phase,
    "checked_at": dt.datetime.now().isoformat(timespec="seconds"),
    "manifest_files": len(rows),
    "manifest_files_matched": n_match,
    "locked_files_modified_since_2026_10_21": len(new_locked),
    "band_dose_files_modified_since_2026_10_21": len(new_bd),
    "examples_modified": ";".join((new_locked + new_bd)[:10]),
    "pass": n_match == len(rows) and not new_locked and not new_bd,
}
res = AW / "results" / "seeds_integrity.csv"
old = []
if res.exists():
    with res.open(encoding="utf-8") as fh:
        old = [r for r in csv.DictReader(fh) if r["phase"] != phase]
with res.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(summary.keys()))
    w.writeheader()
    for r in old:
        w.writerow(r)
    w.writerow(summary)
print(summary)
sys.exit(0 if summary["pass"] else 1)
