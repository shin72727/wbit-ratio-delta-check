"""Integrity check for the additional analyses (run before script 10 and after script 14: A1-A5).

Re-hashes every file listed in the locked outputs/validation/sha256_manifest.csv and checks that no
file in the locked workspace or in band_dose was modified on or after
2026-10-21 00:00 (local time; equivalent of `find -newermt '2026-10-21 00:00'`).
Reads both folders read-only. Appends one block of rows to results/integrity_A1_A8.csv.

Usage: python integrity_check.py <phase_label>
"""
import csv
import datetime as dt
import hashlib
import os
import sys

LOCKED = r"<analysis root>"
BAND = r"<rank-band folder>"
OUT = r"<additional-analysis folder>/results/integrity_A1_A8.csv"
CUTOFF = dt.datetime(2026, 10, 21, 0, 0, 0).timestamp()

phase = sys.argv[1] if len(sys.argv) > 1 else "unspecified"
now = dt.datetime.now().isoformat(timespec="seconds")


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


manifest = os.path.join(LOCKED, "outputs", "validation", "sha256_manifest.csv")
n_files = n_match = n_missing = n_size = 0
mismatches = []
with open(manifest, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        n_files += 1
        p = os.path.join(LOCKED, row["relative_path"])
        if not os.path.exists(p):
            n_missing += 1
            mismatches.append("missing:" + row["relative_path"])
            continue
        if os.path.getsize(p) != int(row["bytes"]):
            n_size += 1
        if sha256(p) == row["sha256"]:
            n_match += 1
        else:
            mismatches.append("sha256:" + row["relative_path"])


def newer(root):
    hits = []
    for d, dirs, files in os.walk(root):
        for name in dirs + files:
            p = os.path.join(d, name)
            try:
                if os.stat(p).st_mtime >= CUTOFF:
                    hits.append(p)
            except OSError:
                pass
    return hits


new_locked = newer(LOCKED)
new_band = newer(BAND)

rows = [
    dict(phase=phase, checked_at=now, check="sha256_manifest", n=n_files, n_ok=n_match,
         n_fail=n_files - n_match, passed=(n_match == n_files and n_size == 0),
         detail=";".join(mismatches[:20]) or "all manifest files re-hashed and matched"),
    dict(phase=phase, checked_at=now, check="newer_than_2026-10-21_locked", n=len(new_locked), n_ok="",
         n_fail=len(new_locked), passed=(len(new_locked) == 0),
         detail=";".join(new_locked[:20]) or "none in the locked workspace"),
    dict(phase=phase, checked_at=now, check="newer_than_2026-10-21_band_dose", n=len(new_band), n_ok="",
         n_fail=len(new_band), passed=(len(new_band) == 0),
         detail=";".join(new_band[:20]) or "none in band_dose"),
]
write_header = not os.path.exists(OUT)
with open(OUT, "a", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    if write_header:
        w.writeheader()
    w.writerows(rows)
for r in rows:
    print(r)
if not all(r["passed"] for r in rows):
    sys.exit("INTEGRITY CHECK FAILED")
print("INTEGRITY CHECK PASSED")
