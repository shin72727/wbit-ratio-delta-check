#!/usr/bin/env python
"""A6 training-seed variability (Supplemental Table 14A-B): create config-only seed roots.

Roots (under additional_analyses/roots_seed; config only, no parquet copies):
  A6_SEED_S20260822            gate root (A6-1): locked config unchanged, CBC LFT TFT, both configs
  A6_SEED_S{1001..5005}        locked config with seeds.fnn = seed; CBC TFT (LFT reused from
                               band_dose/roots/SEED_top10_{seed} after gate A6-2)
  A6_SEED_S{6006..10010}       locked config with seeds.fnn = seed; CBC LFT TFT
  A6_LFTM_{broad7,narrow7}_S{seed}, seed in 1001..10010
                               band_dose LFTM_{set} config with seeds.fnn = seed; LFT; ratio_augmented
All main roots read the locked paired parquets through --paired-glob (same union, hence same feature
order, as the locked run); LFTM roots read band_dose/roots/LFTM_{set}/derived/modeling/*_LFT_paired.parquet.
Writes roots_seed/<root>/config/analysis_config.json and roots_seed/manifest.csv. Nothing else.
"""
from __future__ import annotations

import copy
import csv
import json
from pathlib import Path

LOCKED = Path("<analysis root>")
BD = Path("<rank-band folder>")
AW = Path("<additional-analysis folder>")
RS = AW / "roots_seed"
LOCKED_SEED = 20260822
SEEDS = [1001, 2002, 3003, 4004, 5005, 6006, 7007, 8008, 9009, 10010]
REUSE_LFT = {1001, 2002, 3003, 4004, 5005}
LOCKED_GLOB = (LOCKED / "derived" / "modeling" / "*_paired.parquet").as_posix()

locked_cfg = json.loads((LOCKED / "config" / "analysis_config.json").read_text(encoding="utf-8"))
assert int(locked_cfg["seeds"]["fnn"]) == LOCKED_SEED
lftm_cfg = {s: json.loads((BD / "roots" / f"LFTM_{s}" / "config" / "analysis_config.json").read_text(encoding="utf-8"))
            for s in ("broad7", "narrow7")}

jobs = []


def make_root(name: str, base_cfg: dict, seed: int, kind: str, sset: str, panels: str,
              configurations: str, paired_glob: str) -> None:
    root = RS / name
    if root.exists() and any(p for p in root.rglob("*") if p.is_file() and p.name != "analysis_config.json"):
        raise SystemExit(f"root {root} already contains outputs; refusing to recreate")
    (root / "config").mkdir(parents=True, exist_ok=True)
    cfg = copy.deepcopy(base_cfg)
    cfg["seeds"]["fnn"] = int(seed)
    (root / "config" / "analysis_config.json").write_text(
        json.dumps(cfg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    jobs.append({"root_name": name, "kind": kind, "set": sset, "seed": seed,
                 "sites": "Samsung Ilsan", "panels": panels, "configurations": configurations,
                 "paired_glob": paired_glob, "root_path": root.as_posix()})


make_root(f"A6_SEED_S{LOCKED_SEED}", locked_cfg, LOCKED_SEED, "gate", "top10", "CBC LFT TFT",
          "conventional ratio_augmented", LOCKED_GLOB)
for s in SEEDS:
    panels = "CBC TFT" if s in REUSE_LFT else "CBC LFT TFT"
    make_root(f"A6_SEED_S{s}", locked_cfg, s, "main", "top10", panels,
              "conventional ratio_augmented", LOCKED_GLOB)
for s in SEEDS:
    for sset in ("broad7", "narrow7"):
        glob = (BD / "roots" / f"LFTM_{sset}" / "derived" / "modeling" / "*_LFT_paired.parquet").as_posix()
        make_root(f"A6_LFTM_{sset}_S{s}", lftm_cfg[sset], s, "lftm", sset, "LFT", "ratio_augmented", glob)

with (RS / "manifest.csv").open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(jobs[0].keys()))
    w.writeheader()
    w.writerows(jobs)
print(f"{len(jobs)} roots written to {RS}")
for j in jobs:
    print(f"  {j['root_name']:<26} {j['kind']:<5} seed={j['seed']:<9} panels=[{j['panels']}] cfg=[{j['configurations']}]")
