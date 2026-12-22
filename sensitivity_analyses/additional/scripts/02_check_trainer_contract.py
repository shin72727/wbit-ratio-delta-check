#!/usr/bin/env python
"""Representation and selection analyses (REPSEL), build stage 2: dry-run the LOCKED trainer's own input contract (no training).

For every job in roots/manifest.csv this script imports the locked trainer
(scripts/05_train_fnn.py and its base module) WITHOUT running it and
calls its own functions exactly as main()/train_one() would:
  config read -> paired-glob resolution -> union_by_name relation -> required columns ->
  validate_source_contract -> configuration_numeric_columns -> load_partition(train) ->
  fit_preprocessor (training-control robust scaling; drops all-missing / zero-scale columns).
It checks that the numeric predictors the trainer would retain for each site equal the
intended predictors in roots/expected_predictors.csv, that the only dropped columns are the
other hospital's site-specific columns (all-missing for this site), that seed roots resolve
--paired-glob to the base root's two parquets, and that configs differ from the locked
config only in seeds.fnn. TensorFlow is never imported and nothing is written outside
additional_analyses/logs.

Run with the locked venv:
  PYTHONPATH=<locked>/python_lib  tf_venv/Scripts/python.exe 02_check_trainer_contract.py
"""
from __future__ import annotations

import csv
import importlib.util
import json
import sys
import time
from pathlib import Path

LOCKED = Path("<analysis root>")
BD = Path("<rank-band folder>")
OUT = Path("<additional-analysis folder>")
TRAINER = LOCKED / "scripts" / "05_train_fnn.py"
CATEGORICAL = ["coarse_location", "sex", "department"]
COMMON_NUMERIC = ["age"]
ALL_MISSING_REASON = "no finite authentic training-control values"

t0 = time.time()
sys.dont_write_bytecode = True  # never write __pycache__ into the locked scripts folder
spec = importlib.util.spec_from_file_location("locked_fnn_wrapper", TRAINER)
wrapper = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = wrapper
spec.loader.exec_module(wrapper)  # loads the locked base module + installs canonical prefixes; no TF
BASE = wrapper.BASE
assert BASE.CONFIGURATION_PREFIXES is wrapper.CANONICAL_CONFIGURATION_PREFIXES
assert "tensorflow" not in sys.modules, "tensorflow must not be imported by the dry run"
try:
    import duckdb  # type: ignore
except ModuleNotFoundError:
    sys.path.insert(0, str(LOCKED / "python_lib"))
    import duckdb  # type: ignore

locked_cfg = json.loads((LOCKED / "config" / "analysis_config.json").read_text(encoding="utf-8"))

with (OUT / "roots" / "manifest.csv").open(encoding="utf-8") as fh:
    manifest = list(csv.DictReader(fh))
expected: dict[tuple[str, str, str], list[str]] = {}
with (OUT / "roots" / "expected_predictors.csv").open(encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        expected[(row["root_name"], row["site"], row["configuration"])] = row["predictors"].split(";")

jobs = [dict(r, kind="repsel") for r in manifest]
# reference (read-only): the reused band_dose LFT baseline root (V0/V1)
jobs.append({"root_name": "band_dose/VALIDATE_top10", "variant": "V0 V1", "panel": "LFT",
             "sites": "Samsung Ilsan", "configurations": "conventional ratio_augmented",
             "seed": "20260822", "paired_glob": "", "base_root": "",
             "root_path": (BD / "roots" / "VALIDATE_top10").as_posix(), "kind": "reference"})

rows: list[dict[str, object]] = []
failures = 0
for job in jobs:
    root = Path(job["root_path"]).resolve()
    panel = job["panel"]
    problems: list[str] = []
    cfg_path = root / "config" / "analysis_config.json"
    cfg = BASE.read_json(cfg_path)
    if int(cfg["seeds"]["fnn"]) != int(job["seed"]):
        problems.append(f"seed {cfg['seeds']['fnn']} != manifest {job['seed']}")
    if float(cfg["operating_threshold"]["target_specificity"]) != 0.99:
        problems.append("target specificity != 0.99")
    if job["kind"] == "repsel":
        c2 = json.loads(json.dumps(cfg)); c2["seeds"]["fnn"] = locked_cfg["seeds"]["fnn"]
        if c2 != locked_cfg:
            problems.append("config differs from locked beyond seeds.fnn")
    # paired-glob resolution exactly as BASE.main()
    paired_glob = job["paired_glob"] or str(root / "derived" / "modeling" / "*_paired.parquet")
    input_files = BASE.resolve_parquet_files(paired_glob)
    names = sorted(p.name for p in input_files)
    want = sorted(f"{s}_{panel}_paired.parquet" for s in ("Samsung", "Ilsan"))
    if job["kind"] == "repsel" and names != want:
        problems.append(f"glob resolved {names}, expected {want}")
    if job["kind"] == "repsel" and job["paired_glob"]:
        base_dir = (OUT / "roots" / job["base_root"] / "derived" / "modeling").resolve()
        if any(p.parent != base_dir for p in input_files):
            problems.append("seed-root glob does not point at the base root parquets")
        if (root / "derived").exists():
            problems.append("seed root unexpectedly contains derived/ (parquet copies)")
    sites = BASE.ensure_requested_values(job["sites"].split(), cfg["sites"].keys(), "sites")
    panels = BASE.ensure_requested_values([panel], cfg["panels"].keys(), "panels")
    source_sql = BASE.parquet_relation_sql(input_files)
    con = duckdb.connect(database=":memory:")
    try:
        columns = BASE.schema_columns(con, source_sql)
        BASE.validate_required_columns(columns, [*COMMON_NUMERIC, *CATEGORICAL])
        BASE.validate_source_contract(con, source_sql, sites, panels)
        for configuration in job["configurations"].split():
            numeric_columns = BASE.configuration_numeric_columns(columns, configuration, COMMON_NUMERIC)
            for site in sites:
                p_local = list(problems)
                training = BASE.load_partition(con, source_sql, site, panel, "train",
                                               numeric_columns, CATEGORICAL)
                prep = BASE.fit_preprocessor(training, numeric_columns, CATEGORICAL,
                                             clip=float(cfg["fnn"]["scaled_clip"]))
                retained = [t.name for t in prep.numeric]
                dropped = prep.dropped_numeric
                bad_drop = [d for d in dropped if d["reason"] != ALL_MISSING_REASON]
                if bad_drop:
                    p_local.append(f"unexpected drops {bad_drop}")
                exp_key = (job["base_root"] or job["root_name"], site, configuration)
                if job["kind"] == "repsel":
                    exp = expected.get(exp_key)
                    if exp is None:
                        p_local.append(f"no expected predictors for {exp_key}")
                    elif set(retained) != set(exp) or len(retained) != len(exp):
                        p_local.append(f"retained {retained} != expected {exp}")
                    if any(d["name"] in (exp or []) for d in dropped):
                        p_local.append("an intended predictor was dropped")
                ok = not p_local
                failures += (not ok) and job["kind"] == "repsel"
                rows.append({
                    "kind": job["kind"], "root_name": job["root_name"], "variant": job["variant"],
                    "panel": panel, "site": site, "configuration": configuration,
                    "seed": cfg["seeds"]["fnn"], "paired_glob": job["paired_glob"],
                    "input_files": ";".join(p.as_posix() for p in input_files),
                    "train_rows": training.rows,
                    "n_numeric_retained": len(retained),
                    "numeric_retained_in_trainer_order": ";".join(retained),
                    "n_dropped_all_missing_other_site": len(dropped),
                    "input_dimension": prep.output_dimension,
                    "passed": ok, "problems": " | ".join(p_local),
                })
    finally:
        con.close()
    found = sorted({str(r["problems"]) for r in rows if r["root_name"] == job["root_name"] and not r["passed"]})
    print(f"{job['root_name']:<28} {panel} [{job['configurations']}] seed={cfg['seeds']['fnn']}"
          f" files={len(input_files)} -> {'OK' if not found else 'PROBLEM: ' + '; '.join(found)}")

out_csv = OUT / "logs" / "02_trainer_contract_check.csv"
with out_csv.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader(); w.writerows(rows)
print(f"\n{len(rows)} job x configuration x site checks; failures = {failures}")
for r in rows:
    if r["kind"] == "reference" or r["root_name"] in ("REPSEL_LFT_LOG", "REPSEL_TFT_RAWBASE"):
        print(f"  {r['root_name']} {r['site']} {r['configuration']}: {r['n_numeric_retained']} numeric "
              f"({r['numeric_retained_in_trainer_order']}), dim={r['input_dimension']}")
assert "tensorflow" not in sys.modules
print(f"elapsed {time.time() - t0:.1f}s")
sys.exit(1 if failures else 0)
