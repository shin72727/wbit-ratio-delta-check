#!/usr/bin/env python
"""Dry run of the LOCKED FNN trainer's own input contract for the A7 (cross-site) and A8c
(enriched) shadow roots. No training; TensorFlow is never imported.

Adapted from additional_analyses/scripts/02_check_trainer_contract.py (contract dry run before
training: retained numeric predictors per site and configuration equal the intended set).

For every root of the manifest given by --manifest, the locked trainer
(scripts/05_train_fnn.py and its base module) is imported without being run and
its functions are called exactly as main()/train_one() would call them:
  config read -> --paired-glob resolution -> union_by_name relation -> required columns
  (with the root's --categorical) -> validate_source_contract -> configuration_numeric_columns
  -> load_partition(train / validation / test) -> fit_preprocessor (training controls).
Checks per root x site x configuration:
  * config parses equal to the locked config (no change for A7 / A8c);
  * rows loaded per split equal the intended rows: the record_id set of each partition equals
    the expected record set (--expected-records), with counts by origin reported;
  * retained numeric predictors equal the intended list IN ORDER (--expected-predictors);
    the only dropped columns are all-missing (other hospital's ratio columns in a two-site
    union);
  * if compare_locked is TRUE: the fitted preprocessor's numeric transforms (name, impute, centre,
    scale, scale source, finite training-control count) and the vocabularies of the categorical
    columns used equal the locked preprocessor.json of the same site, panel and configuration;
    training-control rows equal. This shows that A's training data are unchanged.
Writes the --out CSV under additional_analyses; exit code 1 if any check fails.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
import time
from collections import Counter
from pathlib import Path

LOCKED = Path("<analysis root>")
AW = Path("<additional-analysis folder>")
TRAINER = LOCKED / "scripts" / "05_train_fnn.py"
COMMON_NUMERIC = ["age"]
ALL_MISSING_REASON = "no finite authentic training-control values"
SPLITS = ("train", "validation", "test")

ap = argparse.ArgumentParser()
ap.add_argument("--manifest", required=True)
ap.add_argument("--expected-predictors", required=True)
ap.add_argument("--expected-records", required=True)
ap.add_argument("--out", required=True)
args = ap.parse_args()
if not Path(args.out).resolve().as_posix().startswith(AW.as_posix()):
    raise SystemExit("--out must be under additional_analyses")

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
with open(args.manifest, encoding="utf-8") as fh:
    manifest = list(csv.DictReader(fh))
expected: dict[tuple[str, str, str], list[str]] = {}
with open(args.expected_predictors, encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        expected[(row["root_name"], row["site"], row["configuration"])] = row["predictors"].split(";")

# expected records: records_key, site, split, record_id, origin
rec_con = duckdb.connect(database=":memory:")
rec_rows = rec_con.execute(
    "SELECT records_key, site, split, record_id, origin FROM read_parquet(?)",
    [Path(args.expected_records).as_posix()]).fetchall()
rec_con.close()
exp_ids: dict[tuple[str, str, str], set[str]] = {}
exp_origin: dict[str, str] = {}
for key, site, split, rid, origin in rec_rows:
    exp_ids.setdefault((key, site, split), set()).add(rid)
    exp_origin[f"{key}|{rid}"] = origin


def locked_preprocessor(site: str, panel: str, configuration: str) -> dict:
    p = LOCKED / "models" / "fnn" / f"{site}_{panel}" / configuration / "preprocessor.json"
    return json.loads(p.read_text(encoding="utf-8"))


rows: list[dict[str, object]] = []
failures = 0
for job in manifest:
    root = Path(job["root_path"]).resolve()
    panel = job["panel"]
    categorical = job["categorical"].split()
    root_problems: list[str] = []
    cfg = BASE.read_json(root / "config" / "analysis_config.json")
    if cfg != locked_cfg:
        root_problems.append("config differs from the locked config")
    if int(cfg["seeds"]["fnn"]) != int(job["seed"]):
        root_problems.append("seed differs from manifest")
    paired_glob = job["paired_glob"] or str(root / "derived" / "modeling" / "*_paired.parquet")
    input_files = BASE.resolve_parquet_files(paired_glob)
    sites = BASE.ensure_requested_values(job["sites"].split(), cfg["sites"].keys(), "sites")
    panels = BASE.ensure_requested_values([panel], cfg["panels"].keys(), "panels")
    source_sql = BASE.parquet_relation_sql(input_files)
    con = duckdb.connect(database=":memory:")
    try:
        columns = BASE.schema_columns(con, source_sql)
        BASE.validate_required_columns(columns, [*COMMON_NUMERIC, *categorical])
        BASE.validate_source_contract(con, source_sql, sites, panels)  # raises on violation
        for configuration in job["configurations"].split():
            numeric_columns = BASE.configuration_numeric_columns(columns, configuration, COMMON_NUMERIC)
            for site in sites:
                p_local = list(root_problems)
                parts = {}
                for split in SPLITS:
                    parts[split] = BASE.load_partition(con, source_sql, site, panel, split,
                                                       numeric_columns, categorical)
                origin_counts = {}
                for split in SPLITS:
                    got = set(parts[split].record_id.tolist())
                    want = exp_ids.get((job["records_key"], site, split), set())
                    if got != want:
                        p_local.append(f"{split}: {len(got)} rows loaded, {len(want)} intended, "
                                       f"{len(got ^ want)} differ")
                    origin_counts[split] = Counter(exp_origin.get(f"{job['records_key']}|{r}", "UNMAPPED")
                                                   for r in got)
                training = parts["train"]
                prep = BASE.fit_preprocessor(training, numeric_columns, categorical,
                                             clip=float(cfg["fnn"]["scaled_clip"]))
                retained = [t.name for t in prep.numeric]
                dropped = prep.dropped_numeric
                bad_drop = [d for d in dropped if d["reason"] != ALL_MISSING_REASON]
                if bad_drop:
                    p_local.append(f"unexpected drops {bad_drop}")
                exp = expected.get((job["root_name"], site, configuration))
                if exp is None:
                    p_local.append("no expected predictors")
                elif retained != exp:
                    p_local.append(f"retained {retained} != expected {exp}")
                cmp_detail = ""
                if job.get("compare_locked", "FALSE").upper() == "TRUE":
                    lk = locked_preprocessor(site, panel, configuration)
                    mine = prep.to_json_object()
                    keys = ("name", "impute", "centre", "scale", "scale_source", "finite_training_controls")
                    lk_num = [{k: t[k] for k in keys} for t in lk["numeric_transforms"]]
                    my_num = [{k: t[k] for k in keys} for t in mine["numeric_transforms"]]
                    if lk_num != my_num:
                        p_local.append("numeric transforms differ from the locked preprocessor")
                    for c in categorical:
                        if mine["categorical_vocabularies"][c] != lk["categorical_vocabularies"][c]:
                            p_local.append(f"vocabulary of {c} differs from the locked preprocessor")
                    if mine["training_control_rows"] != lk["training_control_rows"]:
                        p_local.append("training-control rows differ from the locked preprocessor")
                    cmp_detail = (f"numeric transforms ({len(my_num)}) and vocabularies of "
                                  f"{','.join(categorical)} equal locked: {not any('locked' in x for x in p_local)}")
                ok = not p_local
                failures += not ok
                rows.append({
                    "root_name": job["root_name"], "panel": panel, "site": site,
                    "configuration": configuration, "categorical": " ".join(categorical),
                    "seed": cfg["seeds"]["fnn"], "input_files": ";".join(p.as_posix() for p in input_files),
                    "train_rows": parts["train"].rows, "validation_rows": parts["validation"].rows,
                    "test_rows": parts["test"].rows,
                    "train_origins": ";".join(f"{k}={v}" for k, v in sorted(origin_counts["train"].items())),
                    "validation_origins": ";".join(f"{k}={v}" for k, v in sorted(origin_counts["validation"].items())),
                    "test_origins": ";".join(f"{k}={v}" for k, v in sorted(origin_counts["test"].items())),
                    "training_control_rows": prep.training_control_rows,
                    "n_numeric_retained": len(retained),
                    "numeric_retained_in_trainer_order": ";".join(retained),
                    "n_dropped_all_missing": len(dropped),
                    "input_dimension": prep.output_dimension,
                    "locked_preprocessor_comparison": cmp_detail,
                    "passed": ok, "problems": " | ".join(p_local),
                })
                print(f"{job['root_name']:<26} {site:<7} {configuration:<15} train={parts['train'].rows} "
                      f"val={parts['validation'].rows} test={parts['test'].rows} "
                      f"[{rows[-1]['test_origins']}] numeric={len(retained)} dim={prep.output_dimension} "
                      f"-> {'OK' if ok else 'PROBLEM: ' + ' | '.join(p_local)}")
    finally:
        con.close()

out = Path(args.out)
out.parent.mkdir(parents=True, exist_ok=True)
with out.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
assert "tensorflow" not in sys.modules
print(f"\n{len(rows)} root x site x configuration checks; failures = {failures}; "
      f"elapsed {time.time() - t0:.1f}s")
sys.exit(1 if failures else 0)
