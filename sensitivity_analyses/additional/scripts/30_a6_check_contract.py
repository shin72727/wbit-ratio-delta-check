#!/usr/bin/env python
"""A6 training-seed variability (Supplemental Table 14A-B): pre-training gates.

Adapted from scripts/02_check_trainer_contract.py (REPSEL). TensorFlow is never imported; the
locked trainer module is loaded only to call its own contract functions. Nothing is written
outside additional_analyses/logs.

Gate A6-5 (contract dry run, every new root in roots_seed/manifest.csv):
  config read -> paired-glob resolution -> union_by_name relation -> required columns ->
  validate_source_contract -> configuration_numeric_columns -> load_partition(train) ->
  fit_preprocessor. The retained numeric predictors (names AND order), the full output feature
  list and the fitted numeric transforms must equal the reference model's preprocessor.json:
    main/gate roots -> the locked model (<analysis root>/models/fnn/<site>_<panel>/<cfg>)
    LFTM roots      -> the locked-seed band_dose model (band_dose/roots/LFTM_<set>/models/fnn/...)
  LFTM ratio predictors must equal the lftm_sets_definition.csv feature ids for site and set.
Config gates:
  main/gate: config == locked config except seeds.fnn (== manifest seed).
  A6-3 (LFTM, new roots and the two band_dose LFTM roots): config == locked config except
       selected_ratio_counts.LFT = 7 and seeds.fnn; new LFTM roots == band_dose LFTM config except seeds.fnn.
Gate A6-2 (reuse of band_dose/roots/SEED_top10_{1001..5005} LFT predictions):
  config == locked except seeds.fnn = seed; the two LFT parquets are content-identical to the locked
  LFT parquets on record_id, split, label, pair_id, patient_key, age, sex, department,
  coarse_location, conv__* and ratio_conv__* (exact multiset equality, both directions);
  predictions carry model_seed = seed; artifact_manifest sha256 values match the files; retained
  numeric predictor SET equals the locked model's (order recorded; a permuted order is acceptable).
Outputs: logs/30_a6_contract_check.csv, logs/30_a6_reuse_check.csv, logs/30_a6_config_check.csv
Exit code 1 if any gate fails.
"""
from __future__ import annotations

import copy
import csv
import hashlib
import importlib.util
import json
import sys
import time
from pathlib import Path

LOCKED = Path("<analysis root>")
BD = Path("<rank-band folder>")
AW = Path("<additional-analysis folder>")
RS = AW / "roots_seed"
TRAINER = LOCKED / "scripts" / "05_train_fnn.py"
CATEGORICAL = ["coarse_location", "sex", "department"]
COMMON_NUMERIC = ["age"]
ALL_MISSING_REASON = "no finite authentic training-control values"
LOCKED_SEED = 20260822
REUSE_SEEDS = [1001, 2002, 3003, 4004, 5005]

t0 = time.time()
sys.dont_write_bytecode = True  # never write __pycache__ into the locked scripts folder
spec = importlib.util.spec_from_file_location("locked_fnn_wrapper", TRAINER)
wrapper = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = wrapper
spec.loader.exec_module(wrapper)
BASE = wrapper.BASE
assert BASE.CONFIGURATION_PREFIXES is wrapper.CANONICAL_CONFIGURATION_PREFIXES
assert "tensorflow" not in sys.modules
try:
    import duckdb  # type: ignore
except ModuleNotFoundError:
    sys.path.insert(0, str(LOCKED / "python_lib"))
    import duckdb  # type: ignore


def read_json(p: Path) -> dict:
    return json.loads(p.read_text(encoding="utf-8"))


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sqlq(x: str) -> str:
    return "'" + x.replace("'", "''") + "'"


locked_cfg = read_json(LOCKED / "config" / "analysis_config.json")
lftm_bd_cfg = {s: read_json(BD / "roots" / f"LFTM_{s}" / "config" / "analysis_config.json") for s in ("broad7", "narrow7")}


def strip(cfg: dict, seed: bool = True, lft7: bool = False) -> dict:
    c = copy.deepcopy(cfg)
    if seed:
        c["seeds"]["fnn"] = locked_cfg["seeds"]["fnn"]
    if lft7:
        c["selected_ratio_counts"]["LFT"] = locked_cfg["selected_ratio_counts"]["LFT"]
    return c


with (RS / "manifest.csv").open(encoding="utf-8") as fh:
    manifest = list(csv.DictReader(fh))

lftm_def: dict[tuple[str, str], set[str]] = {}
with (BD / "lftm_sets_definition.csv").open(encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        lftm_def.setdefault((r["site"], r["set"]), set()).add("ratio_conv__" + r["feature_id"])

failures = 0
config_rows: list[dict] = []


def cfg_gate(name: str, ok: bool, detail: str) -> None:
    global failures
    failures += (not ok)
    config_rows.append({"check": name, "passed": ok, "detail": detail})


# --- config gates ------------------------------------------------------------------------
for s in ("broad7", "narrow7"):
    c = lftm_bd_cfg[s]
    cfg_gate(f"A6-3 band_dose LFTM_{s} config", strip(c, lft7=True) == locked_cfg
             and int(c["selected_ratio_counts"]["LFT"]) == 7 and int(c["seeds"]["fnn"]) == LOCKED_SEED,
             f"selected LFT={c['selected_ratio_counts']['LFT']} seed={c['seeds']['fnn']}")
for job in manifest:
    c = read_json(Path(job["root_path"]) / "config" / "analysis_config.json")
    seed_ok = int(c["seeds"]["fnn"]) == int(job["seed"])
    if job["kind"] in ("gate", "main"):
        ok = seed_ok and strip(c) == locked_cfg
        if job["kind"] == "gate":
            ok = ok and c == locked_cfg
        cfg_gate(f"config {job['root_name']}", ok, f"seed={c['seeds']['fnn']}; equals locked except seeds.fnn")
    else:
        ok = (seed_ok and strip(c, lft7=True) == locked_cfg and int(c["selected_ratio_counts"]["LFT"]) == 7
              and strip(c) == strip(lftm_bd_cfg[job["set"]]))
        cfg_gate(f"A6-3 config {job['root_name']}", ok,
                 f"seed={c['seeds']['fnn']}; equals locked except LFT=7 and seeds.fnn; equals band_dose LFTM_{job['set']} except seeds.fnn")
    if (Path(job["root_path"]) / "derived").exists():
        cfg_gate(f"no derived/ {job['root_name']}", False, "root contains derived/ (parquet copies)")

# --- A6-5 contract dry run ------------------------------------------------------------------
rows: list[dict] = []
ref_cache: dict[Path, dict] = {}


def ref_prep(job: dict, site: str, panel: str, configuration: str) -> dict:
    if job["kind"] in ("gate", "main"):
        p = LOCKED / "models" / "fnn" / f"{site}_{panel}" / configuration / "preprocessor.json"
    else:
        p = BD / "roots" / f"LFTM_{job['set']}" / "models" / "fnn" / f"{site}_{panel}" / configuration / "preprocessor.json"
    if p not in ref_cache:
        ref_cache[p] = read_json(p)
    return ref_cache[p]


for job in manifest:
    root = Path(job["root_path"]).resolve()
    cfg = BASE.read_json(root / "config" / "analysis_config.json")
    input_files = BASE.resolve_parquet_files(job["paired_glob"])
    if job["kind"] in ("gate", "main"):
        want_files = sorted(((LOCKED / "derived" / "modeling").resolve() / f"{s}_{p}_paired.parquet")
                            for s in ("Ilsan", "Samsung") for p in ("CBC", "LFT", "TFT"))
    else:
        want_files = sorted(((BD / "roots" / f"LFTM_{job['set']}" / "derived" / "modeling").resolve() / f"{s}_LFT_paired.parquet")
                            for s in ("Ilsan", "Samsung"))
    files_ok = sorted(input_files) == want_files
    sites = BASE.ensure_requested_values(job["sites"].split(), cfg["sites"].keys(), "sites")
    panels = BASE.ensure_requested_values(job["panels"].split(), cfg["panels"].keys(), "panels")
    source_sql = BASE.parquet_relation_sql(input_files)
    con = duckdb.connect(database=":memory:")
    try:
        columns = BASE.schema_columns(con, source_sql)
        BASE.validate_required_columns(columns, [*COMMON_NUMERIC, *CATEGORICAL])
        BASE.validate_source_contract(con, source_sql, sites, panels)
        for panel in panels:
            for configuration in job["configurations"].split():
                numeric_columns = BASE.configuration_numeric_columns(columns, configuration, COMMON_NUMERIC)
                for site in sites:
                    problems = [] if files_ok else [f"glob resolved {[p.as_posix() for p in input_files]}"]
                    training = BASE.load_partition(con, source_sql, site, panel, "train", numeric_columns, CATEGORICAL)
                    prep = BASE.fit_preprocessor(training, numeric_columns, CATEGORICAL, clip=float(cfg["fnn"]["scaled_clip"]))
                    retained = [t.name for t in prep.numeric]
                    bad_drop = [d for d in prep.dropped_numeric if d["reason"] != ALL_MISSING_REASON]
                    if bad_drop:
                        problems.append(f"unexpected drops {bad_drop}")
                    ref = ref_prep(job, site, panel, configuration)
                    ref_names = [t["name"] for t in ref["numeric_transforms"]]
                    if retained != ref_names:
                        problems.append(f"retained {retained} != reference {ref_names}")
                    mine = prep.to_json_object()
                    same_transforms = mine["numeric_transforms"] == ref["numeric_transforms"]
                    same_outputs = mine["output_feature_names"] == ref["output_feature_names"]
                    same_vocab = mine["categorical_vocabularies"] == ref["categorical_vocabularies"]
                    if not (same_transforms and same_outputs and same_vocab):
                        problems.append(f"preprocessor differs from reference (transforms={same_transforms}, "
                                        f"outputs={same_outputs}, vocab={same_vocab})")
                    if job["kind"] == "lftm":
                        rset = {n for n in retained if n.startswith("ratio_conv__")}
                        if rset != lftm_def[(site, job["set"])]:
                            problems.append(f"LFTM ratios {sorted(rset)} != definition {sorted(lftm_def[(site, job['set'])])}")
                    ok = not problems
                    failures += (not ok)
                    rows.append({
                        "root_name": job["root_name"], "kind": job["kind"], "set": job["set"], "seed": cfg["seeds"]["fnn"],
                        "site": site, "panel": panel, "configuration": configuration,
                        "input_files": len(input_files), "train_rows": training.rows,
                        "n_numeric_retained": len(retained), "input_dimension": prep.output_dimension,
                        "reference_input_dimension": ref["output_dimension"],
                        "numeric_retained_in_trainer_order": ";".join(retained),
                        "same_order_as_reference": retained == ref_names,
                        "same_transforms_as_reference": same_transforms,
                        "passed": ok, "problems": " | ".join(problems)})
    finally:
        con.close()
    nfail = sum(1 for r in rows if r["root_name"] == job["root_name"] and not r["passed"])
    print(f"{job['root_name']:<26} seed={cfg['seeds']['fnn']:<9} files={len(input_files)} "
          f"panels=[{job['panels']}] -> {'OK' if nfail == 0 and files_ok else 'PROBLEM'}", flush=True)

# --- A6-2 reuse checks (band_dose SEED_top10) ------------------------------------------------
reuse_rows: list[dict] = []
con = duckdb.connect(database=":memory:")
key_cols = ["record_id", "split", "label", "pair_id", "patient_key", "age", "sex", "department", "coarse_location"]
for seed in REUSE_SEEDS:
    root = BD / "roots" / f"SEED_top10_{seed}"
    c = read_json(root / "config" / "analysis_config.json")
    checks: list[tuple[str, bool, str]] = []
    checks.append(("config_equals_locked_except_seed", strip(c) == locked_cfg and int(c["seeds"]["fnn"]) == seed,
                   f"seed={c['seeds']['fnn']}"))
    for site in ("Samsung", "Ilsan"):
        a = (root / "derived" / "modeling" / f"{site}_LFT_paired.parquet").as_posix()
        b = (LOCKED / "derived" / "modeling" / f"{site}_LFT_paired.parquet").as_posix()
        ca = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({sqlq(a)})").fetchall()]
        cb = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({sqlq(b)})").fetchall()]
        fa = sorted(x for x in ca if x.startswith("conv__") or x.startswith("ratio_conv__"))
        fb = sorted(x for x in cb if x.startswith("conv__") or x.startswith("ratio_conv__"))
        same_names = fa == fb
        cols = ", ".join('"' + x + '"' for x in key_cols + fb)
        if same_names:
            na = con.execute(f"SELECT count(*) FROM read_parquet({sqlq(a)})").fetchone()[0]
            nb = con.execute(f"SELECT count(*) FROM read_parquet({sqlq(b)})").fetchone()[0]
            d1 = con.execute(f"SELECT count(*) FROM (SELECT {cols} FROM read_parquet({sqlq(a)}) EXCEPT ALL "
                             f"SELECT {cols} FROM read_parquet({sqlq(b)}))").fetchone()[0]
            d2 = con.execute(f"SELECT count(*) FROM (SELECT {cols} FROM read_parquet({sqlq(b)}) EXCEPT ALL "
                             f"SELECT {cols} FROM read_parquet({sqlq(a)}))").fetchone()[0]
            ok = (na == nb) and d1 == 0 and d2 == 0
            checks.append((f"{site}_parquet_content_identical", ok,
                           f"rows {na} vs {nb}; a-not-b {d1}; b-not-a {d2}; columns compared {len(key_cols) + len(fb)}"))
        else:
            checks.append((f"{site}_parquet_content_identical", False, f"conv/ratio column names differ: {fa} vs {fb}"))
        for cfgname in ("conventional", "ratio_augmented"):
            pp = (root / "outputs" / "predictions" / "fnn" / f"{site}_LFT_{cfgname}_predictions.parquet").as_posix()
            bad = con.execute(f"SELECT count(*) FROM read_parquet({sqlq(pp)}) WHERE model_seed <> {seed} OR model_seed IS NULL").fetchone()[0]
            checks.append((f"{site}_{cfgname}_model_seed", bad == 0, f"rows with model_seed != {seed}: {bad}"))
            md = root / "models" / "fnn" / f"{site}_LFT" / cfgname
            man = read_json(md / "artifact_manifest.json")
            mism = []
            for k, v in man["artefacts"].items():
                if sha256_file(Path(v["path"])) != v["sha256"]:
                    mism.append(k)
            checks.append((f"{site}_{cfgname}_artifact_sha256", not mism and int(man["model_seed"]) == seed,
                           f"artefacts {sorted(man['artefacts'])}; mismatched {mism}; manifest model_seed {man['model_seed']}"))
            pr = read_json(md / "preprocessor.json")
            lk = read_json(LOCKED / "models" / "fnn" / f"{site}_LFT" / cfgname / "preprocessor.json")
            n1 = [t["name"] for t in pr["numeric_transforms"]]
            n2 = [t["name"] for t in lk["numeric_transforms"]]
            checks.append((f"{site}_{cfgname}_retained_set_equals_locked", set(n1) == set(n2) and len(n1) == len(n2),
                           f"same order as locked: {n1 == n2}; order: {';'.join(n1)}"))
    for name, ok, detail in checks:
        failures += (not ok)
        reuse_rows.append({"gate": "A6-2", "seed": seed, "root": root.as_posix(), "check": name, "passed": ok, "detail": detail})
    print(f"A6-2 SEED_top10_{seed}: {'OK' if all(ok for _, ok, _ in checks) else 'FAIL'}", flush=True)
con.close()

(AW / "logs").mkdir(exist_ok=True)
for fname, data in (("30_a6_contract_check.csv", rows), ("30_a6_reuse_check.csv", reuse_rows), ("30_a6_config_check.csv", config_rows)):
    with (AW / "logs" / fname).open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0].keys()))
        w.writeheader()
        w.writerows(data)
print(f"\ncontract rows {len(rows)} (failed {sum(not r['passed'] for r in rows)}); reuse checks {len(reuse_rows)} "
      f"(failed {sum(not r['passed'] for r in reuse_rows)}); config checks {len(config_rows)} "
      f"(failed {sum(not r['passed'] for r in config_rows)})")
for r in reuse_rows:
    if "retained_set" in r["check"]:
        print(f"  {r['seed']} {r['check']}: {r['detail'][:60]}")
assert "tensorflow" not in sys.modules
print(f"elapsed {time.time() - t0:.1f}s")
sys.exit(1 if failures else 0)
