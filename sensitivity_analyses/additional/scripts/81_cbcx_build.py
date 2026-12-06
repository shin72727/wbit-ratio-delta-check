"""CBC without the red-cell indices. Stage 2: features and shadow roots (no training).

Specification: ../README.md, analysis A10 (set before the analysis was run).
Port of the reconstruction used for the earlier shadow roots (01_build_repsel_features.R): current and
previous analyte values are rebuilt from the locked visit and pair tables, log changes and log-ratio
changes are computed with the locked missing-value rule (non-positive value -> missing -> median of
non-swapped training records), and one shadow root per arm is written for the locked trainer.
Gates (specification G1 and G5) must pass; a failed gate stops the run.
Outputs: features/cbcx/<site>_CBC_features.parquet, results/cbcx_analyte_eligibility.csv,
results/cbcx_build_feature_summary.csv, results/cbcx_build_gates.csv, roots_cbcx/* with manifest.csv and
expected_predictors.csv.
Reads the locked workspace READ-ONLY; writes only under additional_analyses.
"""
from __future__ import annotations

import csv
import json
import shutil
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np

LOCKED = Path("<analysis root>")
AW = Path("<additional-analysis folder>")
RES = AW / "results"
ROOTS = AW / "roots_cbcx"
FEAT = AW / "features" / "cbcx"
sys.path.insert(0, str(LOCKED / "python_lib"))
import duckdb  # noqa: E402

PANEL = "CBC"
SITES = ("Samsung", "Ilsan")
ALL = [f"a{i:02d}" for i in range(1, 15)]
INDEX = ["a11", "a12", "a13"]
NONIDX = [a for a in ALL if a not in INDEX]
IDX3 = ["lr__a02__a14", "lr__a01__a14", "lr__a01__a02"]
FNN_SEED = 20260822
EXTRA_SEEDS = (1001, 2002, 3003, 4004, 5005)
N_RAND_NN = 20
CORE = ["site", "panel", "split", "pair_id", "record_id", "recipient_event_id", "donor_event_id", "label",
        "patient_key", "collection_date", "coarse_location", "age", "sex", "department"]
t0 = time.time()
cfg_path = LOCKED / "config" / "analysis_config.json"
cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
assert int(cfg["seeds"]["fnn"]) == FNN_SEED and len(cfg["panels"][PANEL]["analytes"]) == 14
MIN_POS = float(cfg["ratio_minimum_positive_fraction"])
analysis_id = str(cfg["analysis_id"])
if (ROOTS / "manifest.csv").exists():
    raise SystemExit("roots_cbcx/manifest.csv exists; remove roots_cbcx for a clean rebuild")
for d in (ROOTS, FEAT):
    d.mkdir(parents=True, exist_ok=True)

con = duckdb.connect()
q = lambda s: "'" + str(s).replace("'", "''") + "'"
gates: list[dict] = []


def gate(name, site, value, tol, detail):
    ok = bool(np.isfinite(value) and value <= tol)
    gates.append({"gate": name, "site": site, "panel": PANEL, "value": value, "tolerance": tol, "pass": ok,
                  "detail": detail})
    print(f"[gate {name}] {site}: value={value:.6g} tol={tol} -> {'PASS' if ok else 'FAIL'} {detail}", flush=True)
    with open(RES / "cbcx_build_gates.csv", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(gates[0].keys()))
        w.writeheader()
        w.writerows(gates)
    if not ok:
        raise SystemExit(f"Gate {name} FAILED for {site}: {detail}")


ranking = {s: [] for s in SITES}
for r in csv.DictReader(open(RES / "cbcx_ratio_ranking.csv", encoding="utf-8")):
    ranking[r["site"]].append(r)
rand_sets = {s: {} for s in SITES}
for r in csv.DictReader(open(RES / "cbcx_random_sets.csv", encoding="utf-8")):
    rand_sets[r["site"]][int(r["k"])] = r["feature_ids"].split(";")

elig_rows, summary_rows, expected_rows = [], [], []
site_info = {}
for site in SITES:
    tag = f"{site}_{PANEL}"
    print(f"\n==== {tag} ====", flush=True)
    visits = (LOCKED / "derived" / "visits" / f"{tag}_visits.parquet").as_posix()
    paired = (LOCKED / "derived" / "modeling" / f"{tag}_paired.parquet").as_posix()
    splits = (LOCKED / "derived" / "patient_splits.parquet").as_posix()
    rk = sorted(ranking[site], key=lambda r: int(r["rank11"]))
    fids = [r["feature_id"] for r in rk]
    nd = {r["feature_id"]: (r["numerator_id"], r["denominator_id"]) for r in rk}
    icc10 = fids[:10]
    assert all(f in fids for f in IDX3)
    sel = sorted(csv.DictReader(open(LOCKED / "outputs" / "feature_rankings" / f"{tag}_selected.csv",
                                     encoding="utf-8")), key=lambda r: int(r["selected_order"]))
    locked_sel = [(r["feature_id"], r["numerator_id"], r["denominator_id"]) for r in sel]
    assert len(locked_sel) == 10

    # daily complete panels and index events (same SQL as the earlier reconstruction)
    con.execute("DROP TABLE IF EXISTS daily")
    con.execute(
        "CREATE TEMP TABLE daily AS SELECT * EXCLUDE(daily_row) FROM (SELECT *, row_number() OVER ("
        "PARTITION BY site,panel,patient_key,collection_date ORDER BY collection_ts,barcode_key) daily_row "
        f"FROM read_parquet({q(visits)}) WHERE site={q(site)} AND panel={q(PANEL)}) WHERE daily_row=1")
    con.execute("DROP TABLE IF EXISTS events")
    con.execute(
        f"CREATE TEMP TABLE events AS SELECT sha256({q(analysis_id + '|analysis-event|')}"
        "||site||'|'||panel||'|'||patient_key||'|'||barcode_key||'|'||CAST(collection_date AS VARCHAR)) event_id,"
        + ",".join(f"CAST({a} AS DOUBLE) AS cur__{a}" for a in ALL) + " FROM daily")
    con.execute("DROP TABLE IF EXISTS prevs")
    con.execute(
        "CREATE TEMP TABLE prevs AS SELECT p.recipient_event_id,"
        + ",".join(f"e.cur__{a}-p.conv__{a} AS prev__{a}" for a in ALL)
        + f" FROM read_parquet({q(paired)}) p JOIN events e ON p.recipient_event_id=e.event_id WHERE p.\"label\"=0")
    con.execute("DROP TABLE IF EXISTS recs")
    con.execute(
        "CREATE TEMP TABLE recs AS SELECT p.*," + ",".join(f"e.cur__{a}" for a in ALL) + ","
        + ",".join(f"v.prev__{a}" for a in ALL)
        + f" FROM read_parquet({q(paired)}) p JOIN events e ON p.donor_event_id=e.event_id "
        "JOIN prevs v ON p.recipient_event_id=v.recipient_event_id")
    n_paired = con.execute(f"SELECT count(*) FROM read_parquet({q(paired)})").fetchone()[0]
    n_recs = con.execute("SELECT count(*) FROM recs").fetchone()[0]
    gate("join_rows", site, abs(n_recs - n_paired), 0, f"reconstructed records {n_recs} vs locked paired {n_paired}")
    v = con.execute("SELECT max(greatest(" + ",".join(f"abs(cur__{a}-prev__{a}-conv__{a})" for a in ALL)
                    + ")) FROM recs WHERE \"label\"=1").fetchone()[0]
    gate("G1a_raw_reconstruction", site, v, 1e-9, "max |current - previous - stored raw difference|, simulated records")
    v = max(con.execute(
        f"SELECT max(abs((ln(cur__{nu})-ln(cur__{de}))-(ln(prev__{nu})-ln(prev__{de}))-ratio_conv__{fid})) FROM recs "
        f"WHERE cur__{nu}>0 AND cur__{de}>0 AND prev__{nu}>0 AND prev__{de}>0").fetchone()[0]
        for fid, nu, de in locked_sel)
    gate("G1b_ratio_reconstruction", site, v, 1e-6,
         "max |rebuilt - stored log-ratio change| over the 10 locked selected ratios, non-imputed rows")

    # positivity in training-set daily complete panels (definition of the locked ranking)
    con.execute("DROP TABLE IF EXISTS trainv")
    con.execute(f"CREATE TEMP TABLE trainv AS SELECT d.* FROM daily d JOIN read_parquet({q(splits)}) s "
                f"USING(site,patient_key) WHERE s.split='train'")
    n_train_visits = con.execute("SELECT count(*) FROM trainv").fetchone()[0]
    pf = con.execute("SELECT " + ",".join(
        f"avg(CASE WHEN {nd[f][0]}>0 AND {nd[f][1]}>0 THEN 1.0 ELSE 0.0 END)" for f in fids) + " FROM trainv").fetchone()
    locked_pf = {r["feature_id"]: float(r["positive_fraction"]) for r in rk}
    gate("G1c_positive_fraction", site, max(abs(pf[i] - locked_pf[f]) for i, f in enumerate(fids)), 1e-12,
         f"ratio positive fractions in {n_train_visits} training visits equal the locked ranking file")
    apf = con.execute("SELECT " + ",".join(f"avg(CASE WHEN {a}>0 THEN 1.0 ELSE 0.0 END)" for a in NONIDX)
                      + " FROM trainv").fetchone()
    names = cfg["panels"][PANEL]["analytes"]
    log_ok = [a for a, p in zip(NONIDX, apf) if p >= MIN_POS]
    for a, p in zip(NONIDX, apf):
        elig_rows.append({"site": site, "analyte_id": a, "analyte": names[int(a[1:]) - 1],
                          "positive_fraction_training_visits": p, "training_visits": n_train_visits,
                          "log_change_eligible": p >= MIN_POS})
    print(f"{site}: log change eligible for {log_ok}; not eligible: {[a for a in NONIDX if a not in log_ok]}", flush=True)

    # log changes and log-ratio changes, missing when a component is non-positive
    ld = [f"CASE WHEN cur__{a}>0 AND prev__{a}>0 THEN ln(cur__{a})-ln(prev__{a}) ELSE NULL END AS ld__{a}" for a in log_ok]
    rd = [f"CASE WHEN cur__{nd[f][0]}>0 AND cur__{nd[f][1]}>0 AND prev__{nd[f][0]}>0 AND prev__{nd[f][1]}>0 THEN "
          f"(ln(cur__{nd[f][0]})-ln(cur__{nd[f][1]}))-(ln(prev__{nd[f][0]})-ln(prev__{nd[f][1]})) ELSE NULL END AS rd__{f}"
          for f in fids]
    con.execute("DROP TABLE IF EXISTS feats")
    con.execute("CREATE TEMP TABLE feats AS SELECT *," + ",".join(ld + rd) + " FROM recs")
    rawc = [f"ld__{a}" for a in log_ok] + [f"rd__{f}" for f in fids]
    med = con.execute("SELECT " + ",".join(f"median({c})" for c in rawc) + ","
                      + ",".join(f"avg(CASE WHEN {c} IS NULL THEN 1.0 ELSE 0.0 END)" for c in rawc)
                      + " FROM feats WHERE split='train' AND \"label\"=0").fetchone()
    miss_all = con.execute("SELECT " + ",".join(f"avg(CASE WHEN {c} IS NULL THEN 1.0 ELSE 0.0 END)" for c in rawc)
                           + " FROM feats").fetchone()
    medians = dict(zip(rawc, med[:len(rawc)]))
    assert all(m is not None and np.isfinite(m) for m in medians.values())
    outc = [c.replace("ld__", "ln__", 1) if c.startswith("ld__") else c.replace("rd__", "ratio__", 1) for c in rawc]
    fpath = (FEAT / f"{tag}_features.parquet").as_posix()
    con.execute(
        "COPY (SELECT record_id, split, pair_id, recipient_event_id, CAST(\"label\" AS INTEGER) AS label,"
        + ",".join(f"conv__{a}" for a in ALL) + ","
        + ",".join(f"coalesce({c},{medians[c]!r}) AS {o}" for c, o in zip(rawc, outc))
        + f" FROM feats ORDER BY split,pair_id,recipient_event_id,\"label\") TO {q(fpath)} (FORMAT PARQUET, COMPRESSION ZSTD)")
    # order and identity against the locked pair table
    same = con.execute(
        f"WITH a AS (SELECT row_number() OVER () i, record_id FROM read_parquet({q(fpath)})), "
        f"b AS (SELECT row_number() OVER () i, record_id FROM read_parquet({q(paired)})) "
        "SELECT count(*) FROM a JOIN b USING(i) WHERE a.record_id<>b.record_id").fetchone()[0]
    gate("record_order", site, same, 0, "feature rows in the order of the locked pair table")
    diff = con.execute(
        "SELECT count(*) FROM read_parquet(" + q(fpath) + ") f JOIN read_parquet(" + q(paired) + ") p USING(record_id) WHERE "
        + " OR ".join(f"f.conv__{a} IS DISTINCT FROM p.conv__{a}" for a in ALL)).fetchone()[0]
    gate("raw_identity", site, diff, 0, "raw differences identical to the locked pair table")
    nonfin = con.execute("SELECT count(*) FROM read_parquet(" + q(fpath) + ") WHERE "
                         + " OR ".join(f"NOT isfinite({o})" for o in outc)).fetchone()[0]
    gate("features_finite", site, nonfin, 0, "non-finite log or ratio changes after imputation")

    # robust scales on non-swapped training records (rule: MAD, IQR fallback; network: IQR, MAD fallback)
    num_cols = [f"conv__{a}" for a in ALL] + outc
    tr = con.execute("SELECT " + ",".join(num_cols) + " FROM read_parquet(" + q(fpath)
                     + ") WHERE split='train' AND label=0").fetchnumpy()
    bad_rule = bad_nn = 0
    for i, c in enumerate(num_cols):
        x = np.asarray(tr[c], dtype=np.float64)
        ce = float(np.median(x))
        mad = 1.4826 * float(np.median(np.abs(x - ce)))
        q25, q75 = np.quantile(x, [0.25, 0.75])
        iqr = float((q75 - q25) / 1.349)
        rule_scale, rule_src = (mad, "1.4826*MAD") if np.isfinite(mad) and mad > 0 else (iqr, "IQR/1.349 fallback")
        tol = 1e-12 * max(1.0, abs(ce))
        nn_scale, nn_src = (iqr, "IQR/1.349") if np.isfinite(iqr) and iqr > tol else (mad, "1.4826*MAD fallback")
        if not (np.isfinite(nn_scale) and nn_scale > tol):
            nn_src = "DROPPED (zero scale)"
        bad_rule += not (np.isfinite(rule_scale) and rule_scale > 0)
        bad_nn += nn_src.startswith("DROPPED")
        src = rawc[i - len(ALL)] if i >= len(ALL) else None
        summary_rows.append({
            "site": site, "feature": c,
            "type": "raw_difference" if c.startswith("conv__") else "log_change" if c.startswith("ln__") else "log_ratio_change",
            "missing_fraction_train_controls": 0.0 if src is None else med[len(rawc) + rawc.index(src)],
            "missing_fraction_all": 0.0 if src is None else miss_all[rawc.index(src)],
            "imputation_median": "" if src is None else medians[src],
            "rule_centre": ce, "rule_scale": rule_scale, "rule_scale_source": rule_src,
            "nn_scale": nn_scale, "nn_scale_source": nn_src})
    gate("G5_rule_scales", site, bad_rule, 0, "inputs with zero or non-finite rule scale")
    gate("G5_network_scales", site, bad_nn, 0, "inputs the network preprocessor would drop for zero scale")
    site_info[site] = {"tag": tag, "paired": paired, "fpath": fpath, "log_ok": log_ok, "fids": fids, "icc10": icc10,
                       "locked_sel": [f for f, _, _ in locked_sel]}
    for t in ("feats", "recs", "prevs", "events", "trainv", "daily"):
        con.execute(f"DROP TABLE IF EXISTS {t}")

for path, rows in ((RES / "cbcx_analyte_eligibility.csv", elig_rows), (RES / "cbcx_build_feature_summary.csv", summary_rows)):
    with open(path, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


# ------------------------------------------------------------------ shadow roots
def root_spec(site):
    """root name -> (raw analytes, [(output column, source expression)], configurations)"""
    si = site_info[site]
    ln = [(f"ratio_conv__ln_{a}", f"f.ln__{a}") for a in si["log_ok"]]
    rs = lambda ids: [(f"ratio_conv__{f}", f"f.ratio__{f}") for f in ids]
    out = {
        "CBCX_ICC10": (NONIDX, rs(si["icc10"]), "conventional ratio_augmented"),          # arms A and C
        "CBCX_LOG": (NONIDX, ln, "ratio_augmented"),                                        # arm D
        "CBCX_IDX3": (NONIDX, rs(IDX3), "ratio_augmented"),                                 # arm C3
        "CBCX_LOGICC": (NONIDX, ln + rs(si["icc10"]), "ratio_augmented"),                   # arm CD
        "CBCX_REPRO14": (ALL, [(f"ratio_conv__{f}", f"p.ratio_conv__{f}") for f in si["locked_sel"]],
                         "conventional ratio_augmented"),                                   # gate G3 (arms B and E)
    }
    for k in range(1, N_RAND_NN + 1):
        out[f"CBCX_RAND{k:02d}"] = (NONIDX, rs(rand_sets[site][k]), "ratio_augmented")
    return out


def write_config(root: Path, seed: int | None):
    (root / "config").mkdir(parents=True, exist_ok=True)
    dst = root / "config" / "analysis_config.json"
    if seed is None:
        shutil.copyfile(cfg_path, dst)
        assert dst.read_bytes() == cfg_path.read_bytes()
    else:
        c2 = json.loads(json.dumps(cfg))
        c2["seeds"]["fnn"] = int(seed)
        dst.write_text(json.dumps(c2, ensure_ascii=False, indent=2), encoding="utf-8")
        back = json.loads(dst.read_text(encoding="utf-8"))
        assert back["seeds"]["fnn"] == seed
        back["seeds"]["fnn"] = cfg["seeds"]["fnn"]
        assert back == cfg, "seed config differs from the locked config beyond seeds.fnn"


root_cfgs = {}
for site in SITES:
    si = site_info[site]
    for rn, (raw, ratio, cfgs) in root_spec(site).items():
        root = ROOTS / rn
        (root / "derived" / "modeling").mkdir(parents=True, exist_ok=True)
        write_config(root, None)
        outp = (root / "derived" / "modeling" / f"{si['tag']}_paired.parquet").as_posix()
        core = ",".join("p.\"label\"" if c == "label" else f"p.{c}" for c in CORE)
        conv = ",".join(f"p.conv__{a}" for a in raw)
        rat = ",".join(f"{src} AS {o}" for o, src in ratio)
        con.execute(f"COPY (SELECT {core},{conv},{rat} FROM read_parquet({q(si['paired'])}) p JOIN read_parquet({q(si['fpath'])}) f "
                    f"USING(record_id) ORDER BY p.split,p.pair_id,p.recipient_event_id,p.\"label\") TO {q(outp)} "
                    "(FORMAT PARQUET, COMPRESSION ZSTD)")
        cols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({q(outp)})").fetchall()]
        want = CORE + [f"conv__{a}" for a in raw] + [o for o, _ in ratio]
        bad = int(cols != want)
        bad += con.execute(
            f"WITH a AS (SELECT row_number() OVER () i, * FROM read_parquet({q(outp)})), "
            f"b AS (SELECT row_number() OVER () i, * FROM read_parquet({q(si['paired'])})) SELECT count(*) FROM a JOIN b USING(i) WHERE "
            + " OR ".join(f"a.{c} IS DISTINCT FROM b.{c}" for c in CORE + [f"conv__{a}" for a in raw])).fetchone()[0]
        bad += abs(con.execute(f"SELECT count(*) FROM read_parquet({q(outp)})").fetchone()[0]
                   - con.execute(f"SELECT count(*) FROM read_parquet({q(si['paired'])})").fetchone()[0])
        bad += con.execute(f"SELECT count(*) FROM read_parquet({q(outp)}) WHERE "
                           + " OR ".join(f"NOT isfinite({o})" for o, _ in ratio)).fetchone()[0]
        gate("root_parquet", f"{rn} {site}", bad, 0,
             f"columns, row order, core columns and raw differences equal the locked pair table; raw={len(raw)} second={len(ratio)}")
        root_cfgs[rn] = cfgs
        for cf in cfgs.split():
            expected_rows.append({"root_name": rn, "site": site, "panel": PANEL, "configuration": cf,
                                  "predictors": ";".join(["age"] + [f"conv__{a}" for a in raw]
                                                         + ([o for o, _ in ratio] if cf == "ratio_augmented" else []))})

ARM = {"CBCX_ICC10": "A C", "CBCX_LOG": "D", "CBCX_IDX3": "C3", "CBCX_LOGICC": "CD", "CBCX_REPRO14": "B E (reproduction)"}
man = []
for rn, cfgs in root_cfgs.items():
    man.append({"root_name": rn, "arm": ARM.get(rn, "R_k" + rn[-2:]), "panel": PANEL, "sites": "Samsung Ilsan",
                "configurations": cfgs, "seed": FNN_SEED, "paired_glob": "", "base_root": rn,
                "root_path": (ROOTS / rn).as_posix()})
for base in ("CBCX_ICC10", "CBCX_LOG", "CBCX_IDX3", "CBCX_LOGICC"):
    for s in EXTRA_SEEDS:
        rn = f"{base}_S{s}"
        write_config(ROOTS / rn, s)
        man.append({"root_name": rn, "arm": ARM[base], "panel": PANEL, "sites": "Samsung Ilsan",
                    "configurations": root_cfgs[base], "seed": s,
                    "paired_glob": (ROOTS / base).as_posix() + "/derived/modeling/*_CBC_paired.parquet",
                    "base_root": base, "root_path": (ROOTS / rn).as_posix()})
for path, rows in ((ROOTS / "manifest.csv", man), (ROOTS / "expected_predictors.csv", expected_rows)):
    with open(path, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
print(f"\n{len(gates)} gates passed; {len(man)} training jobs ({len(root_cfgs)} base roots); {time.time() - t0:.0f}s")
