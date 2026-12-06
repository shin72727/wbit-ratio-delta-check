"""Part A: permutation importance of the stored networks (no retraining).

Specification: ../README.md, analysis A9 (set before the analysis was run).
One run handles one site-panel and one network:
    python 71_permutation_importance.py --site Samsung --panel LFT --network V1
Networks: V0 conventional and V1 ratio-augmented (locked workspace), V4 raw differences + log analyte
changes (additional_analyses/roots/REPSEL_<panel>_RAWLOG).
Gates: G0 (locked per-draw AUROC reproduced with the exported common draws; V0 and V1 only), G1 (stored
predictions and flags reproduced from the stored network and preprocessor). A failed gate stops the run
before any result is written.
Reads the locked workspace and the shadow roots READ-ONLY (no bytecode is written there); writes only
additional_analyses/results/imp_parts/ and additional_analyses/logs/.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "2")

import numpy as np

LOCKED = Path("<analysis root>")
AW = Path("<additional-analysis folder>")
DRAWS = AW / "results" / "imp_draws"
PARTS = AW / "results" / "imp_parts"
REPS_PERM = 20
PERM_SEED = 20261125
BOOT_CHUNK = 200
COVARIATE_NUMERIC = ["age"]

ap = argparse.ArgumentParser()
ap.add_argument("--site", required=True, choices=["Samsung", "Ilsan"])
ap.add_argument("--panel", required=True, choices=["CBC", "LFT", "TFT"])
ap.add_argument("--network", required=True, choices=["V0", "V1", "V4"])
args = ap.parse_args()
TAG = f"{args.site}_{args.panel}"
RUN = f"{TAG}_{args.network}"
PARTS.mkdir(parents=True, exist_ok=True)
out_csv = PARTS / f"{RUN}_importance.csv"
gate_csv = PARTS / f"{RUN}_gates.csv"
log_path = AW / "logs" / f"71_importance_{RUN}.log"
if out_csv.exists():
    raise SystemExit(f"{out_csv} exists; remove it for a clean rerun")
log_handle = open(log_path, "w", encoding="utf-8")


def say(msg: str) -> None:
    line = f"{time.strftime('%H:%M:%S')} {msg}"
    print(line, flush=True)
    log_handle.write(line + "\n")
    log_handle.flush()


gates: list[dict] = []


def gate(name: str, value: float, tol: float, detail: str, passed: bool | None = None) -> None:
    ok = bool(np.isfinite(value) and value <= tol) if passed is None else bool(passed)
    gates.append({"run": RUN, "gate": name, "value": value, "tolerance": tol, "pass": ok, "detail": detail})
    say(f"[gate {name}] value={value:.6g} tol={tol} -> {'PASS' if ok else 'FAIL'} {detail}")
    with open(gate_csv, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(gates[0].keys()))
        w.writeheader()
        w.writerows(gates)
    if not ok:
        raise SystemExit(f"Gate {name} FAILED: {detail}")


# ---------------------------------------------------------------- locked trainer functions (verbatim)
spec = importlib.util.spec_from_file_location("locked_trainer", LOCKED / "scripts" / "fnn_trainer_base.py")
LT = importlib.util.module_from_spec(spec)
sys.modules["locked_trainer"] = LT
spec.loader.exec_module(LT)
sys.path.insert(0, str(LOCKED / "python_lib"))
import duckdb  # noqa: E402
import tensorflow as tf  # noqa: E402

if args.network in ("V0", "V1"):
    root = LOCKED
    configuration = "conventional" if args.network == "V0" else "ratio_augmented"
else:
    if args.panel == "CBC":
        raise SystemExit("V4 exists for LFT and TFT only")
    root = AW / "roots" / f"REPSEL_{args.panel}_RAWLOG"
    configuration = "ratio_augmented"
model_dir = root / "models" / "fnn" / TAG / configuration
paired = root / "derived" / "modeling" / f"{TAG}_paired.parquet"
pred_path = root / "outputs" / "predictions" / "fnn" / f"{TAG}_{configuration}_predictions.parquet"
for p in (model_dir / "model.keras", model_dir / "preprocessor.json", paired, pred_path):
    if not p.exists():
        raise SystemExit(f"missing {p}")
say(f"run {RUN}: root={root} configuration={configuration}")

pj = json.loads((model_dir / "preprocessor.json").read_text(encoding="utf-8"))
prep = LT.FittedPreprocessor(
    numeric=[LT.NumericTransform(**{k: t[k] for k in ("name", "impute", "centre", "scale", "scale_source",
                                                       "finite_training_controls")})
             for t in pj["numeric_transforms"]],
    dropped_numeric=pj["dropped_numeric"],
    categorical_columns=list(pj["categorical_columns"]),
    categorical_vocabularies=pj["categorical_vocabularies"],
    output_feature_names=list(pj["output_feature_names"]),
    clip=float(pj["scaled_clip"]),
    training_control_rows=int(pj["training_control_rows"]),
    numeric_candidates=list(pj["numeric_candidates"]),
)
numeric_names = [t.name for t in prep.numeric]
feature_names = prep.output_feature_names
assert prep.output_dimension == len(feature_names) == int(pj["output_dimension"])

con = duckdb.connect()
q = lambda s: "'" + str(s).replace("'", "''") + "'"
cols = ["pair_id", "record_id", "label", *numeric_names, *prep.categorical_columns]
res = con.execute(
    f"SELECT {', '.join(LT.quote_identifier(c) for c in cols)} FROM read_parquet({q(paired.as_posix())}) "
    f"WHERE site={q(args.site)} AND panel={q(args.panel)} AND split='test' "
    f"ORDER BY CAST(pair_id AS VARCHAR), CAST(record_id AS VARCHAR)"
).fetchnumpy()
record_ids = np.asarray([str(v) for v in LT.masked_to_object(res["record_id"])], dtype=object)
pair_ids = np.asarray([str(v) for v in LT.masked_to_object(res["pair_id"])], dtype=object)
label = LT.masked_to_float(res["label"]).astype(np.int8)
n = label.shape[0]
block = np.cumsum(np.r_[True, pair_ids[1:] != pair_ids[:-1]]) - 1
n_blocks = int(block.max()) + 1
assert np.all(np.bincount(block, minlength=n_blocks) == 4), "blocks are not 4 records"
raw = LT.RawPartition(record_ids, label, {c: LT.masked_to_float(res[c]) for c in numeric_names},
                      {c: LT.masked_to_object(res[c]) for c in prep.categorical_columns})
X = LT.transform_partition(raw, prep)
say(f"test records {n}, pair blocks {n_blocks}, encoded inputs {X.shape[1]}")

W = np.fromfile(DRAWS / f"{TAG}_W.bin", dtype="<i4")
R = W.size // n_blocks
assert R * n_blocks == W.size and R == 2000, "draw file does not match the block count"
W = W.reshape(R, n_blocks)
assert np.all(W.sum(axis=1) == n_blocks)
Wf = W.astype(np.float64)

# ---------------------------------------------------------------- metrics
pos_all = label == 1


def boot_auc(score: np.ndarray) -> tuple[float, np.ndarray]:
    """Point AUROC (unit weights) and per-draw weighted AUROC; ties count one half (port of the locked
    prepare_weighted_auc / weighted_auc_prepared)."""
    order = np.argsort(score, kind="stable")
    s = score[order]
    y = label[order]
    b = block[order]
    new = np.r_[True, s[1:] != s[:-1]]
    gid = np.cumsum(new) - 1
    gstart = np.flatnonzero(new)
    gend = np.r_[gstart[1:], n]
    pos = np.flatnonzero(y == 1)
    gs_pos = gstart[gid[pos]]
    ge_pos = gend[gid[pos]]
    neg_mask = (y == 0).astype(np.float64)

    def one(weights_blocks: np.ndarray) -> np.ndarray:
        wr = weights_blocks[:, b]
        cn0 = np.concatenate([np.zeros((wr.shape[0], 1)), np.cumsum(wr * neg_mask, axis=1)], axis=1)
        wp = wr[:, pos]
        before = cn0[:, gs_pos]
        ingroup = cn0[:, ge_pos] - before
        num = (wp * (before + 0.5 * ingroup)).sum(axis=1)
        return num / (wp.sum(axis=1) * cn0[:, -1])

    point = float(one(np.ones((1, n_blocks)))[0])
    draws = np.empty(R)
    for i in range(0, R, BOOT_CHUNK):
        draws[i:i + BOOT_CHUNK] = one(Wf[i:i + BOOT_CHUNK])
    return point, draws


def sens_spec(score: np.ndarray, threshold: float) -> tuple[float, float, np.ndarray, np.ndarray]:
    flagged = score > threshold
    sim_f = np.bincount(block[pos_all & flagged], minlength=n_blocks).astype(np.float64)
    sim = np.bincount(block[pos_all], minlength=n_blocks).astype(np.float64)
    au_u = np.bincount(block[~pos_all & ~flagged], minlength=n_blocks).astype(np.float64)
    au = np.bincount(block[~pos_all], minlength=n_blocks).astype(np.float64)
    sens_d = (Wf @ sim_f) / (Wf @ sim)
    spec_d = (Wf @ au_u) / (Wf @ au)
    return float(sim_f.sum() / sim.sum()), float(au_u.sum() / au.sum()), sens_d, spec_d


def ci6(x: np.ndarray) -> tuple[float, float]:
    """Type-6 percentile interval (R quantile type 6)."""
    xs = np.sort(x)
    m = xs.size
    out = []
    for p in (0.025, 0.975):
        h = (m + 1) * p
        lo = int(np.floor(h))
        if lo < 1:
            out.append(xs[0])
        elif lo >= m:
            out.append(xs[-1])
        else:
            out.append(xs[lo - 1] + (h - lo) * (xs[lo] - xs[lo - 1]))
    return float(out[0]), float(out[1])


# ---------------------------------------------------------------- stored predictions and gates
pcols = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({q(pred_path.as_posix())})").fetchall()]
stored = con.execute(
    f"SELECT CAST(record_id AS VARCHAR) AS record_id, split, CAST(label AS INTEGER) AS label, "
    f"CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS threshold "
    f"FROM read_parquet({q(pred_path.as_posix())})"
).fetchnumpy()
st_split = np.asarray([str(v) for v in stored["split"]])
st_ids = np.asarray([str(v) for v in stored["record_id"]], dtype=object)
thr_values = np.unique(np.asarray(stored["threshold"], dtype=np.float64))
assert thr_values.size == 1, "more than one stored threshold"
THR = float(thr_values[0])
# the stored threshold must equal the locked selection rule applied to the stored validation scores
val_controls = np.sort(np.asarray(stored["score"], dtype=np.float64)[(st_split == "validation")
                                                                     & (np.asarray(stored["label"]) == 0)])
rule_thr = val_controls[max(1, int(np.ceil(0.99 * val_controls.size))) - 1]
gate("G1a", abs(rule_thr - THR), 0.0, "stored threshold equals the validation rule (ceil(0.99 n)-th non-swapped score)")
test_lookup = {rid: sc for rid, sc, sp in zip(st_ids, np.asarray(stored["score"], dtype=np.float64), st_split)
               if sp == "test"}
assert len(test_lookup) == n and all(r in test_lookup for r in record_ids), "stored test records differ"
stored_score = np.asarray([test_lookup[r] for r in record_ids], dtype=np.float64)

model = tf.keras.models.load_model(model_dir / "model.keras", compile=False)


def predict(matrix: np.ndarray) -> np.ndarray:
    return np.asarray(model.predict(matrix, batch_size=65536, verbose=0), dtype=np.float64).reshape(-1)


base_score = predict(X)
gate("G1b", float(np.max(np.abs(base_score - stored_score))), 1e-6,
     "predictions from the stored network equal the stored predictions")
gate("G1c", float(np.sum((base_score > THR) != (stored_score > THR))), 0.0,
     "flags at the stored threshold identical to the stored predictions")

if args.network in ("V0", "V1"):
    ref = con.execute(
        f"SELECT replicate, auroc FROM read_csv_auto({q((LOCKED / 'outputs' / 'evaluation' / 'bootstrap_auroc_site_panel.csv').as_posix())}) "
        f"WHERE site={q(args.site)} AND panel={q(args.panel)} AND detector='fnn' AND configuration={q(configuration)} "
        f"ORDER BY replicate").fetchnumpy()
    assert np.array_equal(np.asarray(ref["replicate"]), np.arange(1, R + 1))
    _, d_stored = boot_auc(stored_score)
    gate("G0", float(np.max(np.abs(d_stored - np.asarray(ref["auroc"], dtype=np.float64)))), 1e-12,
         "per-draw AUROC of the stored predictions equals the locked bootstrap file (2,000 draws)")
else:
    ref = con.execute(
        f"SELECT auroc, sensitivity, specificity FROM read_csv_auto({q((AW / 'results' / 'repsel_nn_auroc.csv').as_posix())}) "
        f"WHERE variant='V4' AND site={q(args.site)} AND panel={q(args.panel)} AND seed=20260822").fetchall()
    assert len(ref) == 1, f"expected one V4 reference row, found {len(ref)}"
    p_stored, _ = boot_auc(stored_score)
    gate("G0-V4", abs(p_stored - float(ref[0][0])), 1e-12, "point AUROC of the stored predictions equals repsel_nn_auroc.csv")

# From here on the baseline is the recomputed prediction (identical flags, |difference| <= 1e-6).
base_auc, base_auc_d = boot_auc(base_score)
base_sens, base_spec, base_sens_d, base_spec_d = sens_spec(base_score, THR)
say(f"baseline AUROC {base_auc:.6f}, sensitivity {base_sens:.4f}, specificity {base_spec:.4f}, threshold {THR:.6f}")

# ---------------------------------------------------------------- inputs and groups
col_of = {name: j for j, name in enumerate(feature_names)}


def cat_cols(column: str) -> list[int]:
    return [j for j, name in enumerate(feature_names) if name.startswith(f"cat__{column}==")]


raw_inputs = [c for c in numeric_names if c.startswith("conv__")]
second_inputs = [c for c in numeric_names if c.startswith("ratio_conv__")]  # ratio changes (V1) or log changes (V4)
assert set(numeric_names) == set(COVARIATE_NUMERIC) | set(raw_inputs) | set(second_inputs)
second_label = {"V0": None, "V1": "ratio changes", "V4": "log changes"}[args.network]


def analytes_of(name: str) -> list[str]:
    if name.startswith("conv__"):
        return [name[len("conv__"):]]
    body = name[len("ratio_conv__"):]
    if body.startswith("ln_"):
        return [body[len("ln_"):]]
    assert body.startswith("lr__"), name
    return body[len("lr__"):].split("__")


items: list[tuple[str, str, list[int]]] = []  # (kind, name, encoded columns)
for c in numeric_names:
    items.append(("single", c, [col_of[c]]))
for c in prep.categorical_columns:
    items.append(("single", c, cat_cols(c)))
items.append(("group", "all raw differences", [col_of[c] for c in raw_inputs]))
if second_inputs:
    items.append(("group", f"all {second_label}", [col_of[c] for c in second_inputs]))
cov_cols = [col_of[c] for c in COVARIATE_NUMERIC] + [j for c in prep.categorical_columns for j in cat_cols(c)]
items.append(("group", "all covariates", cov_cols))
if args.panel != "CBC" and second_inputs:
    analytes = sorted({a for c in raw_inputs for a in analytes_of(c)})
    for a in analytes:
        sec = [c for c in second_inputs if a in analytes_of(c)]
        if args.network == "V1" and sec:
            items.append(("group", f"ratio changes with {a}", [col_of[c] for c in sec]))
        allc = [c for c in raw_inputs + second_inputs if a in analytes_of(c)]
        items.append(("group", f"all inputs with {a}", [col_of[c] for c in allc]))
say(f"{len(items)} inputs and groups, {REPS_PERM} permutations each")

perms = [np.random.default_rng(PERM_SEED + k).permutation(n) for k in range(REPS_PERM)]

rows = []
t0 = time.time()
for idx, (kind, name, columns) in enumerate(items, start=1):
    auc_p = np.empty(REPS_PERM)
    sens_p = np.empty(REPS_PERM)
    spec_p = np.empty(REPS_PERM)
    auc_d = np.zeros(R)
    sens_d = np.zeros(R)
    for k, perm in enumerate(perms):
        Xp = X.copy()
        Xp[:, columns] = X[np.ix_(perm, columns)]
        sc = predict(Xp)
        a, ad = boot_auc(sc)
        se, sp, sed, _ = sens_spec(sc, THR)
        auc_p[k], sens_p[k], spec_p[k] = a, se, sp
        auc_d += ad
        sens_d += sed
    imp_auc_d = base_auc_d - auc_d / REPS_PERM
    imp_sens_d = base_sens_d - sens_d / REPS_PERM
    lo_a, hi_a = ci6(imp_auc_d)
    lo_s, hi_s = ci6(imp_sens_d)
    rows.append({
        "network": args.network, "site": args.site, "panel": args.panel, "kind": kind, "input": name,
        "encoded_columns": len(columns), "permutations": REPS_PERM,
        "baseline_auroc": base_auc, "importance_auroc": base_auc - auc_p.mean(),
        "importance_auroc_ci_lower": lo_a, "importance_auroc_ci_upper": hi_a,
        "importance_auroc_sd_permutations": auc_p.std(ddof=1),
        "baseline_sensitivity": base_sens, "importance_sensitivity": base_sens - sens_p.mean(),
        "importance_sensitivity_ci_lower": lo_s, "importance_sensitivity_ci_upper": hi_s,
        "baseline_specificity": base_spec, "permuted_specificity_mean": spec_p.mean(),
        "threshold": THR, "test_records": n,
    })
    say(f"[{idx}/{len(items)}] {name}: dAUROC {rows[-1]['importance_auroc']:.4f} "
        f"({lo_a:.4f} to {hi_a:.4f}), dSens {rows[-1]['importance_sensitivity']:.4f}; "
        f"{time.time() - t0:.0f}s elapsed")

with open(out_csv, "w", encoding="utf-8", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
say(f"wrote {out_csv} ({len(rows)} rows) in {time.time() - t0:.0f}s")
log_handle.close()
