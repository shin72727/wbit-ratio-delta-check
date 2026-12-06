"""CBC without the red-cell indices. Stage 4: evaluation of both detectors.

Specification: ../README.md, analysis A10 (set before the analysis was run).
    python 84_cbcx_evaluate.py --site Samsung
Arms: A raw differences of the 11 non-index analytes; B all 14 raw differences (locked conventional);
C = A + 10 ICC ratios among the 11; D = A + log changes; C3 = A + HCT/RBC, HB/RBC, HB/HCT;
CD = A + log changes + the 10 ratios; E = locked ratio-augmented; R_k = A + random 10 ratios.
Gates (a failed gate stops the run before results are written): G0/G4 locked values of arms B and E
reproduced (per-record rule scores, thresholds, AUROC, sensitivity, specificity, per-draw AUROC);
G3 the retrained 14-input roots reproduce the stored network predictions and flags.
Reads the locked workspace, roots_seed and roots_cbcx READ-ONLY; writes results/cbcx_parts/<site>_*.
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np

LOCKED = Path("<analysis root>")
AW = Path("<additional-analysis folder>")
RES = AW / "results"
ROOTS = AW / "roots_cbcx"
PARTS = RES / "cbcx_parts"
sys.path.insert(0, str(LOCKED / "python_lib"))
import duckdb  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--site", required=True, choices=["Samsung", "Ilsan"])
args = ap.parse_args()
SITE, PANEL = args.site, "CBC"
TAG = f"{SITE}_{PANEL}"
PARTS.mkdir(parents=True, exist_ok=True)
if (PARTS / f"{SITE}_arm_metrics.csv").exists():
    raise SystemExit("part files exist; remove results/cbcx_parts for a clean rerun")
ALL = [f"a{i:02d}" for i in range(1, 15)]
NONIDX = [a for a in ALL if a not in ("a11", "a12", "a13")]
IDX3 = ["lr__a02__a14", "lr__a01__a14", "lr__a01__a02"]
SEEDS = (20260822, 1001, 2002, 3003, 4004, 5005)
BOOT_CHUNK = 200
t0 = time.time()
con = duckdb.connect()
q = lambda s: "'" + str(s).replace("'", "''") + "'"


def say(m):
    print(f"{time.strftime('%H:%M:%S')} {m}", flush=True)


gates: list[dict] = []


def gate(name, value, tol, detail):
    ok = bool(np.isfinite(value) and value <= tol)
    gates.append({"site": SITE, "gate": name, "value": value, "tolerance": tol, "pass": ok, "detail": detail})
    say(f"[gate {name}] value={value:.6g} tol={tol} -> {'PASS' if ok else 'FAIL'} {detail}")
    with open(PARTS / f"{SITE}_gates.csv", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(gates[0].keys()))
        w.writeheader()
        w.writerows(gates)
    if not ok:
        raise SystemExit(f"Gate {name} FAILED: {detail}")


# ------------------------------------------------------------------ data
rk = sorted((r for r in csv.DictReader(open(RES / "cbcx_ratio_ranking.csv", encoding="utf-8")) if r["site"] == SITE),
            key=lambda r: int(r["rank11"]))
FIDS = [r["feature_id"] for r in rk]
ICC = {r["feature_id"]: float(r["icc"]) for r in rk}
ICC10 = FIDS[:10]
RAND = {int(r["k"]): r["feature_ids"].split(";") for r in csv.DictReader(open(RES / "cbcx_random_sets.csv", encoding="utf-8"))
        if r["site"] == SITE}
assert len(RAND) == 200
LOG_OK = [r["analyte_id"] for r in csv.DictReader(open(RES / "cbcx_analyte_eligibility.csv", encoding="utf-8"))
          if r["site"] == SITE and r["log_change_eligible"] == "True"]
locked_sel = [r["feature_id"] for r in sorted(csv.DictReader(open(
    LOCKED / "outputs" / "feature_rankings" / f"{TAG}_selected.csv", encoding="utf-8")), key=lambda r: int(r["selected_order"]))]
fpath = (AW / "features" / "cbcx" / f"{TAG}_features.parquet").as_posix()
paired = (LOCKED / "derived" / "modeling" / f"{TAG}_paired.parquet").as_posix()
COLS = ([f"conv__{a}" for a in ALL] + [f"ln__{a}" for a in LOG_OK] + [f"ratio__{f}" for f in FIDS]
        + [f"sel__{f}" for f in locked_sel])
sel_sql = ",".join([f"f.conv__{a}" for a in ALL] + [f"f.ln__{a}" for a in LOG_OK] + [f"f.ratio__{f}" for f in FIDS]
                   + [f"p.ratio_conv__{f} AS sel__{f}" for f in locked_sel])
d = con.execute(
    f"SELECT CAST(f.record_id AS VARCHAR) AS record_id, CAST(f.pair_id AS VARCHAR) AS pair_id, f.split AS split, "
    f"f.label AS label, {sel_sql} FROM read_parquet({q(fpath)}) f JOIN read_parquet({q(paired)}) p USING(record_id) "
    f"ORDER BY CAST(f.pair_id AS VARCHAR), CAST(f.record_id AS VARCHAR)").fetchnumpy()
split = np.asarray([str(v) for v in d["split"]])
label_all = np.asarray(d["label"], dtype=np.int64)
ids_all = np.asarray([str(v) for v in d["record_id"]], dtype=object)
pair_all = np.asarray([str(v) for v in d["pair_id"]], dtype=object)
Xall = np.column_stack([np.asarray(d[c], dtype=np.float64) for c in COLS])
assert np.all(np.isfinite(Xall))
cix = {c: j for j, c in enumerate(COLS)}
tc = (split == "train") & (label_all == 0)
vc = (split == "validation") & (label_all == 0)
te = split == "test"
ids = ids_all[te]
label = label_all[te]
pos = label == 1
n = int(te.sum())
pid = pair_all[te]
block = np.cumsum(np.r_[True, pid[1:] != pid[:-1]]) - 1
n_blocks = int(block.max()) + 1
assert np.all(np.bincount(block, minlength=n_blocks) == 4)
W = np.fromfile(RES / "imp_draws" / f"{TAG}_W.bin", dtype="<i4")
R = W.size // n_blocks
assert R == 2000 and R * n_blocks == W.size
Wf = W.reshape(R, n_blocks).astype(np.float64)
say(f"{TAG}: {n} test records, {n_blocks} pair blocks, {int(tc.sum())} non-swapped training records")


# ------------------------------------------------------------------ metrics (ports validated by the gates below)
def boot_auc(score, draws=True):
    order = np.argsort(score, kind="stable")
    s, y, b = score[order], label[order], block[order]
    new = np.r_[True, s[1:] != s[:-1]]
    gid = np.cumsum(new) - 1
    gstart = np.flatnonzero(new)
    gend = np.r_[gstart[1:], n]
    p = np.flatnonzero(y == 1)
    gs, ge = gstart[gid[p]], gend[gid[p]]
    neg = (y == 0).astype(np.float64)

    def one(wb):
        wr = wb[:, b]
        cn0 = np.concatenate([np.zeros((wr.shape[0], 1)), np.cumsum(wr * neg, axis=1)], axis=1)
        wp = wr[:, p]
        before = cn0[:, gs]
        return (wp * (before + 0.5 * (cn0[:, ge] - before))).sum(axis=1) / (wp.sum(axis=1) * cn0[:, -1])

    point = float(one(np.ones((1, n_blocks)))[0])
    if not draws:
        return point, None
    out = np.empty(R)
    for i in range(0, R, BOOT_CHUNK):
        out[i:i + BOOT_CHUNK] = one(Wf[i:i + BOOT_CHUNK])
    return point, out


SIM = np.bincount(block[pos], minlength=n_blocks).astype(np.float64)
AUT = np.bincount(block[~pos], minlength=n_blocks).astype(np.float64)
WSIM, WAUT = Wf @ SIM, Wf @ AUT


def sens_spec(flag):
    sf = np.bincount(block[pos & flag], minlength=n_blocks).astype(np.float64)
    au = np.bincount(block[~pos & ~flag], minlength=n_blocks).astype(np.float64)
    return float(sf.sum() / SIM.sum()), float(au.sum() / AUT.sum()), (Wf @ sf) / WSIM, (Wf @ au) / WAUT


def q6(x, probs):
    xs = np.sort(np.asarray(x, dtype=np.float64))
    m = xs.size
    out = []
    for p in probs:
        h = (m + 1) * p
        lo = int(np.floor(h))
        out.append(xs[0] if lo < 1 else xs[-1] if lo >= m else xs[lo - 1] + (h - lo) * (xs[lo] - xs[lo - 1]))
    return [float(v) for v in out]


def val_threshold(control_scores):
    o = np.sort(control_scores)
    return float(o[max(1, int(np.ceil(0.99 * o.size))) - 1])


def avg_rank(x):
    o = np.argsort(x, kind="stable")
    xs = x[o]
    new = np.r_[True, xs[1:] != xs[:-1]]
    st = np.flatnonzero(new)
    en = np.r_[st[1:], xs.size]
    r = np.empty(xs.size)
    r[o] = np.repeat((st + en - 1) / 2.0 + 1.0, en - st)
    return r


# ------------------------------------------------------------------ rule-based check
centres = np.median(Xall[tc], axis=0)
mad = 1.4826 * np.median(np.abs(Xall[tc] - centres), axis=0)
q25, q75 = np.quantile(Xall[tc], [0.25, 0.75], axis=0, method="linear")
iqr = (q75 - q25) / 1.349
use_iqr = ~np.isfinite(mad) | (mad <= 0)
scales = np.where(use_iqr, iqr, mad)
assert np.all(np.isfinite(scales) & (scales > 0))
Z = np.abs((Xall - centres) / scales)
raw11 = [f"conv__{a}" for a in NONIDX]
rat = lambda fs: [f"ratio__{f}" for f in fs]
ln = [f"ln__{a}" for a in LOG_OK]
ARM_COLS = {
    "A": raw11, "B": [f"conv__{a}" for a in ALL], "C": raw11 + rat(ICC10), "D": raw11 + ln,
    "C3": raw11 + rat(IDX3), "CD": raw11 + ln + rat(ICC10),
    "E": [f"conv__{a}" for a in ALL] + [f"sel__{f}" for f in locked_sel],
}
for k in range(1, 201):
    ARM_COLS[f"R{k:03d}"] = raw11 + rat(RAND[k])
store = {}  # (detector, arm, seed) -> dict(score, thr, flag, auc, auc_d, sens, spec, sens_d, spec_d, inputs)


def register(det, arm, seed, score_test, thr, n_inputs, draws=True):
    a, ad = boot_auc(score_test, draws)
    flag = score_test > thr
    se, sp, sed, spd = sens_spec(flag)
    store[(det, arm, seed)] = dict(score=score_test, thr=thr, flag=flag, auc=a, auc_d=ad, sens=se, spec=sp,
                                   sens_d=sed, spec_d=spd, inputs=n_inputs)


def stored_pred(path):
    r = con.execute(f"SELECT CAST(record_id AS VARCHAR) AS record_id, split, CAST(label AS INTEGER) AS label, "
                    f"CAST(score AS DOUBLE) AS score, CAST(threshold AS DOUBLE) AS threshold FROM read_parquet({q(Path(path).as_posix())})"
                    ).fetchnumpy()
    sp = np.asarray([str(v) for v in r["split"]])
    sc = np.asarray(r["score"], dtype=np.float64)
    rid = np.asarray([str(v) for v in r["record_id"]], dtype=object)
    thr = np.unique(np.asarray(r["threshold"], dtype=np.float64))
    assert thr.size == 1 and set(sp) == {"validation", "test"}
    look = dict(zip(rid, sc))
    assert len(look) == rid.size
    vcs = sc[(sp == "validation") & (np.asarray(r["label"]) == 0)]
    return look, float(thr[0]), vcs


metrics_ref = {(r["detector"], r["configuration"]): r for r in csv.DictReader(open(
    LOCKED / "outputs" / "evaluation" / "test_metrics.csv", encoding="utf-8")) if r["site"] == SITE and r["panel"] == PANEL}


def locked_draws(det, cf):
    r = con.execute(
        f"SELECT replicate, auroc FROM read_csv_auto({q((LOCKED / 'outputs' / 'evaluation' / 'bootstrap_auroc_site_panel.csv').as_posix())}) "
        f"WHERE site={q(SITE)} AND panel={q(PANEL)} AND detector={q(det)} AND configuration={q(cf)} ORDER BY replicate").fetchnumpy()
    assert np.array_equal(np.asarray(r["replicate"]), np.arange(1, R + 1))
    return np.asarray(r["auroc"], dtype=np.float64)


def gate_locked(det, arm, cf):
    s = store[(det, arm, 20260822)]
    ref = metrics_ref[(det, cf)]
    gate(f"G4_{det}_{arm}_auroc", abs(s["auc"] - float(ref["auroc"])), 1e-12, f"AUROC equals locked test_metrics ({cf})")
    gate(f"G4_{det}_{arm}_sens_spec", max(abs(s["sens"] - float(ref["sensitivity"])), abs(s["spec"] - float(ref["specificity"]))),
         1e-12, "sensitivity and specificity equal locked test_metrics")
    gate(f"G4_{det}_{arm}_threshold", abs(s["thr"] - float(ref["threshold"])), 1e-9, "threshold equals locked test_metrics")
    gate(f"G0_{det}_{arm}_draws", float(np.max(np.abs(s["auc_d"] - locked_draws(det, cf)))), 1e-12,
         "per-draw AUROC equals the locked bootstrap file (2,000 draws)")


say("rule-based check")
for arm, cols in ARM_COLS.items():
    j = [cix[c] for c in cols]
    sc = Z[:, j].max(axis=1)
    register("rule", arm, 20260822, sc[te], val_threshold(sc[vc]), len(cols))
    if arm in ("B", "E"):
        cf = "conventional" if arm == "B" else "ratio_augmented"
        look, thr, _ = stored_pred(LOCKED / "outputs" / "predictions" / "rule" / f"{TAG}_{cf}_predictions.parquet")
        keep = (split == "test") | (split == "validation")
        gate(f"G4_rule_{arm}_scores", float(np.max(np.abs(sc[keep] - np.asarray([look[r] for r in ids_all[keep]])))), 1e-9,
             f"per-record rule scores equal the stored locked predictions ({cf})")
        gate_locked("rule", arm, cf)
say(f"rule-based arms done ({time.time() - t0:.0f}s)")

# ------------------------------------------------------------------ neural network
NN_SRC = {"A": ("CBCX_ICC10", "conventional"), "C": ("CBCX_ICC10", "ratio_augmented"), "D": ("CBCX_LOG", "ratio_augmented"),
          "C3": ("CBCX_IDX3", "ratio_augmented"), "CD": ("CBCX_LOGICC", "ratio_augmented")}
exp_n = {}
for r in csv.DictReader(open(ROOTS / "expected_predictors.csv", encoding="utf-8")):
    if r["site"] == SITE:
        exp_n[(r["root_name"], r["configuration"])] = len(r["predictors"].split(";")) - 1  # without age


def nn_path(arm, seed):
    if arm in ("B", "E"):
        cf = "conventional" if arm == "B" else "ratio_augmented"
        root = LOCKED if seed == 20260822 else AW / "roots_seed" / f"A6_SEED_S{seed}"
        n_in = 14 if arm == "B" else 24
    elif arm.startswith("R"):
        root, cf = ROOTS / f"CBCX_RAND{int(arm[1:]):02d}", "ratio_augmented"
        n_in = exp_n[(root.name, cf)]
    else:
        base, cf = NN_SRC[arm]
        root = ROOTS / (base if seed == 20260822 else f"{base}_S{seed}")
        n_in = exp_n[(base, cf)]
    if root != LOCKED:
        c = json.loads((root / "config" / "analysis_config.json").read_text(encoding="utf-8"))
        assert int(c["seeds"]["fnn"]) == seed, (root, seed)
    return root / "outputs" / "predictions" / "fnn" / f"{TAG}_{cf}_predictions.parquet", n_in


def load_nn(arm, seed, draws):
    path, n_in = nn_path(arm, seed)
    look, thr, vcs = stored_pred(path)
    gate_thr = abs(val_threshold(vcs) - thr)
    assert gate_thr == 0.0, f"stored threshold is not the validation rule: {path}"
    assert len(look) >= n and all(r in look for r in ids)
    register("fnn", arm, seed, np.asarray([look[r] for r in ids], dtype=np.float64), thr, n_in, draws)
    return look


# specification gate G2: the trainer contract dry run (82_cbcx_check_trainer_contract.py) passed for every root and configuration
cc = [r for r in csv.DictReader(open(AW / "logs" / "82_cbcx_trainer_contract_check.csv", encoding="utf-8")) if r["site"] == SITE]
gate("G2_trainer_contract", float(sum(r["passed"] != "True" for r in cc)) + float(len(cc) == 0), 0,
     f"trainer contract dry run passed for {len(cc)} root x configuration checks at this hospital")
say("neural network")
for arm in ("B", "E"):
    look = load_nn(arm, 20260822, True)
    cf = "conventional" if arm == "B" else "ratio_augmented"
    gate_locked("fnn", arm, cf)
    rep, thr_rep, _ = stored_pred(ROOTS / "CBCX_REPRO14" / "outputs" / "predictions" / "fnn" / f"{TAG}_{cf}_predictions.parquet")
    assert set(rep) == set(look)
    keys = list(look)
    a = np.asarray([look[k] for k in keys])
    b = np.asarray([rep[k] for k in keys])
    gate(f"G3_reproduction_{arm}", float(np.max(np.abs(a - b))), 1e-6,
         f"retrained 14-input root reproduces the stored {cf} predictions")
    gate(f"G3_reproduction_{arm}_flags", float(np.sum((a > store[('fnn', arm, 20260822)]['thr']) != (b > thr_rep))), 0,
         "flags of the retrained root identical to the stored predictions")
for arm in ("A", "C", "D", "C3", "CD"):
    load_nn(arm, 20260822, True)
for k in range(1, 21):
    load_nn(f"R{k:03d}", 20260822, True)
for seed in SEEDS[1:]:
    for arm in ("A", "B", "C", "D", "C3", "CD", "E"):
        load_nn(arm, seed, False)
say(f"network arms done ({time.time() - t0:.0f}s)")

# ------------------------------------------------------------------ outputs
arm_rows = []
for (det, arm, seed), s in store.items():
    row = {"detector": det, "site": SITE, "arm": arm, "seed": seed if det == "fnn" else "", "inputs": s["inputs"],
           "auroc": s["auc"], "threshold": s["thr"], "sensitivity": s["sens"], "specificity": s["spec"]}
    if s["auc_d"] is not None:
        row["auroc_ci_lower"], row["auroc_ci_upper"] = q6(s["auc_d"], (0.025, 0.975))
        row["sensitivity_ci_lower"], row["sensitivity_ci_upper"] = q6(s["sens_d"], (0.025, 0.975))
    arm_rows.append(row)

CONTRASTS = [("B", "A", "Q1 reported indices"), ("C", "A", "Q2 ICC ratios without indices"),
             ("C", "B", "Q2 ICC ratios vs reported indices"), ("D", "A", "Q3 log changes"),
             ("C", "D", "Q3 ratios vs log changes"), ("CD", "D", "Q3 ratios beyond log changes"),
             ("C3", "A", "three index-equivalent ratios"), ("C", "C3", "other seven ratios"),
             ("C3", "B", "log-ratio form vs reported index"), ("E", "B", "primary analysis (reference)")]
con_rows, seed_rows = [], []
for det in ("fnn", "rule"):
    for x, y, what in CONTRASTS:
        sx, sy = store[(det, x, 20260822)], store[(det, y, 20260822)]
        da = sx["auc_d"] - sy["auc_d"]
        ds = sx["sens_d"] - sy["sens_d"]
        lo, hi = q6(da, (0.025, 0.975))
        slo, shi = q6(ds, (0.025, 0.975))
        row = {"detector": det, "site": SITE, "contrast": f"{x} - {y}", "question": what,
               "delta_auroc": sx["auc"] - sy["auc"], "delta_auroc_ci_lower": lo, "delta_auroc_ci_upper": hi,
               "ci_excludes_0": bool(lo > 0 or hi < 0),
               "delta_sensitivity": sx["sens"] - sy["sens"], "delta_sensitivity_ci_lower": slo, "delta_sensitivity_ci_upper": shi,
               "sensitivity_ci_excludes_0": bool(slo > 0 or shi < 0),
               "specificity_first": sx["spec"], "specificity_second": sy["spec"],
               "test_records_flag_differs": int(np.sum(sx["flag"] != sy["flag"])),
               "simulated_flag_differs": int(np.sum((sx["flag"] != sy["flag"]) & pos)),
               "simulated_flagged_first_only": int(np.sum(sx["flag"] & ~sy["flag"] & pos)),
               "simulated_flagged_second_only": int(np.sum(~sx["flag"] & sy["flag"] & pos))}
        if det == "fnn":
            dv = np.asarray([store[(det, x, s)]["auc"] - store[(det, y, s)]["auc"] for s in SEEDS])
            sv = np.asarray([store[(det, x, s)]["sens"] - store[(det, y, s)]["sens"] for s in SEEDS])
            row.update({"seeds": len(SEEDS), "seed_mean_delta_auroc": dv.mean(), "seed_sd_delta_auroc": dv.std(ddof=1),
                        "seed_min_delta_auroc": dv.min(), "seed_max_delta_auroc": dv.max(),
                        "seeds_positive": int((dv > 0).sum()), "seeds_negative": int((dv < 0).sum()),
                        "same_sign_all_seeds": bool((dv > 0).all() or (dv < 0).all()),
                        "seed_mean_delta_sensitivity": sv.mean(), "seed_min_delta_sensitivity": sv.min(),
                        "seed_max_delta_sensitivity": sv.max()})
            for s, a_, b_ in zip(SEEDS, dv, sv):
                seed_rows.append({"site": SITE, "contrast": f"{x} - {y}", "seed": s, "delta_auroc": a_, "delta_sensitivity": b_})
        row["present"] = bool(row["ci_excludes_0"] and (det == "rule" or row["same_sign_all_seeds"]))
        con_rows.append(row)
    # recovery fraction (descriptive)
    ba = store[(det, "B", 20260822)]["auc"] - store[(det, "A", 20260822)]["auc"]
    ca = store[(det, "C", 20260822)]["auc"] - store[(det, "A", 20260822)]["auc"]
    bs = store[(det, "B", 20260822)]["sens"] - store[(det, "A", 20260822)]["sens"]
    cs = store[(det, "C", 20260822)]["sens"] - store[(det, "A", 20260822)]["sens"]
    con_rows.append({"detector": det, "site": SITE, "contrast": "(C - A)/(B - A)", "question": "Q2 recovery fraction (descriptive)",
                     "delta_auroc": ca / ba if ba != 0 else float("nan"),
                     "delta_sensitivity": cs / bs if bs != 0 else float("nan")})

# selection: arm C versus the random sets
rand_rows, sel_rows = [], []
for det, K in (("fnn", 20), ("rule", 200)):
    ks = [f"R{k:03d}" for k in range(1, K + 1)]
    ra = np.asarray([store[(det, k, 20260822)]["auc"] for k in ks])
    rs = np.asarray([store[(det, k, 20260822)]["sens"] for k in ks])
    c = store[(det, "C", 20260822)]
    for k, a_, s_ in zip(ks, ra, rs):
        fs = RAND[int(k[1:])]
        rand_rows.append({"detector": det, "site": SITE, "k": int(k[1:]), "auroc": a_, "sensitivity": s_,
                          "specificity": store[(det, k, 20260822)]["spec"], "mean_icc": float(np.mean([ICC[f] for f in fs])),
                          "n_idx3": sum(f in IDX3 for f in fs), "n_overlap_icc10": sum(f in ICC10 for f in fs)})
    med_a = np.median(np.vstack([store[(det, k, 20260822)]["auc_d"] for k in ks]), axis=0)
    med_s = np.median(np.vstack([store[(det, k, 20260822)]["sens_d"] for k in ks]), axis=0)
    for metric, cv, rv, cd, md in (("auroc", c["auc"], ra, c["auc_d"], med_a), ("sensitivity", c["sens"], rs, c["sens_d"], med_s)):
        lo, hi = q6(cd - md, (0.025, 0.975))
        p5, p50, p90, p95 = q6(rv, (0.05, 0.5, 0.9, 0.95))
        sel_rows.append({"detector": det, "site": SITE, "metric": metric, "random_sets": K, "arm_C": cv,
                         "random_below_C": int((rv < cv).sum()), "random_equal_C": int((rv == cv).sum()),
                         "rank_of_C_among_C_and_random": int((rv > cv).sum()) + 1,
                         "random_p5": p5, "random_median": p50, "random_p90": p90, "random_p95": p95,
                         "random_min": float(rv.min()), "random_max": float(rv.max()),
                         "C_exceeds_p90": bool(cv > p90), "C_minus_median_random": cv - float(np.median(rv)),
                         "C_minus_median_ci_lower": lo, "C_minus_median_ci_upper": hi})
    nidx = np.asarray([sum(f in IDX3 for f in RAND[int(k[1:])]) for k in ks])
    micc = np.asarray([np.mean([ICC[f] for f in RAND[int(k[1:])]]) for k in ks])
    for nm, v in (("mean ICC", micc), ("number of index-equivalent ratios", nidx.astype(float))):
        for metric, rv in (("auroc", ra), ("sensitivity", rs)):
            rho = float(np.corrcoef(avg_rank(v), avg_rank(rv))[0, 1]) if np.unique(v).size > 1 else float("nan")
            sel_rows.append({"detector": det, "site": SITE, "metric": f"Spearman of random-set {metric} with {nm}",
                             "random_sets": K, "arm_C": rho})

# descriptive: reported index change versus the computed log-ratio change (non-swapped training records)
agree = []
for a, f, nm in (("a11", "lr__a02__a14", "MCV vs HCT/RBC"), ("a12", "lr__a01__a14", "MCH vs HB/RBC"), ("a13", "lr__a01__a02", "MCHC vs HB/HCT")):
    x, y = Xall[tc, cix[f"conv__{a}"]], Xall[tc, cix[f"ratio__{f}"]]
    agree.append({"site": SITE, "pair": nm, "records": int(tc.sum()),
                  "spearman": float(np.corrcoef(avg_rank(x), avg_rank(y))[0, 1]), "pearson": float(np.corrcoef(x, y)[0, 1])})


def write(name, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(PARTS / f"{SITE}_{name}.csv", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


write("contrasts", con_rows)
write("seed_contrasts", seed_rows)
write("random_sets", rand_rows)
write("selection", sel_rows)
write("index_agreement", agree)
write("arm_metrics", arm_rows)
np.savez_compressed(PARTS / f"{SITE}_draws.npz", **{f"{det}__{arm}__auroc": s["auc_d"] for (det, arm, seed), s in store.items()
                                                    if s["auc_d"] is not None and not arm.startswith("R")})
say(f"done: {len(gates)} gates passed, {len(arm_rows)} arm rows, {len(con_rows)} contrast rows ({time.time() - t0:.0f}s)")
