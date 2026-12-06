"""Part B: simulated records detected only with ratio changes (descriptive).

Specification: ../README.md, analysis A9 (set before the analysis was run).
For LFT (primary) and TFT (secondary) at each hospital, simulated test records are classified by whether
the conventional (V0) and the ratio-augmented (V1) network flagged them at their stored thresholds, and
each class is described by the largest absolute standardized raw difference and the largest absolute
standardized log change across the panel's analytes (standardization by the median and 1.4826 x MAD of
non-swapped training records, IQR/1.349 fallback, as in the rule-based check).
Gates: G2a (largest standardized raw difference equals the stored rule-based conventional score),
G2b (rule on log changes reproduces the published V2 sensitivity). A failed gate stops the run.
Reads the locked workspace and the shadow roots READ-ONLY; writes only additional_analyses/results/imp_*.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np

LOCKED = Path("<analysis root>")
AW = Path("<additional-analysis folder>")
RES = AW / "results"
sys.path.insert(0, str(LOCKED / "python_lib"))
import duckdb  # noqa: E402

out_classes = RES / "imp_detected_classes.csv"
out_analytes = RES / "imp_detected_largest_log_change.csv"
out_gates = RES / "imp_detected_gates.csv"
for p in (out_classes, out_analytes):
    if p.exists():
        raise SystemExit(f"{p} exists; remove it for a clean rerun")
con = duckdb.connect()
q = lambda s: "'" + str(s).replace("'", "''") + "'"
gates = []


def gate(name, tag, value, tol, detail):
    ok = bool(np.isfinite(value) and value <= tol)
    gates.append({"gate": name, "stratum": tag, "value": value, "tolerance": tol, "pass": ok, "detail": detail})
    print(f"[gate {name}] {tag}: value={value:.6g} tol={tol} -> {'PASS' if ok else 'FAIL'} {detail}", flush=True)
    with open(out_gates, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(gates[0].keys()))
        w.writeheader()
        w.writerows(gates)
    if not ok:
        raise SystemExit(f"Gate {name} FAILED for {tag}")


def robust_scales(X0: np.ndarray):
    """Port of the locked fit_robust_rule_scales (median; 1.4826 x MAD; IQR type 7 / 1.349 fallback)."""
    centres = np.median(X0, axis=0)
    mad = 1.4826 * np.median(np.abs(X0 - centres), axis=0)
    q25, q75 = np.quantile(X0, [0.25, 0.75], axis=0, method="linear")
    iqr = (q75 - q25) / 1.349
    use_iqr = ~np.isfinite(mad) | (mad <= 0)
    scales = np.where(use_iqr, iqr, mad)
    assert np.all(np.isfinite(scales) & (scales > 0)), "zero or non-finite robust scale"
    return centres, scales


def quartiles(x: np.ndarray):
    if x.size == 0:
        return (np.nan, np.nan, np.nan)
    return tuple(float(v) for v in np.quantile(x, [0.5, 0.25, 0.75], method="linear"))


def stored(detector: str, tag: str, configuration: str):
    p = LOCKED / "outputs" / "predictions" / detector / f"{tag}_{configuration}_predictions.parquet"
    r = con.execute(
        f"SELECT CAST(record_id AS VARCHAR) AS record_id, CAST(score AS DOUBLE) AS score, "
        f"CAST(threshold AS DOUBLE) AS threshold FROM read_parquet({q(p.as_posix())}) WHERE split='test'"
    ).fetchnumpy()
    thr = np.unique(np.asarray(r["threshold"], dtype=np.float64))
    assert thr.size == 1
    return {str(k): float(v) for k, v in zip(r["record_id"], r["score"])}, float(thr[0])


published_rule = {(r[0], r[1], r[2]): (float(r[3]), float(r[4])) for r in con.execute(
    f"SELECT variant, site, panel, sensitivity, threshold FROM read_csv_auto({q((RES / 'repsel_rule_auroc.csv').as_posix())}) "
    f"WHERE variant IN ('V0','V2')").fetchall()}

class_rows, analyte_rows = [], []
for panel in ("LFT", "TFT"):
    for site in ("Samsung", "Ilsan"):
        tag = f"{site}_{panel}"
        paired = AW / "roots" / f"REPSEL_{panel}_RAWLOG" / "derived" / "modeling" / f"{tag}_paired.parquet"
        names = [r[0] for r in con.execute(f"DESCRIBE SELECT * FROM read_parquet({q(paired.as_posix())})").fetchall()]
        raw_cols = sorted(c for c in names if c.startswith("conv__"))
        log_cols = sorted(c for c in names if c.startswith("ratio_conv__ln_"))
        analytes = [c[len("conv__"):] for c in raw_cols]
        assert [c[len("ratio_conv__ln_"):] for c in log_cols] == analytes, "raw and log columns do not match"
        d = con.execute(
            f"SELECT CAST(record_id AS VARCHAR) AS record_id, split, CAST(label AS INTEGER) AS label, "
            f"{', '.join(raw_cols + log_cols)} FROM read_parquet({q(paired.as_posix())}) "
            f"WHERE site={q(site)} AND panel={q(panel)} ORDER BY CAST(record_id AS VARCHAR)").fetchnumpy()
        split = np.asarray([str(v) for v in d["split"]])
        label = np.asarray(d["label"], dtype=np.int64)
        ids = np.asarray([str(v) for v in d["record_id"]], dtype=object)
        Xraw = np.column_stack([np.asarray(d[c], dtype=np.float64) for c in raw_cols])
        Xlog = np.column_stack([np.asarray(d[c], dtype=np.float64) for c in log_cols])
        assert np.all(np.isfinite(Xraw)) and np.all(np.isfinite(Xlog)), "non-finite deltas"
        tc = (split == "train") & (label == 0)
        c_raw, s_raw = robust_scales(Xraw[tc])
        c_log, s_log = robust_scales(Xlog[tc])
        Zraw = np.abs((Xraw - c_raw) / s_raw)
        Zlog = np.abs((Xlog - c_log) / s_log)
        max_raw, max_log = Zraw.max(axis=1), Zlog.max(axis=1)
        top_log = Zlog.argmax(axis=1)

        te = split == "test"
        rule_v0, _ = stored("rule", tag, "conventional")
        gate("G2a", tag, float(np.max(np.abs(max_raw[te] - np.asarray([rule_v0[r] for r in ids[te]])))), 1e-9,
             "largest standardized raw difference equals the stored rule-based conventional score")
        vc = np.sort(max_log[(split == "validation") & (label == 0)])
        thr_log = vc[max(1, int(np.ceil(0.99 * vc.size))) - 1]
        sens_log = float(np.mean(max_log[te & (label == 1)] > thr_log))
        gate("G2b", tag, abs(sens_log - published_rule[("V2", site, panel)][0]), 1e-12,
             "rule on log changes reproduces the published V2 sensitivity")

        s0, t0 = stored("fnn", tag, "conventional")
        s1, t1 = stored("fnn", tag, "ratio_augmented")
        f0 = np.asarray([s0[r] > t0 for r in ids[te]])
        f1 = np.asarray([s1[r] > t1 for r in ids[te]])
        lab = label[te]
        mr, ml, tl = max_raw[te], max_log[te], top_log[te]
        sim = lab == 1
        classes = [
            ("simulated: flagged by both networks", sim & f0 & f1),
            ("simulated: flagged with ratio changes only", sim & ~f0 & f1),
            ("simulated: flagged with conventional inputs only", sim & f0 & ~f1),
            ("simulated: flagged by neither network", sim & ~f0 & ~f1),
            ("simulated: all", sim),
            ("non-swapped: all", ~sim),
        ]
        for name, m in classes:
            k = int(m.sum())
            a = quartiles(mr[m])
            b = quartiles(ml[m])
            class_rows.append({
                "site": site, "panel": panel, "class": name, "records": k,
                "share_of_simulated": (k / int(sim.sum())) if name.startswith("simulated") else np.nan,
                "max_abs_z_raw_median": a[0], "max_abs_z_raw_q1": a[1], "max_abs_z_raw_q3": a[2],
                "max_abs_z_log_median": b[0], "max_abs_z_log_q1": b[1], "max_abs_z_log_q3": b[2],
                "share_log_exceeds_raw": float(np.mean(ml[m] > mr[m])) if k else np.nan,
                "median_ratio_log_to_raw": float(np.median(ml[m] / mr[m])) if k else np.nan,
                "rule_raw_threshold": published_rule[("V0", site, panel)][1], "rule_log_threshold": float(thr_log),
                "share_above_rule_raw_threshold": float(np.mean(mr[m] > published_rule[("V0", site, panel)][1])) if k else np.nan,
                "share_above_rule_log_threshold": float(np.mean(ml[m] > thr_log)) if k else np.nan,
            })
            for j, an in enumerate(analytes):
                analyte_rows.append({"site": site, "panel": panel, "class": name, "analyte": an,
                                     "records_with_largest_log_change": int(np.sum(tl[m] == j)),
                                     "share": float(np.mean(tl[m] == j)) if k else np.nan})
        print(f"{tag}: simulated {int(sim.sum())}; both {int((sim & f0 & f1).sum())}, ratio only "
              f"{int((sim & ~f0 & f1).sum())}, conventional only {int((sim & f0 & ~f1).sum())}, neither "
              f"{int((sim & ~f0 & ~f1).sum())}", flush=True)

for path, rows in ((out_classes, class_rows), (out_analytes, analyte_rows)):
    with open(path, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print("wrote", path, len(rows))
