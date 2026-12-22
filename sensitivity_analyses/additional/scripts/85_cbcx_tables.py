"""CBC without the red-cell indices (A10). Stage 5: combine the per-hospital parts and write a
Markdown draft of the tables, generated from the result files so that no number is typed by hand.
Outputs: results/cbcx_arm_metrics.csv, cbcx_contrasts.csv, cbcx_seed_contrasts.csv, cbcx_random_sets_metrics.csv,
cbcx_selection.csv, cbcx_index_agreement.csv, cbcx_eval_gates.csv, cbcx_tables_draft.md.
"""
from __future__ import annotations

import csv
from pathlib import Path

RES = Path("<additional-analysis folder>/results")
PARTS = RES / "cbcx_parts"
SITES = ("Samsung", "Ilsan")
MINUS = "\u2212"


def combine(part, out):
    rows, keys = [], []
    for s in SITES:
        for r in csv.DictReader(open(PARTS / f"{s}_{part}.csv", encoding="utf-8")):
            rows.append(r)
            for k in r:
                if k not in keys:
                    keys.append(k)
    with open(RES / out, "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    return rows


arms = combine("arm_metrics", "cbcx_arm_metrics.csv")
cons = combine("contrasts", "cbcx_contrasts.csv")
combine("seed_contrasts", "cbcx_seed_contrasts.csv")
combine("random_sets", "cbcx_random_sets_metrics.csv")
sels = combine("selection", "cbcx_selection.csv")
agree = combine("index_agreement", "cbcx_index_agreement.csv")
gates = combine("gates", "cbcx_eval_gates.csv")
assert all(g["pass"] == "True" for g in gates), "a gate did not pass"


def f(x, d=4):
    v = float(x)
    s = f"{v:.{d}f}"
    if float(s) == 0 and v != 0:
        s = f"{v:.{d + 1}f}"
    return s.replace("-", MINUS)


def ci(e, lo, hi, d=4):
    sep = " to " if (float(lo) < 0 or float(hi) < 0) else "\u2013"
    return f"{f(e, d)} ({f(lo, d)}{sep}{f(hi, d)})"


ARM_LABEL = {"A": "A: 11 raw differences (indices removed)", "B": "B: 14 raw differences (conventional)",
             "C": "C: A + 10 ICC-selected ratios", "D": "D: A + log changes", "C3": "C3: A + 3 index-equivalent ratios",
             "CD": "CD: A + log changes + 10 ICC-selected ratios", "E": "E: B + 10 ICC-selected ratios (ratio-augmented)"}
DET = {"fnn": "Neural network", "rule": "Rule-based delta check"}
out = []
P = out.append
P("**Part A. Test AUROC and sensitivity by arm (original seed for the neural network; 95% CI)**\n")
P("| Detector and arm | Inputs, No. | AUROC, Samsung | Sensitivity, Samsung | Specificity, Samsung | AUROC, Ilsan | Sensitivity, Ilsan | Specificity, Ilsan |")
P("|---|---|---|---|---|---|---|---|")
for det in ("fnn", "rule"):
    P(f"| **{DET[det]}** | | | | | | | |")
    for arm in ("A", "B", "C", "D", "C3", "CD", "E"):
        cells = []
        n_in = ""
        for s in SITES:
            r = next(r for r in arms if r["detector"] == det and r["site"] == s and r["arm"] == arm and r["seed"] in ("", "20260822"))
            n_in = r["inputs"]
            cells += [ci(r["auroc"], r["auroc_ci_lower"], r["auroc_ci_upper"]),
                      ci(r["sensitivity"], r["sensitivity_ci_lower"], r["sensitivity_ci_upper"], 3), f(r["specificity"], 3)]
        P(f"| {ARM_LABEL[arm]} | {n_in} | " + " | ".join(cells) + " |")

P("\n**Part B. Contrasts (difference in AUROC and in sensitivity, 95% CI; neural network also over six seeds)**\n")
P("| Detector and contrast | ΔAUROC, Samsung | ΔAUROC, Ilsan | ΔSensitivity, Samsung | ΔSensitivity, Ilsan | Six seeds, mean ΔAUROC (range), Samsung | Six seeds, Ilsan | Present |")
P("|---|---|---|---|---|---|---|---|")
for det in ("fnn", "rule"):
    P(f"| **{DET[det]}** | | | | | | | |")
    names = []
    for r in cons:
        if r["detector"] == det and r["contrast"] not in names:
            names.append(r["contrast"])
    for nm in names:
        rr = {s: next(r for r in cons if r["detector"] == det and r["site"] == s and r["contrast"] == nm) for s in SITES}
        ba_present = all(next(r for r in cons if r["detector"] == det and r["site"] == s and r["contrast"] == "B - A")["present"] == "True"
                         for s in SITES)
        if nm.startswith("(") and not ba_present:
            P(f"| {nm} ({rr['Samsung']['question']}) | not applicable (B − A not present) | | | | | | |")
            continue
        if nm.startswith("("):
            P(f"| {nm} ({rr['Samsung']['question']}) | {f(rr['Samsung']['delta_auroc'], 2)} | {f(rr['Ilsan']['delta_auroc'], 2)} | "
              f"{f(rr['Samsung']['delta_sensitivity'], 2)} | {f(rr['Ilsan']['delta_sensitivity'], 2)} | | | |")
            continue
        seeds = ["", ""]
        if det == "fnn":
            seeds = [f"{f(rr[s]['seed_mean_delta_auroc'])} ({f(rr[s]['seed_min_delta_auroc'])} to {f(rr[s]['seed_max_delta_auroc'])})" for s in SITES]
        # "present": CI excludes 0 at both hospitals and, for the network, same sign in all six seeds. The condition
        # that the two hospitals agree in direction was added when the tables were prepared (../README.md).
        both = all(rr[s]["present"] == "True" for s in SITES)
        same_dir = (float(rr["Samsung"]["delta_auroc"]) > 0) == (float(rr["Ilsan"]["delta_auroc"]) > 0)
        present = "yes" if both and same_dir else "no (opposite directions)" if both else "no"
        P(f"| {nm} ({rr['Samsung']['question']}) | "
          + " | ".join(ci(rr[s]["delta_auroc"], rr[s]["delta_auroc_ci_lower"], rr[s]["delta_auroc_ci_upper"]) for s in SITES) + " | "
          + " | ".join(ci(rr[s]["delta_sensitivity"], rr[s]["delta_sensitivity_ci_lower"], rr[s]["delta_sensitivity_ci_upper"], 3) for s in SITES)
          + f" | {seeds[0]} | {seeds[1]} | {present} |")

P("\n**Part C. Arm C versus random sets of 10 ratios among the 11 analytes**\n")
P("| Detector, metric | Random sets, No. | Arm C, Samsung | Random median (5th–95th), Samsung | Random sets below arm C, Samsung | Above 90th percentile, Samsung | Arm C, Ilsan | Random median (5th–95th), Ilsan | Random sets below arm C, Ilsan | Above 90th percentile, Ilsan |")
P("|---|---|---|---|---|---|---|---|---|---|")
for det in ("fnn", "rule"):
    for metric in ("auroc", "sensitivity"):
        d = 4 if metric == "auroc" else 3
        cells = []
        K = ""
        for s in SITES:
            r = next(r for r in sels if r["detector"] == det and r["site"] == s and r["metric"] == metric)
            K = r["random_sets"]
            cells += [f(r["arm_C"], d), f"{f(r['random_median'], d)} ({f(r['random_p5'], d)}\u2013{f(r['random_p95'], d)})",
                      r["random_below_C"], "yes" if r["C_exceeds_p90"] == "True" else "no"]
        P(f"| {DET[det]}, {metric} | {K} | " + " | ".join(cells) + " |")

P("\n**Agreement of each reported index change with its computed log-ratio change (non-swapped training records)**\n")
P("| Pair | Spearman, Samsung | Spearman, Ilsan |")
P("|---|---|---|")
for nm in ("MCV vs HCT/RBC", "MCH vs HB/RBC", "MCHC vs HB/HCT"):
    P(f"| {nm} | " + " | ".join(f(next(r for r in agree if r["site"] == s and r["pair"] == nm)["spearman"], 3) for s in SITES) + " |")

(RES / "cbcx_tables_draft.md").write_text("\n".join(out) + "\n", encoding="utf-8")
print("\n".join(out))
print(f"\n{len(gates)} evaluation gates passed")
