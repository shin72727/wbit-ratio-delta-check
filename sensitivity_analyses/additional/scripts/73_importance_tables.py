"""Input importance (A9), tables: combine the per-run importance files, add readable labels, and rank the
selected LFT ratio changes (methods: Supplemental Methods S6; labels: ../README.md).
Outputs: results/imp_permutation_importance.csv, results/imp_lft_ratio_ranking.csv,
results/imp_lft_ratio_site_agreement.csv, results/imp_gates.csv.
Reads the locked workspace and band_dose READ-ONLY.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

LOCKED = Path("<analysis root>")
BD = Path("<rank-band folder>")
AW = Path("<additional-analysis folder>")
RES = AW / "results"
PARTS = RES / "imp_parts"

EXPECTED = [(s, p, n) for p, nets in (("LFT", ("V0", "V1", "V4")), ("TFT", ("V0", "V1", "V4")), ("CBC", ("V1",)))
            for s in ("Samsung", "Ilsan") for n in nets]
cfg = json.loads((LOCKED / "config" / "analysis_config.json").read_text(encoding="utf-8"))
names = {p: {f"a{i:02d}": a for i, a in enumerate(cfg["panels"][p]["analytes"], start=1)} for p in ("CBC", "LFT", "TFT")}
COVARIATES = {"age": "Age", "sex": "Sex", "department": "Department", "coarse_location": "Visit type"}


def label(panel: str, raw: str) -> tuple[str, str]:
    """Readable label and input type."""
    nm = names[panel]
    if raw in COVARIATES:
        return COVARIATES[raw], "covariate"
    if raw.startswith("conv__"):
        return f"{nm[raw[6:]]}, raw difference", "raw difference"
    if raw.startswith("ratio_conv__ln_"):
        return f"{nm[raw[15:]]}, log change", "log change"
    if raw.startswith("ratio_conv__lr__"):
        a, b = raw[16:].split("__")
        return f"{nm[a]}/{nm[b]}, log-ratio change", "ratio change"
    if raw.startswith("ratio changes with "):
        return f"All ratio changes with {nm[raw[19:]]}", "analyte group (ratios)"
    if raw.startswith("all inputs with "):
        return f"All inputs with {nm[raw[16:]]}", "analyte group (all inputs)"
    if raw.startswith("all "):
        return raw[0].upper() + raw[1:], "group"
    raise ValueError(raw)


rows, gates, missing = [], [], []
for site, panel, net in EXPECTED:
    f = PARTS / f"{site}_{panel}_{net}_importance.csv"
    g = PARTS / f"{site}_{panel}_{net}_gates.csv"
    if not f.exists():
        missing.append(f.name)
        continue
    gr = list(csv.DictReader(open(g, encoding="utf-8")))
    if not gr or any(r["pass"] != "True" for r in gr):
        raise SystemExit(f"gate failure or empty gate file: {g}")
    gates.extend(gr)
    for r in csv.DictReader(open(f, encoding="utf-8")):
        lab, typ = label(panel, r["input"])
        rows.append({**r, "label": lab, "input_type": typ})
if missing:
    print("MISSING runs (tables are incomplete):", missing)
    if "--allow-missing" not in sys.argv:
        raise SystemExit(1)

# rank within network x site x panel among single inputs
for key in {(r["network"], r["site"], r["panel"]) for r in rows}:
    singles = sorted((r for r in rows if (r["network"], r["site"], r["panel"]) == key and r["kind"] == "single"),
                     key=lambda r: -float(r["importance_auroc"]))
    for i, r in enumerate(singles, start=1):
        r["rank_among_single_inputs"] = i
for r in rows:
    r.setdefault("rank_among_single_inputs", "")
fields = ["network", "site", "panel", "kind", "input_type", "label", "input", "encoded_columns", "permutations",
          "baseline_auroc", "importance_auroc", "importance_auroc_ci_lower", "importance_auroc_ci_upper",
          "importance_auroc_sd_permutations", "rank_among_single_inputs", "baseline_sensitivity",
          "importance_sensitivity", "importance_sensitivity_ci_lower", "importance_sensitivity_ci_upper",
          "baseline_specificity", "permuted_specificity_mean", "threshold", "test_records"]
with open(RES / "imp_permutation_importance.csv", "w", encoding="utf-8", newline="") as h:
    w = csv.DictWriter(h, fieldnames=fields)
    w.writeheader()
    w.writerows([{k: r[k] for k in fields} for r in rows])
with open(RES / "imp_gates.csv", "w", encoding="utf-8", newline="") as h:
    w = csv.DictWriter(h, fieldnames=list(gates[0].keys()))
    w.writeheader()
    w.writerows(gates)
print("combined rows:", len(rows), "| gates:", len(gates), "all passed")

# LFT ratio ranking (V1): importance next to training-set ICC rank and single-input test AUROC
uni = {(r["site"], r["feature_id"]): r for r in csv.DictReader(open(BD / "lft_ratio_univariate_auroc.csv", encoding="utf-8"))}
rank_rows = []
for site in ("Samsung", "Ilsan"):
    sel = [r for r in rows if r["network"] == "V1" and r["panel"] == "LFT" and r["site"] == site
           and r["input_type"] == "ratio change"]
    sel.sort(key=lambda r: -float(r["importance_auroc"]))
    for i, r in enumerate(sel, start=1):
        fid = r["input"][len("ratio_conv__"):]
        u = uni[(site, fid)]
        rank_rows.append({"site": site, "feature_id": fid, "ratio": r["label"].replace(", log-ratio change", ""),
                          "importance_rank": i, "importance_auroc": r["importance_auroc"],
                          "ci_lower": r["importance_auroc_ci_lower"], "ci_upper": r["importance_auroc_ci_upper"],
                          "importance_sensitivity": r["importance_sensitivity"],
                          "icc_rank": u["rk"], "icc": u["icc"], "single_input_test_auroc": u["auroc_uni"]})
if rank_rows:
    with open(RES / "imp_lft_ratio_ranking.csv", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(rank_rows[0].keys()))
        w.writeheader()
        w.writerows(rank_rows)


def spearman(x, y):
    def rk(v):
        o = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(o):
            j = i
            while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]:
                j += 1
            for k in range(i, j + 1):
                r[o[k]] = (i + j) / 2 + 1
            i = j + 1
        return r
    a, b = rk(x), rk(y)
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    num = sum((p - ma) * (q - mb) for p, q in zip(a, b))
    den = (sum((p - ma) ** 2 for p in a) * sum((q - mb) ** 2 for q in b)) ** 0.5
    return num / den


by = {s: {r["feature_id"]: r for r in rank_rows if r["site"] == s} for s in ("Samsung", "Ilsan")}
shared = sorted(set(by["Samsung"]) & set(by["Ilsan"]))
agree = []
if len(shared) >= 3:
    agree.append({"comparison": "importance (AUROC), Samsung vs Ilsan, ratios selected at both hospitals",
                  "ratios": len(shared),
                  "spearman": spearman([float(by["Samsung"][f]["importance_auroc"]) for f in shared],
                                       [float(by["Ilsan"][f]["importance_auroc"]) for f in shared])})
for s in ("Samsung", "Ilsan"):
    rr = list(by[s].values())
    if len(rr) >= 3:
        agree.append({"comparison": f"{s}: importance vs training-set ICC, selected ratios", "ratios": len(rr),
                      "spearman": spearman([float(r["importance_auroc"]) for r in rr], [float(r["icc"]) for r in rr])})
        agree.append({"comparison": f"{s}: importance vs single-input test AUROC, selected ratios", "ratios": len(rr),
                      "spearman": spearman([float(r["importance_auroc"]) for r in rr],
                                           [float(r["single_input_test_auroc"]) for r in rr])})
if agree:
    with open(RES / "imp_lft_ratio_site_agreement.csv", "w", encoding="utf-8", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(agree[0].keys()))
        w.writeheader()
        w.writerows(agree)
    for a in agree:
        print(f"{a['comparison']}: n={a['ratios']} rho={a['spearman']:.3f}")
