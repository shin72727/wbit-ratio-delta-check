#!/usr/bin/env python3
"""Create aggregate manuscript reporting outputs from locked evaluator CSVs.

This script only reshapes and formats evaluator/audit outputs. It does not
re-estimate AUROCs or confidence intervals.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
from pathlib import Path

import pandas as pd


# The analysis root is WBIT_ANALYSIS_ROOT or, when that is not set, the parent
# of the folder that holds this script.
ROOT = Path(os.environ.get("WBIT_ANALYSIS_ROOT") or Path(__file__).resolve().parents[1])
EVALUATION = ROOT / "outputs" / "evaluation"
AUDIT = ROOT / "outputs" / "cohort_audit"
OUT = ROOT / "outputs" / "reporting"

SITE_ORDER = ["Ilsan", "Samsung"]
PANEL_ORDER = ["CBC", "LFT", "TFT"]
DETECTOR_ORDER = ["fnn", "rule"]
CONFIG_ORDER = ["conventional", "ratio_augmented"]


def require_columns(df: pd.DataFrame, required: list[str], label: str) -> None:
    missing = sorted(set(required) - set(df.columns))
    if missing:
        raise ValueError(f"{label}: missing columns: {missing}")


def require_unique(df: pd.DataFrame, keys: list[str], label: str) -> None:
    duplicated = df.duplicated(keys, keep=False)
    if duplicated.any():
        sample = df.loc[duplicated, keys].head().to_dict("records")
        raise ValueError(f"{label}: duplicate keys {keys}; sample={sample}")


def require_values(observed: set[str], expected: set[str], label: str) -> None:
    if observed != expected:
        raise ValueError(
            f"{label}: observed={sorted(observed)}, expected={sorted(expected)}"
        )


def markdown_table(df: pd.DataFrame, path: Path, note: str | None = None) -> None:
    def escape(value: object) -> str:
        return str(value).replace("|", "\\|").replace("\n", " ")

    headers = [escape(c) for c in df.columns]
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(["---"] * len(headers)) + " |",
    ]
    for row in df.itertuples(index=False, name=None):
        lines.append("| " + " | ".join(escape(x) for x in row) + " |")
    if note:
        lines.extend(["", note])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def raw_auroc_rows(
    test: pd.DataFrame, macro: pd.DataFrame, detector: str
) -> pd.DataFrame:
    site_rows = test.loc[
        test["detector"].eq(detector),
        [
            "site",
            "panel",
            "configuration",
            "auroc",
            "auroc_ci_lower_95",
            "auroc_ci_upper_95",
        ],
    ].copy()
    site_rows.insert(0, "scope", "site-panel")

    macro_rows = macro.loc[
        macro["detector"].eq(detector),
        [
            "configuration",
            "auroc",
            "auroc_ci_lower_95",
            "auroc_ci_upper_95",
        ],
    ].copy()
    macro_rows.insert(0, "scope", "macro")
    macro_rows.insert(1, "site", "Macro")
    macro_rows.insert(2, "panel", "Six strata, equal weight")
    return pd.concat([site_rows, macro_rows], ignore_index=True)


def make_auroc_table(
    test: pd.DataFrame, macro: pd.DataFrame, detector: str
) -> pd.DataFrame:
    long = raw_auroc_rows(test, macro, detector)
    require_unique(long, ["scope", "site", "panel", "configuration"], detector)
    require_values(set(long["configuration"]), set(CONFIG_ORDER), detector)

    row_keys = long[["scope", "site", "panel"]].drop_duplicates().copy()
    row_keys["site_order"] = row_keys["site"].map(
        {"Ilsan": 0, "Samsung": 1, "Macro": 2}
    )
    row_keys["panel_order"] = row_keys["panel"].map(
        {"CBC": 0, "LFT": 1, "TFT": 2, "Six strata, equal weight": 3}
    )
    row_keys = row_keys.sort_values(["site_order", "panel_order"]).drop(
        columns=["site_order", "panel_order"]
    )

    machine = row_keys.copy()
    for configuration in CONFIG_ORDER:
        subset = long.loc[
            long["configuration"].eq(configuration),
            [
                "scope",
                "site",
                "panel",
                "auroc",
                "auroc_ci_lower_95",
                "auroc_ci_upper_95",
            ],
        ].copy()
        prefix = configuration
        subset = subset.rename(
            columns={
                "auroc": f"{prefix}_auroc",
                "auroc_ci_lower_95": f"{prefix}_ci_lower_95",
                "auroc_ci_upper_95": f"{prefix}_ci_upper_95",
            }
        )
        machine = machine.merge(
            subset, on=["scope", "site", "panel"], how="left", validate="one_to_one"
        )
    return machine


def make_cohort_table(test: pd.DataFrame) -> pd.DataFrame:
    split = pd.read_csv(AUDIT / "split_counts.csv", dtype=str, keep_default_na=False)
    require_columns(
        split,
        ["site", "panel", "split", "patients", "daily_complete_visits"],
        "split_counts.csv",
    )
    require_unique(split, ["site", "panel", "split"], "split_counts.csv")
    require_values(set(split["split"]), {"train", "validation", "test"}, "split")

    rows: list[dict[str, str]] = []
    test_count_columns = ["pair_blocks", "records", "controls", "wbit"]
    for site in SITE_ORDER:
        for panel in PANEL_ORDER:
            row: dict[str, str] = {"site": site, "panel": panel}
            for split_name in ["train", "validation", "test"]:
                s = split.loc[
                    split["site"].eq(site)
                    & split["panel"].eq(panel)
                    & split["split"].eq(split_name)
                ]
                if len(s) != 1:
                    raise ValueError(f"missing split count: {site}/{panel}/{split_name}")
                row[f"{split_name}_patients"] = s.iloc[0]["patients"]
                row[f"{split_name}_daily_complete_visits"] = s.iloc[0][
                    "daily_complete_visits"
                ]

            tm = test.loc[test["site"].eq(site) & test["panel"].eq(panel)]
            for column in test_count_columns:
                values = tm[column].drop_duplicates().tolist()
                if len(values) != 1:
                    raise ValueError(
                        f"test_metrics.csv: inconsistent {column} for {site}/{panel}: {values}"
                    )
                row[f"test_{column}"] = values[0]

            audit_path = AUDIT / f"{site}_{panel}_index_pair_audit.csv"
            audit = pd.read_csv(audit_path, dtype=str, keep_default_na=False)
            require_columns(
                audit,
                ["site", "panel", "invariant", "observed", "expected", "pass"],
                audit_path.name,
            )
            if not audit["pass"].str.upper().eq("TRUE").all():
                failed = audit.loc[~audit["pass"].str.upper().eq("TRUE"), "invariant"].tolist()
                raise ValueError(f"{audit_path.name}: failed invariants: {failed}")
            paired = audit.loc[audit["invariant"].eq("reciprocal_donor_rows"), "observed"]
            if len(paired) != 1:
                raise ValueError(f"{audit_path.name}: reciprocal_donor_rows not unique")
            row["all_split_paired_recipient_rows"] = paired.iloc[0]
            row["index_pair_audit_all_pass"] = "TRUE"
            rows.append(row)
    return pd.DataFrame(rows)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    test_path = EVALUATION / "test_metrics.csv"
    macro_path = EVALUATION / "macro_auroc.csv"
    test = pd.read_csv(test_path, dtype=str, keep_default_na=False)
    macro = pd.read_csv(macro_path, dtype=str, keep_default_na=False)

    require_columns(
        test,
        [
            "site", "panel", "detector", "configuration", "pair_blocks",
            "records", "controls", "wbit", "auroc", "auroc_ci_lower_95",
            "auroc_ci_upper_95",
        ],
        test_path.name,
    )
    require_columns(
        macro,
        [
            "detector", "configuration", "auroc", "auroc_ci_lower_95",
            "auroc_ci_upper_95",
        ],
        macro_path.name,
    )
    require_unique(test, ["site", "panel", "detector", "configuration"], test_path.name)
    require_unique(macro, ["detector", "configuration"], macro_path.name)
    require_values(set(test["site"]), set(SITE_ORDER), "test sites")
    require_values(set(test["panel"]), set(PANEL_ORDER), "test panels")
    require_values(set(test["detector"]), set(DETECTOR_ORDER), "test detectors")
    require_values(set(test["configuration"]), set(CONFIG_ORDER), "test configurations")
    require_values(set(macro["detector"]), set(DETECTOR_ORDER), "macro detectors")
    require_values(set(macro["configuration"]), set(CONFIG_ORDER), "macro configurations")
    if len(test) != 24 or len(macro) != 4:
        raise ValueError(
            f"unexpected row counts: test={len(test)}, macro={len(macro)}"
        )

    generated: list[Path] = []
    for detector in DETECTOR_ORDER:
        machine = make_auroc_table(test, macro, detector)
        csv_path = OUT / f"{detector}_auroc_95ci_wide.csv"
        machine.to_csv(csv_path, index=False, quoting=csv.QUOTE_MINIMAL)
        generated.append(csv_path)

    cohort = make_cohort_table(test)
    cohort_csv_path = OUT / "cohort_and_test_pair_counts.csv"
    cohort_md_path = OUT / "cohort_and_test_pair_counts.md"
    cohort.to_csv(cohort_csv_path, index=False, quoting=csv.QUOTE_MINIMAL)
    markdown_table(
        cohort.rename(
            columns={
                "site": "Site",
                "panel": "Panel",
                "train_patients": "Train patients",
                "train_daily_complete_visits": "Train complete visits",
                "validation_patients": "Validation patients",
                "validation_daily_complete_visits": "Validation complete visits",
                "test_patients": "Test patients",
                "test_daily_complete_visits": "Test complete visits",
                "test_pair_blocks": "Test pair blocks",
                "test_records": "Test records",
                "test_controls": "Test controls",
                "test_wbit": "Test simulated WBIT",
                "all_split_paired_recipient_rows": "All-split paired recipient rows",
                "index_pair_audit_all_pass": "Index-pair audit all pass",
            }
        ),
        cohort_md_path,
        note=(
            "Cohort counts are copied from split_counts.csv; test pair/record counts "
            "are copied from test_metrics.csv; all-split paired recipient rows and "
            "audit status are copied from each index-pair audit."
        ),
    )
    generated.extend([cohort_csv_path, cohort_md_path])

    for path in generated:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f"missing or empty output: {path}")

    aggregate_headers = {
        column.lower()
        for path in generated
        if path.suffix == ".csv"
        for column in pd.read_csv(path, nrows=0).columns
    }
    forbidden_headers = {
        "patient_key", "patient_id", "record_id", "recipient_event_id",
        "donor_event_id", "barcode", "name", "date_of_birth",
    }
    found_forbidden = aggregate_headers & forbidden_headers
    if found_forbidden:
        raise RuntimeError(f"aggregate output contains forbidden headers: {found_forbidden}")

    validation = {
        "status": "PASS",
        "source_files": {
            test_path.name: {"rows": len(test), "sha256": sha256(test_path)},
            macro_path.name: {"rows": len(macro), "sha256": sha256(macro_path)},
        },
        "index_pair_audits_all_pass": True,
        "aggregate_outputs_have_no_forbidden_identifier_headers": True,
        "generated_files": [path.name for path in generated],
    }
    print(json.dumps(validation, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
