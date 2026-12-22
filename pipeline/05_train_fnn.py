#!/usr/bin/env python
"""Train the feedforward networks and write evaluator-ready predictions.

This entry point uses the implementation in ``fnn_trainer_base.py`` and adds
the validation-derived threshold to the prediction files read by
``06_evaluate.R``:

* configuration labels are ``conventional`` and ``ratio_augmented``;
* a 99% specificity threshold is selected from validation controls only using
  the empirical order statistic ``ceil(0.99 * n_controls)``;
* the strict alert rule is ``score > threshold``; and
* prediction Parquets retain ``prediction`` and additionally contain
  ``detector='fnn'``, ``score``, ``threshold``, and ``predicted_positive``.

No test outcome is used for preprocessing, fitting, or threshold calibration.
The base implementation still loads the locked test partition only after the
fixed final-epoch model has been fitted and saved.
"""

from __future__ import annotations

import argparse
import importlib.util
import json
import math
import os
import sys
from pathlib import Path
from typing import Any, Sequence

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
BASE_SCRIPT = SCRIPT_DIR / "fnn_trainer_base.py"
# The environment variable WBIT_ANALYSIS_ROOT replaces the default root.
DEFAULT_ANALYSIS_ROOT = Path(
    os.environ.get("WBIT_ANALYSIS_ROOT")
    or "<analysis root>"
)
LOCKED_TARGET_SPECIFICITY = 0.99

CANONICAL_CONFIGURATION_PREFIXES: dict[str, tuple[str, ...]] = {
    "conventional": ("conv__",),
    "ratio_augmented": ("conv__", "ratio_conv__"),
}


def _load_base_module() -> Any:
    if not BASE_SCRIPT.is_file():
        raise FileNotFoundError(f"Base FNN implementation not found: {BASE_SCRIPT}")
    spec = importlib.util.spec_from_file_location("fnn_trainer_base", BASE_SCRIPT)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not create an import specification for {BASE_SCRIPT}")
    module = importlib.util.module_from_spec(spec)
    # Dataclass decoration resolves the defining module through sys.modules.
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


BASE = _load_base_module()
# Same mapping as in fnn_trainer_base.py; the mapping defined here is the one that is used.
BASE.CONFIGURATION_PREFIXES = CANONICAL_CONFIGURATION_PREFIXES


def select_validation_control_threshold(
    scores: Sequence[float] | np.ndarray,
    target_specificity: float = LOCKED_TARGET_SPECIFICITY,
) -> dict[str, float | int | str]:
    """Return the locked strict-rule threshold from validation-control scores.

    If ``s_(1) <= ... <= s_(n)`` are the finite validation-control scores, the
    threshold is ``s_(ceil(target_specificity*n))``.  Since an alert requires
    ``score > threshold``, ties at the cutoff remain negative and empirical
    validation specificity is guaranteed to be at least the target.
    """

    values = np.asarray(scores, dtype=np.float64).reshape(-1)
    if values.size == 0:
        raise ValueError("No validation-control scores were supplied")
    if not np.all(np.isfinite(values)):
        raise ValueError("Validation-control scores must all be finite")
    if not 0.0 < float(target_specificity) < 1.0:
        raise ValueError("target_specificity must lie strictly between 0 and 1")

    ordered = np.sort(values, kind="mergesort")
    order_index = max(1, math.ceil(float(target_specificity) * ordered.size))
    threshold = float(ordered[order_index - 1])
    empirical_specificity = float(np.mean(values <= threshold))
    if empirical_specificity + np.sqrt(np.finfo(np.float64).eps) < target_specificity:
        raise RuntimeError("Selected threshold does not attain target specificity")

    return {
        "threshold": threshold,
        "target_specificity": float(target_specificity),
        "validation_control_rows": int(ordered.size),
        "validation_order_index": int(order_index),
        "threshold_type": "empirical_order_statistic",
        "alert_rule": "score > threshold",
        "validation_specificity": empirical_specificity,
        "validation_false_positives": int(np.sum(values > threshold)),
    }


def write_prediction_parquet(
    connection: Any,
    source_sql: str,
    site: str,
    panel: str,
    configuration: str,
    model_seed: int,
    split_predictions: Sequence[tuple[str, np.ndarray, np.ndarray]],
    output_path: Path,
    overwrite: bool,
) -> int:
    """Write evaluator-ready validation/test predictions atomically.

    The base writer performs the canonical record-id join and its row-count
    checks.  This adapter then calibrates the locked validation-control
    threshold and projects the evaluator schema without inspecting test
    outcomes for calibration.
    """

    if configuration not in CANONICAL_CONFIGURATION_PREFIXES:
        raise ValueError(f"Non-canonical configuration label: {configuration!r}")
    if output_path.exists() and not overwrite:
        raise FileExistsError(f"Refusing to overwrite predictions: {output_path}")

    pid = os.getpid()
    raw_path = output_path.with_name(
        f".{output_path.stem}.{pid}.unthresholded.tmp.parquet"
    )
    final_path = output_path.with_name(
        f".{output_path.stem}.{pid}.evaluator.tmp.parquet"
    )
    raw_path.unlink(missing_ok=True)
    final_path.unlink(missing_ok=True)

    try:
        written_rows = BASE_WRITE_PREDICTION_PARQUET(
            connection=connection,
            source_sql=source_sql,
            site=site,
            panel=panel,
            configuration=configuration,
            model_seed=model_seed,
            split_predictions=split_predictions,
            output_path=raw_path,
            overwrite=False,
        )

        raw_sql = f"read_parquet({BASE.sql_literal(raw_path.as_posix())})"
        validation_control_scores = np.asarray(
            connection.execute(
                "SELECT CAST(prediction AS DOUBLE) AS score "
                f"FROM {raw_sql} "
                "WHERE split='validation' AND CAST(label AS INTEGER)=0 "
                "ORDER BY CAST(record_id AS VARCHAR)"
            ).fetchnumpy()["score"],
            dtype=np.float64,
        )
        calibrated = select_validation_control_threshold(
            validation_control_scores, LOCKED_TARGET_SPECIFICITY
        )
        threshold = float(calibrated["threshold"])
        order_offset = int(calibrated["validation_order_index"]) - 1

        # Preserve every prior metadata field and prediction, while presenting
        # the required evaluator columns first.  The threshold is repeated per
        # record so each prediction Parquet is independently auditable.
        # Select the kth binary DOUBLE inside DuckDB. Interpolating a Python
        # float as a decimal SQL literal can round one ULP away from that score.
        query = f"""
            COPY (
              WITH calibrated_threshold AS (
                SELECT CAST(prediction AS DOUBLE) AS threshold
                FROM {raw_sql}
                WHERE split='validation' AND CAST(label AS INTEGER)=0
                ORDER BY CAST(prediction AS DOUBLE), CAST(record_id AS VARCHAR)
                LIMIT 1 OFFSET {order_offset}
              ), threshold_audit AS (
                SELECT avg(CAST(CAST(p.prediction AS DOUBLE) <= c.threshold AS DOUBLE))
                         AS validation_specificity
                FROM {raw_sql} AS p
                CROSS JOIN calibrated_threshold AS c
                WHERE p.split='validation' AND CAST(p.label AS INTEGER)=0
              )
              SELECT
                'fnn'::VARCHAR AS detector,
                CAST(configuration AS VARCHAR) AS configuration,
                CAST(site AS VARCHAR) AS site,
                CAST(panel AS VARCHAR) AS panel,
                CAST(split AS VARCHAR) AS split,
                pair_id,
                record_id,
                recipient_event_id,
                donor_event_id,
                CAST(label AS INTEGER) AS label,
                CAST(prediction AS DOUBLE) AS score,
                c.threshold AS threshold,
                CAST(CAST(p.prediction AS DOUBLE) > c.threshold AS INTEGER)
                  AS predicted_positive,
                patient_key,
                collection_date,
                coarse_location,
                age,
                sex,
                department,
                model_seed,
                CAST(prediction AS DOUBLE) AS prediction,
                {LOCKED_TARGET_SPECIFICITY!r}::DOUBLE AS target_specificity,
                {int(calibrated['validation_control_rows'])}::BIGINT
                  AS validation_control_rows,
                {int(calibrated['validation_order_index'])}::BIGINT
                  AS validation_order_index,
                'empirical_order_statistic'::VARCHAR AS threshold_type,
                'score > threshold'::VARCHAR AS alert_rule,
                a.validation_specificity AS validation_specificity
              FROM {raw_sql} AS p
              CROSS JOIN calibrated_threshold AS c
              CROSS JOIN threshold_audit AS a
              ORDER BY p.split, CAST(p.record_id AS VARCHAR)
            ) TO {BASE.sql_literal(final_path.as_posix())}
              (FORMAT PARQUET, COMPRESSION ZSTD)
        """
        connection.execute(query)

        audit = connection.execute(
            f"""
            SELECT count(*) AS records,
                   count(DISTINCT threshold) AS thresholds,
                   count(DISTINCT configuration) AS configurations,
                   count(DISTINCT detector) AS detectors,
                   sum(CASE WHEN predicted_positive =
                     CAST(score > threshold AS INTEGER) THEN 0 ELSE 1 END) AS bad_alerts
            FROM read_parquet({BASE.sql_literal(final_path.as_posix())})
            """
        ).fetchone()
        if (
            int(audit[0]) != written_rows
            or int(audit[1]) != 1
            or int(audit[2]) != 1
            or int(audit[3]) != 1
            or int(audit[4]) != 0
        ):
            raise RuntimeError(f"Evaluator prediction-contract audit failed: {audit}")

        stored_threshold = float(connection.execute(
            f"SELECT threshold FROM read_parquet("
            f"{BASE.sql_literal(final_path.as_posix())}) LIMIT 1"
        ).fetchone()[0])
        if np.float64(stored_threshold).view(np.uint64) != np.float64(threshold).view(np.uint64):
            raise RuntimeError(
                "Stored threshold is not bit-identical to the kth validation-control score"
            )

        # The destination is either absent or explicitly authorised for
        # replacement by --overwrite, as checked above and by prepare paths.
        os.replace(final_path, output_path)
        return written_rows
    finally:
        raw_path.unlink(missing_ok=True)
        final_path.unlink(missing_ok=True)


# Save the unmodified base writer before installing the contract adapter.
BASE_WRITE_PREDICTION_PARQUET = BASE.write_prediction_parquet
BASE.write_prediction_parquet = write_prediction_parquet


def _locked_config_from_cli() -> tuple[Path, Path]:
    parser = argparse.ArgumentParser(add_help=False)
    parser.add_argument("--analysis-root", type=Path, default=DEFAULT_ANALYSIS_ROOT)
    parser.add_argument("--config", type=Path, default=None)
    args, _ = parser.parse_known_args()
    analysis_root = args.analysis_root.resolve()
    config_path = (
        args.config.resolve()
        if args.config is not None
        else analysis_root / "config" / "analysis_config.json"
    )
    return analysis_root, config_path


def validate_locked_threshold_config() -> None:
    """Refuse a run whose locked JSON does not specify 99% specificity."""

    if any(arg in ("-h", "--help") for arg in sys.argv[1:]):
        return
    _, config_path = _locked_config_from_cli()
    with config_path.open("r", encoding="utf-8") as handle:
        cfg = json.load(handle)
    target = float(cfg["operating_threshold"]["target_specificity"])
    if not math.isclose(target, LOCKED_TARGET_SPECIFICITY, rel_tol=0.0, abs_tol=1e-15):
        raise ValueError(
            "Integrated locked analysis requires validation-control target "
            f"specificity 0.99; configuration contains {target!r}"
        )


def main() -> int:
    validate_locked_threshold_config()
    return int(BASE.main())


if __name__ == "__main__":
    raise SystemExit(main())
