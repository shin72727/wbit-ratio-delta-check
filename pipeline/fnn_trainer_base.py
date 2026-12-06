#!/usr/bin/env python
"""Train one feedforward network per site, panel, and input configuration.

This script intentionally depends only on the Python standard library, NumPy,
DuckDB, and TensorFlow/Keras.  It does not require pandas, scikit-learn,
SciPy, or PyArrow.

Expected paired-parquet contract
--------------------------------
The default input glob is::

    <analysis-root>/derived/modeling/*_paired.parquet

There is normally one superset parquet per site-panel.  Files are read with
``union_by_name=true`` and must contain these columns:

    site, panel, split, pair_id, record_id, recipient_event_id,
    donor_event_id, label, patient_key, collection_date, coarse_location,
    age, sex, department

``label`` is 0 for an authentic control and 1 for simulated WBIT.  Every
``site, panel, split, pair_id`` block must contain four records: two controls
and two WBIT records belonging to two recipient patients.  ``record_id`` must
be unique within a site-panel-split.

Numeric engineered features are identified only by their locked prefixes:

    conventional:    conv__*
    ratio_augmented: conv__* + ratio_conv__*

Age is a common numeric feature.  ``coarse_location``, ``sex``, and
``department`` are categorical features shared by all configurations.  These
defaults can be changed explicitly on the command line, but identifiers,
dates, labels, and donor information are never predictors.

All preprocessing is fitted from authentic training controls only.  Numeric
missing values are imputed with the training-control median, then centred by
that median and scaled by IQR/1.349, with 1.4826*MAD as the locked fallback.
Zero-scale numeric features are removed.  Categorical vocabularies are learned
from training controls only; missing and unseen values have explicit levels.

For each of 2 sites x 3 panels x 2 configurations, the script writes:

    models/fnn/<site>_<panel>/<configuration>/model.keras
    models/fnn/<site>_<panel>/<configuration>/preprocessor.json
    models/fnn/<site>_<panel>/<configuration>/history.json
    models/fnn/<site>_<panel>/<configuration>/artifact_manifest.json
    outputs/predictions/fnn/<site>_<panel>_<configuration>_predictions.parquet

The prediction parquet contains validation and locked-test records, including
``configuration`` and an unrounded DOUBLE ``prediction`` column.  Test scores
are generated only after the final epoch; they are never used for fitting,
preprocessing, epoch selection, or threshold selection.

The script refuses to overwrite artefacts unless ``--overwrite`` is supplied.
It is designed to be run from the locked TensorFlow virtual environment, e.g.::

    "<python environment>/Scripts/python.exe" \
        fnn_trainer_base.py

The pipeline entry point is ``05_train_fnn.py``, which loads this module and
adds the validation-control threshold to the prediction files.
"""

from __future__ import annotations

import argparse
import csv
import gc
import glob
import hashlib
import json
import logging
import os
import random
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np


# The environment variable WBIT_ANALYSIS_ROOT replaces the default root.
DEFAULT_ANALYSIS_ROOT = Path(
    os.environ.get("WBIT_ANALYSIS_ROOT")
    or "<analysis root>"
)

CONFIGURATION_PREFIXES: dict[str, tuple[str, ...]] = {
    "conventional": ("conv__",),
    "ratio_augmented": ("conv__", "ratio_conv__"),
}

REQUIRED_COLUMNS: tuple[str, ...] = (
    "site",
    "panel",
    "split",
    "pair_id",
    "record_id",
    "recipient_event_id",
    "donor_event_id",
    "label",
    "patient_key",
    "collection_date",
    "coarse_location",
    "age",
    "sex",
    "department",
)

PREDICTION_METADATA_COLUMNS: tuple[str, ...] = REQUIRED_COLUMNS
VALID_SPLITS: tuple[str, ...] = ("train", "validation", "test")
MISSING_LEVEL = "__MISSING__"
OTHER_LEVEL = "__OTHER__"
PREPROCESSOR_SCHEMA_VERSION = "fnn-preprocessor-v1"


@dataclass(frozen=True)
class NumericTransform:
    """Locked transform for one retained numeric feature."""

    name: str
    impute: float
    centre: float
    scale: float
    scale_source: str
    finite_training_controls: int


@dataclass
class RawPartition:
    """A single site-panel-split loaded from the paired parquet source."""

    record_id: np.ndarray
    label: np.ndarray
    numeric: dict[str, np.ndarray]
    categorical: dict[str, np.ndarray]

    @property
    def rows(self) -> int:
        return int(self.label.shape[0])


@dataclass
class FittedPreprocessor:
    """Pure-NumPy preprocessing state, serialisable without pickle."""

    numeric: list[NumericTransform]
    dropped_numeric: list[dict[str, Any]]
    categorical_columns: list[str]
    categorical_vocabularies: dict[str, list[str]]
    output_feature_names: list[str]
    clip: float
    training_control_rows: int
    numeric_candidates: list[str]

    @property
    def output_dimension(self) -> int:
        return len(self.output_feature_names)

    def to_json_object(self) -> dict[str, Any]:
        return {
            "schema_version": PREPROCESSOR_SCHEMA_VERSION,
            "training_source": "authentic training controls (label == 0) only",
            "numeric_definition": (
                "median imputation and centring; IQR/1.349 scaling; "
                "1.4826*MAD fallback; zero-scale removal"
            ),
            "scaled_clip": self.clip,
            "training_control_rows": self.training_control_rows,
            "numeric_candidates": self.numeric_candidates,
            "numeric_transforms": [
                {
                    "name": item.name,
                    "impute": item.impute,
                    "centre": item.centre,
                    "scale": item.scale,
                    "scale_source": item.scale_source,
                    "finite_training_controls": item.finite_training_controls,
                }
                for item in self.numeric
            ],
            "dropped_numeric": self.dropped_numeric,
            "categorical_columns": self.categorical_columns,
            "categorical_vocabularies": self.categorical_vocabularies,
            "missing_level": MISSING_LEVEL,
            "other_level": OTHER_LEVEL,
            "categorical_encoding": "full one-hot; no reference level dropped",
            "output_feature_names": self.output_feature_names,
            "output_dimension": self.output_dimension,
            "output_dtype": "float32",
        }


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--analysis-root",
        type=Path,
        default=DEFAULT_ANALYSIS_ROOT,
        help="Root of the analysis directory.",
    )
    parser.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Locked analysis JSON; defaults to <analysis-root>/config/analysis_config.json.",
    )
    parser.add_argument(
        "--paired-glob",
        default=None,
        help="Input parquet glob; defaults to <analysis-root>/derived/modeling/*_paired.parquet.",
    )
    parser.add_argument(
        "--sites",
        nargs="+",
        default=None,
        help="Optional subset of configured sites; default is all configured sites.",
    )
    parser.add_argument(
        "--panels",
        nargs="+",
        default=None,
        help="Optional subset of configured panels; default is all configured panels.",
    )
    parser.add_argument(
        "--configurations",
        nargs="+",
        choices=tuple(CONFIGURATION_PREFIXES),
        default=list(CONFIGURATION_PREFIXES),
        help="Optional subset of the two locked input configurations.",
    )
    parser.add_argument(
        "--common-numeric",
        nargs="*",
        default=["age"],
        help="Common numeric predictors added to each prefixed configuration.",
    )
    parser.add_argument(
        "--categorical",
        nargs="*",
        default=["coarse_location", "sex", "department"],
        help="Categorical predictors one-hot encoded using training-only vocabularies.",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Explicitly replace model-specific output artefacts if they exist.",
    )
    parser.add_argument(
        "--log-level",
        choices=("DEBUG", "INFO", "WARNING", "ERROR"),
        default="INFO",
    )
    return parser.parse_args()


def read_json(path: Path) -> dict[str, Any]:
    with path.open("r", encoding="utf-8") as handle:
        obj = json.load(handle)
    if not isinstance(obj, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return obj


def sha256_file(path: Path, block_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while True:
            block = handle.read(block_size)
            if not block:
                break
            digest.update(block)
    return digest.hexdigest()


def json_compatible(value: Any) -> Any:
    """Recursively convert NumPy scalars/arrays to strict JSON values."""

    if isinstance(value, Mapping):
        return {str(key): json_compatible(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [json_compatible(item) for item in value]
    if isinstance(value, np.ndarray):
        return [json_compatible(item) for item in value.tolist()]
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, float) and not np.isfinite(value):
        raise ValueError("Non-finite value cannot be written to strict JSON")
    return value


def atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.", suffix=".tmp", dir=path.parent
    )
    temporary_path = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8", newline="\n") as handle:
            json.dump(
                json_compatible(payload),
                handle,
                ensure_ascii=False,
                indent=2,
                allow_nan=False,
            )
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary_path, path)
    except Exception:
        try:
            temporary_path.unlink(missing_ok=True)
        finally:
            raise


def sql_literal(value: str | Path) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def quote_identifier(name: str) -> str:
    return '"' + name.replace('"', '""') + '"'


def parquet_relation_sql(files: Sequence[Path]) -> str:
    if not files:
        raise ValueError("At least one parquet file is required")
    values = ", ".join(sql_literal(path.as_posix()) for path in files)
    return f"read_parquet([{values}], union_by_name=true)"


def resolve_parquet_files(pattern: str) -> list[Path]:
    files = sorted(
        {
            Path(name).resolve()
            for name in glob.glob(pattern, recursive=True)
            if Path(name).is_file()
        },
        key=lambda path: path.as_posix().casefold(),
    )
    if not files:
        raise FileNotFoundError(f"No paired parquet files matched: {pattern}")
    return files


def import_runtime(analysis_root: Path) -> tuple[Any, Any]:
    """Import DuckDB and TensorFlow only after deterministic env is set."""

    try:
        import duckdb  # type: ignore
    except ModuleNotFoundError:
        bundled_duckdb = analysis_root / "python_lib"
        sys.path.insert(0, str(bundled_duckdb))
        import duckdb  # type: ignore

    import tensorflow as tf  # type: ignore

    return duckdb, tf


def configure_determinism(seed: int) -> None:
    # PYTHONHASHSEED cannot retroactively change this interpreter's hash salt,
    # so the code never relies on unordered set/dict iteration for model state.
    os.environ["PYTHONHASHSEED"] = str(seed)
    os.environ["TF_DETERMINISTIC_OPS"] = "1"
    os.environ["TF_CUDNN_DETERMINISTIC"] = "1"
    # oneDNN may choose numerically different kernels across executions.
    os.environ.setdefault("TF_ENABLE_ONEDNN_OPTS", "0")
    random.seed(seed)
    np.random.seed(seed)


def reset_model_seed(tf: Any, seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    tf.keras.backend.clear_session()
    tf.keras.utils.set_random_seed(seed)
    tf.config.experimental.enable_op_determinism()


def schema_columns(connection: Any, source_sql: str) -> list[str]:
    rows = connection.execute(f"DESCRIBE SELECT * FROM {source_sql}").fetchall()
    return [str(row[0]) for row in rows]


def validate_required_columns(columns: Sequence[str], requested_extra: Sequence[str]) -> None:
    available = set(columns)
    required = set(REQUIRED_COLUMNS).union(requested_extra)
    missing = sorted(required.difference(available))
    if missing:
        raise ValueError("Paired parquet is missing required columns: " + ", ".join(missing))


def validate_source_contract(
    connection: Any,
    source_sql: str,
    sites: Sequence[str],
    panels: Sequence[str],
) -> None:
    """Fail before fitting if pairing, labels, IDs, or splits violate the lock."""

    expected = {(site, panel, split) for site in sites for panel in panels for split in VALID_SPLITS}
    observed_rows = connection.execute(
        f"""
        SELECT CAST(site AS VARCHAR), CAST(panel AS VARCHAR), CAST(split AS VARCHAR),
               count(*) AS records,
               sum(CASE WHEN CAST(label AS INTEGER)=0 THEN 1 ELSE 0 END) AS controls,
               sum(CASE WHEN CAST(label AS INTEGER)=1 THEN 1 ELSE 0 END) AS wbit
        FROM {source_sql}
        WHERE site IN ({', '.join(sql_literal(x) for x in sites)})
          AND panel IN ({', '.join(sql_literal(x) for x in panels)})
        GROUP BY site, panel, split
        """
    ).fetchall()
    observed = {(str(row[0]), str(row[1]), str(row[2])) for row in observed_rows}
    missing_strata = sorted(expected.difference(observed))
    unexpected_splits = sorted({key for key in observed if key[2] not in VALID_SPLITS})
    if missing_strata:
        raise ValueError(f"Missing site-panel-split strata: {missing_strata}")
    if unexpected_splits:
        raise ValueError(f"Unexpected split labels: {unexpected_splits}")
    for site, panel, split, records, controls, wbit in observed_rows:
        if int(records) <= 0 or int(controls) != int(wbit):
            raise ValueError(
                f"Expected exact 50% class balance for {site}/{panel}/{split}; "
                f"records={records}, controls={controls}, WBIT={wbit}"
            )

    bad_label_count = int(
        connection.execute(
            f"""
            SELECT count(*) FROM {source_sql}
            WHERE site IN ({', '.join(sql_literal(x) for x in sites)})
              AND panel IN ({', '.join(sql_literal(x) for x in panels)})
              AND (label IS NULL OR CAST(label AS INTEGER) NOT IN (0,1))
            """
        ).fetchone()[0]
    )
    if bad_label_count:
        raise ValueError(f"Found {bad_label_count} records with a non-binary or null label")

    duplicate_record_ids = int(
        connection.execute(
            f"""
            SELECT count(*) FROM (
              SELECT site, panel, split, record_id, count(*) AS n
              FROM {source_sql}
              WHERE site IN ({', '.join(sql_literal(x) for x in sites)})
                AND panel IN ({', '.join(sql_literal(x) for x in panels)})
              GROUP BY site, panel, split, record_id
              HAVING record_id IS NULL OR count(*) <> 1
            )
            """
        ).fetchone()[0]
    )
    if duplicate_record_ids:
        raise ValueError(
            f"Found {duplicate_record_ids} null/duplicate record_id groups within site-panel-split"
        )

    split_overlap = int(
        connection.execute(
            f"""
            SELECT count(*) FROM (
              SELECT site, patient_key, count(DISTINCT split) AS n_splits
              FROM {source_sql}
              WHERE site IN ({', '.join(sql_literal(x) for x in sites)})
              GROUP BY site, patient_key
              HAVING patient_key IS NULL OR count(DISTINCT split) <> 1
            )
            """
        ).fetchone()[0]
    )
    if split_overlap:
        raise ValueError(f"Detected {split_overlap} patient keys spanning multiple partitions")

    invalid_pair_blocks = int(
        connection.execute(
            f"""
            SELECT count(*) FROM (
              SELECT site, panel, split, pair_id,
                     count(*) AS n_records,
                     sum(CASE WHEN CAST(label AS INTEGER)=1 THEN 1 ELSE 0 END) AS n_wbit,
                     count(DISTINCT patient_key) AS n_patients
              FROM {source_sql}
              WHERE site IN ({', '.join(sql_literal(x) for x in sites)})
                AND panel IN ({', '.join(sql_literal(x) for x in panels)})
              GROUP BY site, panel, split, pair_id
              HAVING pair_id IS NULL OR count(*) <> 4
                  OR sum(CASE WHEN CAST(label AS INTEGER)=1 THEN 1 ELSE 0 END) <> 2
                  OR count(DISTINCT patient_key) <> 2
            )
            """
        ).fetchone()[0]
    )
    if invalid_pair_blocks:
        raise ValueError(
            f"Found {invalid_pair_blocks} pairing blocks that are not 4 rows/2 labels/2 patients"
        )


def configuration_numeric_columns(
    all_columns: Sequence[str],
    configuration: str,
    common_numeric: Sequence[str],
) -> list[str]:
    prefixes = CONFIGURATION_PREFIXES[configuration]
    selected: list[str] = []
    for name in common_numeric:
        if name not in selected:
            selected.append(name)
    for prefix in prefixes:
        matches = [name for name in all_columns if name.startswith(prefix)]
        if not matches:
            raise ValueError(
                f"Configuration {configuration!r} found no columns with locked prefix {prefix!r}"
            )
        for name in matches:
            if name not in selected:
                selected.append(name)
    return selected


def masked_to_float(array: Any) -> np.ndarray:
    if np.ma.isMaskedArray(array):
        array = array.filled(np.nan)
    try:
        return np.asarray(array, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError("A declared numeric column could not be converted to float64") from exc


def masked_to_object(array: Any) -> np.ndarray:
    if np.ma.isMaskedArray(array):
        array = array.filled(None)
    return np.asarray(array, dtype=object)


def canonical_category(value: Any) -> str:
    if value is None:
        return MISSING_LEVEL
    if isinstance(value, (float, np.floating)) and np.isnan(value):
        return MISSING_LEVEL
    text = str(value).strip()
    return text if text else MISSING_LEVEL


def load_partition(
    connection: Any,
    source_sql: str,
    site: str,
    panel: str,
    split: str,
    numeric_columns: Sequence[str],
    categorical_columns: Sequence[str],
) -> RawPartition:
    selected = ["record_id", "label", *numeric_columns, *categorical_columns]
    if len(selected) != len(set(selected)):
        duplicates = sorted({name for name in selected if selected.count(name) > 1})
        raise ValueError(f"Duplicate predictor/identifier columns requested: {duplicates}")
    projection = ", ".join(quote_identifier(name) for name in selected)
    query = f"""
        SELECT {projection}
        FROM {source_sql}
        WHERE site={sql_literal(site)}
          AND panel={sql_literal(panel)}
          AND split={sql_literal(split)}
        ORDER BY CAST(record_id AS VARCHAR)
    """
    result = connection.execute(query).fetchnumpy()
    if "label" not in result or len(result["label"]) == 0:
        raise ValueError(f"No records loaded for {site}/{panel}/{split}")

    labels_float = masked_to_float(result["label"])
    if not np.all(np.isfinite(labels_float)):
        raise ValueError(f"Non-finite labels in {site}/{panel}/{split}")
    if not np.all(np.isin(labels_float, (0.0, 1.0))):
        raise ValueError(f"Labels other than 0/1 in {site}/{panel}/{split}")
    labels = labels_float.astype(np.int8)

    raw_ids = masked_to_object(result["record_id"])
    record_ids = np.asarray([str(value) for value in raw_ids], dtype=object)
    if len(set(record_ids.tolist())) != len(record_ids):
        raise ValueError(f"record_id is not unique in {site}/{panel}/{split}")

    numeric = {name: masked_to_float(result[name]) for name in numeric_columns}
    categorical = {name: masked_to_object(result[name]) for name in categorical_columns}
    n = labels.shape[0]
    if any(values.shape[0] != n for values in (*numeric.values(), *categorical.values())):
        raise RuntimeError("DuckDB returned columns with inconsistent lengths")
    return RawPartition(record_ids, labels, numeric, categorical)


def robust_numeric_transform(name: str, values: np.ndarray) -> tuple[NumericTransform | None, str | None]:
    finite_values = np.asarray(values[np.isfinite(values)], dtype=np.float64)
    if finite_values.size == 0:
        return None, "no finite authentic training-control values"

    centre = float(np.median(finite_values))
    q25, q75 = np.quantile(finite_values, [0.25, 0.75], method="linear")
    scale = float((q75 - q25) / 1.349)
    scale_source = "IQR/1.349"
    tolerance = 1e-12 * max(1.0, abs(centre))

    if not np.isfinite(scale) or scale <= tolerance:
        mad = float(np.median(np.abs(finite_values - centre)))
        scale = float(1.4826 * mad)
        scale_source = "1.4826*MAD fallback"
    if not np.isfinite(scale) or scale <= tolerance:
        return None, "zero robust scale after IQR and MAD fallback"

    return (
        NumericTransform(
            name=name,
            impute=centre,
            centre=centre,
            scale=scale,
            scale_source=scale_source,
            finite_training_controls=int(finite_values.size),
        ),
        None,
    )


def fit_preprocessor(
    training: RawPartition,
    numeric_candidates: Sequence[str],
    categorical_columns: Sequence[str],
    clip: float,
) -> FittedPreprocessor:
    control_mask = training.label == 0
    control_count = int(np.sum(control_mask))
    if control_count == 0:
        raise ValueError("Training partition has no authentic controls")

    numeric_transforms: list[NumericTransform] = []
    dropped: list[dict[str, Any]] = []
    for name in numeric_candidates:
        transform, reason = robust_numeric_transform(name, training.numeric[name][control_mask])
        if transform is None:
            dropped.append({"name": name, "reason": reason})
        else:
            numeric_transforms.append(transform)

    if not numeric_transforms:
        raise ValueError("All numeric predictors were removed by training-control preprocessing")

    vocabularies: dict[str, list[str]] = {}
    for name in categorical_columns:
        observed = {
            canonical_category(value)
            for value in training.categorical[name][control_mask]
        }
        actual_levels = sorted(
            observed.difference({MISSING_LEVEL, OTHER_LEVEL}), key=str.casefold
        )
        vocabularies[name] = [MISSING_LEVEL, OTHER_LEVEL, *actual_levels]

    feature_names = [item.name for item in numeric_transforms]
    for column in categorical_columns:
        feature_names.extend(
            f"cat__{column}=={level}" for level in vocabularies[column]
        )
    if len(feature_names) != len(set(feature_names)):
        raise ValueError("Encoded feature names are not unique")

    return FittedPreprocessor(
        numeric=numeric_transforms,
        dropped_numeric=dropped,
        categorical_columns=list(categorical_columns),
        categorical_vocabularies=vocabularies,
        output_feature_names=feature_names,
        clip=float(clip),
        training_control_rows=control_count,
        numeric_candidates=list(numeric_candidates),
    )


def transform_partition(raw: RawPartition, prep: FittedPreprocessor) -> np.ndarray:
    n_rows = raw.rows
    matrix = np.zeros((n_rows, prep.output_dimension), dtype=np.float32)
    offset = 0

    for item in prep.numeric:
        values = np.asarray(raw.numeric[item.name], dtype=np.float64).copy()
        values[~np.isfinite(values)] = item.impute
        values = (values - item.centre) / item.scale
        values = np.clip(values, -prep.clip, prep.clip)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Non-finite scaled values remain for feature {item.name!r}")
        matrix[:, offset] = values.astype(np.float32)
        offset += 1

    for column in prep.categorical_columns:
        vocabulary = prep.categorical_vocabularies[column]
        index = {level: position for position, level in enumerate(vocabulary)}
        other_index = index[OTHER_LEVEL]
        encoded_index = np.fromiter(
            (
                index.get(canonical_category(value), other_index)
                for value in raw.categorical[column]
            ),
            dtype=np.int64,
            count=n_rows,
        )
        matrix[np.arange(n_rows), offset + encoded_index] = 1.0
        offset += len(vocabulary)

    if offset != prep.output_dimension:
        raise RuntimeError("Internal preprocessing output-dimension mismatch")
    return matrix


def build_model(tf: Any, input_dimension: int, fnn_cfg: Mapping[str, Any], seed: int) -> Any:
    hidden_units = [int(value) for value in fnn_cfg["hidden_units"]]
    if hidden_units != [64, 32]:
        raise ValueError(f"Locked architecture requires hidden_units [64, 32], got {hidden_units}")
    if str(fnn_cfg["activation"]).lower() != "relu":
        raise ValueError("Locked activation must be relu")
    if not bool(fnn_cfg["batch_normalisation"]):
        raise ValueError("Locked architecture requires batch normalisation")

    dropout = float(fnn_cfg["dropout"])
    if not np.isclose(dropout, 0.3):
        raise ValueError("Locked dropout must be 0.3")

    # Exact layer order: Dense(ReLU) -> BN -> Dropout for each hidden layer.
    model = tf.keras.Sequential(name="wbit_fnn")
    model.add(tf.keras.layers.Input(shape=(input_dimension,), dtype="float32", name="features"))
    for layer_index, units in enumerate(hidden_units, start=1):
        model.add(
            tf.keras.layers.Dense(
                units,
                activation="relu",
                kernel_initializer=tf.keras.initializers.GlorotUniform(
                    seed=seed + 10 * layer_index
                ),
                bias_initializer="zeros",
                name=f"dense_{units}",
            )
        )
        model.add(tf.keras.layers.BatchNormalization(name=f"batch_norm_{units}"))
        model.add(
            tf.keras.layers.Dropout(
                dropout, seed=seed + 10 * layer_index + 1, name=f"dropout_{units}"
            )
        )
    model.add(
        tf.keras.layers.Dense(
            1,
            activation="sigmoid",
            kernel_initializer=tf.keras.initializers.GlorotUniform(seed=seed + 100),
            bias_initializer="zeros",
            name="wbit_probability",
        )
    )

    learning_rate = float(fnn_cfg["learning_rate"])
    if str(fnn_cfg["optimizer"]).lower() != "adam" or not np.isclose(
        learning_rate, 0.001
    ):
        raise ValueError("Locked optimiser must be Adam with learning rate 0.001")
    if str(fnn_cfg["loss"]).lower() != "binary_crossentropy":
        raise ValueError("Locked loss must be binary_crossentropy")

    model.compile(
        optimizer=tf.keras.optimizers.Adam(learning_rate=learning_rate),
        loss=tf.keras.losses.BinaryCrossentropy(),
        metrics=[
            tf.keras.metrics.BinaryAccuracy(name="accuracy"),
            tf.keras.metrics.AUC(name="auroc", curve="ROC"),
            tf.keras.metrics.AUC(name="auprc", curve="PR"),
        ],
    )
    return model


def save_model_atomic(model: Any, path: Path, overwrite: bool) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if not overwrite:
            raise FileExistsError(f"Refusing to overwrite model: {path}")
        path.unlink()
    temporary = path.with_name(f".{path.stem}.{os.getpid()}.tmp.keras")
    temporary.unlink(missing_ok=True)
    try:
        model.save(temporary, overwrite=False)
        os.replace(temporary, path)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise


def prepare_output_paths(
    analysis_root: Path,
    site: str,
    panel: str,
    configuration: str,
    overwrite: bool,
) -> dict[str, Path]:
    model_dir = analysis_root / "models" / "fnn" / f"{site}_{panel}" / configuration
    prediction_dir = analysis_root / "outputs" / "predictions" / "fnn"
    paths = {
        "model": model_dir / "model.keras",
        "preprocessor": model_dir / "preprocessor.json",
        "history": model_dir / "history.json",
        "manifest": model_dir / "artifact_manifest.json",
        "predictions": prediction_dir / f"{site}_{panel}_{configuration}_predictions.parquet",
    }
    existing = [path for path in paths.values() if path.exists()]
    if existing and not overwrite:
        joined = "\n  ".join(str(path) for path in existing)
        raise FileExistsError(f"Refusing to overwrite existing artefacts:\n  {joined}")
    for path in paths.values():
        path.parent.mkdir(parents=True, exist_ok=True)
    return paths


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
    """Join scores back to canonical metadata and atomically write parquet."""

    if output_path.exists():
        if not overwrite:
            raise FileExistsError(f"Refusing to overwrite predictions: {output_path}")
        output_path.unlink()

    expected_rows = sum(int(predictions.shape[0]) for _, _, predictions in split_predictions)
    temporary_csv = output_path.with_name(
        f".{output_path.stem}.{os.getpid()}.scores.tmp.csv"
    )
    temporary_parquet = output_path.with_name(
        f".{output_path.stem}.{os.getpid()}.tmp.parquet"
    )
    temporary_csv.unlink(missing_ok=True)
    temporary_parquet.unlink(missing_ok=True)

    try:
        with temporary_csv.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(("split", "record_id", "prediction"))
            for split, record_ids, predictions in split_predictions:
                if len(record_ids) != len(predictions):
                    raise ValueError(f"Prediction length mismatch for split {split}")
                for record_id, prediction in zip(record_ids, predictions, strict=True):
                    value = float(prediction)
                    if not np.isfinite(value):
                        raise ValueError(
                            f"Non-finite prediction for {site}/{panel}/{configuration}/{split}"
                        )
                    # 17 significant digits guarantee round-trip conversion to DOUBLE.
                    writer.writerow((split, str(record_id), format(value, ".17g")))

        metadata_projection = [
            "d." + quote_identifier(name) for name in PREDICTION_METADATA_COLUMNS
        ]
        projection = ",\n                   ".join(
            [
                metadata_projection[0],
                metadata_projection[1],
                metadata_projection[2],
                f"{sql_literal(configuration)}::VARCHAR AS configuration",
                *metadata_projection[3:],
                f"{int(model_seed)}::BIGINT AS model_seed",
                "CAST(s.prediction AS DOUBLE) AS prediction",
            ]
        )
        query = f"""
            COPY (
              SELECT {projection}
              FROM {source_sql} AS d
              INNER JOIN read_csv(
                {sql_literal(temporary_csv.as_posix())},
                header=true,
                columns={{'split':'VARCHAR','record_id':'VARCHAR','prediction':'DOUBLE'}}
              ) AS s
                ON CAST(d.record_id AS VARCHAR)=s.record_id
               AND CAST(d.split AS VARCHAR)=s.split
              WHERE d.site={sql_literal(site)}
                AND d.panel={sql_literal(panel)}
                AND d.split IN ('validation','test')
              ORDER BY d.split, CAST(d.record_id AS VARCHAR)
            ) TO {sql_literal(temporary_parquet.as_posix())}
              (FORMAT PARQUET, COMPRESSION ZSTD)
        """
        connection.execute(query)
        written_rows = int(
            connection.execute(
                f"SELECT count(*) FROM read_parquet({sql_literal(temporary_parquet.as_posix())})"
            ).fetchone()[0]
        )
        if written_rows != expected_rows:
            raise RuntimeError(
                f"Prediction join wrote {written_rows} rows, expected {expected_rows}; "
                "record_id/split join contract may be violated"
            )
        os.replace(temporary_parquet, output_path)
        return written_rows
    finally:
        temporary_csv.unlink(missing_ok=True)
        temporary_parquet.unlink(missing_ok=True)


def count_labels(raw: RawPartition) -> dict[str, int]:
    return {
        "records": raw.rows,
        "controls": int(np.sum(raw.label == 0)),
        "simulated_wbit": int(np.sum(raw.label == 1)),
    }


def runtime_versions(tf: Any, duckdb: Any) -> dict[str, str]:
    keras_version = getattr(tf.keras, "__version__", "unknown")
    return {
        "python": sys.version.replace("\n", " "),
        "numpy": np.__version__,
        "duckdb": getattr(duckdb, "__version__", "unknown"),
        "tensorflow": getattr(tf, "__version__", "unknown"),
        "keras": str(keras_version),
    }


def train_one(
    *,
    connection: Any,
    source_sql: str,
    input_files: Sequence[Path],
    all_columns: Sequence[str],
    analysis_root: Path,
    config_path: Path,
    cfg: Mapping[str, Any],
    tf: Any,
    duckdb: Any,
    site: str,
    panel: str,
    configuration: str,
    common_numeric: Sequence[str],
    categorical_columns: Sequence[str],
    overwrite: bool,
) -> dict[str, Any]:
    logger = logging.getLogger(__name__)
    fnn_cfg = cfg["fnn"]
    seed = int(cfg["seeds"]["fnn"])
    numeric_columns = configuration_numeric_columns(
        all_columns, configuration, common_numeric
    )
    paths = prepare_output_paths(
        analysis_root, site, panel, configuration, overwrite=overwrite
    )

    logger.info(
        "Loading train/validation: site=%s panel=%s configuration=%s",
        site,
        panel,
        configuration,
    )
    training = load_partition(
        connection,
        source_sql,
        site,
        panel,
        "train",
        numeric_columns,
        categorical_columns,
    )
    validation = load_partition(
        connection,
        source_sql,
        site,
        panel,
        "validation",
        numeric_columns,
        categorical_columns,
    )

    prep = fit_preprocessor(
        training,
        numeric_columns,
        categorical_columns,
        clip=float(fnn_cfg["scaled_clip"]),
    )
    x_train = transform_partition(training, prep)
    x_validation = transform_partition(validation, prep)
    y_train = training.label.astype(np.float32, copy=False)
    y_validation = validation.label.astype(np.float32, copy=False)

    reset_model_seed(tf, seed)
    model = build_model(tf, prep.output_dimension, fnn_cfg, seed)
    epochs = int(fnn_cfg["epochs"])
    batch_size = int(fnn_cfg["batch_size"])
    if epochs != 20 or batch_size != 512:
        raise ValueError(
            f"Locked training requires 20 epochs and batch size 512; got {epochs}/{batch_size}"
        )

    logger.info(
        "Fitting %s/%s/%s: train=%d validation=%d input_dim=%d",
        site,
        panel,
        configuration,
        training.rows,
        validation.rows,
        prep.output_dimension,
    )
    fitted = model.fit(
        x_train,
        y_train,
        validation_data=(x_validation, y_validation),
        epochs=epochs,
        batch_size=batch_size,
        shuffle=True,
        verbose=2,
    )

    # Save the locked final-epoch model before any test data are loaded.
    save_model_atomic(model, paths["model"], overwrite=overwrite)

    preprocessor_payload = prep.to_json_object()
    preprocessor_payload.update(
        {
            "analysis_id": cfg.get("analysis_id"),
            "site": site,
            "panel": panel,
            "configuration": configuration,
            "engineered_prefixes": list(CONFIGURATION_PREFIXES[configuration]),
            "input_files": [path.as_posix() for path in input_files],
            "locked_config_path": config_path.as_posix(),
            "locked_config_sha256": sha256_file(config_path),
        }
    )
    atomic_write_json(paths["preprocessor"], preprocessor_payload)

    history_payload = {
        "analysis_id": cfg.get("analysis_id"),
        "site": site,
        "panel": panel,
        "configuration": configuration,
        "model_seed": seed,
        "fixed_epochs": epochs,
        "batch_size": batch_size,
        "shuffle": True,
        "checkpoint_selection": "none; final epoch 20 is saved",
        "train_counts": count_labels(training),
        "validation_counts": count_labels(validation),
        "input_dimension": prep.output_dimension,
        "keras_history": {
            key: [float(value) for value in values]
            for key, values in fitted.history.items()
        },
        "runtime_versions": runtime_versions(tf, duckdb),
    }
    atomic_write_json(paths["history"], history_payload)

    prediction_batch_size = int(fnn_cfg.get("prediction_batch_size", 4096))
    validation_prediction = np.asarray(
        model.predict(
            x_validation, batch_size=prediction_batch_size, verbose=0
        )
    ).reshape(-1)

    # Locked-test input is loaded only after final fitting and artefact creation.
    logger.info("Loading locked test: %s/%s/%s", site, panel, configuration)
    test = load_partition(
        connection,
        source_sql,
        site,
        panel,
        "test",
        numeric_columns,
        categorical_columns,
    )
    x_test = transform_partition(test, prep)
    test_prediction = np.asarray(
        model.predict(x_test, batch_size=prediction_batch_size, verbose=0)
    ).reshape(-1)

    written_rows = write_prediction_parquet(
        connection=connection,
        source_sql=source_sql,
        site=site,
        panel=panel,
        configuration=configuration,
        model_seed=seed,
        split_predictions=(
            ("validation", validation.record_id, validation_prediction),
            ("test", test.record_id, test_prediction),
        ),
        output_path=paths["predictions"],
        overwrite=overwrite,
    )

    manifest_payload = {
        "analysis_id": cfg.get("analysis_id"),
        "site": site,
        "panel": panel,
        "configuration": configuration,
        "model_seed": seed,
        "test_counts": count_labels(test),
        "prediction_rows": written_rows,
        "prediction_dtype": "Parquet DOUBLE; no decimal rounding",
        "artefacts": {
            name: {
                "path": path.as_posix(),
                "sha256": sha256_file(path),
            }
            for name, path in paths.items()
            if name != "manifest"
        },
        "runtime_versions": runtime_versions(tf, duckdb),
    }
    atomic_write_json(paths["manifest"], manifest_payload)

    result = {
        "site": site,
        "panel": panel,
        "configuration": configuration,
        "model": paths["model"].as_posix(),
        "preprocessor": paths["preprocessor"].as_posix(),
        "history": paths["history"].as_posix(),
        "predictions": paths["predictions"].as_posix(),
        "prediction_rows": written_rows,
        "input_dimension": prep.output_dimension,
    }

    del x_train, y_train, x_validation, y_validation, x_test
    del validation_prediction, test_prediction, training, validation, test
    del fitted, model, prep
    tf.keras.backend.clear_session()
    gc.collect()
    return result


def ensure_requested_values(
    requested: Sequence[str] | None, configured: Iterable[str], label: str
) -> list[str]:
    available = list(configured)
    if requested is None:
        return available
    unknown = sorted(set(requested).difference(available))
    if unknown:
        raise ValueError(f"Unknown {label}: {unknown}; configured values are {available}")
    # Preserve configuration order rather than caller/set order.
    return [value for value in available if value in requested]


def main() -> int:
    args = parse_args()
    logging.basicConfig(
        level=getattr(logging, args.log_level),
        format="%(asctime)s %(levelname)s %(message)s",
    )
    logger = logging.getLogger(__name__)

    analysis_root = args.analysis_root.resolve()
    config_path = (
        args.config.resolve()
        if args.config is not None
        else analysis_root / "config" / "analysis_config.json"
    )
    cfg = read_json(config_path)
    fnn_seed = int(cfg["seeds"]["fnn"])
    configure_determinism(fnn_seed)
    duckdb, tf = import_runtime(analysis_root)
    tf.keras.backend.set_floatx("float32")

    sites = ensure_requested_values(args.sites, cfg["sites"].keys(), "sites")
    panels = ensure_requested_values(args.panels, cfg["panels"].keys(), "panels")
    configurations = list(args.configurations)
    if not sites or not panels or not configurations:
        raise ValueError("At least one site, panel, and configuration must be requested")

    paired_glob = args.paired_glob or str(
        analysis_root / "derived" / "modeling" / "*_paired.parquet"
    )
    input_files = resolve_parquet_files(paired_glob)
    source_sql = parquet_relation_sql(input_files)
    logger.info("Using %d paired parquet files", len(input_files))

    connection = duckdb.connect(database=":memory:")
    try:
        columns = schema_columns(connection, source_sql)
        validate_required_columns(
            columns, [*args.common_numeric, *args.categorical]
        )
        validate_source_contract(connection, source_sql, sites, panels)

        completed: list[dict[str, Any]] = []
        for site in sites:
            for panel in panels:
                for configuration in configurations:
                    completed.append(
                        train_one(
                            connection=connection,
                            source_sql=source_sql,
                            input_files=input_files,
                            all_columns=columns,
                            analysis_root=analysis_root,
                            config_path=config_path,
                            cfg=cfg,
                            tf=tf,
                            duckdb=duckdb,
                            site=site,
                            panel=panel,
                            configuration=configuration,
                            common_numeric=args.common_numeric,
                            categorical_columns=args.categorical,
                            overwrite=args.overwrite,
                        )
                    )

        run_summary_path = (
            analysis_root
            / "outputs"
            / "manifests"
            / "fnn_training_run_summary.json"
        )
        if run_summary_path.exists() and not args.overwrite:
            raise FileExistsError(
                f"Refusing to overwrite run summary: {run_summary_path}"
            )
        atomic_write_json(
            run_summary_path,
            {
                "analysis_id": cfg.get("analysis_id"),
                "locked_config": config_path.as_posix(),
                "locked_config_sha256": sha256_file(config_path),
                "paired_glob": paired_glob,
                "input_files": [path.as_posix() for path in input_files],
                "model_seed": fnn_seed,
                "completed_models": completed,
                "runtime_versions": runtime_versions(tf, duckdb),
            },
        )
    finally:
        connection.close()

    logger.info("Completed %d locked FNN fits", len(completed))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
