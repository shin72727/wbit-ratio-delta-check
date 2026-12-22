#!/usr/bin/env python
"""Build a site-wide patient identity reconciliation map before outcome modelling.

Only exact same-site, same-barcode, same-calendar-date observations with fully
concordant sex, age, department, and coarse-location metadata may create an
identity edge. Raw identifiers remain inside the staging DuckDB; audit exports
contain counts only.
"""

from __future__ import annotations

import csv
import hashlib
import json
import sys
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(r"<analysis root>")
sys.path.insert(0, str(ROOT / "python_lib"))
import duckdb  # type: ignore

CONFIG_PATH = ROOT / "config" / "analysis_config.json"
IDENTITY_DB = ROOT / "derived" / "staging" / "patient_identity.duckdb"
AUDIT_PATH = ROOT / "outputs" / "cohort_audit" / "patient_identity_reconciliation.csv"
SIZE_PATH = ROOT / "outputs" / "cohort_audit" / "patient_identity_component_sizes.csv"
MANIFEST_PATH = ROOT / "outputs" / "manifests" / "patient_identity_manifest.csv"
LOG_PATH = ROOT / "logs" / "01d_build_patient_identity.log"
PANELS = ("CBC", "LFT", "TFT")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sql_literal(value: str | Path) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def utc_now() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace("+00:00", "Z")


def log(message: str) -> None:
    line = f"[{utc_now()}] {message}"
    print(line, flush=True)
    with LOG_PATH.open("a", encoding="utf-8", newline="\n") as handle:
        handle.write(line + "\n")


class UnionFind:
    def __init__(self) -> None:
        self.parent: dict[str, str] = {}

    def find(self, item: str) -> str:
        self.parent.setdefault(item, item)
        root = item
        while self.parent[root] != root:
            root = self.parent[root]
        while self.parent[item] != item:
            parent = self.parent[item]
            self.parent[item] = root
            item = parent
        return root

    def union(self, left: str, right: str) -> None:
        a, b = self.find(left), self.find(right)
        if a == b:
            return
        if a > b:
            a, b = b, a
        self.parent[b] = a


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def build_site(site: str, output: duckdb.DuckDBPyConnection) -> tuple[dict[str, object], list[dict[str, object]]]:
    con = duckdb.connect()
    try:
        for panel in PANELS:
            path = ROOT / "derived" / "staging" / f"{site}_{panel}.duckdb"
            if not path.is_file():
                raise FileNotFoundError(path)
            con.execute(f"ATTACH {sql_literal(path.as_posix())} AS {panel.lower()} (READ_ONLY)")

        union_parts = []
        for panel in PANELS:
            union_parts.append(
                "SELECT DISTINCT patient_id,barcode,CAST(collection_ts AS DATE) collection_date,"
                "CAST(sex AS VARCHAR) sex,CAST(age AS INTEGER) age,"
                "CAST(department AS VARCHAR) department,CAST(coarse_location AS VARCHAR) coarse_location "
                f"FROM {panel.lower()}.long_raw"
            )
        con.execute("CREATE TEMP TABLE identity_observations AS " + " UNION ".join(union_parts))
        con.execute(
            """
            CREATE TEMP TABLE shared_specimens AS
            SELECT barcode,collection_date,
                   count(DISTINCT patient_id) n_patients,
                   count(DISTINCT coalesce(sex,'__NULL__')) n_sex,
                   count(DISTINCT coalesce(CAST(age AS VARCHAR),'__NULL__')) n_age,
                   count(DISTINCT coalesce(department,'__NULL__')) n_department,
                   count(DISTINCT coalesce(coarse_location,'__NULL__')) n_location
            FROM identity_observations
            GROUP BY barcode,collection_date
            HAVING count(DISTINCT patient_id)>1
            """
        )
        con.execute(
            """
            CREATE TEMP TABLE safe_specimens AS
            SELECT barcode,collection_date
            FROM shared_specimens
            WHERE n_sex=1 AND n_age=1 AND n_department=1 AND n_location=1
            """
        )
        con.execute(
            """
            CREATE TEMP TABLE identity_edges AS
            WITH bp AS (
              SELECT DISTINCT o.patient_id,o.barcode,o.collection_date
              FROM identity_observations o
              JOIN safe_specimens s USING(barcode,collection_date)
            )
            SELECT DISTINCT least(a.patient_id,b.patient_id) patient_a,
                            greatest(a.patient_id,b.patient_id) patient_b
            FROM bp a JOIN bp b USING(barcode,collection_date)
            WHERE a.patient_id<b.patient_id
            """
        )

        summary = con.execute(
            """
            SELECT
              (SELECT count(DISTINCT patient_id) FROM identity_observations) raw_patient_ids,
              (SELECT count(*) FROM shared_specimens) shared_specimens,
              (SELECT count(*) FROM safe_specimens) safe_shared_specimens,
              (SELECT count(*) FROM shared_specimens s LEFT JOIN safe_specimens q USING(barcode,collection_date)
                 WHERE q.barcode IS NULL) unsafe_shared_specimens,
              (SELECT sum(n_sex>1) FROM shared_specimens) sex_conflict_specimens,
              (SELECT sum(n_age>1) FROM shared_specimens) age_conflict_specimens,
              (SELECT sum(n_department>1) FROM shared_specimens) department_conflict_specimens,
              (SELECT sum(n_location>1) FROM shared_specimens) location_conflict_specimens,
              (SELECT count(*) FROM identity_edges) distinct_edges
            """
        ).fetchone()
        edges = [(str(a), str(b)) for a, b in con.execute(
            "SELECT patient_a,patient_b FROM identity_edges ORDER BY patient_a,patient_b"
        ).fetchall()]
    finally:
        con.close()

    uf = UnionFind()
    for left, right in edges:
        uf.union(left, right)
    components: dict[str, list[str]] = {}
    for patient_id in sorted(uf.parent):
        components.setdefault(uf.find(patient_id), []).append(patient_id)

    mapping_rows: list[tuple[str, str, str, str, int]] = []
    component_sizes = Counter()
    for members in components.values():
        members.sort()
        canonical = members[0]
        patient_key = hashlib.sha256(
            f"{site}|patient-component|{canonical}".encode("utf-8")
        ).hexdigest()
        size = len(members)
        component_sizes[size] += 1
        mapping_rows.extend((site, member, canonical, patient_key, size) for member in members)

    if mapping_rows:
        output.executemany(
            "INSERT INTO patient_identity_map VALUES (?,?,?,?,?)", mapping_rows
        )

    raw_patient_ids = int(summary[0])
    linked_ids = len(mapping_rows)
    reduction = sum(len(members) - 1 for members in components.values())
    audit = {
        "site": site,
        "raw_patient_ids": raw_patient_ids,
        "shared_specimens": int(summary[1]),
        "safe_shared_specimens": int(summary[2]),
        "unsafe_shared_specimens": int(summary[3]),
        "sex_conflict_specimens": int(summary[4] or 0),
        "age_conflict_specimens": int(summary[5] or 0),
        "department_conflict_specimens": int(summary[6] or 0),
        "location_conflict_specimens": int(summary[7] or 0),
        "distinct_edges": int(summary[8]),
        "identity_components": len(components),
        "linked_raw_ids": linked_ids,
        "maximum_component_size": max(component_sizes, default=1),
        "components_larger_than_two": sum(n for size, n in component_sizes.items() if size > 2),
        "reconciled_patient_count": raw_patient_ids - reduction,
        "created_utc": utc_now(),
    }
    sizes = [
        {"site": site, "component_size": size, "components": count, "linked_raw_ids": size * count}
        for size, count in sorted(component_sizes.items())
    ]
    return audit, sizes


def main() -> int:
    with CONFIG_PATH.open("r", encoding="utf-8") as handle:
        cfg = json.load(handle)
    sites = list(cfg["sites"])
    outputs = (IDENTITY_DB, AUDIT_PATH, SIZE_PATH, MANIFEST_PATH, LOG_PATH)
    existing = [path for path in outputs if path.exists()]
    if existing:
        raise FileExistsError("Refusing to overwrite identity outputs: " + ", ".join(map(str, existing)))
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)

    output = duckdb.connect(str(IDENTITY_DB))
    try:
        output.execute(
            """
            CREATE TABLE patient_identity_map(
              site VARCHAR,
              patient_id VARCHAR,
              canonical_patient_id VARCHAR,
              patient_key VARCHAR,
              component_size INTEGER,
              PRIMARY KEY(site,patient_id)
            )
            """
        )
        audits: list[dict[str, object]] = []
        size_rows: list[dict[str, object]] = []
        for site in sites:
            log(f"Building identity graph for {site}")
            audit, sizes = build_site(site, output)
            audits.append(audit)
            size_rows.extend(sizes)
            log(
                f"{site}: safe shared specimens={audit['safe_shared_specimens']}; "
                f"components={audit['identity_components']}; linked IDs={audit['linked_raw_ids']}"
            )
        output.execute(
            "CREATE TABLE identity_metadata AS SELECT ?::VARCHAR analysis_id,?::VARCHAR config_sha256,?::VARCHAR created_utc",
            [cfg.get("analysis_id"), sha256_file(CONFIG_PATH), utc_now()],
        )
        output.execute("CHECKPOINT")
    finally:
        output.close()

    audit_fields = list(audits[0])
    write_csv(AUDIT_PATH, audit_fields, audits)
    write_csv(SIZE_PATH, ["site", "component_size", "components", "linked_raw_ids"], size_rows)
    manifest_rows = []
    for artefact, path in (
        ("patient_identity_database", IDENTITY_DB),
        ("patient_identity_audit", AUDIT_PATH),
        ("patient_identity_component_sizes", SIZE_PATH),
    ):
        manifest_rows.append(
            {"artefact": artefact, "path": path.as_posix(), "sha256": sha256_file(path)}
        )
    write_csv(MANIFEST_PATH, ["artefact", "path", "sha256"], manifest_rows)
    log("Patient identity reconciliation map complete")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
