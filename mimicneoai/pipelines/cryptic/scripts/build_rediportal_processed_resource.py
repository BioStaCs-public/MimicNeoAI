#!/usr/bin/env python3
"""Build the REDIportal exact-allele resource consumed by cryptic RNA QC."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import time
from pathlib import Path
from typing import Any


POLICY_VERSION = "rediportal_processed_resource_v1.0"
SOURCE_RELEASE = "REDIportal_v3_hg38"
NORMALIZATION_RULES = (
    "Extract Region, Position, Ref, Ed, Strand, Accession from official REDIportal v3 hg38 TABLE1; "
    "strip chr prefix from chromosome names; uppercase single-nucleotide genomic-forward REF/ALT alleles; "
    "deduplicate exact chrom/pos_1based/ref/alt keys keeping the first resource_record_id."
)
OUTPUT_FIELDS = [
    "chrom",
    "pos_1based",
    "ref",
    "alt",
    "editing_type",
    "resource_record_id",
    "source_release",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def file_identity(path: Path) -> dict[str, Any]:
    return {
        "path": str(path),
        "exists": path.exists(),
        "size": path.stat().st_size if path.exists() else 0,
        "sha256": sha256_file(path) if path.exists() else "",
    }


def normalize_chromosome(value: object) -> str:
    text = str(value).strip()
    if text.lower().startswith("chr"):
        text = text[3:]
    return text.upper()


def atomic_json(path: Path, payload: dict[str, Any]) -> None:
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)
    os.replace(tmp, path)


def build_resource(raw_table: Path, processed_table: Path, manifest_path: Path) -> dict[str, Any]:
    if not raw_table.exists():
        raise FileNotFoundError(raw_table)
    processed_table.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    if processed_table.exists() or manifest_path.exists():
        raise FileExistsError(
            f"Refusing to overwrite existing processed REDIportal resource: {processed_table} / {manifest_path}"
        )

    started_at = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    seen: set[tuple[str, int, str, str]] = set()
    raw_rows = 0
    valid_rows = 0
    invalid_rows = 0
    duplicate_exact_events = 0

    tmp_processed = processed_table.with_suffix(processed_table.suffix + ".tmp")
    with gzip.open(raw_table, "rt", encoding="utf-8", errors="replace", newline="") as inp, \
            tmp_processed.open("w", encoding="utf-8", newline="") as out:
        reader = csv.DictReader(inp, delimiter="\t")
        required = {"Accession", "Region", "Position", "Ref", "Ed", "Strand"}
        if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"REDIportal raw table lacks required fields {sorted(required)}: {raw_table}")
        writer = csv.DictWriter(out, fieldnames=OUTPUT_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in reader:
            raw_rows += 1
            chrom = normalize_chromosome(row.get("Region", ""))
            try:
                pos = int(str(row.get("Position", "")).strip())
            except ValueError:
                invalid_rows += 1
                continue
            ref = str(row.get("Ref", "")).strip().upper()
            alt = str(row.get("Ed", "")).strip().upper()
            if not chrom or pos <= 0 or len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
                invalid_rows += 1
                continue
            key = (chrom, pos, ref, alt)
            if key in seen:
                duplicate_exact_events += 1
                continue
            seen.add(key)
            valid_rows += 1
            writer.writerow({
                "chrom": chrom,
                "pos_1based": pos,
                "ref": ref,
                "alt": alt,
                "editing_type": "A-to-I",
                "resource_record_id": str(row.get("Accession", "")).strip(),
                "source_release": SOURCE_RELEASE,
            })
    os.replace(tmp_processed, processed_table)
    completed_at = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    manifest = {
        "policy_version": POLICY_VERSION,
        "reference_build": "GRCh38",
        "source_release": SOURCE_RELEASE,
        "source_database": "REDIportal",
        "source_download_url": "https://rediportal.cloud.ba.infn.it/download/TABLE1_hg38_v3.txt.gz",
        "raw_table": file_identity(raw_table),
        "processed_table_path": str(processed_table),
        "processed_table_sha256": sha256_file(processed_table),
        "processed_table_size_bytes": processed_table.stat().st_size,
        "records": valid_rows,
        "raw_rows": raw_rows,
        "invalid_rows": invalid_rows,
        "duplicate_exact_events": duplicate_exact_events,
        "output_fields": OUTPUT_FIELDS,
        "normalization_rules": NORMALIZATION_RULES,
        "processing_script": str(Path(__file__).resolve()),
        "processing_script_sha256": sha256_file(Path(__file__).resolve()),
        "started_at_utc": started_at,
        "completed_at_utc": completed_at,
    }
    atomic_json(manifest_path, manifest)
    return manifest


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-table", required=True, type=Path)
    parser.add_argument("--processed-table", required=True, type=Path)
    parser.add_argument("--manifest", required=True, type=Path)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    manifest = build_resource(args.raw_table, args.processed_table, args.manifest)
    print(json.dumps({
        "processed_table": manifest["processed_table_path"],
        "records": manifest["records"],
        "raw_rows": manifest["raw_rows"],
        "invalid_rows": manifest["invalid_rows"],
        "duplicate_exact_events": manifest["duplicate_exact_events"],
        "processed_table_sha256": manifest["processed_table_sha256"],
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
