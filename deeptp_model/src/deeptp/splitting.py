import csv
import hashlib
import json
import random
from collections import defaultdict
from pathlib import Path

from .constants import AMINO_ACIDS, MAX_LENGTH, MIN_LENGTH


def _sequence_hash(sequence: str) -> str:
    return hashlib.sha256(sequence.encode("ascii")).hexdigest()[:16]


def _read_records(data_path: str | Path) -> list[dict]:
    records = []
    with Path(data_path).open(encoding="utf-8-sig", newline="") as handle:
        for row_index, row in enumerate(csv.reader(handle)):
            if not row:
                continue
            if len(row) < 2:
                raise ValueError(f"Row {row_index} has fewer than two columns")
            sequence = row[0].strip().upper()
            label = int(row[1])
            if label not in (0, 1):
                raise ValueError(f"Row {row_index} has invalid label: {label}")
            invalid = sorted(set(sequence) - set(AMINO_ACIDS))
            if invalid or not MIN_LENGTH <= len(sequence) <= MAX_LENGTH:
                raise ValueError(f"Row {row_index} has invalid sequence: {sequence}")
            records.append({"row_index": row_index, "sequence": sequence, "label": label})
    return records


def _stratified_partition(records: list[dict], seed: int, validation_fraction: float, test_fraction: float):
    by_label = defaultdict(list)
    for record in records:
        by_label[record["label"]].append(record)
    partitions = {"train": [], "validation": [], "test": []}
    for label in (0, 1):
        label_records = list(by_label[label])
        random.Random(seed + label).shuffle(label_records)
        test_count = round(len(label_records) * test_fraction)
        validation_count = round(len(label_records) * validation_fraction)
        partitions["test"].extend(label_records[:test_count])
        partitions["validation"].extend(label_records[test_count : test_count + validation_count])
        partitions["train"].extend(label_records[test_count + validation_count :])
    return partitions


def create_sequence_level_split(
    data_path: str | Path,
    output_path: str | Path,
    conflicts_path: str | Path,
    seed: int = 42,
    validation_fraction: float = 0.15,
    test_fraction: float = 0.15,
    conflict_policy: str = "error",
) -> dict:
    if validation_fraction <= 0 or test_fraction <= 0 or validation_fraction + test_fraction >= 1:
        raise ValueError("validation_fraction and test_fraction must be positive and sum to < 1")
    data = _read_records(data_path)
    records_by_sequence = defaultdict(list)
    for record in data:
        records_by_sequence[record["sequence"]].append(record)
    conflicting_sequences = {
        sequence
        for sequence, records in records_by_sequence.items()
        if len({record["label"] for record in records}) > 1
    }
    conflicts = [
        record
        for sequence in sorted(conflicting_sequences)
        for record in records_by_sequence[sequence]
    ]
    conflicts_path = Path(conflicts_path)
    conflicts_path.parent.mkdir(parents=True, exist_ok=True)
    with conflicts_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["row_index", "sequence", "label"])
        writer.writeheader()
        writer.writerows(conflicts)
    if conflicting_sequences and conflict_policy == "error":
        raise ValueError(
            f"Found {len(conflicting_sequences)} identical sequences with conflicting labels. "
            f"Inspect {conflicts_path} or rerun with --conflict-policy drop."
        )
    if conflict_policy not in {"error", "drop"}:
        raise ValueError("conflict_policy must be 'error' or 'drop'")
    clean = [
        records[0]
        for sequence, records in records_by_sequence.items()
        if sequence not in conflicting_sequences
    ]
    partitions = _stratified_partition(clean, seed, validation_fraction, test_fraction)
    result = []
    for name, records in partitions.items():
        for record in records:
            result.append({
                "row_index": record["row_index"],
                "split": name,
                "label": record["label"],
                "sequence_hash": _sequence_hash(record["sequence"]),
            })
    result.sort(key=lambda record: record["row_index"])
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["row_index", "split", "label", "sequence_hash"])
        writer.writeheader()
        writer.writerows(result)
    audit = {
        "source_rows": len(data),
        "unique_sequences": len(records_by_sequence),
        "conflicting_sequences_dropped": int(len(conflicting_sequences)),
        "conflicting_rows_dropped": int(len(conflicts)),
        "retained_unique_sequences": len(clean),
        "seed": int(seed),
        "splits": {
            name: {
                "rows": len(partitions[name]),
                "label_0": sum(record["label"] == 0 for record in partitions[name]),
                "label_1": sum(record["label"] == 1 for record in partitions[name]),
            }
            for name in ("train", "validation", "test")
        },
    }
    audit_path = output_path.with_suffix(".audit.json")
    audit_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")
    return audit
