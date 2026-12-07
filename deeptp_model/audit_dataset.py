import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description="Audit DeepTP data duplicates and split leakage")
    parser.add_argument("--data", required=True)
    parser.add_argument("--split")
    parser.add_argument("--output-dir", default="reports")
    return parser.parse_args()


def main():
    args = parse_args()
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    with Path(args.data).open(encoding="utf-8-sig", newline="") as handle:
        for row_index, row in enumerate(csv.reader(handle)):
            if not row:
                continue
            rows.append((row_index, row[0].strip().upper(), int(row[1])))
    split_by_index = {}
    if args.split:
        with Path(args.split).open(encoding="utf-8-sig", newline="") as handle:
            for row in csv.DictReader(handle):
                split_by_index[int(row["row_index"])] = row["split"].lower()
    labels_by_sequence = defaultdict(set)
    splits_by_sequence = defaultdict(set)
    occurrences = Counter()
    indices_by_sequence = defaultdict(list)
    for row_index, sequence, label in rows:
        labels_by_sequence[sequence].add(label)
        occurrences[sequence] += 1
        indices_by_sequence[sequence].append(row_index)
        if row_index in split_by_index:
            splits_by_sequence[sequence].add(split_by_index[row_index])
    conflicts = sorted(sequence for sequence, labels in labels_by_sequence.items() if len(labels) > 1)
    cross_split = sorted(sequence for sequence, splits in splits_by_sequence.items() if len(splits) > 1)
    conflict_file = output_dir / "conflicting_sequences.csv"
    with conflict_file.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sequence", "occurrences", "labels", "splits", "row_indices"])
        for sequence in conflicts:
            writer.writerow([
                sequence,
                occurrences[sequence],
                ";".join(map(str, sorted(labels_by_sequence[sequence]))),
                ";".join(sorted(splits_by_sequence[sequence])),
                ";".join(map(str, indices_by_sequence[sequence])),
            ])
    pair_counts = {}
    for left, right in (("train", "validation"), ("train", "test"), ("validation", "test")):
        pair_counts[f"{left}–{right}"] = sum(
            1 for splits in splits_by_sequence.values() if {left, right}.issubset(splits)
        )
    split_counts = Counter(split_by_index.values())
    report = [
        "# DeepTP dataset and test-set audit",
        "",
        f"- Data rows: {len(rows):,}",
        f"- Unique sequences: {len(labels_by_sequence):,}",
        f"- Duplicate rows: {len(rows) - len(labels_by_sequence):,}",
        f"- Label-conflicting sequences: {len(conflicts):,}",
        f"- Sequences straddling partitions: {len(cross_split):,}",
        "",
        "## Current split",
        "",
    ]
    if split_counts:
        for name in ("train", "validation", "test"):
            report.append(f"- {name}: {split_counts[name]:,}")
        report.extend(["", "## Exact-sequence overlap between partitions", ""])
        for pair, count in pair_counts.items():
            report.append(f"- {pair}: {count} sequences")
    else:
        report.append("No split file was provided.")
    if cross_split:
        conclusion = (
            "The current split shares identical sequences between partitions and cannot be regarded as a "
            "leak-free test set. Conflicting sequences should be removed or adjudicated manually, after which "
            "the data should be re-split at the level of unique sequences."
        )
    elif split_counts:
        conclusion = (
            "No overlap between train/validation/test is detectable at the level of identical sequences. "
            "The source data still contain label-conflicting sequences; if the split files never reference them, "
            "the exclusion rule should nevertheless be reported in the Methods."
        )
    else:
        conclusion = ("No split file was provided, so leakage between train/validation/test cannot be assessed.")
    report.extend([
        "",
        "## Conclusion",
        "",
        conclusion,
        "",
        f"Per-conflict details: `{conflict_file.name}`",
    ])
    (output_dir / "dataset_audit.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()
