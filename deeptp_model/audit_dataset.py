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
        "# DeepTP 数据集与测试集审计",
        "",
        f"- 数据行数：{len(rows):,}",
        f"- 唯一序列数：{len(labels_by_sequence):,}",
        f"- 重复行数：{len(rows) - len(labels_by_sequence):,}",
        f"- 标签冲突序列数：{len(conflicts):,}",
        f"- 跨数据划分序列数：{len(cross_split):,}",
        "",
        "## 当前划分",
        "",
    ]
    if split_counts:
        for name in ("train", "validation", "test"):
            report.append(f"- {name}: {split_counts[name]:,}")
        report.extend(["", "## 精确序列跨划分重叠", ""])
        for pair, count in pair_counts.items():
            report.append(f"- {pair}: {count} 个序列")
    else:
        report.append("未提供划分文件。")
    if cross_split:
        conclusion = (
            "当前划分存在完全相同序列跨划分，不能视为无泄漏测试集。"
            "建议删除或人工裁决标签冲突序列后，按唯一序列重新分层划分。"
        )
    elif split_counts:
        conclusion = (
            "当前划分在完全相同序列层面未发现 train/validation/test 重叠。"
            "源数据仍包含标签冲突序列；若它们未被划分文件引用，则应在方法中报告排除规则。"
        )
    else:
        conclusion = "未提供划分文件，因此无法判断 train/validation/test 之间是否存在泄漏。"
    report.extend([
        "",
        "## 结论",
        "",
        conclusion,
        "",
        f"冲突明细：`{conflict_file.name}`",
    ])
    (output_dir / "dataset_audit.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    print("\n".join(report))


if __name__ == "__main__":
    main()
