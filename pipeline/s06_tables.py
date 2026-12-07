"""Stage 06 - assemble the published tables from benchmark + external scores."""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from .common import load_config, log

REFERENCE_TABLE_S2 = "source: Supplementary Materials/TableS2_ROC_31models_ranked_metrics.csv"


def merge_external(results_dir: Path, threshold: float) -> pd.DataFrame:
    """Merge scores produced by external tools kept in results/external/."""
    ext_dir = results_dir / "external"
    frames = []
    if ext_dir.exists():
        for path in sorted(ext_dir.glob("*.csv")):
            frame = pd.read_csv(path)
            if {"sequence", "score"} - set(frame.columns):
                log("s06", "skip external file (need sequence,score)", file=str(path))
                continue
            frame["model"] = path.stem
            frames.append(frame)
    if not frames:
        return pd.DataFrame(columns=["sequence", "score", "model"])
    return pd.concat(frames, ignore_index=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--results-dir", default=None)
    ap.add_argument("--threshold", type=float, default=None)
    args = ap.parse_args(argv)

    cfg = load_config()
    results = Path(args.results_dir or cfg["paths"]["results_dir"])
    thr = args.threshold if args.threshold is not None else float(cfg["deeptp"]["threshold"])
    out = results / "tables"
    out.mkdir(parents=True, exist_ok=True)

    bench = results / "benchmark" / "benchmark_descriptor_models.csv"
    if not bench.exists():
        log("s06", "missing benchmark table - run s05_benchmark first")
        return 1
    frame = pd.read_csv(bench)

    deep = results / "deeptp" / "evaluation_metrics.csv"
    if deep.exists():
        d = pd.read_csv(deep)
        if len(d):
            row = d.iloc[-1].to_dict()
            row["model"] = "DeepTp"
            frame = pd.concat([frame, pd.DataFrame([row])], ignore_index=True)
            log("s06", "DeepTp metrics merged", MCC=row.get("MCC"))

    frame = frame.sort_values("AUROC", ascending=False)
    frame.to_csv(out / "tableS2_like_six_metrics.csv", index=False)
    log("s06", "written", file=str(out / "tableS2_like_six_metrics.csv"),
        n_models=len(frame), threshold=thr, reference=REFERENCE_TABLE_S2)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
