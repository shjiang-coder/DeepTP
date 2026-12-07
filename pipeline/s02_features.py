"""Stage 02 - descriptor matrices for the labelled dataset.

Reads the unlabelled-format label file (sequence,label without header, as in
data/Toxin_nonToxin.csv), plus the split file produced by
deeptp_model/prepare_split.py, and writes one .npz per feature family:

    results/features/AAC.npz  ->  X_train, y_train, X_test, y_test, X_val, y_val
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from . import features
from .common import load_config, log, require


def load_dataset(data_csv, split_csv):
    data = pd.read_csv(data_csv, header=None, names=["sequence", "label"])
    data["sequence"] = data["sequence"].astype(str).str.strip().str.upper()
    split = pd.read_csv(split_csv)
    merged = split.merge(data, left_on="row_index", right_index=True,
                         suffixes=("", "_y"))
    return merged


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", help="CSV with sequence,label (no header)")
    ap.add_argument("--split", help="CSV from prepare_split.py")
    ap.add_argument("--out", default=None)
    ap.add_argument("--families", nargs="*", default=None)
    args = ap.parse_args(argv)

    cfg = load_config()
    data_csv = args.data or cfg["paths"]["dataset"]
    split_csv = args.split or cfg["paths"]["split"]
    out = Path(args.out or Path(cfg["paths"]["results_dir"]) / "features")
    out.mkdir(parents=True, exist_ok=True)

    require(data_csv)
    require(split_csv)
    frame = load_dataset(data_csv, split_csv)
    families = args.families or list(features.FEATURES)

    partitions = {}
    for name in ("train", "validation", "test"):
        sub = frame[frame["split"] == name]
        partitions[name] = (sub["sequence"].tolist(),
                            sub["label"].astype(int).to_numpy())
        log("s02", "partition", name=name, n=len(sub))

    for family in families:
        arrays = {}
        for name, (seqs, labels) in partitions.items():
            arrays["X_" + name] = features.compute(family, seqs)
            arrays["y_" + name] = labels
        path = out / ("%s.npz" % family)
        np.savez_compressed(path, **arrays)
        log("s02", "encoded", family=family, dim=int(arrays["X_train"].shape[1]),
            file=str(path))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
