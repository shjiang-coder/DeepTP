"""Stage 05 - benchmark classical models on the fixed hold-out split.

Reproduces the descriptor-based rows of Table S2 (AAC/DPC/CKSAAP/CTD/GAAC/
PAAC/APAAC/QSOrder/PhysChem/AAC+DPC x {RF, SVM}) using the same split file as
DeepTp. External tools (ToxinPred2/3, AMPlify, ToxPLTC, ESM-2 embedding model)
are not redistributable; run them separately and drop their per-residue scores
into results/external/ as <model>.csv with columns
    sequence,score      (probability of toxicity)

Usage
-----
python -m pipeline.s05_benchmark
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (accuracy_score, average_precision_score,
                             confusion_matrix, matthews_corrcoef,
                             roc_auc_score)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from .common import load_config, log, set_seed

CLASSIFIERS = {
    "RF": lambda seed: RandomForestClassifier(
        n_estimators=500, max_features="sqrt", n_jobs=-1, random_state=seed),
    "SVM": lambda seed: make_pipeline(StandardScaler(),
                                      SVC(probability=True, random_state=seed)),
    "LR": lambda seed: make_pipeline(StandardScaler(),
                                     LogisticRegression(max_iter=2000)),
}

FEATURE_SETS = {
    "AAC": ["AAC"], "DPC": ["DPC"], "CKSAAP": ["CKSAAP"], "CTD": ["CTD"],
    "GAAC": ["GAAC"], "PAAC": ["PAAC"], "APAAC": ["APAAC"],
    "QSOrder": ["QSOrder"], "PhysChem": ["PhysChem"], "AAC+DPC": ["AAC", "DPC"],
}


def six_metrics(y_true, y_score, threshold=0.5) -> dict:
    y_pred = (y_score >= threshold).astype(int)
    tn, fp, fn, tp = confusion_matrix(y_true, y_pred, labels=[0, 1]).ravel()
    return dict(
        Accuracy=round(accuracy_score(y_true, y_pred), 4),
        Sensitivity=round(tp / max(tp + fn, 1), 4),
        Specificity=round(tn / max(tn + fp, 1), 4),
        MCC=round(matthews_corrcoef(y_true, y_pred), 4),
        AUROC=round(roc_auc_score(y_true, y_score), 4),
        AUPRC=round(average_precision_score(y_true, y_score), 4),
        TP=int(tp), FP=int(fp), TN=int(tn), FN=int(fn),
    )


def load_matrix(paths):
    parts = [np.load(p) for p in paths]
    feature_keys = ("X_train", "X_validation", "X_test")
    label_keys = ("y_train", "y_validation", "y_test")
    out = {}
    for key in feature_keys:
        out[key] = np.concatenate([p[key] for p in parts], axis=1)
    for key in label_keys:
        out[key] = parts[0][key]                    # identical across families
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--features-dir", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset of feature sets, e.g. AAC AAC+DPC")
    args = ap.parse_args(argv)

    cfg = load_config()
    seed = args.seed if args.seed is not None else int(cfg["project"]["seed"])
    set_seed(seed)
    feat_dir = Path(args.features_dir or Path(cfg["paths"]["results_dir"]) / "features")
    out = Path(args.out or Path(cfg["paths"]["results_dir"]) / "benchmark")
    out.mkdir(parents=True, exist_ok=True)

    rows = []
    sets = args.only or list(FEATURE_SETS)
    for name in sets:
        paths = [feat_dir / ("%s.npz" % f) for f in FEATURE_SETS[name]]
        missing = [p for p in paths if not p.exists()]
        if missing:
            log("s05", "skip (missing features)", model=name, missing=[str(m) for m in missing])
            continue
        mats = load_matrix(paths)
        for clf_name, factory in CLASSIFIERS.items():
            if name not in ("AAC+DPC",) and clf_name == "LR":
                continue                     # manuscript compares RF and SVM only
            model = factory(seed)
            model.fit(mats["X_train"], mats["y_train"])
            score = model.predict_proba(mats["X_test"])[:, 1]
            metrics = six_metrics(mats["y_test"], score)
            metrics.update(model="%s_%s" % (name.replace("+", ""), clf_name),
                           feature_set=name, classifier=clf_name)
            rows.append(metrics)
            log("s05", "evaluated", model=metrics["model"], MCC=metrics["MCC"],
                AUROC=metrics["AUROC"])

    if rows:
        frame = pd.DataFrame(rows)
        frame.sort_values("AUROC", ascending=False, inplace=True)
        frame.to_csv(out / "benchmark_descriptor_models.csv", index=False)
        log("s05", "written", file=str(out / "benchmark_descriptor_models.csv"),
            n_models=len(frame))
    else:
        log("s05", "no models evaluated - run s02_features first")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
