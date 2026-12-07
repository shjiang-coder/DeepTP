"""Stage 03/04 - train DeepTp and score a FASTA with it.

Thin wrappers around the packaged model code in code/deeptp_model so that the
whole study runs from one entry point with one config file.

    python -m pipeline.s03_train              # train -> models/deeptp.pth
    python -m pipeline.s04_predict --input results/digestion/all_enzyme_nr.fasta \
                                    --output results/predictions/proteome.tsv
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from .common import ROOT, load_config, log, require


def _model_dir(cfg) -> Path:
    return Path(cfg["paths"].get("model_dir") or (ROOT / "deeptp_model"))


def train(argv=None):
    ap = argparse.ArgumentParser(prog="s03_train")
    ap.add_argument("--epochs", type=int, default=None)
    ap.add_argument("--batch-size", type=int, default=None)
    ap.add_argument("--learning-rate", type=float, default=None)
    ap.add_argument("--device", default=None)
    args = ap.parse_args(argv)

    cfg = load_config()
    hp = cfg["deeptp"]
    mdir = _model_dir(cfg)
    out = Path(cfg["paths"]["results_dir"]) / "deeptp"
    out.mkdir(parents=True, exist_ok=True)

    cmd = [sys.executable, str(mdir / "train.py"),
           "--data", str(mdir / "data" / "Toxin_nonToxin.csv"),
           "--split", str(mdir / "data" / "data_split_clean.csv"),
           "--output-dir", str(out),
           "--epochs", str(args.epochs or hp["epochs"]),
           "--batch-size", str(args.batch_size or hp["batch_size"]),
           "--learning-rate", str(args.learning_rate or hp["learning_rate"]),
           "--seed", str(cfg["project"]["seed"])]
    if args.device or hp.get("device"):
        cmd += ["--device", str(args.device or hp["device"])]
    log("s03", "running", cmd=" ".join(cmd))
    subprocess.run(cmd, check=True, cwd=str(mdir))
    log("s03", "done", output=str(out))
    return 0


def predict(argv=None):
    ap = argparse.ArgumentParser(prog="s04_predict")
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--checkpoint", default=None)
    args = ap.parse_args(argv)

    cfg = load_config()
    mdir = _model_dir(cfg)
    ckpt = Path(args.checkpoint or cfg["deeptp"]["checkpoint"])
    if not ckpt.is_absolute():
        ckpt = mdir / ckpt
    require(ckpt, "train first or set deeptp.checkpoint in config/config.yaml")
    Path(args.output).parent.mkdir(parents=True, exist_ok=True)

    cmd = [sys.executable, str(mdir / "predict.py"),
           "--checkpoint", str(ckpt),
           "--input", args.input,
           "--output", args.output]
    log("s04", "running", cmd=" ".join(cmd), n_input=None)
    subprocess.run(cmd, check=True, cwd=str(mdir))
    log("s04", "done", output=args.output)
    return 0


if __name__ == "__main__":
    sys.exit(train() if (sys.argv[0].endswith("s03_train.py")) else predict())
