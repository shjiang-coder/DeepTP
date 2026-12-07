"""End-to-end runner.

    python -m pipeline.run_all --stage all

Stages (in order): digest -> features -> train -> benchmark -> predict -> tables
Each stage can be run alone, e.g. `--stage digest`. Stages that need external
inputs (proteome FASTA, trained checkpoint) are skipped with a message rather
than failing silently.
"""
from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from .common import load_config, log

STAGES = ["digest", "features", "train", "benchmark", "predict", "tables"]


def run(module: str, argv) -> None:
    cmd = [sys.executable, "-m", module] + argv
    log("run_all", "exec", cmd=" ".join(cmd))
    subprocess.run(cmd, check=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", default="all", choices=["all"] + STAGES)
    ap.add_argument("--proteome", default=None)
    ap.add_argument("--input", default=None, help="FASTA for prediction stage")
    ap.add_argument("--only-features", nargs="*", default=None)
    args = ap.parse_args(argv)

    cfg = load_config()
    chosen = STAGES if args.stage == "all" else [args.stage]

    for stage in chosen:
        if stage == "digest":
            proteome = args.proteome or cfg["paths"].get("proteome")
            if not proteome or not Path(proteome).exists():
                log("run_all", "skip digest (no proteome)", hint="pass --proteome or set paths.proteome")
                continue
            run("pipeline.s01_digest", ["--proteome", proteome,
                                        "--out", str(Path(cfg["paths"]["results_dir"]) / "digestion"),
                                        "--verify"])
        elif stage == "features":
            extra = ["--families"] + args.only_features if args.only_features else []
            run("pipeline.s02_features", extra)
        elif stage == "train":
            run("pipeline.s03_train", [])
        elif stage == "benchmark":
            run("pipeline.s05_benchmark", [])
        elif stage == "predict":
            if not args.input:
                log("run_all", "skip predict (no --input FASTA)")
                continue
            run("pipeline.s04_predict", ["--input", args.input,
                                         "--output", str(Path(cfg["paths"]["results_dir"]) /
                                                         "predictions" / "proteome.tsv")])
        elif stage == "tables":
            run("pipeline.s06_tables", [])

    log("run_all", "finished", stages=chosen)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
