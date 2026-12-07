"""Shared helpers for the reproduction pipeline."""
from __future__ import annotations

import json
import os
import random
import sys
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]      # .../code
DEFAULT_CONFIG = ROOT / "config" / "config.yaml"


def load_config(path=None) -> dict:
    path = Path(path) if path else DEFAULT_CONFIG
    with open(path, encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_root"] = str(ROOT)
    paths = cfg.setdefault("paths", {})
    for key in ("workdir", "results_dir", "figures_dir", "raw_dir"):
        if key not in paths:
            paths[key] = {"workdir": "work", "results_dir": "results",
                          "figures_dir": "results/figures", "raw_dir": "data/raw"}[key]
        value = Path(paths[key])
        if not value.is_absolute():
            value = ROOT / value
        paths[key] = str(value)
        Path(paths[key]).mkdir(parents=True, exist_ok=True)
    return cfg


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
    try:
        import torch
        torch.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
    except Exception:
        pass


def log(stage: str, message: str, **extra) -> None:
    payload = dict(stage=stage, message=message, **extra)
    print(json.dumps(payload, ensure_ascii=False), flush=True)


def read_fasta_records(path) -> list[tuple[str, str]]:
    from .digest import iter_fasta
    return list(iter_fasta(str(path)))


def write_json(path, obj) -> None:
    Path(path).write_text(json.dumps(obj, indent=2, ensure_ascii=False), encoding="utf-8")


def require(path, hint: str = "") -> Path:
    p = Path(path)
    if not p.exists():
        raise SystemExit("missing input: %s%s" % (p, (" (" + hint + ")") if hint else ""))
    return p
