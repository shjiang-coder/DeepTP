"""Stage 04 - score a FASTA file with the trained DeepTp checkpoint.

    python -m pipeline.s04_predict --input results/digestion/all_enzyme_nr.fasta \
                                   --output results/predictions/proteome.tsv
"""
from __future__ import annotations

from .s03_train import predict

if __name__ == "__main__":
    raise SystemExit(predict())
