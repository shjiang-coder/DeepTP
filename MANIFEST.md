# MANIFEST — origin and verification of every part

| Path | Files | Origin | How it was verified |
|---|---|---|---|
| `deeptp_model/` | 35 | GitHub `shjiang-coder/DeepTP` (byte-identical to the local `DeepTp_repo/code/deeptp_model`) | 35/35 identical md5 |
| `deeptp_model/models/best_model_legacy.pth` | 1 | GitHub | Identical md5 (4,778,437 B) |
| `deeptp_model/models/best_model.pth` | 1 | Local `03.script\DeepTp_New20260925\best_model.pth` | 4,779,276 B; loads and produces metrics in this package |
| `pipeline/` | 10 | Local `DeepTp_repo/code/pipeline` (absent on GitHub) | `tests/selftest.py` passes 11/11 |
| `config/` | 2 | Local `DeepTp_repo/code/config` | `expected_merged` changed from 910735 to 1095850 |
| `tests/` (root) | 3 | Local `DeepTp_repo/code/tests` | Executed in this package |
| `01_…`–`06_…` (R) | 16 | GitHub | Copied unchanged |
| `data/` | 3 | Local `DeepTp_repo/code/data` (manifest and checksums; no bulk raw data) | `checksums.sha256` |
| `deeptp_model/data/` | 4 | GitHub (`Toxin_nonToxin.csv`, two split files, RA_BA FASTA) | Upstream, unchanged |
| `results/`, `work/` | 0 | Created at run time | — |
| `README.md` | 1 | **Written for this package** | — |
| `GAPS.md` | 1 | **Written for this package** | — |
| `MANIFEST.md` | 1 | **Written for this package** | — |
| `Makefile` | 1 | **Written for this package** | — |
| `.gitignore` | 1 | **Written for this package** | — |
| `docs/VERIFICATION.md` | 1 | **Written for this package** (all numbers produced on this machine) | Commands are given in the file |
| `docs/UPLOAD_TO_GITHUB.md` | 1 | **Written for this package** | — |
| `docs/GitHub_README_original.md` | 1 | Upstream root README, archived copy | Reference only |
| `REPRODUCTION.md`, `CITATION.cff`, `LICENSE`, `environment.yml`, `requirements.txt` | 5 | Local `DeepTp_repo/code` | `requirements.txt` now pins biopython==1.88 |

## Provenance note on translations

The Markdown documents in this package were originally written in Chinese and have been translated into English. Numbers, table structures and commands were preserved verbatim during translation, so any figure quoted here can still be traced back to the original analysis. `docs/GitHub_README_original.md` is retained as an archival copy of the upstream README.

## Environment

- Python 3.12.14
- numpy 2.3.5 / pandas 3.0.1 / scipy 1.18.1 / scikit-learn 1.9.1 / torch 2.14.0+cpu / xgboost 3.4.1 / biopython 1.88 / PyYAML 6.0.3 / pytest 8.4.2
- Windows 11; Linux works equally well (all descriptor models and evaluations run without a GPU)
