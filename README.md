# DeepTp — complete release package (v1.0)

This directory merges the **model source code from the GitHub repository** (`shjiang-coder/DeepTP`) with the **local reproduction pipeline** (pipeline / config / tests / documentation) into a single runnable package, and fills the parts that the upstream repository is missing.

- Manuscript: *A deep learning-driven framework for mining toxic peptides from genome-derived sequence space* (Cells, under review)
- Upstream repository: https://github.com/shjiang-coder/DeepTP
- Assembled: 2026-12-02

---

## 1. The chain in one picture

```
19,355 Mesobuthus martensii proteins
   │  pipeline/digest.py (BIOPEP rules for five enzymes)
   ├─> 1,095,850 fragments of 5–100 aa          (Table S4)
   │  CD-HIT at 90% identity
   ├─> 172,838 non-redundant peptides
   │  DeepTp scoring (deeptp_model/models/best_model.pth)
   └─> 12,794 candidates (thresholds: see section 5)
```

## 2. Layout

| Directory / file | Content | Origin |
|---|---|---|
| `deeptp_model/` | Model package: `src/deeptp/{model,data,training,splitting,evaluation,inference,metrics,reproducibility}.py`, `train.py` / `evaluate.py` / `predict.py`, `tests/`, checkpoint | GitHub (byte-identical to the local copy) |
| `pipeline/` | Digestion `digest.py`, nine descriptor families `features.py`, `s01_digest` … `s06_tables`, `run_all.py` | Added locally (absent upstream) |
| `config/` | `config.yaml` (paths, seeds, hyper-parameters, acceptance values), `models_31.yaml` (registry of the 31 methods) | Added locally |
| `tests/` | `selftest.py` (11 checks, numpy only), `test_digest.py`, `test_features.py` | Added locally |
| `01_…`–`06_…` | R scripts for Figures 1–6 | GitHub |
| `deeptp_model/models/` | `best_model.pth` (release), `best_model_legacy.pth` (old split) | Local + GitHub |
| `data/` | Dataset manifest and checksums (no bulk raw data) | Local + GitHub |
| `docs/` | `VERIFICATION.md` (measured numbers), `UPLOAD_TO_GITHUB.md` (what to publish) | New in this package |
| `GAPS.md` | **Still missing; must come from the authors** | New in this package |
| `MANIFEST.md` | Origin and verification of every part | New in this package |

## 3. Quick verification (3 minutes)

```bash
# dependencies (on Windows use .venv\Scripts\python)
pip install -r requirements.txt

# (1) logic self-check: 11 items, no GPU and no data needed
python tests/selftest.py

# (2) the model loads and produces metrics (reproduces the n = 3,933 legacy test set)
cd deeptp_model
python evaluate.py --data data/Toxin_nonToxin.csv \
                   --split data/data_split_legacy.csv \
                   --checkpoint models/best_model_legacy.pth \
                   --partition test --output ../results/legacy_test.json
```

Measured outcome: see `docs/VERIFICATION.md` — `MCC 0.89161 / AUC 0.98630 / Threshold 0.592293`.

## 4. Full reproduction

See `REPRODUCTION.md` (Steps 0–9, with an acceptance value for every step). Alternatively:

```bash
python -m pipeline.run_all --stage all --proteome data/raw/proteome.faa
```

Stages whose inputs are missing are skipped with a message rather than failing silently.

## 5. The three number conventions (**the easiest thing to get wrong**)

This package contains two checkpoints, three evaluation sets and three thresholds. They must be kept apart:

| Set | Partition | n | Threshold | Result | Source |
|---|---|---|---|---|---|
A | legacy test | 3,933 | **0.592293** (stored in the checkpoint) | MCC **0.8916** / AUC 0.9863 | `best_model_legacy.pth`, measured here |
B | legacy test | 3,933 | **0.226969** (stored in the checkpoint) | MCC 0.8890 / AUC **0.9981** | `best_model.pth`, measured here |
C | benchmark test set | **5,244** | **0.50** | MCC **0.9328** / AUC 0.9922 | Table S2 of the manuscript |

The manuscript text and Table S2 use set **C**. Sets A and B are the older conventions stored inside the checkpoints and must not be mixed with C. Details in `docs/VERIFICATION.md`.

## 6. Differences from the upstream repository

See `docs/UPLOAD_TO_GITHUB.md`: compared with GitHub, this package additionally contains `pipeline/`, `config/`, `tests/`, `environment.yml`, `REPRODUCTION.md`, a root `CITATION.cff`, and the release checkpoint `best_model.pth`. To bring the repository to a reproducible state, upload those items as listed in that document.

## 7. Licence

`LICENSE` retains the authors' original file (MIT). If a different licence is required, change it before publication — **this decision belongs to the authors**; see `GAPS.md` G5.
