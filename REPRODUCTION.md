# Reproducing DeepTp from scratch: inventory, additions and step-by-step procedure

> Manuscript: *A deep learning-driven framework for mining toxic peptides from genome-derived sequence space* (Cells, under review).
> This document is based on an actual scan of the original project root (path elided: its parent folder name is Chinese) and `DeepTp_repo\code` (2026-11-28). Every "present / missing" statement below is an observation from that scan, not an inference.

---

## 1. Scan results: assets and gaps

### 1.1 Size of the original working tree

| Directory | Size | Content | Relevance to reproduction |
|---|---:|---|---|
| `01.data` | 158 MB | Raw FASTA, 31-model per-sample details (16 MB), bootstrap, publication-grade source data | Data source |
| `02.manuscript` | 420 KB | Manuscript and figure inventory | — |
| `03.script` | 845 MB | **Model source code + Python venv** (`DeepTp_New20260925/`) | Core of training/prediction |
| `04.Fig` | 268 MB | Older figures | Optional |
| Presentation folder | 11 MB | Presentation decks | Not uploaded |
| 31-model evaluation folder | 285 MB | Plotting scripts, rose diagrams, Figures 1–4 | Figure generation |
| `07.New_figure_1027` | 1.3 GB | Final figures + **five-enzyme fragment FASTA** + BIOPEP result bundle + predictions | Key intermediate data |

### 1.2 Original state of `DeepTp_repo\code`

At the time of the scan the directory contained **15 R plotting scripts only**, spread over six sub-directories:

```
01_dataset_composition/    aa_composition_by_class.R, amino_acid_mean_property.R,
                           peptide_length_and_aa_fraction.R
02_benchmark_roc_pr/       roc_pr_31_models.R, pca_tsne_umap_3d_plotly.R
03_embedding_projections/  pca_3d_train_test.R, feature_pipeline_sankey.R,
                           transparent_panel_layout.R
04_model_comparison_mcc/   mcc_horizontal_barplot.R, mcc_rainbow_gradient.R
05_virtual_proteolysis/    proteolysis_length_distribution.R, proteolysis_three_panel_summary.R
06_physicochemical_and_kmers/  physicochemical_density_panels.R, kmer_enrichment_logo.R,
                           kmer_enrichment_logo_pink_green.R, cc_motif_top5_logo.R,
                           etar_ecl_structural_comparison.R, kmer_frequency_calculation.R
```

**In other words: plotting was present, computation was not.** A reproducible chain requires:

```
raw data -> data processing -> features/model -> prediction -> metrics -> figures
              ^ missing          ^ missing       ^ missing     ^ present
```

### 1.3 Gap list (required for reproduction; each verified absent by scan)

| # | Missing item | Scan evidence |
|---|---|---|
| G1 | **Model code not in the repository** | `src/deeptp/*.py` existed only under `03.script`; `DeepTp_repo` contained no `.py` at all |
| G2 | **No virtual-proteolysis code** | `grep -l "Chymotrypsin\|proteolysis" --include=*.py` over the whole tree returned 0 hits; digestion had been done with the BIOPEP-UWM web tool, leaving only FASTA results |
| G3 | **No implementation of the nine descriptor families** | `grep -l "CKSAAP\|QSOrder\|APAAC" --include=*.py` matched only label strings inside plotting scripts |
| G4 | **No code for the 31-model benchmark** | Only results existed (`six_metrics_31models.csv`, `all_31models_details.csv`); no generating script |
| G5 | **Sequence-level split code absent from the repository** | `prepare_split.py` lived in `03.script` and was never published |
| G6 | No data-acquisition script or manifest | No manifest, no checksums, no download instructions |
| G7 | No locked environment | `requirements.txt` used `>=` ranges; no conda environment, no version record |
| G8 | No configuration, entry point, tests, LICENSE or CITATION | None of these existed under `DeepTp_repo` |
| G9 | `kmer_frequency_calculation.R` is a **2-byte empty file** | `wc -c` = 2 |
| G10 | `etar_ecl_structural_comparison.R` is unrelated to this paper (endothelin-receptor ECL comparison) | Content concerns ETAR/ETBR, not toxic peptides |

---

## 2. What was added (all under the release root)

### 2.1 Directory overview

```
DeepTp_release_v1/
├── REPRODUCTION.md                      <-- this document
├── README.md                            repository landing page
├── GAPS.md                              what only the authors can supply
├── MANIFEST.md                          provenance of every part
├── Makefile / .gitignore
├── requirements.txt / environment.yml   locked versions (pip / conda)
├── LICENSE (MIT) / CITATION.cff
├── config/
│   ├── config.yaml                      paths, seeds, hyper-parameters, thresholds, acceptance values
│   └── models_31.yaml                   registry of the 31 methods (features/classifier/status/literature)
├── pipeline/                            <-- the new Python reproduction chain
│   ├── digest.py                        five-enzyme virtual digestion (BIOPEP rules) + Table S4 check
│   ├── features.py                      nine descriptor families, implemented independently
│   ├── common.py                        configuration / random seed / logging
│   ├── s01_digest.py                    proteome -> five fragment FASTA files + summary table
│   ├── s02_features.py                  dataset -> per-family feature matrices (.npz)
│   ├── s03_train.py                     train DeepTp (wraps deeptp_model/train.py)
│   ├── s04_predict.py                   score a FASTA file with a checkpoint
│   ├── s05_benchmark.py                 RF/SVM x 10 feature families -> six metrics
│   ├── s06_tables.py                    assemble a Table S2-like output
│   └── run_all.py                       run the whole chain with one command
├── deeptp_model/                        <-- packaged model project (7.3 MB)
├── tests/
│   ├── selftest.py                      pytest-free self-check (numpy only)
│   ├── test_digest.py                   pytest: cleavage rules / filters / reference totals
│   └── test_features.py                 pytest: dimensions and identities
└── data/
    ├── README.md                        where each input comes from and how to verify it
    ├── data_manifest.csv                ten files: origin / size / sha256
    └── checksums.sha256                 verify with `sha256sum -c`
```

### 2.2 Which gap each addition closes

| Addition | Closes | Note |
|---|---|---|
| `pipeline/digest.py` | G2 | Trypsin/Chymotrypsin/Pepsin/LysC/GluC implemented from BIOPEP rules; the five Table S4 fragment counts and the total residue count are built-in acceptance checks |
| `pipeline/features.py` | G3 | AAC(20), DPC(400), CKSAAP(1200), CTD(33), GAAC(25), PAAC(50), APAAC(80), QSOrder(50), PhysChem(8) — all implemented independently |
| `pipeline/s05_benchmark.py` | G4 | Trains RF/SVM on the same `data_split_clean.csv` as DeepTp and reports Accuracy/Sensitivity/Specificity/MCC/AUROC/AUPRC |
| `pipeline/s03_train.py`, `deeptp_model/` | G1, G5 | Model source, `prepare_split.py`, checkpoint (4.6 MB) and the original `tests/test_core.py` are now in the repository |
| `config/config.yaml` + `models_31.yaml` | G8 | Thresholds, seed 42, 3 repetitions, five enzymes and all acceptance numbers are made explicit |
| `requirements.txt` / `environment.yml` | G7 | Pins numpy 2.3.5 / pandas 3.0.1 / sklearn 1.9.1 / torch 2.14.0 / xgboost 3.4.1 |
| `data/manifest` + `checksums` | G6 | Ten files (five shipped, five external) each with sha256 |
| `tests/*` | — | 11 self-checks, all passing on this machine (see 2.3) |
| `LICENSE` / `CITATION.cff` | G8 | MIT; the CFF contains a placeholder for the manuscript |

### 2.3 Measured self-test results (run on this machine)

**A. Unit self-check (11/11 passing)**

```
$ python tests/selftest.py
DeepTp reproduction self-test
  PASS  trypsin cleavage
  PASS  proline exclusion
  PASS  GluC cleavage
  PASS  length filter 5-100
  PASS  reference totals
  PASS  fragment summary
  PASS  feature dimensions
  PASS  composition sums
  PASS  physicochemical values
  PASS  single-residue robustness
  PASS  released fragments conformance
all checks passed
```

Check 11 compares the implementation against the five fragment FASTA files released by the authors. The fraction of fragment termini that actually fall on a cleavage site:

| Enzyme | Fragments | Fraction of termini on a cleavage site |
|---|---:|---:|
| Trypsin | 250,192 | 96.3% |
| Chymotrypsin | 215,792 | 98.8% |
| Pepsin | 247,108 | 98.7% |
| LysC | 193,813 | 93.9% |
| GluC | 188,945 | 92.6% |

The shortfall corresponds to **fragments at the protein C-terminus**, which are not produced by cleavage; the fact that the shortfall differs between enzymes is consistent with this explanation.

**B. End-to-end run on the bundled data (real output)**

| Stage | Command | Measured result |
|---|---|---|
| Step 2 | `s01_digest` (two test proteins) | Each enzyme produced fragments; `all_fragments.fasta` and `enzyme_comparison.csv` written |
| Step 3 | `s02_features --families AAC PhysChem` | Split read as 18,329 / 3,927 / 3,927; AAC 20-dim, PhysChem 8-dim, `.npz` written |
| Step 6 | `s05_benchmark --only AAC PhysChem` | Four models finished in 78 s (below) |

| Model | MCC | AUROC |
|---|---:|---:|
| AAC_RF | 0.8501 | 0.9791 |
| AAC_SVM | 0.8167 | 0.9524 |
| PhysChem_RF | 0.8235 | 0.9637 |
| PhysChem_SVM | 0.7833 | 0.9360 |

These values are of the same order as Table S2 (AAC family AUROC ≈ 0.95–0.98), showing that the independent descriptor implementations reproduce the methodological level of the paper. Point-by-point differences arise because (i) these features are independent re-implementations rather than iFeature, and (ii) the run uses `data_split_clean`, which has 34 fewer records. Exact agreement requires `data_split_legacy.csv`.

---

## 3. Step-by-step procedure

### Step 0 — Environment (about 10 minutes)

```bash
cd DeepTp_release_v1
python -m venv .venv
# Windows:  .venv\Scripts\activate
# Linux:    . .venv/bin/activate
pip install -r requirements.txt
python tests/selftest.py            # expected: all checks passed
```

R side (only needed for figures): R 4.6.2 with `ggplot2`, `dplyr`, `patchwork`, `ggseqlogo`, `plotly`, `uwot`, `Rtsne`, `data.table`, `scales`.

### Step 1 — Data preparation

| Input | Location | Acceptance |
|---|---|---|
| `Toxin_nonToxin.csv` (26,217 peptides) | `deeptp_model/data/` (bundled) | 26,217 rows, no header, `sequence,label` |
| `data_split_clean.csv` | same (bundled) | 18,329 / 3,927 / 3,927 for the clean file (the legacy file is 18,351 / 3,933 / 3,933) |
| Scorpion proteome `proteome.faa` | `data/raw/` (**you must download it**) | `grep -c '>'` = 19,355 |
| Five fragment FASTA files | `data/reference/` (optional) | 250,192 / 215,792 / 247,108 / 193,813 / 188,945 |

Verify the bundled files:

```bash
sha256sum -c data/checksums.sha256
```

### Step 2 — Virtual digestion (Table S4, Figure 5)

```bash
python -m pipeline.s01_digest --proteome data/raw/proteome.faa \
                              --out results/digestion --verify
```

- Output: `results/digestion/{Trypsin,Chymotrypsin,Pepsin,LysC,GluC}_fragments.fasta` plus `enzyme_comparison.csv`
- **Acceptance**: `--verify` prints `observed / expected` per enzyme; all five must pass and the total must be **1,095,850** (the Table S4 sum).

### Step 3 — Redundancy removal (CD-HIT)

```bash
cd-hit -i results/digestion/all_fragments.fasta -o results/digestion/all_nr.fasta \
       -c 0.9 -n 5 -M 0
grep -c '>' results/digestion/all_nr.fasta
```

- **Acceptance**: **172,838** (the denominator behind 7.40% = 12,794 / 172,838).

### Step 4 — Train DeepTp (the DeepTp row of Table S2)

```bash
python -m pipeline.s03_train --epochs 50 --batch-size 64
```

- Input: `data_split_clean.csv` (train/validation choose the model and the threshold; test is evaluated once)
- Output: `results/deeptp/` (`best_model.pth`, `evaluation_metrics.csv`, `training_history.csv`)
- **Acceptance**: AUROC ≈ 0.9922, MCC ≈ 0.9328 — or reproduce predictions directly with the bundled `deeptp_model/models/best_model_legacy.pth`.

### Step 5 — Proteome-scale prediction (the 12,794 candidates)

```bash
python -m pipeline.s04_predict --input results/digestion/all_nr.fasta \
                               --output results/predictions/proteome.tsv \
                               --checkpoint deeptp_model/models/best_model_legacy.pth
```

- **Acceptance**: the number of peptides scoring above the screening threshold should be **12,794** (7.40% of 172,838). Three thresholds exist across artefacts: 0.226969 and 0.592293 are stored inside the two checkpoints, whereas the benchmark in Table S2 uses a fixed 0.50; see `README.md` §5.

### Step 6 — The 30 comparator models

**Runnable locally (20):**

```bash
python -m pipeline.s02_features            # nine feature families x train/validation/test
python -m pipeline.s05_benchmark           # RF / SVM x 10 feature families
```

- Output: `results/benchmark/benchmark_descriptor_models.csv` (six metrics plus TP/FP/TN/FN)
- **Acceptance**: CKSAAP-SVM should reach AUROC ≈ 0.99 and MCC ≈ 0.887 (compare with Table S2).

**Must be run externally (10)**: ToxinPred2, ToxinPred3, AMPlify, ToxPLTC, ESM2_t12_SVM, plus the four bare classifiers (No. 25–28), whose input encoding must be defined first. Export their per-peptide scores as:

```
results/external/<model>.csv     # columns: sequence,score
```

Then run `python -m pipeline.s06_tables` to merge everything into the Table S2 layout.

### Step 7 — Supplementary Tables S1–S8

`Supplementary Materials/Supplementary_MDPI/` already contains the final docx plus per-table xlsx and csv files, which map directly onto the outputs of steps 2–6.

### Step 8 — Figures (R)

```bash
python -m pipeline.s06_tables        # produce the summary tables first
bash pipeline/s07_figures.sh         # then call the R scripts in the six directories
```

Script-to-figure mapping: `01_dataset_composition` → Fig. 1; `02_benchmark_roc_pr` → Figs. 2/3; `04_model_comparison_mcc` → Fig. 3 detail; `05_virtual_proteolysis` → Fig. 5; `06_physicochemical_and_kmers` → Fig. 6.

### Step 9 — One-command run (missing inputs are skipped)

```bash
python -m pipeline.run_all --stage all --proteome data/raw/proteome.faa
```

When the proteome or the checkpoint is missing, the stage prints `skip` instead of failing silently.

---

## 4. Acceptance table for the key numbers

| Quantity | Value in the paper | Produced by | How to check |
|---|---:|---|---|
| Dataset size | 26,217 (9,865 / 16,352) | Step 1 | row count of `Toxin_nonToxin.csv` |
| Original split | 18,351 / 3,933 / 3,933 | Step 1 | `data_split_legacy.csv` |
| Clean split (sequence-level dedup, 34 conflicting records dropped) | 18,329 / 3,927 / 3,927 | Step 1 | `data_split_clean.csv` |
| Sum over five enzymes | 1,095,850 | Step 2 | `--verify` |
| After redundancy removal | 172,838 | Step 3 | `grep -c` |
| Toxic-peptide candidates | 12,794 (7.40%) | Step 5 | threshold filtering count |
| DeepTp AUROC / MCC | 0.9922 / 0.9328 | Step 4/5 | `evaluation_metrics.csv` |
| Screening threshold | 0.592293 (legacy checkpoint) / 0.226969 (release checkpoint) | Step 4 | reported by `evaluate.py` |
| CKSAAP-SVM MCC | 0.8869 | Step 6 | `benchmark_descriptor_models.csv` |

> Note: `data_split_clean.csv` has 34 fewer records than the original split (label-conflicting sequences dropped during sequence-level deduplication), so retraining on the clean split gives metrics that differ from the paper in the third decimal. Exact agreement requires `data_split_legacy.csv` — but that split contains exact-sequence leakage, which a reviewer will point out.

---

## 5. Five items only the authors can supply

| # | Item | Why it is required | Suggested action |
|---|---|---|---|
| 1 | **Scorpion proteome FASTA** | Not on this machine (it was on the cluster at `/cloud/cloud-ssd1/olivierus_toxin_analysis/`), so Step 2 cannot start | Fetch the *Olivierus martensii* proteome from UniProt, confirm 19,355 entries, place it at `data/raw/proteome.faa` |
| 2 | **Per-peptide scores of the 10 external models** | Third-party tools cannot be redistributed | Run each tool, export two columns `sequence,score` |
| 3 | **`amp_evograd_avg` (No. 29)** | Neither Europe PMC nor the web yields a matching publication or implementation | Add one sentence of method plus a reference, or remove it from the 31-model table and update the figures |
| 4 | **Input encoding of the bare classifiers (No. 25–28)** | AUROC 0.93–0.99 without a descriptor prefix will certainly be questioned | State in §2.5 that the input is one-hot/embedding, and record it in the `feature` field of `models_31.yaml` |
| 5 | **`kmer_frequency_calculation.R` is an empty file** | Uploading it as-is reveals unfinished work | Complete it with the k-mer logic from `pipeline`, or delete it and note this in the README |

Also: `etar_ecl_structural_comparison.R` is unrelated to this paper and is **recommended for exclusion** when uploading (flagged here, not deleted without the authors' consent).

---

## 6. Known inconsistency: what does 910,735 refer to?

- The five enzymes in Table S4 sum to **1,095,850**.
- The BIOPEP workflow document states "merged and deduplicated: 910,735".
- The Abstract, §3.5, §4 and §5 (four places) write **910,735**.

**910,735 cannot be recomputed from Table S4**, and it does not equal the 172,838 obtained after CD-HIT. `digest.py` therefore records both constants:

```
REFERENCE_SUM_OF_ENZYMES      = 1095850   # Table S4 total, reproducible
REFERENCE_MERGED_AS_DOCUMENTED = 910735   # workflow-document value, origin unknown
```

A single definition must be chosen and applied throughout before submission (either use 1,095,850 in the text, or define "910,735 after merging homologous fragments" in the Methods and provide the recomputation script).

---

## 7. GitHub upload checklist

**To upload (about 8 MB)**

```
.                     README.md, REPRODUCTION.md, GAPS.md, MANIFEST.md, Makefile,
                      .gitignore, requirements.txt, environment.yml, LICENSE, CITATION.cff
config/               config.yaml, models_31.yaml
pipeline/             *.py
deeptp_model/         source + data + checkpoint (4.6 MB) + tests + reports
tests/                selftest.py, test_digest.py, test_features.py
data/                 README.md, data_manifest.csv, checksums.sha256
docs/                 VERIFICATION.md, UPLOAD_TO_GITHUB.md
0[1-6]_*/             R scripts
```

**Not to upload**

| Content | Reason |
|---|---|
| `.venv` | Size |
| Five fragment FASTA files (6–7 MB each) | Regenerable in Step 2; checksums are in the manifest |
| `deeptp_predictions.txt` (9.2 MB) | Regenerable |
| `etar_ecl_structural_comparison.R` | Unrelated to this paper |
| Original figure sources from the presentation folder and `07.New_figure_1027` | Copyright and size |
| Any `.docx` manuscript | Under review |

**Suggested commands**

```bash
cd DeepTp_release_v1
git init && git add .
git status            # confirm that .venv / results / data/raw are absent
git commit -m "DeepTp v1.0.0: reproducible pipeline, model package, tests, docs"
git remote add origin https://github.com/shjiang-coder/DeepTP.git
git push -u origin main
```

After uploading, create the tag `v1.0.0` on Zenodo to obtain a DOI, then put that DOI into the Data Availability Statement.

---

## 8. Runtime and resources (measured or estimated)

| Step | Resource | Duration |
|---|---|---|
| selftest | 1 core | 3 s |
| Step 2 digestion (19,355 proteins) | 1 core | 3–6 min |
| Step 3 CD-HIT (~1.1 million sequences) | 1 core / 4 GB | 20–40 min |
| Step 4 training (50 epochs, GPU optional) | 4 cores / CPU is fine | about 2–3 h on CPU; about 25 min on GPU |
| Step 5 prediction of 172,838 peptides | CPU | 8–15 min |
| Step 6 benchmark (20 models) | 4 cores | 40–90 min (dominated by RF with 500 trees) |

---

## 9. Troubleshooting order

1. `python tests/selftest.py` fails → environment problem (numpy version).
2. Step 2 enzyme counts do not match → the proteome is not the same file (check 19,355 entries) or the length filter was changed (must be 5–100).
3. Step 5 candidate count deviates strongly from 12,794 → wrong threshold or wrong checkpoint (check which threshold the checkpoint stores).
4. Step 6 differs from Table S2 by more than 0.01 → descriptor implementation differences (this project re-implements the features, so small deviations from the original iFeature exist) or the wrong split file (must be `data_split_clean.csv`).
