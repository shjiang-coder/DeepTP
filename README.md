# DeepTp — Toxic Peptide Prediction

Code, figure source data and supplementary tables accompanying the manuscript
**“DeepTp: A convolution–recurrent–attention hybrid framework for toxic peptide prediction”**
(Shihe Jiang, Anqiang Jia).

---

## 1. What is in this repository

```
./
  01_dataset_composition/          dataset overview: composition, length, amino-acid usage
  02_benchmark_roc_pr/             31-model ROC/PR benchmarking on the held-out test set
  03_embedding_projections/        PCA / t-SNE / UMAP projections and the feature-pipeline sankey
  04_model_comparison_mcc/         MCC ranking (horizontal bar chart, rainbow-gradient version)
  05_virtual_proteolysis/          in silico proteolysis of the East Asian scorpion proteome
  06_physicochemical_and_kmers/    physicochemical density panels, k-mer enrichment logos
tables/                            TableS1–TableS7 (CSV), one file per supplementary table
source_data/                       large per-panel source data (coordinates, raw frequency tables)
docs/manifest_final.csv             mapping: repository path -> original working file
                                   (including the Chinese-named .txt scripts)
```

Every directory name states **what analysis it performs**, not which figure it belongs to, so the
code can be read independently of the manuscript layout.

---

## 2. Directory-by-directory description

### `01_dataset_composition/`
Describes the curated dataset itself.

| Script | Analysis | Input | Output |
|---|---|---|---|
| `aa_composition_by_class.R` | Mean amino-acid composition of toxic vs non-toxic peptides, with 95% CI error bars | per-class composition table | `amino_acid_composition.png` (600 dpi) |
| `peptide_length_and_aa_fraction.R` | Peptide length distribution and amino-acid fraction comparison | length/fraction table | length + fraction panels |
| `amino_acid_mean_property.R` | Mean hydrophobicity / hydrophilicity per amino acid, toxic vs non-toxic | property table | bar chart |

### `02_benchmark_roc_pr/`
Head-to-head comparison of DeepTp with 30 published methods.

| Script | Analysis | Output |
|---|---|---|
| `roc_pr_31_models.R` | ROC and PR curves for all 31 models, AUROC/AUPRC ranking | `Figure2_ROC_PR.pdf/.png` |
| `pca_tsne_umap_3d_plotly.R` | Interactive 3-D projections (PCA / t-SNE / UMAP × train/test) via plotly | standalone `.html` (+ optional PNG via orca) |

### `03_embedding_projections/`
How the 31 methods cluster in representation space, and how their feature pipelines differ.

| Script | Analysis | Output |
|---|---|---|
| `pca_3d_train_test.R` | 3-D PCA of learned representations, train vs test, translucent scatter | PDF + 300 dpi PNG |
| `feature_pipeline_sankey.R` | Sankey diagram mapping 31 models → feature dimension → feature category → algorithm class | `Figure1_Sankey_Pillar3_Widened.pdf/.png` |
| `transparent_panel_layout.R` | Panel layout helper producing transparent-background variant of the sankey | PDF/PNG with alpha |

### `04_model_comparison_mcc/`
Threshold-dependent comparison.

| Script | Analysis | Output |
|---|---|---|
| `mcc_horizontal_barplot.R` | MCC of the 31 models as a horizontal bar chart, colour ramp by rank | vector PDF + 300 dpi PNG |
| `mcc_rainbow_gradient.R` | Alternative rainbow-gradient rendering of the same MCC ranking (7 spectral anchors) | PDF + PNG |

### `05_virtual_proteolysis/`
Proteome-scale candidate generation.

| Script | Analysis | Output |
|---|---|---|
| `proteolysis_length_distribution.R` | Fragment-length distribution produced by the five proteases (truncated at 80 aa) | merged histogram |
| `proteolysis_three_panel_summary.R` | Three-panel summary (fragment count, mean length, length distribution) with pastel palette | Panel A/B/C PDFs |

### `06_physicochemical_and_kmers/`
Sequence-level interpretation of what the model has learned.

| Script | Analysis | Output |
|---|---|---|
| `physicochemical_density_panels.R` | Kernel-density comparison of 12 physicochemical properties, toxic vs non-toxic, panels a–l | PDF + 300 dpi PNG |
| `kmer_enrichment_logo.R` | k-mer enrichment logo plot (2–6 mers) | logo PDF/PNG |
| `kmer_enrichment_logo_pink_green.R` | Same logo with the pink/green publication palette | logo PDF/PNG |
| `cc_motif_top5_logo.R` | Top-5 cysteine-containing motif logos | motif logo |
| `kmer_frequency_calculation.R` | Raw k-mer counting used by the logo plots | `kmer{2..6}_frequency.csv` |
| `etar_ecl_structural_comparison.R` | Structural comparison of ETAR extracellular-loop regions (side analysis) | ECL figure |

---

## 3. Requirements

All scripts are written in **R (tested on R 4.2–4.6)**. Install the packages once:

```r
install.packages(c("ggplot2", "dplyr", "tidyr", "data.table", "scales",
                   "pROC", "PRROC", "ggrepel", "patchwork",
                   "RColorBrewer", "ggalluvial", "plotly"))
```

`requirements_R.txt` lists the same set for scripted installs:

```bash
Rscript -e 'install.packages(readLines("requirements_R.txt"))'
```

---

## 4. How to run

Each script is self-contained. Set the working directory to the repository root and run:

```bash
Rscript code/02_benchmark_roc_pr/roc_pr_31_models.R
```

Notes:

* Scripts read CSVs from `tables/` or `source_data/` using **relative** paths.
* Output figures are written to the current working directory as PDF and 300–600 dpi PNG.
* A few scripts still contain a `work_dir` variable inherited from the original analysis
  environment (`E:/DeepTp_project/manuscript_figures/...`). **Change it to your local path**
  before the first run — it is marked with an inline comment in each affected script.
* The script `pca_tsne_umap_3d_plotly.R` requires `plotly`; static export additionally needs
  the `orca` command-line utility.

---

## 5. Data

| Location | Content |
|---|---|
| `tables/TableS1…S7` | exactly the CSVs printed as supplementary tables S1–S7 |
| `source_data/` | large per-panel data: 3-D coordinates (26k rows), raw k-mer frequency tables (up to 2.9 M rows), per-peptide prediction scores (589k rows) |
| public sources | UniProt, ArachnoServer, ConoServer, ToxinPred; East Asian scorpion proteome as described in Methods |

The 58万-row prediction-score table and the million-row k-mer tables are **not** printed as
supplementary tables; they are provided as source data only, which is the MDPI-recommended
practice for machine-readable large tables.

---

## 6. Citation

```bibtex
@article{jiang2026deeptp,
  title   = {DeepTp: a convolution-recurrent-attention hybrid framework for toxic peptide prediction},
  author  = {Jiang, Shihe and Jia, Anqiang},
  journal = {[journal name]},
  year    = {2026},
  doi     = {[DOI]}
}
```

A machine-readable `CITATION.cff` is included for GitHub’s “Cite this repository” button.

---

## 7. License

MIT — see `LICENSE`. Copyright (c) 2026 Shihe Jiang, Anqiang Jia.

---

## 8. Notes on the file-name mapping

The original working files had Chinese names (e.g. `桑基图脚本.txt`, `MCC脚本.txt`).
They have been renamed to descriptive English identifiers for this repository.
`docs/manifest_final.csv` records the original working file of every script, so any figure can still be traced
back to the exact script that produced it during manuscript preparation.
