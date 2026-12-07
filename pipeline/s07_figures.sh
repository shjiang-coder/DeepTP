#!/usr/bin/env bash
# Stage 07 - regenerate the manuscript figures from the analysis outputs.
# Requires R 4.6.2 with ggplot2, dplyr, patchwork, ggseqlogo, plotly, uwot,
# Rtsne, data.table, scales.  Run after `python -m pipeline.s06_tables`.
set -euo pipefail

RSCRIPT="${RSCRIPT:-Rscript}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
OUT="${OUT:-$HERE/results/figures}"
mkdir -p "$OUT"

run() {  # run <script> <label>
  echo "==> $2"
  "$RSCRIPT" "$HERE/$1"
}

# Figure 1 - dataset composition
run 01_dataset_composition/aa_composition_by_class.R          "Fig1 amino-acid composition"
run 01_dataset_composition/peptide_length_and_aa_fraction.R   "Fig1 length / AA fractions"

# Figure 2/3 - benchmark, projections
run 02_benchmark_roc_pr/roc_pr_31_models.R                    "Fig2 ROC/PR 31 models"
run 02_benchmark_roc_pr/pca_tsne_umap_3d_plotly.R             "Fig2/3 PCA-tSNE-UMAP"
run 03_embedding_projections/pca_3d_train_test.R              "Fig3 PCA train/test"
run 03_embedding_projections/feature_pipeline_sankey.R        "Fig3 feature flow sankey"

# Model comparison
run 04_model_comparison_mcc/mcc_horizontal_barplot.R          "MCC bar plot"
run 04_model_comparison_mcc/mcc_rainbow_gradient.R            "MCC gradient plot"

# Figure 5 - virtual proteolysis
run 05_virtual_proteolysis/proteolysis_length_distribution.R  "Fig5 length distribution"
run 05_virtual_proteolysis/proteolysis_three_panel_summary.R  "Fig5 three-panel summary"

# Figure 6 - physicochemical and kmers
run 06_physicochemical_and_kmers/physicochemical_density_panels.R "Fig6 physicochemical panels"
run 06_physicochemical_and_kmers/kmer_enrichment_logo.R           "Fig6 k-mer logo"
run 06_physicochemical_and_kmers/cc_motif_top5_logo.R             "Fig6 Cys motif logo"

echo "figures written under: $OUT"
