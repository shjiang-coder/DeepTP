#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(svglite)
  library(ragg)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript replot_amino_acid_sequence_mean.R <input_csv> <output_dir> [bootstrap_reps]")
}

input_csv <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[2]], winslash = "/", mustWork = TRUE)
bootstrap_reps <- if (length(args) >= 3L) as.integer(args[[3]]) else 2000L
if (!is.finite(bootstrap_reps) || bootstrap_reps < 200L) {
  stop("bootstrap_reps must be an integer >= 200")
}

aa_order <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1]]
aa_names <- c(
  A = "Ala", C = "Cys", D = "Asp", E = "Glu", F = "Phe",
  G = "Gly", H = "His", I = "Ile", K = "Lys", L = "Leu",
  M = "Met", N = "Asn", P = "Pro", Q = "Gln", R = "Arg",
  S = "Ser", T = "Thr", V = "Val", W = "Trp", Y = "Tyr"
)

raw <- read_csv(
  input_csv,
  col_names = c("sequence", "label"),
  col_types = cols(sequence = col_character(), label = col_double()),
  show_col_types = FALSE,
  progress = FALSE
) %>%
  mutate(
    source_row = row_number(),
    sequence = toupper(trimws(sequence)),
    sequence_length = nchar(sequence),
    valid_label = label %in% c(0, 1),
    valid_sequence = sequence_length > 0 & grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", sequence)
  )

excluded <- raw %>% filter(!valid_label | !valid_sequence)
if (nrow(excluded) > 0L) {
  write_csv(excluded, file.path(output_dir, "amino_acid_composition_excluded_rows.csv"))
}

dat <- raw %>%
  filter(valid_label, valid_sequence) %>%
  mutate(
    label = as.integer(label),
    class = factor(if_else(label == 1L, "Toxin", "Non-toxin"),
                   levels = c("Toxin", "Non-toxin")),
    sample_id = sprintf("seq_%06d", source_row)
  )

if (nrow(dat) == 0L || !all(c(0L, 1L) %in% unique(dat$label))) {
  stop("No valid two-class dataset remained after validation")
}

# Per-sequence AAC: each sequence contributes equally, irrespective of length.
count_matrix <- vapply(
  aa_order,
  function(aa) nchar(gsub(paste0("[^", aa, "]"), "", dat$sequence)),
  integer(nrow(dat))
)
colnames(count_matrix) <- aa_order
aac_matrix <- 100 * sweep(count_matrix, 1L, dat$sequence_length, "/")

per_sequence <- bind_cols(
  dat %>% select(sample_id, source_row, class, label, sequence_length, sequence),
  as_tibble(aac_matrix, .name_repair = "minimal")
)
write_csv(per_sequence, file.path(output_dir, "amino_acid_composition_per_sequence.csv"))

per_sequence_long <- per_sequence %>%
  select(sample_id, class, all_of(aa_order)) %>%
  pivot_longer(all_of(aa_order), names_to = "amino_acid", values_to = "aac_percent") %>%
  mutate(amino_acid = factor(amino_acid, levels = aa_order))

# Non-parametric percentile bootstrap of the class mean. Sampling unit: sequence.
bootstrap_class <- function(class_name, seed) {
  x <- per_sequence %>%
    filter(class == class_name) %>%
    select(all_of(aa_order)) %>%
    as.matrix()
  n <- nrow(x)
  set.seed(seed)
  weights <- rmultinom(bootstrap_reps, size = n, prob = rep(1 / n, n))
  boot_means <- crossprod(x, weights) / n
  ci <- t(apply(boot_means, 1L, quantile, probs = c(0.025, 0.975),
                names = FALSE, type = 6))
  tibble(
    class = class_name,
    amino_acid = aa_order,
    n_sequences = n,
    mean_percent = colMeans(x),
    sd_percent = apply(x, 2L, sd),
    se_percent = apply(x, 2L, sd) / sqrt(n),
    ci_low = ci[, 1L],
    ci_high = ci[, 2L]
  )
}

summary_long <- bind_rows(
  bootstrap_class("Toxin", 20261027L),
  bootstrap_class("Non-toxin", 20261028L)
) %>%
  mutate(
    class = factor(class, levels = c("Toxin", "Non-toxin")),
    amino_acid = factor(amino_acid, levels = aa_order),
    amino_acid_name = unname(aa_names[as.character(amino_acid)])
  )

# Sequence-level group comparison for each residue; 20 tests corrected together.
test_table <- lapply(aa_order, function(aa) {
  toxin <- per_sequence_long %>%
    filter(class == "Toxin", amino_acid == aa) %>%
    pull(aac_percent)
  nontoxin <- per_sequence_long %>%
    filter(class == "Non-toxin", amino_acid == aa) %>%
    pull(aac_percent)
  wt <- suppressWarnings(wilcox.test(
    toxin, nontoxin,
    alternative = "two.sided",
    exact = FALSE,
    correct = FALSE
  ))
  tibble(
    amino_acid = aa,
    mean_difference_pp = mean(toxin) - mean(nontoxin),
    wilcoxon_W = unname(wt$statistic),
    p_value = wt$p.value
  )
}) %>%
  bind_rows() %>%
  mutate(fdr_q = p.adjust(p_value, method = "BH"))

summary_wide <- summary_long %>%
  mutate(class_key = if_else(class == "Toxin", "toxin", "non_toxin")) %>%
  select(amino_acid, amino_acid_name, class_key, n_sequences,
         mean_percent, sd_percent, se_percent, ci_low, ci_high) %>%
  pivot_wider(
    names_from = class_key,
    values_from = c(n_sequences, mean_percent, sd_percent, se_percent, ci_low, ci_high),
    names_glue = "{class_key}_{.value}"
  ) %>%
  left_join(test_table, by = "amino_acid") %>%
  mutate(amino_acid = factor(amino_acid, levels = aa_order)) %>%
  arrange(amino_acid)

write_csv(summary_long, file.path(output_dir, "amino_acid_sequence_mean_plot_data.csv"))
write_csv(summary_wide, file.path(output_dir, "amino_acid_sequence_mean_statistics.csv"))

class_counts <- dat %>% count(class, name = "n")
n_toxin <- class_counts$n[class_counts$class == "Toxin"]
n_nontoxin <- class_counts$n[class_counts$class == "Non-toxin"]

palette <- c(Toxin = "#D95F4C", `Non-toxin` = "#287C8E")
label_map <- setNames(paste0(aa_order, "\n(", unname(aa_names[aa_order]), ")"), aa_order)
y_max <- ceiling(max(summary_long$ci_high) + 0.5)

theme_pub <- function() {
  theme_classic(base_size = 7.2, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.4, colour = "#252525"),
      axis.ticks = element_line(linewidth = 0.35, colour = "#252525"),
      axis.text = element_text(size = 6.2, colour = "#252525"),
      axis.text.x = element_text(size = 5.6, lineheight = 0.92, margin = margin(t = 2.5)),
      axis.title = element_text(size = 7.2, colour = "#252525"),
      plot.title = element_text(size = 8.2, face = "bold", hjust = 0),
      plot.subtitle = element_text(size = 6.2, colour = "#5A6168", hjust = 0),
      plot.tag = element_text(size = 8.5, face = "bold"),
      plot.tag.position = c(0.005, 0.99),
      plot.margin = margin(7, 5, 4, 7),
      panel.grid.major.y = element_line(linewidth = 0.25, colour = "#E4E8EB"),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

make_panel <- function(class_name, n_value, show_x = TRUE) {
  panel_data <- summary_long %>% filter(class == class_name)
  p <- ggplot(panel_data, aes(x = amino_acid, y = mean_percent)) +
    geom_col(
      width = 0.68,
      fill = unname(palette[[class_name]]),
      colour = NA
    ) +
    geom_errorbar(
      aes(ymin = ci_low, ymax = ci_high),
      width = 0.22,
      linewidth = 0.38,
      colour = "#202124"
    ) +
    scale_x_discrete(labels = label_map, drop = FALSE) +
    scale_y_continuous(
      limits = c(0, y_max),
      breaks = seq(0, y_max, by = 3),
      labels = function(x) paste0(x, "%"),
      expand = expansion(mult = c(0, 0.035))
    ) +
    labs(
      title = sprintf("%s (n = %s sequences)", class_name, format(n_value, big.mark = ",")),
      subtitle = "Bars show the mean per-sequence composition; error bars show bootstrap 95% CI",
      x = if (show_x) "Amino acid" else NULL,
      y = "Mean composition per sequence"
    ) +
    theme_pub()
  if (!show_x) {
    p <- p + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  }
  p
}

p_toxin <- make_panel("Toxin", n_toxin, show_x = FALSE)
p_nontoxin <- make_panel("Non-toxin", n_nontoxin, show_x = TRUE)

figure <- (p_toxin / p_nontoxin) +
  plot_layout(heights = c(1, 1)) +
  plot_annotation(
    title = "Mean amino-acid composition of toxin and non-toxin peptides",
    subtitle = sprintf(
      "Each peptide is weighted equally; percentile bootstrap, %s resamples",
      format(bootstrap_reps, big.mark = ",")
    ),
    tag_levels = "a",
    theme = theme(
      plot.title = element_text(family = "sans", size = 10.5, face = "bold", hjust = 0),
      plot.subtitle = element_text(family = "sans", size = 6.8, colour = "#505860", hjust = 0),
      plot.margin = margin(5, 5, 5, 5),
      plot.tag = element_text(family = "sans", size = 8.5, face = "bold")
    )
  )

prefix <- file.path(output_dir, "Amino_acid_composition_sequence_mean")
width_in <- 183 / 25.4
height_in <- 128 / 25.4

alignment_helper <- file.path(output_dir, "panel_alignment.R")
if (file.exists(alignment_helper)) {
  source(alignment_helper)
  require_patchwork_panel_alignment(
    figure,
    manifest_path = paste0(prefix, ".alignment-layout.json"),
    report_path = paste0(prefix, ".alignment.json"),
    overlay_svg = paste0(prefix, ".alignment.svg"),
    width_in = width_in,
    height_in = height_in,
    panel_ids = c("a", "b"),
    column_groups = list(c("a", "b")),
    tolerance_pt = 1.5,
    gutter_tolerance_pt = 1.5,
    audit_script = "C:/Users/Administrator/.codex/skills/nature-figure/scripts/audit_panel_alignment.py",
    python = "D:/Sofoware/ChimeraX 1.12/bin/python.exe",
    strict = TRUE
  )
}

svglite::svglite(paste0(prefix, ".svg"), width = width_in, height = height_in)
print(figure)
dev.off()

grDevices::pdf(paste0(prefix, ".pdf"), width = width_in, height = height_in,
               family = "Helvetica", useDingbats = FALSE)
print(figure)
dev.off()

ragg::agg_png(paste0(prefix, "_600dpi.png"), width = width_in, height = height_in,
              units = "in", res = 600, background = "white")
print(figure)
dev.off()

ragg::agg_tiff(paste0(prefix, "_600dpi.tiff"), width = width_in, height = height_in,
               units = "in", res = 600, compression = "lzw", background = "white")
print(figure)
dev.off()

methods_text <- c(
  "Statistical unit: one peptide sequence.",
  "For each peptide, the composition of each of the 20 canonical amino acids was calculated as residue count divided by peptide length and multiplied by 100.",
  sprintf("Class bars report the arithmetic mean across sequences (toxin n=%s; non-toxin n=%s).", n_toxin, n_nontoxin),
  sprintf("Error bars are non-parametric percentile bootstrap 95%% confidence intervals based on %s sequence-level resamples (fixed random seeds).", bootstrap_reps),
  "For each amino acid, toxin and non-toxin per-sequence compositions were compared using a two-sided Wilcoxon rank-sum test.",
  "P values across the 20 amino acids were adjusted using the Benjamini-Hochberg method.",
  sprintf("Input rows: %s; retained valid sequences: %s; excluded rows: %s.", nrow(raw), nrow(dat), nrow(excluded))
)
writeLines(methods_text, file.path(output_dir, "Amino_acid_composition_sequence_mean_METHODS.txt"), useBytes = TRUE)

message(sprintf("retained=%s toxin=%s non_toxin=%s excluded=%s", nrow(dat), n_toxin, n_nontoxin, nrow(excluded)))
message(sprintf("bootstrap_reps=%s", bootstrap_reps))
message(sprintf("output_prefix=%s", prefix))
