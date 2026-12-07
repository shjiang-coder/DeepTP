#!/usr/bin/env Rscript

# Figure contract
# Core conclusion: recurrent 2-6-mer patterns show length-dependent enrichment
# relative to the amino-acid background of the supplied sequence corpus.
# Archetype: quantitative grid (ranked enrichment + sequence-logo summary).
# Backend: R (ggplot2 + patchwork + ggseqlogo).
# Export: editable SVG/PDF, 600-dpi TIFF, 300-dpi PNG, source-data tables,
# and a render-time panel-alignment manifest.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggseqlogo)
  library(readr)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(svglite)
  library(ragg)
  library(jsonlite)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript plot_kmer_enrichment.R <input_dir> <output_dir>")
}
input_dir <- normalizePath(args[[1]], mustWork = TRUE)
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)

skill_dir <- "C:/Users/Administrator/.codex/skills/nature-figure"
alignment_python <- "C:/Users/Administrator/.lark-channel-workspaces/codex/default/.pymol-env/python.exe"

required_packages <- c(
  "ggplot2", "patchwork", "ggseqlogo", "readr", "dplyr", "tidyr",
  "scales", "svglite", "ragg", "jsonlite", "grid"
)
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Missing R package(s): ", paste(missing_packages, collapse = ", "))
}

input_files <- file.path(input_dir, sprintf("kmer%d_frequency.csv", 2:6))
if (any(!file.exists(input_files))) {
  stop("Missing input file(s): ", paste(basename(input_files[!file.exists(input_files)]), collapse = ", "))
}

palette <- list(
  navy = "#3F7F6E",
  blue = "#72B59D",
  light_blue = "#D9EFE6",
  neutral = "#D8D4D2",
  coral = "#E9A0B7",
  red = "#C85F87",
  ink = "#28323B",
  light = "#EFF2F4",
  border = "#C8CDD2"
)

theme_set(
  theme_classic(base_size = 7.0, base_family = "sans") +
    theme(
      axis.line = element_line(linewidth = 0.32, colour = palette$ink),
      axis.ticks = element_line(linewidth = 0.30, colour = palette$ink),
      axis.text = element_text(size = 6.2, colour = palette$ink),
      axis.title = element_text(size = 6.7, colour = palette$ink),
      strip.background = element_rect(fill = palette$light, colour = palette$border, linewidth = 0.32),
      strip.text = element_text(size = 6.7, face = "bold", colour = palette$ink, margin = margin(1.4, 0, 1.4, 0)),
      panel.grid = element_blank(),
      plot.margin = margin(1.2, 2.0, 1.2, 2.0, unit = "pt"),
      legend.title = element_text(size = 6.1),
      legend.text = element_text(size = 5.7)
    )
)

read_kmer_file <- function(k) {
  path <- file.path(input_dir, sprintf("kmer%d_frequency.csv", k))
  dat <- read_csv(path, show_col_types = FALSE, progress = FALSE, na = character())
  names(dat)[1] <- "kmer"
  dat <- dat %>%
    transmute(
      k = k,
      kmer = as.character(kmer),
      count = as.numeric(count),
      frequency_reported = as.numeric(frequency)
    )
  if (any(nchar(dat$kmer) != k)) {
    bad <- dat$kmer[nchar(dat$kmer) != k]
    stop("Invalid ", k, "-mer string(s): ", paste(head(bad, 5), collapse = ", "))
  }
  if (any(!is.finite(dat$count)) || any(dat$count < 0)) stop("Invalid count in ", basename(path))
  total <- sum(dat$count)
  dat %>% mutate(total_kmers = total, frequency = count / total)
}

kmer_tables <- lapply(2:6, read_kmer_file)
names(kmer_tables) <- as.character(2:6)

# Estimate a single-residue background from both positions of all observed 2-mers.
d2 <- kmer_tables[["2"]]
aa_chars <- strsplit(d2$kmer, "", fixed = TRUE)
aa_long <- tibble(
  aa = unlist(aa_chars, use.names = FALSE),
  count = rep(d2$count, times = lengths(aa_chars))
) %>%
  group_by(aa) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  mutate(probability = count / sum(count))

standard_aa <- strsplit("ACDEFGHIKLMNPQRSTVWY", "", fixed = TRUE)[[1]]
if (!setequal(aa_long$aa, standard_aa)) {
  stop("The supplied data do not contain exactly the 20 standard amino-acid symbols")
}
aa_prob <- setNames(aa_long$probability, aa_long$aa)

compute_expected <- function(kmer) {
  chars <- strsplit(kmer, "", fixed = TRUE)
  vapply(chars, function(x) prod(aa_prob[x]), numeric(1))
}

# A minimum observed frequency of 0.001% prevents singletons and near-singletons
# from dominating the observed/expected ranking while retaining every supported
# sequence pattern. No low-complexity motif is removed.
min_frequency <- 1e-5
top_n <- 5L

ranked_tables <- lapply(kmer_tables, function(dat) {
  dat %>%
    mutate(
      expected_frequency = compute_expected(kmer),
      enrichment_oe = frequency / expected_frequency,
      frequency_percent = 100 * frequency,
      supported = frequency >= min_frequency
    )
})

top_tables <- lapply(ranked_tables, function(dat) {
  dat %>%
    filter(supported, is.finite(enrichment_oe), enrichment_oe > 0) %>%
    arrange(desc(enrichment_oe), desc(count), kmer) %>%
    slice_head(n = top_n) %>%
    mutate(rank = row_number())
})

if (any(vapply(top_tables, nrow, integer(1)) < top_n)) {
  stop("At least one k-mer length has fewer than ", top_n, " supported patterns")
}

top_source <- bind_rows(top_tables) %>%
  select(k, rank, kmer, count, total_kmers, frequency, frequency_percent,
         frequency_reported, expected_frequency, enrichment_oe, supported)

frequency_diff <- bind_rows(ranked_tables) %>%
  summarise(max_abs_difference = max(abs(frequency - frequency_reported), na.rm = TRUE)) %>%
  pull(max_abs_difference)

aa_class <- tibble(
  aa = standard_aa,
  class = case_when(
    aa %in% strsplit("DEHKNQR", "", fixed = TRUE)[[1]] ~ "Hydrophilic",
    aa %in% strsplit("GPST", "", fixed = TRUE)[[1]] ~ "Neutral",
    TRUE ~ "Hydrophobic"
  )
)

class_cols <- c(
  Hydrophilic = palette$blue,
  Neutral = palette$neutral,
  Hydrophobic = palette$coral
)
logo_scheme <- make_col_scheme(
  chars = aa_class$aa,
  groups = aa_class$class,
  cols = unname(class_cols[aa_class$class]),
  name = "Residue class"
)

make_logo_matrix <- function(dat, k) {
  weights <- dat$frequency / sum(dat$frequency)
  mat <- matrix(0, nrow = length(standard_aa), ncol = k,
                dimnames = list(standard_aa, as.character(seq_len(k))))
  chars <- strsplit(dat$kmer, "", fixed = TRUE)
  for (i in seq_along(chars)) {
    for (pos in seq_len(k)) {
      mat[chars[[i]][[pos]], pos] <- mat[chars[[i]][[pos]], pos] + weights[[i]]
    }
  }
  mat
}

logo_matrices <- Map(make_logo_matrix, top_tables, 2:6)
names(logo_matrices) <- as.character(2:6)

logo_source <- bind_rows(lapply(2:6, function(k) {
  mat <- logo_matrices[[as.character(k)]]
  as.data.frame(mat, check.names = FALSE) %>%
    mutate(aa = rownames(mat)) %>%
    pivot_longer(-aa, names_to = "position", values_to = "probability") %>%
    mutate(k = k, position = as.integer(position)) %>%
    left_join(aa_class, by = "aa") %>%
    select(k, position, aa, class, probability)
}))

global_max <- max(top_source$enrichment_oe)
x_upper <- 10 ^ ceiling(log10(global_max * 1.08))
x_breaks <- 10 ^ seq(0, ceiling(log10(x_upper)), by = 1)
x_breaks <- x_breaks[x_breaks <= x_upper]
fill_breaks <- c(1, 100, 10000, 100000)
fill_breaks <- fill_breaks[fill_breaks <= global_max]
freq_max <- max(top_source$frequency_percent)
freq_breaks <- pretty(c(0, freq_max), n = 3)
freq_breaks <- freq_breaks[freq_breaks > 0 & freq_breaks <= freq_max]

make_bubble_panel <- function(dat, k) {
  dat <- dat %>%
    mutate(
      kmer = factor(kmer, levels = rev(kmer)),
      mer_label = paste0(k, "-mer")
    )
  p <- ggplot(dat, aes(enrichment_oe, kmer)) +
    geom_point(
      aes(size = frequency_percent, fill = enrichment_oe),
      shape = 21, colour = palette$ink, stroke = 0.28, alpha = 0.97
    ) +
    scale_x_log10(
      limits = c(1, x_upper), breaks = x_breaks,
      labels = label_number(big.mark = "", accuracy = 1), expand = expansion(mult = c(0.02, 0.04))
    ) +
    scale_fill_gradientn(
      colours = c(palette$light_blue, "#F2E3E9", palette$coral, palette$red),
      trans = "log10", limits = c(1, x_upper), oob = squish, breaks = fill_breaks,
      labels = label_number(big.mark = "", accuracy = 1), name = "O/E enrichment"
    ) +
    scale_size_area(
      max_size = 5.6, limits = c(0, freq_max), breaks = freq_breaks,
      labels = label_number(accuracy = 0.001, suffix = "%"),
      name = "Observed frequency"
    ) +
    facet_wrap(~mer_label, nrow = 1) +
    labs(x = if (k == 6) "O/E enrichment ratio (log scale)" else NULL, y = NULL) +
    guides(
      fill = guide_colourbar(title.position = "top", barwidth = unit(25, "mm"), barheight = unit(2.0, "mm"), order = 1),
      size = guide_legend(title.position = "top", direction = "horizontal", order = 2,
                          override.aes = list(fill = "white", colour = palette$ink))
    ) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.spacing = unit(1, "pt"),
      legend.margin = margin(0, 0, 0, 0),
      axis.text.x = if (k == 6) element_text(size = 6.0) else element_blank(),
      axis.ticks.x = if (k == 6) element_line(linewidth = 0.30) else element_blank(),
      axis.title.x = if (k == 6) element_text(size = 6.7, margin = margin(t = 2)) else element_blank()
    )
  p
}

make_logo_panel <- function(mat, k) {
  named <- setNames(list(mat), paste0(k, "-mer"))
  ggseqlogo(named, method = "prob", seq_type = "aa", col_scheme = logo_scheme) +
    scale_x_continuous(breaks = seq_len(k), expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = c(0, 0)) +
    labs(x = if (k == 6) "Position" else NULL, y = NULL) +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      axis.text.x = element_text(size = 6.0),
      axis.text.y = element_text(size = 5.8),
      axis.title.x = if (k == 6) element_text(size = 6.7, margin = margin(t = 2)) else element_blank(),
      axis.line = element_line(linewidth = 0.32, colour = palette$ink),
      axis.ticks = element_line(linewidth = 0.30, colour = palette$ink)
    )
}

bubble_panels <- Map(make_bubble_panel, top_tables, 2:6)
logo_panels <- Map(make_logo_panel, logo_matrices, 2:6)

chem_legend <- ggplot(
  tibble(
    class = factor(names(class_cols), levels = names(class_cols)),
    x = seq_along(class_cols), y = 1
  ),
  aes(x, y)
) +
  geom_tile(aes(fill = class), width = 0.98, height = 0.23) +
  geom_text(aes(label = class), y = 1.22, size = 2.0, colour = palette$ink) +
  scale_fill_manual(values = class_cols) +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0.82, 1.38), clip = "off") +
  theme_void(base_family = "sans") +
  theme(legend.position = "none", plot.margin = margin(0, 8, 0, 8, unit = "pt"))

plot_items <- list()
for (i in seq_along(bubble_panels)) {
  plot_items <- append(plot_items, list(bubble_panels[[i]], logo_panels[[i]]))
}
plot_items <- append(plot_items, list(guide_area(), chem_legend))

figure <- wrap_plots(
  plot_items,
  ncol = 2,
  widths = c(1.07, 1.00),
  heights = c(1, 1, 1, 1, 1, 1.20),
  guides = "collect"
) +
  plot_annotation(
    title = "D",
    theme = theme(
      plot.title = element_text(size = 11, face = "bold", hjust = 0, margin = margin(b = 1)),
      plot.margin = margin(2, 3, 2, 3, unit = "pt")
    )
  )

extract_panel_rectangles_from_svg <- function(svg_path, expected_n) {
  svg <- paste(readLines(svg_path, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
  root <- regexec("<svg[^>]*width='([0-9.]+)pt' height='([0-9.]+)pt'", svg, perl = TRUE)
  root_match <- regmatches(svg, root)[[1]]
  if (length(root_match) != 3) stop("Could not read SVG page dimensions")
  page_width <- as.numeric(root_match[[2]])
  page_height <- as.numeric(root_match[[3]])

  clip_pattern <- paste0(
    "<clipPath id='([^']+)'>[[:space:]]*",
    "<rect x='([0-9.]+)' y='([0-9.]+)' width='([0-9.]+)' height='([0-9.]+)'[[:space:]]*/>",
    "[[:space:]]*</clipPath>"
  )
  hits <- gregexpr(clip_pattern, svg, perl = TRUE)[[1]]
  if (identical(hits, -1L)) stop("No SVG clipping rectangles were found")
  blocks <- regmatches(svg, list(hits))[[1]]

  parse_block <- function(block) {
    tibble(
      id = sub(".*<clipPath id='([^']+)'.*", "\\1", block),
      x = as.numeric(sub(".*<rect x='([0-9.]+)'.*", "\\1", block)),
      y = as.numeric(sub(".*<rect x='[0-9.]+' y='([0-9.]+)'.*", "\\1", block)),
      width = as.numeric(sub(".*width='([0-9.]+)'.*", "\\1", block)),
      height = as.numeric(sub(".*height='([0-9.]+)'.*", "\\1", block))
    )
  }
  rects <- bind_rows(lapply(blocks, parse_block)) %>%
    mutate(
      x_key = round(x, 2), y_key = round(y, 2),
      w_key = round(width, 2), h_key = round(height, 2),
      area = width * height
    ) %>%
    distinct(x_key, y_key, w_key, h_key, .keep_all = TRUE) %>%
    filter(
      width > 50, height > 40,
      y < 0.90 * page_height,
      area < 0.40 * page_width * page_height
    ) %>%
    arrange(desc(area))

  if (nrow(rects) < expected_n) {
    stop("Could not identify ", expected_n, " rendered panel rectangles in SVG; found ", nrow(rects))
  }
  chosen <- rects %>% slice_head(n = expected_n) %>% arrange(y, x)
  message("SVG_PANEL_RECTS: ", paste(sprintf("x=%.1f y=%.1f w=%.1f h=%.1f",
          chosen$x, chosen$y, chosen$width, chosen$height), collapse = " | "))
  list(rects = chosen, page_width = page_width, page_height = page_height)
}

require_svg_panel_alignment <- function(svg_path, manifest_path, report_path, overlay_svg) {
  panel_ids <- as.vector(rbind(paste0("bubble_", 2:6), paste0("logo_", 2:6)))
  measured <- extract_panel_rectangles_from_svg(svg_path, length(panel_ids))
  chosen <- measured$rects
  panels <- lapply(seq_along(panel_ids), function(i) {
    row_index <- (i - 1) %/% 2
    col_index <- (i - 1) %% 2
    list(
      id = panel_ids[[i]],
      bbox_pt = unname(c(
        chosen$x[[i]],
        measured$page_height - (chosen$y[[i]] + chosen$height[[i]]),
        chosen$x[[i]] + chosen$width[[i]],
        measured$page_height - chosen$y[[i]]
      )),
      grid_id = "svg-final-layout",
      row_start = row_index,
      row_stop = row_index + 1,
      col_start = col_index,
      col_stop = col_index + 1
    )
  })
  manifest <- list(
    schema_version = 1L,
    backend = "r-svglite",
    figure = list(width_pt = measured$page_width, height_pt = measured$page_height),
    panels = panels,
    row_groups = lapply(0:4, function(i) panel_ids[(2 * i + 1):(2 * i + 2)]),
    column_groups = list(panel_ids[seq(1, 10, by = 2)], panel_ids[seq(2, 10, by = 2)]),
    exemptions = list(list(
      panels = panel_ids,
      checks = "panel-width",
      reason = "Intentional 1.07:1.00 bubble-to-logo column width ratio"
    ))
  )
  write_json(manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  audit_script <- file.path(skill_dir, "scripts", "audit_panel_alignment.py")
  audit_args <- c(
    shQuote(audit_script), shQuote(manifest_path),
    "--json-out", shQuote(report_path),
    "--overlay-svg", shQuote(overlay_svg),
    "--tolerance-pt", "1.5", "--gutter-tolerance-pt", "1.5", "--strict"
  )
  audit_output <- suppressWarnings(system2(alignment_python, audit_args, stdout = TRUE, stderr = TRUE))
  status <- attr(audit_output, "status")
  if (is.null(status)) status <- 0L
  if (length(audit_output)) message(paste(audit_output, collapse = "\n"))
  if (status != 0L) stop("SVG panel alignment gate failed; inspect ", report_path)
}

write_csv(top_source, file.path(output_dir, "kmer_top_patterns_source_data.csv"))
write_csv(logo_source, file.path(output_dir, "kmer_logo_probabilities_source_data.csv"))
write_csv(aa_long %>% arrange(desc(probability)), file.path(output_dir, "amino_acid_background.csv"))

figure_base <- file.path(output_dir, "Figure_D_kmer_enrichment_and_logos_pink_green")
width_mm <- 183
height_mm <- 190
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

svglite(paste0(figure_base, ".svg"), width = width_in, height = height_in, bg = "white")
print(figure)
dev.off()

require_svg_panel_alignment(
  paste0(figure_base, ".svg"),
  paste0(figure_base, ".alignment-layout.json"),
  paste0(figure_base, ".alignment.json"),
  paste0(figure_base, ".alignment.svg")
)

grDevices::pdf(paste0(figure_base, ".pdf"), width = width_in, height = height_in,
               family = "Helvetica", useDingbats = FALSE, onefile = TRUE)
print(figure)
dev.off()

if (identical(Sys.getenv("NATURE_FIGURE_EXPORT_CAIRO"), "1")) {
  grDevices::cairo_pdf(paste0(figure_base, ".cairo.pdf"), width = width_in,
                       height = height_in, family = "sans", onefile = TRUE)
  print(figure)
  dev.off()
}

agg_tiff(paste0(figure_base, ".tiff"), width = width_in, height = height_in,
         units = "in", res = 600, compression = "lzw", background = "white")
print(figure)
dev.off()

agg_png(paste0(figure_base, ".png"), width = width_in, height = height_in,
        units = "in", res = 300, background = "white")
print(figure)
dev.off()

contract_lines <- c(
  "Core conclusion: recurrent 2-6-mer patterns show length-dependent enrichment relative to the amino-acid background of the supplied sequence corpus.",
  "Results-level question: Which supported k-mer patterns are most over-represented, and which residue classes dominate their positions?",
  "Figure archetype: quantitative grid.",
  "Backend: R (ggplot2 + patchwork + ggseqlogo).",
  "Final size: 183 x 190 mm.",
  "Left panels: top five supported patterns by observed/expected enrichment for each k.",
  "Right panels: frequency-weighted residue probability logos for those five patterns.",
  "Support rule: observed frequency >= 0.001% (1e-5); no low-complexity patterns were removed.",
  "Important scope: the inputs contain one sequence corpus only, so O/E enrichment is relative to its own single-residue background, not toxin-versus-nontoxin enrichment.",
  "Uncertainty/statistics: descriptive frequency analysis; no replicate-level uncertainty or hypothesis test is available in the supplied inputs."
)
writeLines(contract_lines, file.path(output_dir, "figure_contract.txt"), useBytes = TRUE)

qa_lines <- c(
  "DATA INTEGRITY",
  paste0("Input tables: ", length(input_files), " (2-mer through 6-mer)."),
  paste0("Total rows by k: ", paste(sprintf("%d-mer=%d", 2:6, vapply(kmer_tables, nrow, integer(1))), collapse = "; "), "."),
  paste0("Maximum absolute difference between reported and count-derived frequency: ", signif(frequency_diff, 4), "."),
  "All rows were retained for background and enrichment calculation.",
  "Only the displayed top-pattern ranking uses the declared frequency support threshold; no sequence class was excluded.",
  "",
  "TRANSFORMATIONS",
  "Observed frequency = count / total count within each k-mer length.",
  "Single-residue background = count-weighted marginal distribution across both positions of the 2-mer table.",
  "Expected k-mer frequency = product of the corresponding single-residue probabilities (independence model).",
  "O/E enrichment = observed frequency / expected frequency; all denominators are finite and positive.",
  "The x-axis and fill scale are logarithmic; all plotted enrichment values are strictly positive.",
  "Logo probability at each position is weighted by observed frequency among the five displayed k-mers.",
  "",
  "VISUAL/EXPORT",
  "White background; restrained mint-green/neutral-grey/blush-pink palette; amino acids additionally remain identifiable by letter.",
  "Editable SVG and PDF, 600-dpi TIFF, and 300-dpi PNG exported.",
  "A final-render SVG panel-geometry manifest and strict alignment audit are included.",
  "Collision and PDF glyph audits are generated separately after export."
)
writeLines(qa_lines, file.path(output_dir, "QA_notes.txt"), useBytes = TRUE)

message("Completed k-mer figure bundle in: ", output_dir)
