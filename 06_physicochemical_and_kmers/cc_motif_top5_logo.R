#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(ggseqlogo)
  library(dplyr)
  library(readr)
  library(scales)
  library(svglite)
  library(ragg)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript plot_CC_motif_top5.R <input.csv> <output_dir> <alignment_helper> <alignment_audit>", call. = FALSE)
}

input_csv <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- args[[2]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (nzchar(args[[3]])) {
  alignment_helper <- normalizePath(args[[3]], winslash = "/", mustWork = TRUE)
  source(alignment_helper)
  .nature_alignment_panel_rows <- function(grob) {
    rows <- grob$layout[grepl("^panel(?:;|$)", grob$layout$name, perl = TRUE), , drop = FALSE]
    if (nrow(rows) < 2) {
      stop("At least two patchwork panel cells are required for alignment QA", call. = FALSE)
    }
    rows[order(rows$t, rows$l), , drop = FALSE]
  }
} else {
  stop("The panel-alignment helper path is required for multi-panel QA.", call. = FALSE)
}
alignment_audit <- normalizePath(args[[4]], winslash = "/", mustWork = TRUE)

required_columns <- c("mer_length", "kmer", "count", "frequency")
dat <- read_csv(input_csv, show_col_types = FALSE, progress = FALSE)
missing_columns <- setdiff(required_columns, names(dat))
if (length(missing_columns)) {
  stop(sprintf("Missing required columns: %s", paste(missing_columns, collapse = ", ")), call. = FALSE)
}

dat <- dat %>%
  transmute(
    mer_length = as.character(mer_length),
    kmer = toupper(trimws(as.character(kmer))),
    count = as.numeric(count),
    frequency = as.numeric(frequency)
  )

if (anyNA(dat) || any(!is.finite(dat$count)) || any(!is.finite(dat$frequency))) {
  stop("The input contains missing or non-finite values.", call. = FALSE)
}
if (any(dat$count <= 0) || any(dat$frequency <= 0)) {
  stop("Counts and frequencies must be strictly positive for the log-scaled display.", call. = FALSE)
}

expected_lengths <- paste0(2:6, "mer")
if (!setequal(unique(dat$mer_length), expected_lengths)) {
  stop("Expected mer_length groups 2mer through 6mer.", call. = FALSE)
}
if (any(nchar(dat$kmer) != as.integer(sub("mer", "", dat$mer_length)))) {
  stop("At least one motif length does not match mer_length.", call. = FALSE)
}
if (any(table(dat$mer_length) != 5L)) {
  stop("Each mer_length group must contain exactly five motifs.", call. = FALSE)
}

mer_levels <- expected_lengths
dat <- dat %>%
  mutate(
    mer_length = factor(mer_length, levels = mer_levels),
    mer_label = factor(
      paste0(sub("mer", "", mer_length), "-mer"),
      levels = paste0(2:6, "-mer")
    ),
    frequency_per_million = frequency * 1e6
  ) %>%
  group_by(mer_length) %>%
  mutate(within_length_frequency = frequency / max(frequency)) %>%
  ungroup() %>%
  mutate(
    motif_id = factor(
      paste(kmer, mer_length, sep = "__"),
      levels = paste(kmer[order(frequency)], mer_length[order(frequency)], sep = "__")
    )
  )

base_family <- "Helvetica"
mint <- "#78C6A3"
mint_dark <- "#2F8F73"
pink <- "#E58A9D"
strip_fill <- "#F1F5F3"
axis_grey <- "#3A3A3A"

theme_set(
  theme_classic(base_size = 7.2, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = axis_grey),
      axis.ticks = element_line(linewidth = 0.35, colour = axis_grey),
      axis.ticks.length = unit(1.4, "mm"),
      axis.title = element_text(size = 7.2, colour = axis_grey),
      axis.text = element_text(size = 6.3, colour = axis_grey),
      strip.background = element_rect(fill = strip_fill, colour = "#C9D2CE", linewidth = 0.35),
      strip.text = element_text(size = 6.7, face = "bold", colour = axis_grey, margin = margin(1.5, 0, 1.5, 0)),
      legend.title = element_text(size = 6.3),
      legend.text = element_text(size = 5.8),
      legend.key.height = unit(2.8, "mm"),
      legend.key.width = unit(6.5, "mm"),
      plot.margin = margin(2.5, 3.5, 2.5, 3.5)
    )
)

left_plot <- ggplot(
  dat,
  aes(
    x = frequency_per_million,
    y = motif_id,
    size = count,
    fill = within_length_frequency
  )
) +
  geom_point(shape = 21, colour = "#4A4A4A", stroke = 0.45, alpha = 0.96) +
  facet_grid(mer_label ~ ., scales = "free_y", switch = "y") +
  scale_x_log10(
    limits = c(2, 3000),
    breaks = c(3, 10, 30, 100, 300, 1000, 3000),
    labels = label_number(accuracy = 1),
    expand = expansion(mult = c(0.03, 0.05))
  ) +
  scale_y_discrete(labels = function(x) sub("__.*$", "", x), expand = expansion(add = 0.6)) +
  scale_size_continuous(
    trans = "log10",
    range = c(2.2, 6.2),
    breaks = c(10, 100, 1000, 10000),
    labels = label_number(big.mark = ","),
    name = "Observed count"
  ) +
  scale_fill_gradientn(
    colours = c(mint, "#F1D5DB", pink),
    values = c(0, 0.55, 1),
    limits = c(0, 1),
    breaks = c(0.25, 0.5, 1),
    labels = label_percent(accuracy = 1),
    name = "Relative frequency\nwithin length"
  ) +
  guides(
    fill = guide_colourbar(order = 1, title.position = "top", barwidth = unit(25, "mm")),
    size = guide_legend(order = 2, title.position = "top", override.aes = list(fill = "white"))
  ) +
  labs(
    x = "Motif frequency per million (log scale)",
    y = "Top CC-containing motif"
  ) +
  theme(
    strip.placement = "outside",
    strip.text.y.left = element_blank(),
    panel.spacing.y = unit(0.7, "mm"),
    panel.border = element_rect(fill = NA, colour = "#B9C2BE", linewidth = 0.3),
    axis.line = element_blank(),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.spacing.y = unit(0.4, "mm"),
    plot.margin = margin(1.5, 5, 2, 2)
  )

amino_acids <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]
residue_group <- function(aa) {
  ifelse(
    aa %in% strsplit("AVILMFWY", "")[[1]], "Hydrophobic",
    ifelse(
      aa %in% strsplit("STNQCGP", "")[[1]], "Polar/turn",
      "Charged"
    )
  )
}
group_colours <- c(
  "Hydrophobic" = pink,
  "Polar/turn" = mint,
  "Charged" = mint_dark
)
logo_scheme <- make_col_scheme(
  chars = amino_acids,
  groups = residue_group(amino_acids),
  cols = unname(group_colours[residue_group(amino_acids)]),
  name = "Residue class"
)

sequence_sets <- lapply(mer_levels, function(group_name) {
  group_data <- dat %>% filter(as.character(mer_length) == group_name)
  rep(group_data$kmer, times = as.integer(round(group_data$count)))
})
names(sequence_sets) <- paste0(2:6, "-mer")

right_plot <- ggseqlogo(
  sequence_sets,
  method = "prob",
  facet = "wrap",
  ncol = 1,
  scales = "free_x",
  col_scheme = logo_scheme
) +
  scale_x_continuous(breaks = 1:6, expand = expansion(mult = c(0.035, 0.035))) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Position", y = "Probability") +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE, title.position = "left")) +
  theme(
    panel.spacing.y = unit(0.7, "mm"),
    panel.border = element_rect(fill = NA, colour = "#B9C2BE", linewidth = 0.3),
    axis.line = element_blank(),
    strip.background = element_rect(fill = strip_fill, colour = "#C9D2CE", linewidth = 0.35),
    strip.text = element_text(size = 6.7, face = "bold", margin = margin(1.5, 0, 1.5, 0)),
    axis.title = element_text(size = 7.2, colour = axis_grey),
    axis.text = element_text(size = 6.3, colour = axis_grey),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 6.1),
    legend.text = element_text(size = 5.6),
    legend.key.size = unit(3.2, "mm"),
    legend.spacing.x = unit(1.2, "mm"),
    plot.margin = margin(1.5, 2, 2, 5)
  )

figure <- left_plot + right_plot +
  plot_layout(widths = c(1.08, 1), guides = "keep") +
  plot_annotation(
    title = "D",
    caption = "Logo probabilities are count-weighted across the five motifs in each length class.",
    theme = theme(
      plot.title = element_text(family = base_family, face = "bold", size = 10, hjust = 0, margin = margin(0, 0, 0, 0)),
      plot.caption = element_text(family = base_family, size = 5.7, colour = "#555555", hjust = 0.5, margin = margin(2, 0, 0, 0)),
      plot.margin = margin(3, 3, 2, 3)
    )
  )

width_mm <- 180
height_mm <- 150
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4
prefix <- file.path(output_dir, "CC_motif_top5_pinkgreen")

resolve_grid_units_pt <- function(units, total_pt, converter) {
  types <- grid::unitType(units)
  resolved <- numeric(length(units))
  fixed <- types != "null"
  if (any(fixed)) {
    resolved[fixed] <- converter(units[fixed], "pt", valueOnly = TRUE)
  }
  if (any(!fixed)) {
    null_weights <- vapply(
      seq_along(units)[!fixed],
      function(index) as.numeric(units[index]),
      numeric(1)
    )
    remaining <- total_pt - sum(resolved[fixed])
    if (!is.finite(remaining) || remaining <= 0 || sum(null_weights) <= 0) {
      stop("Could not resolve patchwork null units to positive physical dimensions.", call. = FALSE)
    }
    resolved[!fixed] <- remaining * null_weights / sum(null_weights)
  }
  resolved
}

write_resolved_patchwork_layout <- function(plot, manifest_path, width_in, height_in) {
  grob <- patchwork::patchworkGrob(plot)
  panel_rows <- .nature_alignment_panel_rows(grob)
  probe_path <- tempfile(fileext = ".pdf")
  grDevices::pdf(probe_path, width = width_in, height = height_in, family = "sans", useDingbats = FALSE)
  device_open <- TRUE
  on.exit({
    if (device_open) grDevices::dev.off()
    unlink(probe_path)
  }, add = TRUE)
  grid::grid.newpage()
  grid::grid.draw(grob)
  grid::grid.force()

  widths_pt <- resolve_grid_units_pt(grob$widths, width_in * 72, grid::convertWidth)
  heights_pt <- resolve_grid_units_pt(grob$heights, height_in * 72, grid::convertHeight)
  x_edges <- c(0, cumsum(widths_pt))
  top_edges <- c(0, cumsum(heights_pt))
  total_height_pt <- sum(heights_pt)
  panel_ids <- c("a", "b")

  panels <- lapply(seq_len(nrow(panel_rows)), function(index) {
    row <- panel_rows[index, ]
    list(
      id = panel_ids[index],
      bbox_pt = unname(c(
        x_edges[row$l],
        total_height_pt - top_edges[row$b + 1],
        x_edges[row$r + 1],
        total_height_pt - top_edges[row$t]
      )),
      grid_id = "patchwork-grid-1",
      row_start = as.integer(row$t - 1),
      row_stop = as.integer(row$b),
      col_start = as.integer(row$l - 1),
      col_stop = as.integer(row$r)
    )
  })

  manifest <- list(
    schema_version = 1L,
    backend = "r-patchwork",
    figure = list(width_pt = width_in * 72, height_pt = height_in * 72),
    panels = panels,
    exemptions = list(),
    row_groups = list(c("a", "b"))
  )
  jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE, digits = NA)
  grDevices::dev.off()
  device_open <- FALSE
  unlink(probe_path)
}

write_resolved_patchwork_layout(
  plot = figure,
  manifest_path = paste0(prefix, ".alignment-layout.json"),
  width_in = width_in,
  height_in = height_in
)

require_patchwork_panel_alignment <- function(prefix, audit_script) {
  py_launcher <- Sys.which("py")
  if (!nzchar(py_launcher)) {
    stop("The Python 3 launcher is required for the backend-neutral alignment audit.", call. = FALSE)
  }
  output <- suppressWarnings(system2(
    py_launcher,
    args = c(
      "-3",
      shQuote(audit_script),
      shQuote(paste0(prefix, ".alignment-layout.json")),
      "--json-out", shQuote(paste0(prefix, ".alignment.json")),
      "--overlay-svg", shQuote(paste0(prefix, ".alignment.svg")),
      "--tolerance-pt", "1.5",
      "--gutter-tolerance-pt", "1.5",
      "--strict"
    ),
    stdout = TRUE,
    stderr = TRUE
  ))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  if (length(output)) message(paste(output, collapse = "\n"))
  if (status != 0L) {
    stop(sprintf("Panel-alignment audit failed with exit code %d.", status), call. = FALSE)
  }
}

require_patchwork_panel_alignment(prefix, alignment_audit)

svglite(paste0(prefix, ".svg"), width = width_in, height = height_in)
print(figure)
dev.off()

grDevices::pdf(
  paste0(prefix, ".pdf"),
  width = width_in,
  height = height_in,
  family = base_family,
  useDingbats = FALSE
)
print(figure)
dev.off()

grDevices::cairo_pdf(
  paste0(prefix, ".cairo.pdf"),
  width = width_in,
  height = height_in,
  family = "sans"
)
print(figure)
dev.off()

agg_tiff(
  paste0(prefix, ".tiff"),
  width = width_in,
  height = height_in,
  units = "in",
  res = 600,
  compression = "lzw",
  background = "white"
)
print(figure)
dev.off()

agg_png(
  paste0(prefix, ".png"),
  width = width_in,
  height = height_in,
  units = "in",
  res = 300,
  background = "white"
)
print(figure)
dev.off()

write_csv(
  dat %>%
    select(mer_length, kmer, count, frequency, frequency_per_million, within_length_frequency),
  paste0(prefix, ".source-data.csv")
)

message("Created: ", prefix)
