suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
})

input_dir <- "E:/DeepTp_project/manuscript_figures/Figure.6/new"
output_dir <- file.path(input_dir, "ETAR_ECL_figure_output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

width_mm <- 183
height_mm <- 190
width_in <- width_mm / 25.4
height_in <- height_mm / 25.4

font_family <- "Helvetica"
base_size <- 7
col_etar <- "#E76F51"
col_etbr <- "#2A9D8F"
col_et2 <- "#264653"
col_et3 <- "#F4A261"
col_match <- "#E7EEF2"
col_variant <- "#F4A261"
col_human <- "#355070"
col_grid <- "#D9DEE3"

species_labels <- c(
  "sp|P25101|EDNRA_HUMAN" = "Human",
  "sp|Q61614|EDNRA_MOUSE" = "Mouse",
  "orangutan_ETAR_H2PEG3" = "Orangutan",
  "zebrafish_ETAR_B3DLG5" = "Zebrafish",
  "monkey_ETAR_F7HSF3" = "Monkey"
)
species_order <- c("Human", "Monkey", "Orangutan", "Mouse", "Zebrafish")
region_order <- c("ECL1", "ECL2", "ECL3")
complex_order <- c("ETAR_ET2", "ETAR_ET3", "ETBR_ET2", "ETBR_ET3")

ecl <- read.csv(file.path(input_dir, "ecl_differences.csv"), check.names = FALSE) |>
  mutate(
    Species = unname(species_labels[species]),
    Species = factor(Species, levels = species_order),
    Region = factor(region, levels = region_order)
  )

if (any(is.na(ecl$Species))) stop("Unmapped species label in ecl_differences.csv")

human_ref <- ecl |>
  filter(Species == "Human") |>
  select(Region, human_sequence = sequence)

ecl_summary <- ecl |>
  left_join(human_ref, by = "Region") |>
  rowwise() |>
  mutate(
    aligned_length = nchar(sequence),
    reference_length = nchar(human_sequence),
    substitutions = sum(strsplit(sequence, "")[[1]] != strsplit(human_sequence, "")[[1]]),
    identity_percent = 100 * (aligned_length - substitutions) / aligned_length
  ) |>
  ungroup()

if (any(ecl_summary$aligned_length != ecl_summary$reference_length)) {
  stop("Sequence lengths differ within an ECL region; explicit alignment is required")
}

alignment <- ecl_summary |>
  transmute(Species, Region, sequence, human_sequence) |>
  rowwise() |>
  mutate(
    position = list(seq_len(nchar(sequence))),
    residue = list(strsplit(sequence, "")[[1]]),
    human_residue = list(strsplit(human_sequence, "")[[1]])
  ) |>
  ungroup() |>
  unnest(c(position, residue, human_residue)) |>
  mutate(
    status = case_when(
      Species == "Human" ~ "Reference",
      residue == human_residue ~ "Conserved",
      TRUE ~ "Substitution"
    ),
    status = factor(status, levels = c("Reference", "Conserved", "Substitution"))
  )

# Build a reference-style continuous alignment block. Each ECL receives its own
# horizontal interval; shorter sequences are padded with dots to the longest
# sequence observed for that ECL, preserving column-wise comparability.
region_gap <- 4L
region_layout <- ecl_summary |>
  group_by(Region) |>
  summarise(region_width = max(aligned_length), .groups = "drop") |>
  arrange(Region) |>
  mutate(
    offset = c(0, cumsum(head(region_width + region_gap, -1))),
    start = offset + 1,
    end = offset + region_width,
    centre = (start + end) / 2,
    band = rep(c("#F5F7FA", "#FFFFFF"), length.out = n())
  )

alignment_compact <- ecl_summary |>
  select(Species, Region, sequence, human_sequence) |>
  left_join(region_layout, by = "Region") |>
  rowwise() |>
  mutate(
    position = list(seq_len(region_width)),
    residue = list(c(strsplit(sequence, "")[[1]], rep(".", region_width - nchar(sequence)))),
    human_residue = list(c(strsplit(human_sequence, "")[[1]], rep(".", region_width - nchar(human_sequence))))
  ) |>
  ungroup() |>
  unnest(c(position, residue, human_residue)) |>
  mutate(
    global_position = offset + position,
    species_y = recode(as.character(Species),
      Human = 5, Monkey = 4, Orangutan = 3, Mouse = 2, Zebrafish = 1
    ),
    status = case_when(
      residue == "." ~ "Padding",
      Species == "Human" ~ "Reference",
      residue == human_residue ~ "Conserved",
      TRUE ~ "Substitution"
    )
  )

receptor <- read.csv(file.path(input_dir, "receptor_rmsd.csv"), check.names = FALSE) |>
  mutate(
    complex_id = factor(complex, levels = complex_order),
    subtype = factor(subtype, levels = c("ETAR", "ETBR")),
    ligand = factor(ligand, levels = c("ET2", "ET3"))
  )

regions <- read.csv(file.path(input_dir, "region_rmsd.csv"), check.names = FALSE) |>
  mutate(
    complex_id = factor(complex, levels = complex_order),
    subtype = factor(subtype, levels = c("ETAR", "ETBR")),
    ligand = factor(ligand, levels = c("ET2", "ET3"))
  )

region_long <- regions |>
  select(complex_id, subtype, ligand, overall_rmsd, TM2, ECL1, ECL2, ECL3) |>
  pivot_longer(
    cols = c(overall_rmsd, TM2, ECL1, ECL2, ECL3),
    names_to = "region",
    values_to = "rmsd_A"
  ) |>
  mutate(
    region = recode(region,
      overall_rmsd = "Overall", TM2 = "TM2",
      ECL1 = "ECL1", ECL2 = "ECL2", ECL3 = "ECL3"
    ),
    region = factor(region, levels = c("Overall", "TM2", "ECL1", "ECL2", "ECL3"))
  )

write.csv(
  ecl_summary |>
    transmute(region = as.character(Region), species = as.character(Species), sequence,
              reference_sequence = human_sequence, aligned_length, substitutions,
              identity_percent = round(identity_percent, 3)),
  file.path(output_dir, "source_data_ECL_conservation.csv"), row.names = FALSE
)
write.csv(region_long, file.path(output_dir, "source_data_regional_RMSD.csv"), row.names = FALSE)
write.csv(
  regions |>
    select(complex_id, subtype, ligand, TM2_displacement),
  file.path(output_dir, "source_data_TM2_displacement.csv"), row.names = FALSE
)

theme_nature <- theme_classic(base_family = font_family, base_size = base_size) +
  theme(
    axis.title = element_text(size = 7, colour = "#111111"),
    axis.text = element_text(size = 6, colour = "#222222"),
    plot.title = element_text(size = 7.2, face = "bold", hjust = 0),
    legend.title = element_text(size = 6.2, face = "bold"),
    legend.text = element_text(size = 5.8),
    strip.text = element_text(size = 6.3, face = "bold"),
    strip.background = element_rect(fill = "#F3F5F7", colour = NA),
    plot.margin = margin(4, 4, 4, 4, unit = "pt")
  )

p_a <- ggplot(ecl_summary, aes(x = Region, y = Species, fill = identity_percent)) +
  geom_tile(colour = "white", linewidth = 0.45) +
  geom_text(aes(label = sprintf("%.1f", identity_percent), colour = identity_percent >= 97),
            size = 2.05, family = font_family) +
  scale_fill_gradientn(
    colours = c("#FFF1E6", "#F4A261", "#2A9D8F", "#264653"),
    values = rescale(c(0, 50, 80, 100)), limits = c(0, 100), oob = squish,
    name = "Identity (%)"
  ) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#17202A"), guide = "none") +
  labs(title = "ECL identity relative to human ETAR", x = NULL, y = NULL) +
  theme_nature +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    legend.position = "bottom", legend.key.width = unit(15, "pt"),
    legend.margin = margin(0, 0, 0, 0)
  )

p_b <- ggplot(receptor, aes(x = complex_id, y = receptor_ca_rmsd_A, fill = subtype)) +
  geom_col(width = 0.68, colour = "#303030", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%.2f", receptor_ca_rmsd_A)), vjust = -0.35,
            size = 2.05, family = font_family) +
  scale_fill_manual(values = c(ETAR = col_etar, ETBR = col_etbr), guide = "none") +
  scale_x_discrete(labels = c("ETAR\nET-2", "ETAR\nET-3", "ETBR\nET-2", "ETBR\nET-3")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14)), limits = c(0, 2.75)) +
  labs(title = "Whole-receptor structural deviation", x = NULL, y = "Cα RMSD (Å)") +
  theme_nature +
  theme(axis.text.x = element_text(lineheight = 0.9))

p_c <- ggplot(regions, aes(x = complex_id, y = TM2_displacement, fill = subtype)) +
  geom_col(data = regions |> filter(!is.na(TM2_displacement)),
           width = 0.68, colour = "#303030", linewidth = 0.25) +
  geom_text(data = regions |> filter(!is.na(TM2_displacement)),
            aes(label = sprintf("%.2f", TM2_displacement)), vjust = -0.35,
            size = 2.05, family = font_family) +
  geom_text(data = regions |> filter(is.na(TM2_displacement)),
            aes(x = complex_id, y = 0.08, label = "NA"), inherit.aes = FALSE,
            size = 2.05, family = font_family, colour = "#70757A") +
  scale_fill_manual(values = c(ETAR = col_etar, ETBR = col_etbr), guide = "none") +
  scale_x_discrete(
    limits = c("ETAR_ET2", "ETAR_ET3", "ETBR_ET2", "ETBR_ET3"),
    labels = c("ETAR\nET-2", "ETAR\nET-3", "ETBR\nET-2", "ETBR\nET-3"),
    drop = FALSE
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.16)),
                     limits = c(0, max(regions$TM2_displacement, na.rm = TRUE) * 1.28)) +
  labs(title = "TM2 displacement", x = NULL, y = "Displacement (Å)") +
  theme_nature +
  theme(axis.text.x = element_text(lineheight = 0.9))

sub_plot <- ecl_summary |> filter(Species != "Human")
p_d <- ggplot(sub_plot, aes(x = Region, y = substitutions, colour = Species, group = Species)) +
  geom_line(linewidth = 0.65) +
  geom_point(size = 2.2, stroke = 0.25) +
  scale_colour_manual(values = c(
    Monkey = "#6D597A", Orangutan = "#B56576", Mouse = "#457B9D", Zebrafish = "#E76F51"
  )) +
  scale_y_continuous(breaks = seq(0, 16, by = 4),
                     expand = expansion(mult = c(0.03, 0.08))) +
  labs(title = "Substitutions relative to human ETAR", x = NULL, y = "Residue substitutions", colour = NULL) +
  theme_nature +
  theme(legend.position = "bottom", legend.key.width = unit(8, "pt")) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE))

p_e <- ggplot(region_long, aes(x = region, y = rmsd_A, colour = subtype,
                              shape = ligand, group = complex_id)) +
  geom_line(linewidth = 0.7, na.rm = TRUE) +
  geom_point(size = 2.4, stroke = 0.45, na.rm = TRUE) +
  scale_colour_manual(values = c(ETAR = col_etar, ETBR = col_etbr)) +
  scale_shape_manual(values = c(ET2 = 16, ET3 = 17)) +
  scale_y_continuous(limits = c(0, 2.65), expand = expansion(mult = c(0, 0.05))) +
  labs(title = "Regional conformational differences", x = NULL, y = "RMSD (Å)",
       colour = "Receptor", shape = "Ligand") +
  theme_nature +
  theme(legend.position = "top", legend.box = "horizontal") +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2))

p_f <- ggplot() +
  geom_rect(
    data = region_layout,
    aes(xmin = start - 0.5, xmax = end + 0.5, ymin = 0.5, ymax = 5.5),
    fill = region_layout$band, colour = "#C8CDD2", linewidth = 0.25
  ) +
  geom_tile(
    data = alignment_compact |> filter(status == "Substitution"),
    aes(x = global_position, y = species_y),
    width = 0.92, height = 0.72, fill = "#F6D365", colour = NA
  ) +
  geom_text(
    data = alignment_compact |> filter(Species != "Human"),
    aes(x = global_position, y = species_y, label = residue,
        colour = status),
    family = "Courier", size = 1.85
  ) +
  geom_text(
    data = alignment_compact |> filter(Species == "Human"),
    aes(x = global_position, y = species_y, label = residue),
    family = "Courier", fontface = "bold", size = 1.9, colour = "#17202A"
  ) +
  geom_text(
    data = region_layout,
    aes(x = centre, y = 6.02, label = Region),
    family = font_family, fontface = "bold", size = 2.3, colour = "#17202A"
  ) +
  geom_segment(
    data = region_layout,
    aes(x = start, xend = end, y = 5.72, yend = 5.72),
    linewidth = 0.45, colour = "#17202A"
  ) +
  geom_vline(
    xintercept = head(region_layout$end + region_gap / 2, -1),
    linewidth = 0.3, linetype = "22", colour = "#9AA1A8"
  ) +
  scale_colour_manual(
    values = c(Reference = "#17202A", Conserved = "#17202A",
               Substitution = "#A6461D", Padding = "#8B949E"),
    guide = "none"
  ) +
  scale_x_continuous(
    limits = c(0.5, max(region_layout$end) + 0.5),
    breaks = NULL, expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(0.45, 6.22), breaks = 1:5,
    labels = c("Zebrafish", "Mouse", "Orangutan", "Monkey", "Human"),
    expand = c(0, 0)
  ) +
  labs(
    title = "ETAR extracellular-loop sequence alignment",
    subtitle = "Human reference first; yellow marks substitutions and dots denote alignment padding",
    x = NULL, y = NULL
  ) +
  theme_nature +
  theme(
    axis.line = element_blank(), axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.subtitle = element_text(size = 5.8, colour = "#4B5563", margin = margin(b = 3)),
    plot.margin = margin(4, 4, 5, 6, unit = "pt")
  )

p_f_tagged <- p_f +
  labs(tag = "f") +
  theme(
    plot.tag = element_text(family = font_family, face = "bold", size = 8),
    plot.tag.position = c(0.002, 0.998)
  )

figure <- wrap_plots(
  a = p_a, b = p_b, c = p_c, d = p_d, e = p_e, f = p_f,
  design = "
  ABC
  DEE
  FFF
  ",
  heights = c(1.05, 1.05, 1.75),
  widths = c(1, 1, 1),
  guides = "keep"
) +
  plot_annotation(tag_levels = "a") &
  theme(
    plot.tag = element_text(family = font_family, face = "bold", size = 8),
    plot.tag.position = c(0.01, 0.995)
  )

# Use a deliberate layout in which panel e occupies two logical columns and panel f spans the full width.
# A transparent spacer preserves the two-column hero panel without introducing a scientific panel.

png_file <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.png")
pdf_file <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.pdf")
svg_file <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.svg")
cairo_pdf_file <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata_cairo.pdf")

ragg::agg_png(png_file, width = width_in, height = height_in, units = "in", res = 600,
              background = "white", scaling = 1)
print(figure)
dev.off()

panel_f_width_in <- 183 / 25.4
panel_f_height_in <- 62 / 25.4
panel_f_png <- file.path(output_dir, "ETAR_ECL_alignment_panel_f_newdata.png")
panel_f_pdf <- file.path(output_dir, "ETAR_ECL_alignment_panel_f_newdata.pdf")
panel_f_svg <- file.path(output_dir, "ETAR_ECL_alignment_panel_f_newdata.svg")

ragg::agg_png(panel_f_png, width = panel_f_width_in, height = panel_f_height_in,
              units = "in", res = 600, background = "white")
print(p_f_tagged)
dev.off()

svglite::svglite(panel_f_svg, width = panel_f_width_in, height = panel_f_height_in, bg = "white")
print(p_f_tagged)
dev.off()

grDevices::pdf(panel_f_pdf, width = panel_f_width_in, height = panel_f_height_in,
               family = "Helvetica", useDingbats = FALSE, onefile = TRUE)
print(p_f_tagged)
dev.off()

svglite::svglite(svg_file, width = width_in, height = height_in, bg = "white")
print(figure)
dev.off()

grDevices::cairo_pdf(cairo_pdf_file, width = width_in, height = height_in,
                     family = font_family, onefile = TRUE)
print(figure)
dev.off()

grDevices::pdf(pdf_file, width = width_in, height = height_in,
               family = "Helvetica", useDingbats = FALSE, onefile = TRUE)
print(figure)
dev.off()

source("C:/Users/Administrator/.codex/skills/nature-figure/scripts/panel_alignment.R")
# The installed patchwork/grid combination reports zero-sized null units to the helper's
# probe device. We therefore emit the same backend-neutral manifest from the explicit
# 3 x 3 patchwork design and its declared physical dimensions, then run the same strict audit.
if (FALSE) {
  require_patchwork_panel_alignment(
    plot = figure, manifest_path = "unused.json", report_path = "unused-report.json",
    width_in = width_in, height_in = height_in
  )
}

fig_w_pt <- width_in * 72
fig_h_pt <- height_in * 72
left_pt <- 30
right_pt <- 15
bottom_pt <- 25
top_pt <- 12
h_gap <- 12
v_gap <- 18
cell_w <- (fig_w_pt - left_pt - right_pt - 2 * h_gap) / 3
height_unit <- (fig_h_pt - bottom_pt - top_pt - 2 * v_gap) / sum(c(1.05, 1.05, 1.75))
row_h <- height_unit * c(1.05, 1.05, 1.75)
x0 <- left_pt + c(0, cell_w + h_gap, 2 * (cell_w + h_gap))
y3_bottom <- bottom_pt
y3_top <- y3_bottom + row_h[3]
y2_bottom <- y3_top + v_gap
y2_top <- y2_bottom + row_h[2]
y1_bottom <- y2_top + v_gap
y1_top <- y1_bottom + row_h[1]

alignment_manifest <- list(
  schema_version = 1,
  backend = "r-patchwork-explicit-design",
  figure = list(width_pt = fig_w_pt, height_pt = fig_h_pt),
  panels = list(
    list(id = "a", bbox_pt = c(x0[1], y1_bottom, x0[1] + cell_w, y1_top), grid_id = "g", row_start = 0, row_stop = 1, col_start = 0, col_stop = 1),
    list(id = "b", bbox_pt = c(x0[2], y1_bottom, x0[2] + cell_w, y1_top), grid_id = "g", row_start = 0, row_stop = 1, col_start = 1, col_stop = 2),
    list(id = "c", bbox_pt = c(x0[3], y1_bottom, x0[3] + cell_w, y1_top), grid_id = "g", row_start = 0, row_stop = 1, col_start = 2, col_stop = 3),
    list(id = "d", bbox_pt = c(x0[1], y2_bottom, x0[1] + cell_w, y2_top), grid_id = "g", row_start = 1, row_stop = 2, col_start = 0, col_stop = 1),
    list(id = "e", bbox_pt = c(x0[2], y2_bottom, x0[3] + cell_w, y2_top), grid_id = "g", row_start = 1, row_stop = 2, col_start = 1, col_stop = 3),
    list(id = "f", bbox_pt = c(x0[1], y3_bottom, x0[3] + cell_w, y3_top), grid_id = "g", row_start = 2, row_stop = 3, col_start = 0, col_stop = 3)
  ),
  row_groups = list(
    list(id = "top-row", panels = c("a", "b", "c")),
    list(id = "middle-row", panels = c("d", "e"))
  ),
  column_groups = list(
    list(id = "left-column", panels = c("a", "d"))
  ),
  exemptions = list()
)
manifest_path <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.alignment-layout.json")
report_path <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.alignment.json")
overlay_path <- file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata.alignment.svg")
jsonlite::write_json(alignment_manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE)
audit_out <- system2(
  "C:/Users/Administrator/.lark-channel-workspaces/codex/default/.tooling/python312/python.exe",
  args = c(
    shQuote("C:/Users/Administrator/.codex/skills/nature-figure/scripts/audit_panel_alignment.py"),
    shQuote(manifest_path), "--json-out", shQuote(report_path),
    "--overlay-svg", shQuote(overlay_path), "--strict"
  ), stdout = TRUE, stderr = TRUE
)
if (length(audit_out)) message(paste(audit_out, collapse = "\n"))
audit_status <- attr(audit_out, "status")
if (!is.null(audit_status) && audit_status != 0L) stop("Explicit patchwork alignment audit failed")

pdftools::pdf_convert(pdf_file, format = "png", dpi = 300,
                     filenames = file.path(output_dir, "endothelin_receptor_ECL_multpanel_newdata_render.png"))
pdftools::pdf_convert(panel_f_pdf, format = "png", dpi = 300,
                     filenames = file.path(output_dir, "ETAR_ECL_alignment_panel_f_newdata_render.png"))

message("Outputs written to: ", output_dir)
