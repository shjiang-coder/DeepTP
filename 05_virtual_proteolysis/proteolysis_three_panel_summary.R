# ==============================================================================
# Nature-Style Virtual Digestion Summary Plots (a, b, c)
# ==============================================================================

# 1. Load required libraries
library(ggplot2)
library(scales)
library(dplyr)

# Set the data and output directories
data_dir <- "C:/Users/Administrator/Downloads"

# 2. Define enzyme names, pastel palette, marker shapes and line types
enzyme_levels <- c("Trypsin", "Chymotrypsin", "Pepsin", "Lys-C", "Glu-C")

# Lighter pastel palette (Nature-grade)
soft_palette <- c(
  "Trypsin"      = "#CFE4FB",  # light steel blue
  "Chymotrypsin" = "#FCE8D8",  # soft warm orange / light coral
  "Pepsin"       = "#F1E2EC",  # light orchid
  "Lys-C"        = "#B3E1D2",  # fresh mint
  "Glu-C"        = "#F9E0AD"   # soft golden
)

# Panel b marker shapes
enzyme_shapes <- c(
  "Trypsin"      = 16,  # filled circle
  "Chymotrypsin" = 17,  # filled triangle
  "Pepsin"       = 15,  # filled square
  "Lys-C"        = 18,  # filled diamond
  "Glu-C"        = 8    # asterisk
)

# Panel c line types
enzyme_linetypes <- c(
  "Trypsin"      = "solid",
  "Chymotrypsin" = "solid",
  "Pepsin"       = "longdash",
  "Lys-C"        = "dashed",
  "Glu-C"        = "twodash"
)

# Nature-style blank theme
theme_nature <- function() {
  theme_classic(base_size = 11, base_family = "sans") %+replace%
    theme(
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      axis.ticks.length = unit(0.15, "cm"),
      axis.title = element_text(color = "black", size = 11, face = "plain"),
      axis.text = element_text(color = "black", size = 9.5),
      plot.tag = element_text(color = "black", size = 14, face = "bold"),
      plot.tag.position = c(0.04, 0.98),
      plot.margin = margin(t = 10, r = 15, b = 10, l = 10)
    )
}

# ==============================================================================
# Panel A: Average residues per peptide
# ==============================================================================
file_a <- file.path(data_dir, "three_panel_virtual_digestion_summary_panel_a_source.csv")
df_a <- read.csv(file_a, stringsAsFactors = FALSE)

# Standardise names and factor order
df_a$enzyme <- recode(df_a$enzyme, "LysC" = "Lys-C", "GluC" = "Glu-C")
df_a$enzyme <- factor(df_a$enzyme, levels = enzyme_levels)

p_a <- ggplot(df_a, aes(x = enzyme, y = mean_length, fill = enzyme)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.55, show.legend = FALSE) +
  geom_text(
    aes(label = sprintf("%.1f", mean_length)),
    vjust = -0.5,
    size = 3.5,
    color = "black"
  ) +
  scale_fill_manual(values = soft_palette) +
  scale_y_continuous(
    limits = c(0, 21),
    breaks = seq(0, 20, by = 5),
    expand = expansion(mult = c(0, 0.05))
  ) +
  labs(
    tag = "a",
    x = "Protease",
    y = "Average residues per peptide"
  ) +
  theme_nature() +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1, color = "black"),
    axis.title.x = element_text(margin = margin(t = 8))
  )

# Export Panel A PDF
ggsave(
  filename = file.path(data_dir, "Figure_a_average_residues.pdf"),
  plot = p_a,
  width = 3.6,
  height = 3.8,
  units = "in",
  device = cairo_pdf
)

# ==============================================================================
# Panel B: Mean length vs Unique peptide sequences (Linear Fit)
# ==============================================================================
file_b <- file.path(data_dir, "three_panel_virtual_digestion_summary_panel_b_source.csv")
df_b <- read.csv(file_b, stringsAsFactors = FALSE)
df_b$enzyme <- recode(df_b$enzyme, "LysC" = "Lys-C", "GluC" = "Glu-C")
df_b$enzyme <- factor(df_b$enzyme, levels = enzyme_levels)

# Precise label offsets to avoid overlapping the lines
label_offsets <- data.frame(
  enzyme = factor(enzyme_levels, levels = enzyme_levels),
  nudge_x = c(0.0,   1.9,  -0.6,  -0.6,   0.0),
  nudge_y = c(-4500, -500, -3800,  3500, -4800)
)
df_b <- left_join(df_b, label_offsets, by = "enzyme")

p_b <- ggplot(df_b, aes(x = mean_length, y = unique_count)) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    color = "#4D4D4D",
    linewidth = 0.9,
    fullrange = TRUE
  ) +
  geom_point(
    aes(color = enzyme, shape = enzyme),
    size = 3.6,
    stroke = 1.0,
    show.legend = FALSE
  ) +
  geom_text(
    aes(
      x = mean_length + nudge_x,
      y = unique_count + nudge_y,
      label = enzyme,
      color = enzyme
    ),
    size = 3.5,
    fontface = "plain",
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = 18.8,
    y = 254000,
    label = expression(paste("Linear fit  ", R^2, " = 0.454")),
    size = 3.5,
    color = "black"
  ) +
  scale_color_manual(values = soft_palette) +
  scale_shape_manual(values = enzyme_shapes) +
  scale_x_continuous(
    limits = c(6.5, 20.8),
    breaks = c(10, 15, 20),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    limits = c(178000, 262000),
    breaks = seq(180000, 260000, by = 20000),
    labels = comma,
    expand = c(0, 0)
  ) +
  labs(
    tag = "b",
    x = "Mean peptide length (residues)",
    y = "Unique peptide sequences"
  ) +
  theme_nature() +
  theme(
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 8))
  )

# Export Panel B PDF
ggsave(
  filename = file.path(data_dir, "Figure_b_linear_fit.pdf"),
  plot = p_b,
  width = 3.8,
  height = 3.8,
  units = "in",
  device = cairo_pdf
)

# ==============================================================================
# Panel C: Peptide length distribution
# ==============================================================================
file_c <- file.path(data_dir, "three_panel_virtual_digestion_summary_panel_c_source.csv")
df_c <- read.csv(file_c, stringsAsFactors = FALSE)
df_c$enzyme <- recode(df_c$enzyme, "LysC" = "Lys-C", "GluC" = "Glu-C")
df_c$enzyme <- factor(df_c$enzyme, levels = enzyme_levels)

p_c <- ggplot(df_c, aes(x = length, y = unique_count, color = enzyme, linetype = enzyme)) +
  geom_line(linewidth = 0.88) +
  scale_color_manual(values = soft_palette) +
  scale_linetype_manual(values = enzyme_linetypes) +
  scale_x_continuous(
    limits = c(5, 100),
    breaks = c(5, 20, 40, 60, 80, 100),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, 62000),
    breaks = seq(0, 60000, by = 10000),
    labels = comma,
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    tag = "c",
    x = "Peptide length (residues)",
    y = "Unique peptide sequences"
  ) +
  theme_nature() +
  theme(
    legend.position = c(0.85, 0.78),
    legend.title = element_blank(),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.text = element_text(size = 9.5, color = "black"),
    legend.key.width = unit(1.0, "cm"),
    axis.title.x = element_text(margin = margin(t = 15)),
    axis.title.y = element_text(margin = margin(r = 8))
  )

# Export Panel C PDF
ggsave(
  filename = file.path(data_dir, "Figure_c_distribution.pdf"),
  plot = p_c,
  width = 4.0,
  height = 3.8,
  units = "in",
  device = cairo_pdf
)

message(">>> Three separate PDFs written to: ", data_dir)
