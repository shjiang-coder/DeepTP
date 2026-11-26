# ==============================================================================
# Kernel-density comparison of 12 physicochemical properties (a-l layout)
# Input/output path: C:\Users\Administrator\Downloads
# Colours: Toxic (#FF76A0), Non-toxin (#71BC95)
# ==============================================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(scales)
})

# ------------------------------------------------------------------------------
# 1. Path setup and data loading
# ------------------------------------------------------------------------------
work_dir  <- "C:/Users/Administrator/Downloads"
file_path <- file.path(work_dir, "scorpion_peptides_group_summary.csv")

if (!file.exists(file_path)) {
  stop(paste0("File not found: ", file_path, ", please check the file name and path!"))
}

df_summary <- read.csv(file_path, stringsAsFactors = FALSE)

# Dedicated colours
col_toxin    <- "#FF76A0"
col_nontoxin <- "#71BC95"

# ------------------------------------------------------------------------------
# 2. Metadata for the 12 property panels (order a-l)
# ------------------------------------------------------------------------------
panels_meta <- list(
  list(metric = "length",                   tag = "a", title = "Length (residues)",       xlim = c(0, 100)),
  list(metric = "small_residues_pct",        tag = "b", title = "Small residues (%)",      xlim = c(0, 100)),
  list(metric = "aromatic_residues_pct",     tag = "c", title = "Aromatic residues (%)",   xlim = c(0, 100)),
  list(metric = "hydrophobicity",            tag = "d", title = "Hydrophobicity",          xlim = c(-80, 60)),
  list(metric = "hydrophobic_residues_pct",  tag = "e", title = "Hydrophobic residues (%)",xlim = c(0, 100)),
  list(metric = "charged_residues_pct",      tag = "f", title = "Charged residues (%)",    xlim = c(0, 100)),
  list(metric = "instability_index",         tag = "g", title = "Instability index",       xlim = c(-50, 350)),
  list(metric = "gravy",                     tag = "h", title = "GRAVY",                   xlim = c(-4, 3)),
  list(metric = "basic_residues_pct",        tag = "i", title = "Basic residues (%)",      xlim = c(0, 100)),
  list(metric = "polar_residues_pct",        tag = "j", title = "Polar residues (%)",      xlim = c(0, 100)),
  list(metric = "boman_index",               tag = "k", title = "Boman index",             xlim = c(-3, 11)),
  list(metric = "hydrophobic_moment",        tag = "l", title = "Hydrophobic moment",      xlim = c(0, 1.2))
)

# Extract true sample sizes for legend labels
n_non <- df_summary %>% filter(label == "Non-toxin") %>% pull(n) %>% first()
n_tox <- df_summary %>% filter(label == "Toxin") %>% pull(n) %>% first()
lbl_non <- sprintf("Non-toxin (n= %s)", format(n_non, big.mark = ","))
lbl_tox <- sprintf("Toxin (n= %s)", format(n_tox, big.mark = ","))

# ------------------------------------------------------------------------------
# 3. Single-panel density function (panel letter + centred title)
# ------------------------------------------------------------------------------
plot_density_panel <- function(meta, show_legend = FALSE) {
  sub_sum <- df_summary %>% filter(metric == meta$metric)
  
  # 500-point sampling for a smooth density curve
  x_seq <- seq(meta$xlim[1], meta$xlim[2], length.out = 500)
  
  curve_data <- lapply(1:nrow(sub_sum), function(i) {
    row <- sub_sum[i, ]
    y_dens <- dnorm(x_seq, mean = row$mean, sd = row$sd)
    data.frame(
      x = x_seq,
      density = y_dens,
      Group = factor(row$label, levels = c("Non-toxin", "Toxin"))
    )
  }) %>% bind_rows()
  
  p <- ggplot(curve_data, aes(x = x, y = density, color = Group, fill = Group)) +
    geom_area(position = "identity", alpha = 0.35, linewidth = 0.7) +
    scale_fill_manual(
      values = c("Non-toxin" = col_nontoxin, "Toxin" = col_toxin),
      labels = c("Non-toxin" = lbl_non, "Toxin" = lbl_tox)
    ) +
    scale_color_manual(
      values = c("Non-toxin" = col_nontoxin, "Toxin" = col_toxin),
      labels = c("Non-toxin" = lbl_non, "Toxin" = lbl_tox)
    ) +
    coord_cartesian(xlim = meta$xlim, clip = "off") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = "Density") +
    theme_classic(base_size = 11) +
    theme(
      axis.title.y = element_text(size = 9, color = "black", margin = margin(r = 3)),
      axis.text = element_text(size = 8.5, color = "black"),
      axis.line = element_line(color = "black", linewidth = 0.45),
      axis.ticks = element_line(color = "black", linewidth = 0.45),
      legend.position = if(show_legend) "top" else "none",
      legend.title = element_blank(),
      legend.text = element_text(size = 10.5, face = "bold"),
      legend.key.size = unit(0.42, "cm"),
      legend.spacing.x = unit(0.3, "cm"),
      plot.margin = margin(t = 20, r = 8, b = 6, l = 6)
    ) +
    # Panel letter (top-left) and metric name (top-centre)
    annotate("text", x = -Inf, y = Inf, label = meta$tag, 
             hjust = -0.3, vjust = -0.6, fontface = "bold", size = 4.2, color = "black") +
    annotate("text", x = mean(meta$xlim), y = Inf, label = meta$title, 
             hjust = 0.5, vjust = -0.7, fontface = "bold", size = 3.6, color = "black")
  
  return(p)
}

# ------------------------------------------------------------------------------
# 4. Arrange 12 panels as 3 x 4 with patchwork
# ------------------------------------------------------------------------------
plot_list <- lapply(seq_along(panels_meta), function(i) {
  plot_density_panel(panels_meta[[i]], show_legend = (i == 1))
})

combined_plot <- (
  (plot_list[[1]] | plot_list[[2]] | plot_list[[3]] | plot_list[[4]]) /
    (plot_list[[5]] | plot_list[[6]] | plot_list[[7]] | plot_list[[8]]) /
    (plot_list[[9]] | plot_list[[10]] | plot_list[[11]] | plot_list[[12]])
) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",
    legend.justification = "center"
  )

# ------------------------------------------------------------------------------
# 5. Save the vector PDF and 300 DPI PNG to the output directory
# ------------------------------------------------------------------------------
out_pdf <- file.path(work_dir, "Figure6_12Properties_Density_Comparison.pdf")
out_png <- file.path(work_dir, "Figure6_12Properties_Density_Comparison.png")

# Save as a vector PDF
ggsave(
  filename = out_pdf,
  plot = combined_plot,
  device = cairo_pdf,
  width = 13.5,
  height = 9.5,
  units = "in"
)

# Save as a 300 DPI PNG
ggsave(
  filename = out_png,
  plot = combined_plot,
  dpi = 300,
  width = 13.5,
  height = 9.5,
  units = "in"
)

message(">>> Done. Figures written to：")
message("    PDF: ", out_pdf)
message("    PNG: ", out_png)
