# ==============================================================================
# Horizontal bar chart comparing MCC across 31 models (Nature style, uniform rainbow gradient)
# ==============================================================================

# 1. Load packages
if (!require("pacman")) install.packages("pacman")
pacman::p_load(ggplot2, dplyr, readr, scales)

# 2. Read and process data
file_path <- "C:/Users/Administrator/Downloads/mcc_31models_final.csv"
data <- read_csv(file_path, show_col_types = FALSE)

# Sort ascending by MCC so the best model appears on top after coord_flip; map row index to a colour ramp
plot_data <- data %>%
  arrange(MCC) %>%
  mutate(
    model = factor(model, levels = model),
    color_rank = row_number(),                 # Uniform mapping across ranks 1-31
    label_text = sprintf("%.4f", MCC)          # Four-decimal label
  )

# 3. Define a spectral palette (deep purple/blue -> teal -> yellow -> orange -> magenta)
spectrum_palette <- c(
  "#4A148C", # bottom (rank 1): deep purple
  "#311B92", # blue-purple
  "#1A237E", # deep navy
  "#0D47A1", # classic deep blue
  "#0288D1", # bright sky blue
  "#0097A7", # cyan-blue
  "#00897B", # lake green
  "#43A047", # emerald
  "#7CB342", # yellow-green
  "#C0CA33", # light yellow-green
  "#FDD835", # bright yellow
  "#FB8C00", # warm orange
  "#F4511E", # orange-red
  "#E53935", # vivid red
  "#D81B60"  # top (rank 31): magenta / deep red
)

# Compute axis range and margin buffer
min_mcc <- min(plot_data$MCC)
max_mcc <- max(plot_data$MCC)
x_lower <- ifelse(min_mcc < 0, floor(min_mcc * 10) / 10 - 0.05, 0)
x_upper <- ceiling(max_mcc * 10) / 10 + 0.1

# 4. Build the ggplot2 object
p <- ggplot(plot_data, aes(x = model, y = MCC, fill = color_rank)) +
  # Light-grey vertical dashed grid
  geom_hline(yintercept = seq(x_lower, x_upper, by = 0.2), 
             color = "#E0E0E0", linetype = "dashed", linewidth = 0.5) +
  # Solid baseline at zero
  geom_hline(yintercept = 0, color = "#616161", linewidth = 0.6) +
  
  # Bars with a thin black outline
  geom_col(width = 0.72, color = "black", linewidth = 0.45) +
  
  # Uniform gradient fill
  scale_fill_gradientn(colors = spectrum_palette) +
  
  # Value labels at bar ends (overlap-aware)
  geom_text(
    aes(
      label = label_text,
      hjust = ifelse(MCC >= 0, -0.15, 1.15)
    ),
    size = 3.2,
    fontface = "plain",
    family = "sans",
    color = "black"
  ) +
  
  # Flip to horizontal; allow slight label overflow
  coord_flip(clip = "off") +
  
  # Axis ticks and limits
  scale_y_continuous(
    limits = c(x_lower, x_upper),
    breaks = seq(x_lower, x_upper, by = 0.2),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  
  # Title and axis labels
  labs(
    title = expression(bold("B") * "   " * bold("Matthews Correlation Coefficient(MCC)")),
    x = "Model",
    y = "MCC Score"
  ) +
  
  # Nature-style theme
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 13, face = "bold", hjust = 0, margin = margin(b = 12)),
    axis.title.x = element_text(size = 11, face = "bold", margin = margin(t = 8)),
    axis.title.y = element_text(size = 11, face = "bold", margin = margin(r = 6)),
    axis.text.y = element_text(size = 9, color = "black", face = "plain"),
    axis.text.x = element_text(size = 9.5, color = "black"),
    axis.line = element_line(color = "black", linewidth = 0.6),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 15, r = 25, b = 15, l = 15)
  )

# 5. Render a preview
print(p)

# 6. Save a vector PDF and a 300 DPI PNG
output_dir <- "C:/Users/Administrator/Downloads"
ggsave(file.path(output_dir, "MCC_31Models_Gradient.pdf"), plot = p, width = 6.8, height = 9.2, device = cairo_pdf)
ggsave(file.path(output_dir, "MCC_31Models_Gradient.png"), plot = p, width = 6.8, height = 9.2, dpi = 300)
