library(ggplot2)
library(dplyr)
library(scales)

# ==========================================
# 1. Simulated / loaded data (replace with your own data)
# ==========================================
set.seed(42)

# If reading from an external file:
# df <- read.csv("peptide_lengths_5_proteases.csv")

# Simulated data demo:
proteases <- c("Trypsin", "Chymotrypsin", "Pepsin", "LysC", "GluC")
df <- bind_rows(
  data.frame(protease = "Trypsin",      length = pmin(100, round(rgamma(150000, shape = 2.0, scale = 5.0) + 4))),
  data.frame(protease = "Chymotrypsin", length = pmin(100, round(rgamma(180000, shape = 1.8, scale = 3.5) + 4))),
  data.frame(protease = "Pepsin",       length = pmin(100, round(rgamma(200000, shape = 1.5, scale = 3.0) + 4))),
  data.frame(protease = "LysC",         length = pmin(100, round(rgamma(120000, shape = 1.6, scale = 11.0) + 4))),
  data.frame(protease = "GluC",         length = pmin(100, round(rgamma(110000, shape = 1.8, scale = 9.0) + 4)))
)

# Filter to <= 80 aa and fix the factor order
df <- df %>% 
  filter(length <= 80) %>% 
  mutate(protease = factor(protease, levels = c("Trypsin", "Chymotrypsin", "Pepsin", "LysC", "GluC")))

# ==========================================
# 2. Colour scheme (matching the five enzyme colours)
# ==========================================
custom_colors <- c(
  "Trypsin"      = "#e05a47",  # coral / vermilion
  "Chymotrypsin" = "#56b4d3",  # light sky blue
  "Pepsin"       = "#1fa187",  # emerald / teal
  "LysC"         = "#475c87",  # steel blue / blue-grey
  "GluC"         = "#f19c79"   # light peach
)

# ==========================================
# 3. Merged distribution plot (truncated at 80 aa)
# ==========================================
p <- ggplot(df, aes(x = length, fill = protease, color = protease)) +
  # Translucent histogram of counts
  geom_histogram(
    aes(y = after_stat(count)),
    binwidth = 1,
    position = "identity",
    alpha = 0.45,
    size = 0.2
  ) +
  # x range 0-80 aa with ticks every 20 aa
  scale_x_continuous(
    limits = c(0, 80),
    breaks = seq(0, 80, by = 20),
    expand = c(0, 0)
  ) +
  scale_y_continuous(
    labels = comma,
    expand = expansion(mult = c(0, 0.05))
  ) +
  scale_fill_manual(values = custom_colors, name = NULL) +
  scale_color_manual(values = custom_colors, name = NULL) +
  labs(
    title = "Peptide length distribution of five proteases",
    x = "Peptide length (aa)",
    y = "Count"
  ) +
  theme_classic(base_size = 14) +
  theme(
    # Centred title and styling
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16, margin = margin(b = 15)),
    # Axes and text
    axis.title.x = element_text(size = 13, margin = margin(t = 8)),
    axis.title.y = element_text(size = 13, margin = margin(r = 8)),
    axis.text = element_text(color = "black", size = 11),
    axis.line = element_line(linewidth = 0.6, color = "black"),
    axis.ticks = element_line(linewidth = 0.6, color = "black"),
    # Legend at the top right
    legend.position = c(0.88, 0.82),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key.size = unit(0.5, "cm"),
    legend.text = element_text(size = 11),
    legend.spacing.y = unit(0.2, "cm"),
    plot.margin = margin(t = 15, r = 20, b = 15, l = 15)
  )

# ==========================================
# 4. Save a vector figure (PDF/SVG) and PNG
# ==========================================
ggsave("Peptide_length_distribution_merged_80aa.pdf", plot = p, width = 8, height = 4.5, device = cairo_pdf)
ggsave("Peptide_length_distribution_merged_80aa.png", plot = p, width = 8, height = 4.5, dpi = 300)
