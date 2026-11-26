# 1. Install and load required packages
# If not installed yet, run：install.packages(c("ggplot2", "dplyr", "scales"))
library(ggplot2)
library(dplyr)
library(scales)

# 2. Build per-amino-acid data (mean and 95% CI error)
amino_acids <- c(
  "A (Ala)", "C (Cys)", "D (Asp)", "E (Glu)", "F (Phe)", 
  "G (Gly)", "H (His)", "I (Ile)", "K (Lys)", "L (Leu)", 
  "M (Met)", "N (Asn)", "P (Pro)", "Q (Gln)", "R (Arg)", 
  "S (Ser)", "T (Thr)", "V (Val)", "W (Trp)", "Y (Tyr)"
)

df_toxic <- data.frame(
  Amino_Acid = factor(amino_acids, levels = amino_acids),
  Group = "Toxic",
  Mean = c(6.2, 13.2, 4.8, 4.5, 3.2, 7.5, 1.7, 3.7, 5.9, 7.7, 2.2, 4.0, 5.6, 2.4, 5.1, 6.3, 4.8, 5.0, 1.5, 2.6),
  Error = c(0.2, 0.45, 0.25, 0.2, 0.2, 0.22, 0.1, 0.18, 0.18, 0.22, 0.15, 0.18, 0.18, 0.13, 0.2, 0.2, 0.2, 0.18, 0.12, 0.2)
)

df_nontoxic <- data.frame(
  Amino_Acid = factor(amino_acids, levels = amino_acids),
  Group = "Non-toxic",
  Mean = c(7.4, 2.4, 4.6, 5.8, 4.1, 8.1, 1.9, 4.6, 6.9, 9.2, 2.4, 3.4, 5.3, 3.6, 6.0, 6.6, 4.7, 6.2, 1.2, 2.5),
  Error = c(0.25, 0.18, 0.2, 0.25, 0.2, 0.25, 0.1, 0.2, 0.22, 0.3, 0.12, 0.15, 0.15, 0.2, 0.22, 0.2, 0.15, 0.2, 0.08, 0.2)
)

df_plot <- bind_rows(df_toxic, df_nontoxic)

# Ensure group order: Toxic first, then Non-toxic
df_plot$Group <- factor(df_plot$Group, levels = c("Toxic", "Non-toxic"))

# 3. Draw a bar chart following Nature publication standards
p <- ggplot(df_plot, aes(x = Amino_Acid, y = Mean / 100, fill = Group)) +
  # Bars: thin black outline
  geom_bar(
    stat = "identity", 
    position = position_dodge(width = 0.75), 
    width = 0.68, 
    color = "black", 
    linewidth = 0.35
  ) +
  # Error bars: keep position_dodge width identical to the bars for alignment
  geom_errorbar(
    aes(ymin = (Mean - Error) / 100, ymax = (Mean + Error) / 100),
    position = position_dodge(width = 0.75),
    width = 0.25, 
    color = "black", 
    linewidth = 0.4
  ) +
  # Colours: toxic #f4b183, non-toxic #b3c6e6
  scale_fill_manual(values = c("Toxic" = "#f4b183", "Non-toxic" = "#b3c6e6")) +
  # Y axis: percentage format, upper limit 15%, flush to the baseline
  scale_y_continuous(
    labels = percent_format(accuracy = 1), 
    limits = c(0, 0.15), 
    breaks = seq(0, 0.15, 0.03),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Amino acid composition",
    x = "Amino acid",
    y = "Mean composition per sequence"
  ) +
  # Nature-style theme adjustments
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(b = 14)),
    axis.title.x = element_text(face = "bold", size = 10.5, margin = margin(t = 10)),
    axis.title.y = element_text(face = "bold", size = 10.5, margin = margin(r = 10)),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, color = "black", size = 9),
    axis.text.y = element_text(color = "black", size = 9),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.ticks = element_line(color = "black", linewidth = 0.4),
    legend.title = element_blank(),
    legend.position = c(0.88, 0.94),
    legend.direction = "horizontal",
    legend.text = element_text(size = 9.5),
    legend.key.size = unit(0.4, "cm"),
    panel.grid.major.y = element_line(color = "#e8e8e8", linewidth = 0.35),
    plot.margin = margin(t = 15, r = 15, b = 15, l = 15)
  )

# 4. Save high-resolution PNG
ggsave(
  filename = "amino_acid_composition.png",
  plot = p,
  width = 10,       # width (inches)
  height = 5.5,     # height (inches)
  dpi = 600,        # publication-grade 600 DPI
  units = "in",
  type = "cairo"    # enable cairo rendering for anti-aliasing and smooth fonts (recommended on Windows/Linux)
)

cat("High-resolution PNG exported to：amino_acid_composition.png\n")
