# ------------------------------------------------------------------------------
# MCC comparison across 31 models - uniform rainbow-gradient bar chart and export
# Uses 7 spectral anchors; scale_fill_gradientn interpolates across the 31 models
# ------------------------------------------------------------------------------
# 1. Load required libraries
library(ggplot2)
library(dplyr)

# 2. Build data (31 models with their MCC values)
df <- data.frame(
  Model = c(
    "DeepTp", "DPC_SVM", "CKSAAP_SVM", "AAC+DPC_SVM", "CKSAAP_RF", 
    "XGBoost", "DPC_RF", "CTD_RF", "AAC+DPC_RF", "CTD_SVM", 
    "AAC_RF", "AAC_SVM", "RandomForest", "PAAC_RF", "APAAC_RF", 
    "ToxPLTC", "LogisticRegression", "APAAC_SVM", "toxinpred2", "SVM", 
    "toxinpred3", "ESM2_t12_SVM", "PAAC_SVM", "PhysChem_RF", "GAAC_RF", 
    "GAAC_SVM", "amp_evograd_avg", "QSOrder_RF", "PhysChem_SVM", "QSOrder_SVM", 
    "AMPlify"
  ),
  MCC = c(
    0.9338, 0.9164, 0.9157, 0.8999, 0.8869, 
    0.8846, 0.8819, 0.8760, 0.8758, 0.8612, 
    0.8538, 0.8481, 0.8475, 0.8475, 0.8442, 
    0.8181, 0.7824, 0.7655, 0.7606, 0.7545, 
    0.7243, 0.7223, 0.6853, 0.5920, 0.5879, 
    0.4688, 0.4491, 0.4226, 0.3403, 0.2158, 
    0.0035
  )
)

# 3. Sort and compute a uniform rank index
df <- df %>%
  arrange(MCC) %>%
  mutate(
    Model = factor(Model, levels = Model),
    Rank = row_number() # 1-31, increasing uniformly
  )

# ===================== Core change: seven spectral anchors =====================
# Standard rainbow: purple -> blue -> cyan -> green -> yellow -> orange -> red
rainbow_7 <- c(
  "#6A0DAD",   # purple (rank 1, lowest MCC)
  "#0047AB",   # blue
  "#00CED1",   # cyan
  "#32CD32",   # green
  "#FFD700",   # golden yellow
  "#FF8C00",   # orange
  "#DC143C"    # scarlet (rank 31, highest MCC, DeepTp)
)
# ======================================================================

# 5. Build the plot object
p <- ggplot(df, aes(x = Model, y = MCC, fill = Rank)) +
  geom_bar(stat = "identity", color = "black", width = 0.75, linewidth = 0.45) +
  scale_fill_gradientn(
    colors = rainbow_7,
    limits = c(1,31),   # Fixed 1-31 range so the 31 models are spread evenly over the palette
    guide = "none"
  ) +
  geom_text(
    aes(label = sprintf("%.4f", MCC)),
    hjust = -0.15,
    size = 3.3,
    fontface = "bold",
    color = "black"
  ) +
  coord_flip() +
  scale_y_continuous(
    limits = c(0, 1.12),
    breaks = seq(0, 1.0, by = 0.2),
    expand = c(0, 0)
  ) +
  labs(
    title = "MCC (Matthews correlation coefficient)",
    x = NULL,
    y = "MCC Score"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 15, hjust = 0, margin = margin(b = 12)),
    axis.text.y = element_text(face = "bold", color = "black", size = 9.5),
    axis.text.x = element_text(color = "black", size = 10),
    axis.title.x = element_text(face = "bold", size = 11, margin = margin(t = 10)),
    panel.grid.major.x = element_line(color = "grey82", linetype = "dashed", linewidth = 0.4),
    axis.line.y = element_line(color = "black", linewidth = 0.6),
    axis.line.x = element_line(color = "black", linewidth = 0.6),
    axis.ticks.y = element_line(color = "black", linewidth = 0.5),
    axis.ticks.x = element_line(color = "black", linewidth = 0.5),
    plot.margin = margin(t = 20, r = 25, b = 20, l = 15)
  )

# 6. Save a vector PDF (cairo_pdf for font embedding and crisp rendering)
ggsave(
  filename = "MCC_Comparison_Barplot.pdf",
  plot = p,
  width = 7.5,
  height = 11,
  units = "in",
  device = cairo_pdf
)
# 7. Save a 300 DPI PNG
ggsave(
  filename = "MCC_Comparison_Barplot.png",
  plot = p,
  width = 7.5,
  height = 11,
  units = "in",
  dpi = 300
)
