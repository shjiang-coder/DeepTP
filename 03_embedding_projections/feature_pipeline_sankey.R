# ==============================================================================
# Nature-Grade Alluvial Diagram for 31 Benchmark Models (Optimized Pillar 3 Width)
# Ordering: 
#   Pillar 1: 31 Benchmark Models
#   Pillar 2: Feature Representation (Dimensions)
#   Pillar 3: Feature Category (Widened & Optimized for Long Terms)
#   Pillar 4: Algorithm Architecture
# ==============================================================================

required_pkgs <- c("ggplot2", "ggalluvial", "dplyr", "readr", "stringr", "ggfittext")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(ggplot2)
library(ggalluvial)
library(dplyr)
library(readr)
library(stringr)
library(ggfittext)

# 1. Read the raw CSV
raw_df <- read_csv("sankey_31models_4layer.csv", col_types = cols())

# 2. Standard bioinformatics English dictionary (line breaks tuned for long terms in column 3)
en_dict <- c(
  # Pillar 3: feature categories (long text wraps naturally after widening)
  "Amino acid\ncomposition"               = "Amino acid\ncomposition",
  "Dipeptide\ncomposition"                 = "Dipeptide\ncomposition",
  "Spaced amino\nacid pairs"             = "Spaced amino\nacid pairs",
  "Sequence order\n& distribution"             = "Sequence order\n& distribution",
  "Composition\n& order"                = "Composition\n& order",
  "Physicochemical\nproperties"                 = "Physicochemical\nproperties",
  "Composition\n& dipeptide"            = "Composition\n& dipeptide",
  "Semantic context\n(pLM)"               = "Semantic context\n(pLM)",
  "Tool-intrinsic\nfeatures"                 = "Tool-intrinsic\nfeatures",
  "End-to-end\nrepresentation"               = "End-to-end\nrepresentation",
  "Positional\nencoding"                 = "Positional\nencoding",
  
  # Pillar 2: Feature Representations & Dimensions
  "AAC(20D)"                = "AAC (20D)",
  "DPC(400D)"               = "DPC (400D)",
  "CKSAAP(1600D)"           = "CKSAAP (1,600D)",
  "CTD(147D)"               = "CTD (147D)",
  "GAAC(5D)"                = "GAAC (5D)",
  "PAAC(23D)"               = "PAAC (23D)",
  "APAAC(23D)"              = "APAAC (23D)",
  "PhysChem(6D)"            = "PhysChem (6D)",
  "QSOrder(5D)"             = "QSOrder (5D)",
  "AAC+DPC(420D)"           = "AAC+DPC (420D)",
  "ESM-2 embedding (480D)"  = "ESM-2 (480D)",
  "ProtT5 embedding (1024D)" = "ProtT5 (1,024D)",
  "one-hot + position + length (2200D)" = "One-hot+Pos+Len\n(2,200D)",
  "Tool-intrinsic\nspace"         = "Tool-intrinsic\nspace",
  "DL end-to-end\nspace"           = "DL end-to-end\nspace",
  
  # Pillar 4: Algorithm Classes
  "Standalone tools"                 = "Standalone tools",
  "Deep learning"                 = "Deep learning",
  "Logistic regression"                 = "Logistic regression",
  "RF"                       = "Random Forest",
  "SVM"                      = "SVM",
  "XGBoost"                  = "XGBoost"
)

translate_term <- function(x) ifelse(x %in% names(en_dict), en_dict[x], x)

# 3. Extract pipeline metadata for the 31 models
n_models <- nrow(raw_df) / 3
pipeline_list <- lapply(1:n_models, function(i) {
  sub <- raw_df[((i - 1) * 3 + 1):(i * 3), ]
  data.frame(
    Benchmark_Model   = translate_term(sub$target[2]), # bar 1: 31 models
    Feature_Dimension = translate_term(sub$target[1]), # bar 2: feature dimension
    Feature_Category  = translate_term(sub$source[1]), # bar 3: feature category (widened and re-laid-out)
    Algorithm_Class   = translate_term(sub$target[3]), # bar 4: underlying algorithm
    Weight            = 1,
    stringsAsFactors  = FALSE
  )
})
model_pipeline <- bind_rows(pipeline_list)

# 4. Classic Nature NPG palette for the category labels
nature_palette <- c(
  "Amino acid\ncomposition"         = "#E64B35",
  "Dipeptide\ncomposition"          = "#4DBBD5",
  "Spaced amino\nacid pairs"        = "#00A087",
  "Sequence order\n& distribution"  = "#3C5488",
  "Composition\n& order"            = "#F39B7F",
  "Physicochemical\nproperties"     = "#8491B4",
  "Composition\n& dipeptide"        = "#91D1C2",
  "Semantic context\n(pLM)"         = "#DC0000",
  "Tool-intrinsic\nfeatures"        = "#7E6148",
  "End-to-end\nrepresentation"      = "#B09C85",
  "Positional\nencoding"           = "#4A6999"
)

# 5. Draw the sankey (width widened from 0.38 to 0.45)
p <- ggplot(model_pipeline,
            aes(axis1 = Benchmark_Model,
                axis2 = Feature_Dimension,
                axis3 = Feature_Category,
                axis4 = Algorithm_Class,
                y = Weight)) +
  # Links: width 0.45 for fully packed bars
  geom_alluvium(aes(fill = Feature_Category), 
                width = 0.45, 
                knot.pos = 0.32, 
                alpha = 0.62, 
                color = "white", 
                linewidth = 0.22) +
  # Node bars: width 0.45 (sufficient horizontal thickness)
  geom_stratum(width = 0.45, 
               fill = "#FAFAFA", 
               color = "#2E2E2E", 
               linewidth = 0.45) +
  # In-bar text: larger size tolerance, centred with padding
  geom_fit_text(stat = "stratum",
                aes(label = after_stat(stratum)),
                family = "Arial",
                fontface = "plain",
                color = "#111111",
                min.size = 6.0,          # Slightly larger minimum font size for legibility
                padding.x = grid::unit(2.0, "mm"), # 2 mm horizontal padding inside bars
                padding.y = grid::unit(0.8, "mm"),
                reflow = TRUE) +
  # Axis facet titles
  scale_x_discrete(limits = c("Benchmark Model\n(n = 31)", 
                              "Feature Representation\n(Dimension)", 
                              "Feature Category\n(Domain)", 
                              "Algorithm Architecture\n(Framework)"),
                   expand = c(0.14, 0.14)) +
  scale_fill_manual(values = nature_palette, name = "Feature Domain") +
  # Nature-style layout rules
  theme_minimal(base_size = 11, base_family = "Arial") +
  theme(
    plot.title = element_text(face = "bold", size = 14, color = "#000000", hjust = 0, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 10, color = "#444444", hjust = 0, margin = margin(b = 18)),
    axis.text.x = element_text(face = "bold", size = 11, color = "#111111", vjust = 0),
    axis.text.y = element_blank(),
    axis.title = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.42, "cm"),
    legend.box.spacing = unit(0.4, "cm")
  ) +
  labs(
    title = "Figure 1 | Model-centric architectural flow across 31 peptide benchmarks",
    subtitle = "Pipelines originating from individual models, mapping into feature spaces, and resolving into algorithmic paradigms"
  )

# 6. Save as a high-resolution vector figure (16.5 x 9.5 in)
ggsave("Figure1_Sankey_Pillar3_Widened.pdf", plot = p, width = 16.5, height = 9.5, device = cairo_pdf)
ggsave("Figure1_Sankey_Pillar3_Widened.png", plot = p, width = 16.5, height = 9.5, dpi = 600)

cat(">>> Tuning complete: bar and link widths raised to 0.45：Figure1_Sankey_Pillar3_Widened.pdf / .png\n")
