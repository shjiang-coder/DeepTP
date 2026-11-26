# ============================================================
# 3-D visualisation of PCA / t-SNE / UMAP (training + test sets)
# Layout: 2 rows (train/test) x 3 columns (PCA/t-SNE/UMAP)
# Colours：Toxic #f4b183，Non-toxic #b3c6e6
# Dependencies: plotly
# ============================================================

library(plotly)

# ---------- Set the working directory (edit to your data path)----------
setwd("/cloud/cloud-ssd1/1020moxin/16.dim_reduction")

# ---------- Read data ----------
pca  <- read.csv("pca_3d_coords.csv")
tsne <- read.csv("tsne_3d_coords.csv")
umap <- read.csv("umap_3d_coords.csv")

# ---------- Colours ----------
col_toxic    <- "#f4b183"   # toxic peptides (label = 1)
col_nontoxic <- "#b3c6e6"   # non-toxic peptides (label = 0)

# ---------- 3-D scatter function ----------
make_3d <- function(df) {
  df$label_name <- ifelse(df$label == 1, "Toxic", "Non-toxic")
  df$color <- ifelse(df$label == 1, col_toxic, col_nontoxic)
  p <- plot_ly(
    df, x = ~x, y = ~y, z = ~z,
    color = ~label_name,
    colors = c("Non-toxic" = col_nontoxic, "Toxic" = col_toxic),
    type = "scatter3d", mode = "markers",
    marker = list(size = 1.5, opacity = 0.5),
    hoverinfo = "none"
  )
  return(p)
}

# ---------- Split into training and test sets ----------
pca_tr  <- pca[pca$split == "train", ]
pca_te  <- pca[pca$split == "test", ]
tsne_tr <- tsne[tsne$split == "train", ]
tsne_te <- tsne[tsne$split == "test", ]
umap_tr <- umap[umap$split == "train", ]
umap_te <- umap[umap$split == "test", ]

# ---------- Six 3-D subplots ----------
p1 <- make_3d(pca_tr);  p2 <- make_3d(tsne_tr);  p3 <- make_3d(umap_tr)
p4 <- make_3d(pca_te);  p5 <- make_3d(tsne_te);  p6 <- make_3d(umap_te)

# ---------- Combine into a 2 x 3 grid ----------
fig <- subplot(
  p1, p2, p3, p4, p5, p6,
  nrows = 2,
  margin = 0.01
)

fig <- fig %>% layout(
  title = list(text = "PCA / t-SNE / UMAP 3D Visualization (ESM-2 embeddings)", font = list(size = 16)),
  annotations = list(
    # Column titles (first row)
    list(x = 0.15, y = 1.02, text = "PCA",  showarrow = FALSE, xref = "paper", yref = "paper", font = list(size = 14, color = "black")),
    list(x = 0.50, y = 1.02, text = "t-SNE", showarrow = FALSE, xref = "paper", yref = "paper", font = list(size = 14, color = "black")),
    list(x = 0.85, y = 1.02, text = "UMAP", showarrow = FALSE, xref = "paper", yref = "paper", font = list(size = 14, color = "black")),
    # Row titles (left)
    list(x = -0.02, y = 0.75, text = "Train", showarrow = FALSE, xref = "paper", yref = "paper", font = list(size = 14, color = "black"), textangle = 0),
    list(x = -0.02, y = 0.25, text = "Test",  showarrow = FALSE, xref = "paper", yref = "paper", font = list(size = 14, color = "black"), textangle = 0)
  ),
  legend = list(title = list(text = "Class"))
)

# Hide axis labels for clarity
for (i in 1:6) {
  fig$x$layout[[paste0("scene", i)]][["xaxis"]]$title <- ""
  fig$x$layout[[paste0("scene", i)]][["yaxis"]]$title <- ""
  fig$x$layout[[paste0("scene", i)]][["zaxis"]]$title <- ""
}

# ---------- Display and save ----------
fig

# Save as a standalone interactive HTML
htmlwidgets::saveWidget(fig, "dim_reduction_3d.html", selfcontained = TRUE)

# For static output, export PNG/PDF via orca
# orca(fig, "dim_reduction_3d.pdf")
