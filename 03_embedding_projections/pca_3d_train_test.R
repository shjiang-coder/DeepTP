# ==============================================================================
# Figure 2B - 3-D dimensionality-reduction panel (PCA / t-SNE / UMAP x Train / Test)
# target path: E:\DeepTp_project\manuscript_figures\Figure.2\B\new
# ==============================================================================

# 1. Check and load dependencies
required_pkgs <- c("scatterplot3d", "scales")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(scatterplot3d)
library(scales)

# 2. Set the working directory (use \\ or / in R on Windows)
work_dir <- "E:\\DeepTp_project\\manuscript_figures\\Figure.2\\B\\new"

if (dir.exists(work_dir)) {
  setwd(work_dir)
} else {
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(work_dir)
}

# 3. Colour and marker definitions (translucent)
alpha_val   <- 0.45 
col_toxic   <- alpha("#f4b183", alpha_val)  # translucent brick orange
col_notoxic <- alpha("#8faadc", alpha_val)  # translucent grey-blue

pch_toxic   <- 16  # filled circle
pch_notoxic <- 17  # filled triangle

# 4. Single-panel plotting function
draw_single_panel <- function(file_name, method_name, split_type) {
  file_path <- file.path(work_dir, file_name)
  if (!file.exists(file_path)) {
    stop(paste("file not found in the specified directory:", file_path))
  }
  
  df <- read.csv(file_path, stringsAsFactors = FALSE)
  sub_df <- df[df$split == split_type, ]
  
  pt_cols <- ifelse(sub_df$label == 1, col_toxic, col_notoxic)
  pt_pchs <- ifelse(sub_df$label == 1, pch_toxic, pch_notoxic)
  
  split_title <- ifelse(split_type == "train", "Training Dataset", "Test Dataset")
  main_title  <- sprintf("%s on %s", method_name, split_title)
  if (method_name == "UMAP") main_title <- paste0(main_title, " (3D)")
  
  # Initialise 3-D axes
  s3d <- scatterplot3d(
    x = sub_df$x, y = sub_df$y, z = sub_df$z,
    type = "n",
    main = main_title,
    xlab = "Dim1", ylab = "Dim2", zlab = "Dim3",
    angle = 55,
    scale.y = 0.82,
    grid = TRUE,
    box = TRUE,
    cex.lab = 1.05,
    cex.axis = 0.82,
    font.main = 2
  )
  
  # Draw 3-D background and side grid lines
  grid_col <- "#E2E5E8"
  grid_lwd <- 0.8
  
  x_ticks <- pretty(sub_df$x, n = 6)
  y_ticks <- pretty(sub_df$y, n = 5)
  z_ticks <- pretty(sub_df$z, n = 6)
  
  min_x <- min(x_ticks); max_x <- max(x_ticks)
  min_y <- min(y_ticks); max_y <- max(y_ticks)
  min_z <- min(z_ticks); max_z <- max(z_ticks)
  
  # X-Z back grid
  for (zt in z_ticks) {
    p1 <- s3d$xyz.convert(min_x, max_y, zt)
    p2 <- s3d$xyz.convert(max_x, max_y, zt)
    segments(p1$x, p1$y, p2$x, p2$y, col = grid_col, lty = "dotted", lwd = grid_lwd)
  }
  for (xt in x_ticks) {
    p1 <- s3d$xyz.convert(xt, max_y, min_z)
    p2 <- s3d$xyz.convert(xt, max_y, max_z)
    segments(p1$x, p1$y, p2$x, p2$y, col = grid_col, lty = "dotted", lwd = grid_lwd)
  }
  
  # Y-Z side grid
  for (zt in z_ticks) {
    p1 <- s3d$xyz.convert(max_x, min_y, zt)
    p2 <- s3d$xyz.convert(max_x, max_y, zt)
    segments(p1$x, p1$y, p2$x, p2$y, col = grid_col, lty = "dotted", lwd = grid_lwd)
  }
  for (yt in y_ticks) {
    p1 <- s3d$xyz.convert(max_x, yt, min_z)
    p2 <- s3d$xyz.convert(max_x, yt, max_z)
    segments(p1$x, p1$y, p2$x, p2$y, col = grid_col, lty = "dotted", lwd = grid_lwd)
  }
  
  # Draw translucent scatter points
  pt_size <- ifelse(split_type == "train", 0.70, 0.90)
  s3d$points3d(
    x = sub_df$x, y = sub_df$y, z = sub_df$z,
    col = pt_cols, 
    bg = pt_cols, 
    pch = pt_pchs, 
    cex = pt_size
  )
  
  # Draw translucent legend
  par(xpd = TRUE)
  legend(
    "topright",
    inset = c(-0.10, 0),
    legend = c("Toxic", "no-Toxic"),
    col = c(col_toxic, col_notoxic),
    pt.bg = c(col_toxic, col_notoxic),
    pch = c(pch_toxic, pch_notoxic),
    pt.cex = 1.15,
    bty = "n",
    cex = 0.90,
    y.intersp = 1.15
  )
}

# 5. Assemble panels and export
render_all <- function() {
  par(mfrow = c(2, 3), mar = c(3.2, 3.2, 2.8, 1.5), oma = c(0, 0, 0, 0), family = "sans")
  # first row: Train
  draw_single_panel("pca_3d_coords.csv",  "PCA",   "train")
  draw_single_panel("tsne_3d_coords.csv", "t-SNE", "train")
  draw_single_panel("umap_3d_coords.csv", "UMAP",  "train")
  # second row: Test
  draw_single_panel("pca_3d_coords.csv",  "PCA",   "test")
  draw_single_panel("tsne_3d_coords.csv", "t-SNE", "test")
  draw_single_panel("umap_3d_coords.csv", "UMAP",  "test")
}

# Export 300 DPI PNG
png_path <- file.path(work_dir, "Figure_2B_3D_Dimensionality_Reduction.png")
png(png_path, width = 16, height = 10, units = "in", res = 300)
render_all()
dev.off()

# Export publication-grade vector PDF
pdf_path <- file.path(work_dir, "Figure_2B_3D_Dimensionality_Reduction.pdf")
pdf(pdf_path, width = 16, height = 10)
render_all()
dev.off()

cat("Done. Figures written to：\n", work_dir, "\n")
