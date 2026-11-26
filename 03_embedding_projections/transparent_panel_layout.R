# ==============================================================================
# Figure 2B - 3-D PCA comparison (PCA x Train / Test)
# target path: E:\DeepTp_project\manuscript_figures\Figure.2\B\new
# ==============================================================================

# 1. Check and load dependencies
required_pkgs <- c("scatterplot3d", "scales")
new_pkgs <- required_pkgs[!(required_pkgs %in% installed.packages()[, "Package"])]
if (length(new_pkgs) > 0) install.packages(new_pkgs)

library(scatterplot3d)
library(scales)

# 2. Set the working directory
work_dir <- "E:\\DeepTp_project\\manuscript_figures\\Figure.2\\B\\new"

if (dir.exists(work_dir)) {
  setwd(work_dir)
} else {
  dir.create(work_dir, recursive = TRUE, showWarnings = FALSE)
  setwd(work_dir)
}

# 3. Colour and marker definitions (translucent)
alpha_val   <- 0.25 
col_toxic   <- alpha("#91F3BF", alpha_val)  # translucent brick orange
col_notoxic <- alpha("#FAB5F8", alpha_val)  # translucent grey-blue

pch_toxic   <- 16  # filled circle
pch_notoxic <- 17  # filled triangle

# Read the sample-count summary (use dynamic n when available)
counts_file <- file.path(work_dir, "dim_reduction_combined_3D_figure_group_counts.csv")
counts_df <- if (file.exists(counts_file)) read.csv(counts_file, stringsAsFactors = FALSE) else NULL

get_group_n <- function(split_type, class_label, default_n) {
  if (is.null(counts_df)) return(default_n)
  ds_name <- ifelse(split_type == "train", "Training dataset", "Test dataset")
  val <- counts_df$n[counts_df$method == "PCA" & 
                       counts_df$dataset == ds_name & 
                       counts_df$class == class_label]
  if (length(val) > 0) return(val[1]) else return(default_n)
}

# 4. Single-panel PCA plotting function
draw_pca_panel <- function(file_name, split_type) {
  file_path <- file.path(work_dir, file_name)
  if (!file.exists(file_path)) {
    stop(paste("coordinate file not found in the specified directory:", file_path))
  }
  
  df <- read.csv(file_path, stringsAsFactors = FALSE)
  sub_df <- df[df$split == split_type, ]
  
  pt_cols <- ifelse(sub_df$label == 1, col_toxic, col_notoxic)
  pt_pchs <- ifelse(sub_df$label == 1, pch_toxic, pch_notoxic)
  
  split_title <- ifelse(split_type == "train", "Training Dataset", "Test Dataset")
  main_title  <- sprintf("PCA on %s", split_title)
  
  # Get group sample sizes for legend labels
  n_toxic   <- get_group_n(split_type, "Toxic peptide",     ifelse(split_type == "train", 9865, 12794))
  n_notoxic <- get_group_n(split_type, "Non-toxic peptide", ifelse(split_type == "train", 16352, 12794))
  
  # Initialise 3-D axes
  s3d <- scatterplot3d(
    x = sub_df$x, y = sub_df$y, z = sub_df$z,
    type = "n",
    main = main_title,
    xlab = "PC1", ylab = "PC2", zlab = "PC3",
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
  pt_size <- ifelse(split_type == "train", 0.70, 0.75)
  s3d$points3d(
    x = sub_df$x, y = sub_df$y, z = sub_df$z,
    col = pt_cols, 
    bg = pt_cols, 
    pch = pt_pchs, 
    cex = pt_size
  )
  
  # Draw translucent legend with exact sample sizes
  legend_labels <- c(
    sprintf("Toxic (n = %s)", format(n_toxic, big.mark = ",")),
    sprintf("Non-toxic (n = %s)", format(n_notoxic, big.mark = ","))
  )
  
  par(xpd = TRUE)
  legend(
    "topright",
    inset = c(-0.06, 0),
    legend = legend_labels,
    col = c(col_toxic, col_notoxic),
    pt.bg = c(col_toxic, col_notoxic),
    pch = c(pch_toxic, pch_notoxic),
    pt.cex = 1.15,
    bty = "n",
    cex = 0.88,
    y.intersp = 1.15
  )
}

# 5. Assemble a 1x2 panel figure and export
render_pca <- function() {
  par(mfrow = c(1, 2), mar = c(3.2, 3.2, 2.8, 2.2), oma = c(0, 0, 0, 0), family = "sans")
  draw_pca_panel("pca_3d_coords.csv", "train")
  draw_pca_panel("pca_3d_coords.csv", "test")
}

# Export 300 DPI PNG
png_path <- file.path(work_dir, "Figure_2B_3D_PCA_Only.png")
png(png_path, width = 11, height = 5.5, units = "in", res = 300)
render_pca()
dev.off()

# Export publication-grade vector PDF
pdf_path <- file.path(work_dir, "Figure_2B_3D_PCA_Only.pdf")
pdf(pdf_path, width = 11, height = 5.5)
render_pca()
dev.off()

cat("Done. PCA-only 3-D figure written to：\n", work_dir, "\n")
