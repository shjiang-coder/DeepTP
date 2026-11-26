#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(ggplot2)
  library(ragg)
  library(svglite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript plot_roc_pr_31models.R <source_data_dir> <output_dir>")
}

source_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
output_dir <- normalizePath(args[[2]], winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

curve_file <- file.path(source_dir, "figure2_pr_roc_curves_31models.csv")
metric_file <- file.path(source_dir, "figure2_point_metrics_31models.csv")
prediction_file <- file.path(source_dir, "cleaned_predictions_31models.csv")

stopifnot(file.exists(curve_file), file.exists(metric_file), file.exists(prediction_file))

curves <- read.csv(curve_file, stringsAsFactors = FALSE, check.names = FALSE)
metrics <- read.csv(metric_file, stringsAsFactors = FALSE, check.names = FALSE)
predictions <- read.csv(prediction_file, stringsAsFactors = FALSE, check.names = FALSE)

required_curve <- c("model", "recall", "precision", "fpr", "tpr")
required_metric <- c("model", "AUROC", "AUPRC")
required_pred <- c("model", "sample_id", "true_label")
stopifnot(all(required_curve %in% names(curves)))
stopifnot(all(required_metric %in% names(metrics)))
stopifnot(all(required_pred %in% names(predictions)))

models <- sort(unique(metrics$model))
if (length(models) != 31L) stop("Expected 31 models, found ", length(models))
if (!setequal(models, unique(curves$model))) stop("Curve and metric model sets differ")
if (!setequal(models, unique(predictions$model))) stop("Prediction and metric model sets differ")

per_model_n <- table(predictions$model)
if (length(unique(as.integer(per_model_n))) != 1L) stop("Models do not have equal sample counts")

truth_by_sample <- unique(predictions[, c("sample_id", "true_label")])
if (anyDuplicated(truth_by_sample$sample_id)) {
  stop("A sample_id is associated with more than one consensus label")
}
truth_by_sample$true_label <- as.integer(truth_by_sample$true_label)
n_total <- nrow(truth_by_sample)
n_positive <- sum(truth_by_sample$true_label == 1L)
n_negative <- sum(truth_by_sample$true_label == 0L)
prevalence <- n_positive / n_total

finite_cols <- c("recall", "precision", "fpr", "tpr")
if (any(!is.finite(as.matrix(curves[, finite_cols])))) stop("Non-finite curve coordinates detected")
if (any(as.matrix(curves[, finite_cols]) < 0 | as.matrix(curves[, finite_cols]) > 1)) {
  stop("Curve coordinates outside [0, 1]")
}
if (any(!is.finite(metrics$AUROC)) || any(!is.finite(metrics$AUPRC))) {
  stop("Non-finite AUROC or AUPRC detected")
}

ranked_models <- metrics$model[order(metrics$AUROC, decreasing = TRUE)]
base_colours <- grDevices::hcl.colors(length(ranked_models), palette = "Dynamic")
model_colours <- stats::setNames(base_colours, ranked_models)
model_colours["DeepTp"] <- "#D1495B"

metrics$roc_label <- sprintf("%02d  %s  (AUROC %.3f)",
                             rank(-metrics$AUROC, ties.method = "first"),
                             metrics$model, metrics$AUROC)
metrics$pr_label <- sprintf("%02d  %s  (AUPRC %.3f)",
                            rank(-metrics$AUPRC, ties.method = "first"),
                            metrics$model, metrics$AUPRC)

roc_order <- metrics$model[order(metrics$AUROC, decreasing = TRUE)]
pr_order <- metrics$model[order(metrics$AUPRC, decreasing = TRUE)]
roc_labels <- stats::setNames(metrics$roc_label, metrics$model)
pr_labels <- stats::setNames(metrics$pr_label, metrics$model)

curves$model <- factor(curves$model, levels = models)
curves$emphasis <- ifelse(as.character(curves$model) == "DeepTp", "DeepTp", "Other")
metrics$model_factor <- factor(metrics$model, levels = models)

theme_pub <- theme_classic(base_size = 7.2, base_family = "Helvetica") +
  theme(
    axis.line = element_line(linewidth = 0.38, colour = "#252525"),
    axis.ticks = element_line(linewidth = 0.35, colour = "#252525"),
    axis.text = element_text(size = 6.4, colour = "#252525"),
    axis.title = element_text(size = 7.2, colour = "#1F2933"),
    plot.title = element_text(size = 9.3, face = "bold", colour = "#17202A", hjust = 0),
    plot.subtitle = element_text(size = 6.5, colour = "#52606D", hjust = 0,
                                 margin = margin(b = 5)),
    panel.grid.major = element_line(linewidth = 0.22, colour = "#E8ECEF"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(size = 6.4, face = "bold"),
    legend.text = element_text(size = 5.6, colour = "#28323C"),
    legend.key.width = grid::unit(6.5, "mm"),
    legend.key.height = grid::unit(3.1, "mm"),
    legend.spacing.x = grid::unit(1.8, "mm"),
    legend.spacing.y = grid::unit(0.3, "mm"),
    panel.background = element_rect(fill = "white", colour = NA),
    plot.background = element_rect(fill = "white", colour = NA),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.key = element_blank(),
    plot.margin = margin(7, 7, 5, 7)
  )

curve_layers <- function(x, y) {
  list(
    geom_line(
      data = curves[curves$emphasis == "Other", ],
      aes(x = .data[[x]], y = .data[[y]], colour = model, group = model),
      linewidth = 0.46, alpha = 0.72, lineend = "round", show.legend = FALSE
    ),
    geom_line(
      data = curves[curves$emphasis == "DeepTp", ],
      aes(x = .data[[x]], y = .data[[y]], colour = model, group = model),
      linewidth = 1.05, alpha = 1, lineend = "round", show.legend = FALSE
    )
  )
}

subtitle_text <- sprintf(
  "Common independent test set: n = %s (%s toxin, %s non-toxin); DeepTp highlighted",
  format(n_total, big.mark = ","), format(n_positive, big.mark = ","),
  format(n_negative, big.mark = ",")
)

p_roc <- ggplot() +
  annotate("segment", x = 0, y = 0, xend = 1, yend = 1,
           linetype = "dashed", colour = "#7B8794", linewidth = 0.45) +
  curve_layers("fpr", "tpr") +
  geom_point(data = metrics, aes(x = 0, y = 0, colour = model_factor),
             inherit.aes = FALSE, alpha = 0, size = 0, show.legend = TRUE) +
  scale_colour_manual(values = model_colours, breaks = roc_order,
                      labels = roc_labels[roc_order], drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.01))) +
  coord_equal() +
  labs(
    title = "ROC curves across 31 toxin-peptide prediction models",
    subtitle = subtitle_text,
    x = "False-positive rate",
    y = "True-positive rate",
    colour = "Model and AUROC"
  ) +
  theme_pub +
  guides(colour = guide_legend(ncol = 2, byrow = FALSE,
                               override.aes = list(linetype = 0, shape = 16,
                                                   size = 1.8, alpha = 1)))

p_pr <- ggplot() +
  annotate("segment", x = 0, xend = 1, y = prevalence, yend = prevalence,
           linetype = "dashed", colour = "#7B8794", linewidth = 0.45) +
  curve_layers("recall", "precision") +
  geom_point(data = metrics, aes(x = 0, y = 0, colour = model_factor),
             inherit.aes = FALSE, alpha = 0, size = 0, show.legend = TRUE) +
  scale_colour_manual(values = model_colours, breaks = pr_order,
                      labels = pr_labels[pr_order], drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.01))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2),
                     expand = expansion(mult = c(0, 0.01))) +
  coord_equal() +
  labs(
    title = "Precision-recall curves across 31 toxin-peptide prediction models",
    subtitle = subtitle_text,
    x = "Recall",
    y = "Precision",
    colour = "Model and AUPRC"
  ) +
  theme_pub +
  guides(colour = guide_legend(ncol = 2, byrow = FALSE,
                               override.aes = list(linetype = 0, shape = 16,
                                                   size = 1.8, alpha = 1)))

save_plot <- function(plot, stem, width_mm = 183, height_mm = 170, dpi = 600) {
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4

  svglite::svglite(paste0(stem, ".svg"), width = width_in, height = height_in,
                   bg = "white")
  print(plot)
  grDevices::dev.off()

  grDevices::pdf(paste0(stem, ".pdf"), width = width_in, height = height_in,
                 family = "Helvetica", bg = "white", useDingbats = FALSE,
                 paper = "special")
  print(plot)
  grDevices::dev.off()

  ragg::agg_png(paste0(stem, "_600dpi.png"), width = width_in, height = height_in,
                units = "in", res = dpi, background = "white")
  print(plot)
  grDevices::dev.off()

  ragg::agg_tiff(paste0(stem, "_600dpi.tiff"), width = width_in, height = height_in,
                 units = "in", res = dpi, background = "white", compression = "lzw")
  print(plot)
  grDevices::dev.off()
}

save_plot(p_roc, file.path(output_dir, "ROC_curves_31models"))
save_plot(p_pr, file.path(output_dir, "PR_curves_31models"))

roc_table <- metrics[order(metrics$AUROC, decreasing = TRUE),
                     c("model", "AUROC", "AUPRC", "Accuracy", "Sensitivity", "Specificity", "MCC")]
pr_table <- metrics[order(metrics$AUPRC, decreasing = TRUE),
                    c("model", "AUPRC", "AUROC", "Accuracy", "Sensitivity", "Specificity", "MCC")]
write.csv(roc_table, file.path(output_dir, "ROC_31models_ranked_metrics.csv"), row.names = FALSE)
write.csv(pr_table, file.path(output_dir, "PR_31models_ranked_metrics.csv"), row.names = FALSE)

qa <- c(
  "Core conclusion: all 31 models are evaluated on the same independent test set; DeepTp is highlighted for visual comparison.",
  sprintf("Rows: %d samples per model; %d models; %d prediction rows total.", n_total, length(models), nrow(predictions)),
  sprintf("Class counts: toxin n=%d; non-toxin n=%d; positive prevalence=%.6f.", n_positive, n_negative, prevalence),
  "All models and all supplied curve coordinates were retained; no curve was sampled, smoothed, or filtered.",
  "ROC reference: random-classifier diagonal. PR reference: test-set positive prevalence.",
  "Legend order is metric-specific (descending AUROC or AUPRC). DeepTp is drawn last and with increased line width.",
  "The supplied benchmark uses a fixed 0.5 classification threshold for threshold-dependent metrics; ROC and PR curves themselves are threshold-free.",
  "No confidence band is shown because only one common test-set prediction vector per model is available in the curve source."
)
writeLines(qa, file.path(output_dir, "ROC_PR_31models_QA_notes.txt"), useBytes = TRUE)

caption <- c(
  "ROC and precision-recall curves for 31 toxin-peptide prediction models.",
  sprintf("All models were evaluated on the same independent test set of %d peptides (%d toxin and %d non-toxin peptides).", n_total, n_positive, n_negative),
  "The dashed diagonal in the ROC plot denotes random classification, whereas the dashed horizontal line in the precision-recall plot denotes the positive-class prevalence.",
  "DeepTp is highlighted by increased line width. Legend entries are ordered by the corresponding area-under-the-curve metric."
)
writeLines(caption, file.path(output_dir, "ROC_PR_31models_figure_legend.txt"), useBytes = TRUE)

message("Outputs written to: ", output_dir)
