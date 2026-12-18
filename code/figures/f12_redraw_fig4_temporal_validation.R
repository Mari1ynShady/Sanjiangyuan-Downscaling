# ---------------------------------------------------------------------------
# Path configuration. No absolute paths are stored in this script: every input
# and output path is resolved through config.R at the repository root.
#   SJY_ROOT       repository root
#   SJY_DATA_ROOT  shipped data       (default: <root>/data)
#   SJY_RAW_ROOT   raw source data    (default: <root>/data-raw)
#   SJY_OUT_ROOT   generated products (default: <root>/outputs)
# ---------------------------------------------------------------------------
local({
  .a <- commandArgs(trailingOnly = FALSE)
  .f <- sub("^--file=", "", .a[grep("^--file=", .a)])
  .d <- if (length(.f)) dirname(normalizePath(.f, mustWork = FALSE)) else getwd()
  while (!file.exists(file.path(.d, "config.R")) && dirname(.d) != .d) .d <- dirname(.d)
  if (!file.exists(file.path(.d, "config.R"))) stop("config.R not found: run the script from inside the repository.")
  if (!exists("SJY_ROOT", inherits = FALSE)) assign("SJY_ROOT", .d, envir = globalenv())
  source(file.path(.d, "config.R"))
})
# ---------------------------------------------------------------------------
# Fig. 4: redraw both temporal validation panels from the saved validation results.
# Run with source(..., encoding = "UTF-8") in RStudio.
# Optional: set SJY_FIG4_INPUT_DIR or SJY_FIG4_OUTPUT_DIR to use other directories.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

project_dir <- SJY_ROOT
validation_dir <- Sys.getenv(
  "SJY_FIG4_INPUT_DIR",
  unset = file.path(DATA_ROOT, "validation",
                    "Strict_Time_Block_Validation")
)
output_dir <- Sys.getenv(
  "SJY_FIG4_OUTPUT_DIR",
  unset = file.path(OUT_ROOT, "Fig4_Validation")
)

read_validation <- function(prefix) {
  prediction_file <- file.path(validation_dir, paste0(prefix, "_predictions.csv"))
  metrics_file <- file.path(validation_dir, paste0(prefix, "_metrics.csv"))
  paths <- c(prediction_file, metrics_file)
  missing_paths <- paths[!file.exists(paths)]
  if (length(missing_paths)) {
    stop("Missing validation file(s):\n", paste(missing_paths, collapse = "\n"),
         call. = FALSE)
  }

  predictions <- fread(prediction_file, select = c("Obs", "Sim"))
  metrics <- fread(metrics_file)[Validation_Block == "Overall"]
  required_metrics <- c("N", "R", "RMSE", "NSE")
  if (nrow(metrics) != 1L || !all(required_metrics %in% names(metrics))) {
    stop("The metrics file needs one Overall row with N, R, RMSE and NSE: ",
         metrics_file, call. = FALSE)
  }
  if (!nrow(predictions) || any(!is.finite(predictions$Obs)) ||
      any(!is.finite(predictions$Sim))) {
    stop("The predictions must contain finite Obs and Sim values: ",
         prediction_file, call. = FALSE)
  }

  obs <- predictions$Obs
  sim <- predictions$Sim
  squared_error <- (obs - sim)^2
  actual_metrics <- c(
    length(obs), cor(obs, sim), sqrt(mean(squared_error)),
    1 - sum(squared_error) / sum((obs - mean(obs))^2)
  )
  saved_metrics <- as.numeric(unlist(metrics[, ..required_metrics]))
  if (!isTRUE(all.equal(actual_metrics, saved_metrics, tolerance = 1e-8))) {
    stop("Saved Overall metrics do not match the prediction file: ",
         prediction_file, call. = FALSE)
  }

  list(predictions = predictions, metrics = metrics)
}

plot_validation <- function(data, title, subtitle, panel_label) {
  pred <- data$predictions
  m <- data$metrics
  val_range <- range(pred$Obs, pred$Sim)
  buffer <- 0.05 * diff(val_range)
  limits <- val_range + c(-buffer, buffer)
  metric_label <- sprintf(
    "R = %.3f\nRMSE = %.2f mm\nNSE = %.3f\nN = %s",
    m$R, m$RMSE, m$NSE, scales::comma(m$N)
  )

  ggplot(pred, aes(Obs, Sim)) +
    geom_abline(intercept = 0, slope = 1, colour = "black",
                linetype = "dashed", linewidth = 0.35) +
    geom_bin2d(bins = 95) +
    scale_fill_viridis_c("Count", transform = "sqrt", option = "C",
                         labels = scales::label_comma()) +
    annotate(
      "text",
      x = limits[1] + 0.4 * buffer,
      y = limits[2] - 0.4 * buffer,
      label = metric_label,
      hjust = 0, vjust = 1, family = "serif", fontface = "bold", size = 2.50
    ) +
    coord_fixed(xlim = limits, ylim = limits, expand = FALSE) +
    labs(
      title = title, subtitle = subtitle, tag = panel_label,
      x = "Observed GRACE/GRACE-FO TWSA (mm)", y = "Predicted TWSA (mm)"
    ) +
    theme_classic(base_size = 7.4, base_family = "serif") +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.35),
      axis.text = element_text(colour = "black"),
      axis.title = element_text(face = "bold"),
      axis.ticks.length = grid::unit(1.6, "pt"),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 9),
      plot.subtitle = element_text(hjust = 0.5, size = 7.3),
      plot.tag = element_text(face = "plain", size = 10),
      plot.tag.position = "topright",
      legend.title = element_text(face = "bold"),
      legend.key.width = grid::unit(6, "pt"),
      legend.key.height = grid::unit(11, "pt"),
      legend.margin = margin(1, 1, 1, 1),
      plot.margin = margin(3, 4, 3, 4)
    )
}

loyo <- read_validation("leave_one_year")
holdout <- read_validation("recent_period_holdout")

fig4 <- plot_validation(
  loyo, "Strict Time-block Validation",
  "Leave-one-year-out validation by calendar year", "(a)"
) + plot_validation(
  holdout, "Recent-period Holdout Validation",
  "Training excludes all samples from 2022-2024", "(b)"
) + plot_layout(nrow = 1, widths = c(1, 1), guides = "keep")

figure_width <- 7.2
figure_height <- 3.09
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
png_file <- file.path(output_dir, "Fig4_Validation_Revised_600dpi.png")
pdf_file <- file.path(output_dir, "Fig4_Validation_Revised.pdf")

ggsave(png_file, fig4, width = figure_width, height = figure_height,
       units = "in", dpi = 600, bg = "white")
ggsave(pdf_file, fig4, width = figure_width, height = figure_height,
       units = "in", device = grDevices::cairo_pdf, bg = "white")

cat("Fig. 4 saved successfully. Saved metrics checked against the prediction files.\n")
summary <- rbind(loyo$metrics, holdout$metrics)[, .(N, R, RMSE, NSE)]
summary[, Panel := c("(a) LOYO", "(b) 2022-2024 holdout")]
print(summary[, .(Panel, N, R, RMSE, NSE)])
cat("\nPNG: ", png_file, "\nPDF: ", pdf_file, "\n", sep = "")
