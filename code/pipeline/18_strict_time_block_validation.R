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
# ==============================================================================
# Script: 18.Strict_Time_Block_Validation_LightGBM.R
# Purpose:
#   Strict time-block validation for the Sanjiangyuan LightGBM TWSA model.
#
# What this script adds:
#   1) Leave-one-year-out temporal validation:
#      each complete year is withheld from model training and predicted independently.
#   2) Optional recent-period holdout:
#      the latest several years are withheld as one independent block.
#
# Notes:
#   - This script does not change the final production model or downscaled rasters.
#   - It reproduces the same feature engineering used in 09.Final_Production_Run.R.
#   - NDVI remains excluded from predictors.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(lightgbm)
  library(ggplot2)
  library(scales)
})

# ------------------------------------------------------------------------------
# 1. Paths and switches
# ------------------------------------------------------------------------------
# Chinese paths can fail in some non-RStudio terminals when the system locale is
# not UTF-8. Optional environment variable support is added for command-line
# testing on an ASCII-only temporary copy. Normal RStudio users can ignore it.
# Data root comes from config.R (SJY_DATA_ROOT); no absolute paths are stored here.
output_root <- DATA_ROOT

train_path <- file.path(output_root, "model_ready", "Train_Data_05deg_Final.rds")
out_dir <- file.path(output_root, "validation", "Strict_Time_Block_Validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_leave_one_year <- TRUE
run_recent_holdout <- TRUE
recent_holdout_n_years <- 3

set.seed(20260708)

# Use fewer rounds than the final production run to keep repeated validation practical.
# Increase to 3000 only if you want exact consistency with the final production training.
nrounds_time_block <- 1500

params <- list(
  objective = "regression",
  metric = "rmse",
  learning_rate = 0.05,
  num_leaves = 80,
  feature_fraction = 0.85,
  bagging_fraction = 0.8,
  bagging_freq = 5,
  num_threads = 8,
  force_col_wise = TRUE,
  verbosity = -1
)

# ------------------------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------------------------
add_features <- function(dt) {
  dt <- as.data.table(dt)
  if (!"Year" %in% names(dt) || !"Month" %in% names(dt)) {
    stop("Training table must contain Year and Month columns. Re-run 07.构建训练集.R if missing.")
  }

  dt[, Date := as.Date(sprintf("%04d-%02d-01", as.integer(Year), as.integer(Month)))]

  if (!"sin_mon" %in% names(dt)) dt[, sin_mon := sin(2 * pi * Month / 12)]
  if (!"cos_mon" %in% names(dt)) dt[, cos_mon := cos(2 * pi * Month / 12)]

  needed <- c("tp", "DEM", "total_soil_mm", "stl1")
  missing_needed <- setdiff(needed, names(dt))
  if (length(missing_needed)) {
    stop("Missing required predictor(s): ", paste(missing_needed, collapse = ", "))
  }

  if (!"Inter_TP_DEM" %in% names(dt)) {
    dt[, Inter_TP_DEM := tp * DEM]
  }
  if (!"Inter_Soil_DEM" %in% names(dt)) {
    dt[, Inter_Soil_DEM := total_soil_mm * DEM]
  }
  if (!"Inter_TP_Temp" %in% names(dt)) {
    dt[, Inter_TP_Temp := tp * stl1]
  }

  dt
}

calc_metrics <- function(obs, sim) {
  ok <- is.finite(obs) & is.finite(sim)
  obs <- obs[ok]
  sim <- sim[ok]
  if (!length(obs)) {
    return(data.table(N = 0, R = NA_real_, RMSE = NA_real_, MAE = NA_real_, Bias = NA_real_, NSE = NA_real_))
  }
  r <- if (length(unique(obs)) > 1 && length(unique(sim)) > 1) cor(obs, sim) else NA_real_
  rmse <- sqrt(mean((obs - sim)^2))
  mae <- mean(abs(obs - sim))
  bias <- mean(sim - obs)
  denom <- sum((obs - mean(obs))^2)
  nse <- if (is.finite(denom) && denom > 0) 1 - sum((obs - sim)^2) / denom else NA_real_
  data.table(N = length(obs), R = r, RMSE = rmse, MAE = mae, Bias = bias, NSE = nse)
}

train_predict_block <- function(dt, feature_names, target_name, train_idx, test_idx, block_label) {
  train_data <- dt[train_idx]
  test_data <- dt[test_idx]

  dtrain <- lgb.Dataset(
    data = as.matrix(train_data[, ..feature_names]),
    label = train_data[[target_name]]
  )

  model <- lgb.train(
    params = params,
    data = dtrain,
    nrounds = nrounds_time_block,
    verbose = -1
  )

  pred <- predict(model, as.matrix(test_data[, ..feature_names]))

  data.table(
    Validation_Block = block_label,
    Year = test_data$Year,
    Month = test_data$Month,
    x = test_data$x,
    y = test_data$y,
    Obs = test_data[[target_name]],
    Sim = pred,
    Residual = pred - test_data[[target_name]]
  )
}

plot_validation <- function(pred_dt, metrics_dt, filename_prefix, title_text, subtitle_text) {
  val_range <- range(c(pred_dt$Obs, pred_dt$Sim), na.rm = TRUE)
  buffer <- diff(val_range) * 0.05
  if (!is.finite(buffer) || buffer == 0) buffer <- 1
  axis_lims <- c(val_range[1] - buffer, val_range[2] + buffer)

  m <- metrics_dt[Validation_Block == "Overall"]
  label_txt <- sprintf(
    "R = %.3f\nRMSE = %.2f mm\nNSE = %.3f\nN = %s",
    m$R, m$RMSE, m$NSE, scales::comma(m$N)
  )

  p <- ggplot(pred_dt, aes(Obs, Sim)) +
    geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 0.7) +
    geom_bin2d(bins = 95) +
    scale_fill_viridis_c("Count", trans = "sqrt", option = "C", labels = comma_format()) +
    annotate(
      "text",
      x = axis_lims[1] + buffer * 0.4,
      y = axis_lims[2] - buffer * 0.4,
      label = label_txt,
      hjust = 0,
      vjust = 1,
      family = "serif",
      fontface = "bold",
      size = 5.2
    ) +
    coord_fixed(xlim = axis_lims, ylim = axis_lims, expand = FALSE) +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = "Observed GRACE/GRACE-FO TWSA (mm)",
      y = "Predicted TWSA (mm)"
    ) +
    theme_classic(base_size = 13, base_family = "serif") +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      legend.title = element_text(face = "bold")
    )

  ggsave(file.path(out_dir, paste0(filename_prefix, ".png")), p, width = 7.6, height = 6.5, dpi = 600)
  ggsave(file.path(out_dir, paste0(filename_prefix, ".pdf")), p, width = 7.6, height = 6.5, device = cairo_pdf)
  invisible(p)
}

write_metrics <- function(pred_dt, filename_prefix) {
  by_block <- pred_dt[, calc_metrics(Obs, Sim), by = Validation_Block]
  overall <- calc_metrics(pred_dt$Obs, pred_dt$Sim)
  overall[, Validation_Block := "Overall"]
  metrics <- rbindlist(list(overall, by_block), use.names = TRUE, fill = TRUE)
  setcolorder(metrics, c("Validation_Block", "N", "R", "RMSE", "MAE", "Bias", "NSE"))
  fwrite(metrics, file.path(out_dir, paste0(filename_prefix, "_metrics.csv")))
  metrics
}

# ------------------------------------------------------------------------------
# 3. Load and prepare data
# ------------------------------------------------------------------------------
cat(">>> Loading model-ready training table:\n", train_path, "\n")
if (!file.exists(train_path)) {
  stop("Training table not found. Please run 07.构建训练集.R first: ", train_path)
}

dt <- readRDS(train_path)
dt <- add_features(dt)
dt <- na.omit(dt)

target_name <- "Y_GRACE"
drop_cols <- c("Y_GRACE", "x", "y", "Date", "Validation_Block", "Residual", "Obs", "Sim")
feature_names <- setdiff(names(dt), drop_cols)

cat(">>> Strict temporal validation feature list:\n")
cat("    ", paste(feature_names, collapse = ", "), "\n")
cat(sprintf(">>> Samples: %s rows; years: %s\n", comma(nrow(dt)), paste(range(dt$Year), collapse = "-")))

unique_years <- sort(unique(dt$Year))

# ------------------------------------------------------------------------------
# 4. Leave-one-year-out temporal validation
# ------------------------------------------------------------------------------
if (run_leave_one_year) {
  cat("\n>>> Running leave-one-year-out time-block validation...\n")
  loyo_results <- vector("list", length(unique_years))

  pb <- txtProgressBar(min = 0, max = length(unique_years), style = 3)
  for (i in seq_along(unique_years)) {
    val_year <- unique_years[i]
    train_idx <- dt$Year != val_year
    test_idx <- dt$Year == val_year
    loyo_results[[i]] <- train_predict_block(
      dt = dt,
      feature_names = feature_names,
      target_name = target_name,
      train_idx = train_idx,
      test_idx = test_idx,
      block_label = as.character(val_year)
    )
    setTxtProgressBar(pb, i)
  }
  close(pb)

  pred_loyo <- rbindlist(loyo_results, use.names = TRUE, fill = TRUE)
  fwrite(pred_loyo, file.path(out_dir, "leave_one_year_predictions.csv"))
  saveRDS(pred_loyo, file.path(out_dir, "leave_one_year_predictions.rds"))

  metrics_loyo <- write_metrics(pred_loyo, "leave_one_year")
  plot_validation(
    pred_loyo,
    metrics_loyo,
    "leave_one_year_time_block_validation",
    "Strict Time-block Validation",
    "Leave-one-year-out validation; each complete year is withheld from training"
  )

  cat("\n>>> Leave-one-year-out overall metrics:\n")
  print(metrics_loyo[Validation_Block == "Overall"])
}

# ------------------------------------------------------------------------------
# 5. Recent-period holdout validation
# ------------------------------------------------------------------------------
if (run_recent_holdout) {
  recent_years <- tail(unique_years, recent_holdout_n_years)
  cat("\n>>> Running recent-period holdout validation. Test years: ", paste(recent_years, collapse = ", "), "\n")

  pred_recent <- train_predict_block(
    dt = dt,
    feature_names = feature_names,
    target_name = target_name,
    train_idx = !(dt$Year %in% recent_years),
    test_idx = dt$Year %in% recent_years,
    block_label = paste0(min(recent_years), "-", max(recent_years))
  )

  fwrite(pred_recent, file.path(out_dir, "recent_period_holdout_predictions.csv"))
  saveRDS(pred_recent, file.path(out_dir, "recent_period_holdout_predictions.rds"))

  metrics_recent <- write_metrics(pred_recent, "recent_period_holdout")
  plot_validation(
    pred_recent,
    metrics_recent,
    "recent_period_holdout_validation",
    "Recent-period Holdout Validation",
    paste0("Training excludes all samples from ", min(recent_years), "-", max(recent_years))
  )

  cat("\n>>> Recent-period holdout metrics:\n")
  print(metrics_recent)
}

cat("\n>>> Strict time-block validation finished.\n")
cat("Outputs written to:\n", out_dir, "\n")
