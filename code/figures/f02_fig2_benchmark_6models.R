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
# Script: 02_Fix_Fig2_Benchmark_6Models.R
# Purpose: 修复 Fig. 2 (补充 RMSE 单位 mm，修复 Count 为 log10 整数刻度)
# ==============================================================================

library(data.table)
library(ggplot2)
library(caret)
library(viridis)
library(scales)
library(lightgbm)
library(ranger)
library(xgboost)
library(nnet)
library(e1071)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 路径设置
output_root <- DATA_ROOT
train_path  <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
out_dir     <- file.path(OUT_ROOT, "Fig2_Benchmark")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 1. 数据准备与特征工程
df_all <- readRDS(train_path)
if (!"sin_mon" %in% names(df_all)) {
  df_all$sin_mon <- sin(2 * pi * df_all$Month / 12)
  df_all$cos_mon <- cos(2 * pi * df_all$Month / 12)
}
if (!"Inter_TP_DEM" %in% names(df_all)) {
  df_all$Inter_TP_DEM   <- df_all$tp * df_all$DEM
  df_all$Inter_Soil_DEM <- df_all$total_soil_mm * df_all$DEM
  df_all$Inter_TP_Temp  <- df_all$tp * df_all$stl1
}

df_all <- na.omit(df_all)
feature_names <- setdiff(names(df_all), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

set.seed(123)
sample_size <- min(50000, nrow(df_all))
if (nrow(df_all) > sample_size) df_all <- df_all[sample(nrow(df_all), sample_size), ]

train_idx <- createDataPartition(df_all[[target_name]], p = 0.8, list = FALSE)
train_data <- df_all[train_idx, ]
test_data  <- df_all[-train_idx, ]
rm(df_all); gc()

# 仅对输入特征标准化，Y_GRACE 保持原始物理单位 (mm)
preproc <- preProcess(train_data[, ..feature_names], method = c("center", "scale"))
train_data_norm <- predict(preproc, train_data)
test_data_norm  <- predict(preproc, test_data)

# 2. 训练 6 种模型
results_list <- list()
cat(">>> 正在训练 6 种对比模型...\n")

fit_lm <- lm(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with = FALSE])
results_list[["Linear Regression"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_lm, newdata = test_data_norm), Model = "Linear Regression")

fit_ann <- nnet(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with = FALSE], size = 20, linout = TRUE, trace = FALSE, maxit = 500, decay = 0.01)
results_list[["ANN"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_ann, newdata = test_data_norm)[, 1], Model = "ANN")

fit_svm <- svm(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with = FALSE], type = "eps-regression", kernel = "radial")
results_list[["SVM"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_svm, newdata = test_data_norm), Model = "SVM")

fit_rf <- ranger(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with = FALSE], num.trees = 100, num.threads = 8)
results_list[["Random Forest"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_rf, data = test_data_norm)$predictions, Model = "Random Forest")

dtrain_xgb <- xgb.DMatrix(data = as.matrix(train_data_norm[, ..feature_names]), label = train_data_norm[[target_name]])
fit_xgb <- xgb.train(data = dtrain_xgb, nrounds = 500, max_depth = 8, eta = 0.05, objective = "reg:squarederror", verbose = 0)
results_list[["XGBoost"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_xgb, xgb.DMatrix(data = as.matrix(test_data_norm[, ..feature_names]))), Model = "XGBoost")

dtrain_lgb <- lgb.Dataset(data = as.matrix(train_data_norm[, ..feature_names]), label = train_data_norm[[target_name]])
fit_lgb <- lgb.train(params = list(objective = "regression", metric = "rmse", learning_rate = 0.05, num_leaves = 80, force_col_wise = TRUE), data = dtrain_lgb, nrounds = 1000, verbose = -1)
results_list[["LightGBM"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_lgb, as.matrix(test_data_norm[, ..feature_names])), Model = "LightGBM")

# 3. 汇总指标并绘图（核心修复：RMSE 加 mm，Count 用 log10 整数刻度）
plot_data <- rbindlist(results_list)
metrics_summary <- plot_data[, .(
  R    = cor(Obs, Sim),
  RMSE = sqrt(mean((Obs - Sim)^2)),
  NSE  = 1 - sum((Obs - Sim)^2) / sum((Obs - mean(Obs))^2)
), by = Model]

metrics_summary[, Label := sprintf("R = %.3f\nRMSE = %.2f mm\nNSE = %.3f", R, RMSE, NSE)]
fwrite(metrics_summary, file.path(out_dir, "Fig2_Benchmark_Metrics.csv"))

plot_data <- merge(plot_data, metrics_summary[, .(Model, Label)], by = "Model")
plot_data$Model <- factor(plot_data$Model, levels = c("Linear Regression", "ANN", "SVM", "Random Forest", "XGBoost", "LightGBM"))

p <- ggplot(plot_data, aes(x = Obs, y = Sim)) +
  geom_hex(bins = 50) +
  scale_fill_viridis(
    option = "magma",
    trans = "log10",
    name = "Count",
    breaks = c(1, 10, 100, 1000),
    labels = comma_format(accuracy = 1)
  ) +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 0.9) +
  geom_label(
    data = unique(plot_data[, .(Model, Label)]),
    aes(label = Label, x = min(plot_data$Obs), y = max(plot_data$Sim)),
    hjust = 0, vjust = 1, size = 5.2, fontface = "bold", alpha = 0.85,
    family = my_font
  ) +
  facet_wrap(~Model, ncol = 3) +
  labs(
    x = "Observed TWSA (mm)",
    y = "Simulated TWSA (mm)"
  ) +
  theme_bw() +
  theme(
    text = element_text(family = my_font),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    strip.text = element_text(size = 17, face = "bold"),
    strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.9),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.9)
  )

out_png <- file.path(out_dir, "Fig2_Benchmark_6Models_Revised.png")
ggsave(out_png, plot = p, width = 15, height = 8.8, dpi = 600, type = "cairo")
cat(sprintf(">>> Fig. 2 重绘完成！已保存至: %s\n", out_png))