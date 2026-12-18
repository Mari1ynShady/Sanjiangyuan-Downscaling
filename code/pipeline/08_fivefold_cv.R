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
# R Script: 12_Cross_Validation_5Fold_Sanjiangyuan.R
# Description: 对“三江源无NDVI模型”进行 5折交叉验证 (包含完整特征工程)
# ==============================================================================

library(lightgbm)
library(data.table)

# 1. 路径设置 (统一使用全局根目录) ---------------------------------------------
output_root <- DATA_ROOT
train_path  <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")

cat(">>> [Step 1] 加载三江源训练数据...\n")
if (!file.exists(train_path)) stop("找不到训练集，请先运行构建训练集的代码！")
df_train <- readRDS(train_path)

# ================= 【关键：复刻特征工程】 =================
cat(">>> [Step 2] 正在构建增强特征 (Harmonics + Interactions)...\n")

# 1. 季节性谐波
if(!"sin_mon" %in% names(df_train)) {
  df_train$sin_mon <- sin(2 * pi * df_train$Month / 12)
  df_train$cos_mon <- cos(2 * pi * df_train$Month / 12)
}

# 2. 物理交互项 (基于 ERA5 和 DEM)
if(! "Inter_TP_DEM" %in% names(df_train)) {
  df_train$Inter_TP_DEM   <- df_train$tp * df_train$DEM
  df_train$Inter_Soil_DEM <- df_train$total_soil_mm * df_train$DEM
  df_train$Inter_TP_Temp  <- df_train$tp * df_train$stl1
}
# =======================================================================

# 定义特征 (自动排除 Y 和 坐标，此时 df_train 里已经没有 NDVI)
feature_names <- setdiff(names(df_train), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

cat("    用于验证的特征列表 (已确认无 NDVI):\n    ", paste(feature_names, collapse=", "), "\n")

cat(">>> [Step 3] 准备 LightGBM 数据集...\n")
dtrain <- lgb.Dataset(data = as.matrix(df_train[, ..feature_names]), 
                      label = df_train[[target_name]])
rm(df_train); gc() # 释放内存

# 2. 设置参数 (保持与生产脚本完全一致)
params <- list(
  objective = "regression",
  metric = "rmse",
  learning_rate = 0.05, 
  num_leaves = 80,          
  feature_fraction = 0.85, 
  bagging_fraction = 0.8, 
  bagging_freq = 5, 
  num_threads = 8, 
  force_col_wise = TRUE
)

# 3. 执行 5折交叉验证
cat(">>> [Step 4] 开始 5-Fold Cross Validation (三江源版，请耐心等待)...\n")

cv_results <- lgb.cv(
  params = params,
  data = dtrain,
  nfold = 5,              # 5折
  nrounds = 1500,         # 迭代次数
  early_stopping_rounds = 50, 
  verbose = 1,
  stratified = FALSE
)

# 4. 输出结果
cat("\n========== 三江源模型 5折交叉验证结果 ==========\n")
best_iter <- cv_results$best_iter
best_rmse <- cv_results$record_evals$valid$rmse$eval[[best_iter]]
best_rmse_std <- cv_results$record_evals$valid$rmse$eval_err[[best_iter]]

cat(sprintf("最佳迭代次数: %d\n", best_iter))
cat(sprintf("平均 RMSE: %.4f mm (± %.4f)\n", best_rmse, best_rmse_std))
cat("================================================\n")