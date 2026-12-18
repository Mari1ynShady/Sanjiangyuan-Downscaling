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
# R Script: 13_Final_Production_Run_Sanjiangyuan.R
# Description: 基于三江源无 NDVI 特征，使用 3000 次迭代生成最终产品
# ==============================================================================

library(terra)
library(data.table)
library(lubridate)
library(lightgbm)

# 1. 路径设置 (统一使用全局根目录) ---------------------------------------------
output_root     <- DATA_ROOT

train_data_path <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
era5_nc_path    <- file.path(output_root, "model_input/SJY_ERA5_Monthly_Combined.nc")
dem_path        <- file.path(output_root, "model_input/Static_DEM_01deg.tif")

model_out_dir   <- file.path(output_root, "model_ready")
out_tif_dir     <- file.path(output_root, "twsa_01deg") 

if (!dir.exists(out_tif_dir)) dir.create(out_tif_dir, recursive = TRUE)

# 2. 准备训练数据 (含特征工程) -------------------------------------------------
cat(">>> [Step 1] 加载并增强训练数据...\n")
df_train <- readRDS(train_data_path)

# --- 特征工程 ---
cat("    正在添加谐波与交互特征...\n")
# 1. 季节性谐波
if(!"sin_mon" %in% names(df_train)) {
  df_train$sin_mon <- sin(2 * pi * df_train$Month / 12)
  df_train$cos_mon <- cos(2 * pi * df_train$Month / 12)
}

# 2. 物理交互项
if(! "Inter_TP_DEM" %in% names(df_train)) {
  df_train$Inter_TP_DEM   <- df_train$tp * df_train$DEM
  df_train$Inter_Soil_DEM <- df_train$total_soil_mm * df_train$DEM
  df_train$Inter_TP_Temp  <- df_train$tp * df_train$stl1
}

feature_names <- setdiff(names(df_train), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

cat("    最终输入模型的特征列表:\n    ", paste(feature_names, collapse=", "), "\n")

# 3. 训练模型 ------------------------------------------------------------------
cat(">>> [Step 2] 训练 LightGBM (3000 rounds)...\n")
dtrain <- lgb.Dataset(data = as.matrix(df_train[, ..feature_names]), 
                      label = df_train[[target_name]])
rm(df_train); gc()

# 参数设置
params <- list(
  objective = "regression", metric = "rmse", 
  learning_rate = 0.05, 
  num_leaves = 80,          
  feature_fraction = 0.85, 
  bagging_fraction = 0.8, 
  bagging_freq = 5, 
  num_threads = 8, 
  force_col_wise = TRUE
)

model <- lgb.train(params = params, data = dtrain, nrounds = 3000, verbose = 1)

# 保存最终模型
lgb.save(model, file.path(model_out_dir, "LightGBM_Model_Final_Sanjiangyuan.txt"))
cat("    最终模型训练完成并已保存。\n")

# 4. 逐月预测 (生成 0.1 度降尺度栅格) ------------------------------------------
cat("\n>>> [Step 3] 开始三江源全分辨率 (0.1度) 预测...\n")

r_era5_all <- rast(era5_nc_path)
r_dem      <- rast(dem_path); names(r_dem) <- "DEM"
time_points <- time(r_era5_all)
unique_dates <- sort(unique(as.Date(time_points)))

# Wrapper 修复 (防止 predict 格式报错)
lgb_predict_wrapper <- function(model, data, ...) {
  if (is.data.frame(data)) { data <- as.matrix(data) }
  predict(model, data, ...)
}

pb <- txtProgressBar(min = 0, max = length(unique_dates), style = 3)

for (i in seq_along(unique_dates)) {
  curr_date <- unique_dates[i]
  curr_ym   <- format(curr_date, "%Y-%m")
  
  # (A) 提取当前月份的基础变量
  idx_era5 <- which(format(as.Date(time(r_era5_all)), "%Y-%m") == curr_ym)
  if(length(idx_era5) == 0) next 
  
  r_era5_curr <- r_era5_all[[idx_era5]]
  # 清理列名以防匹配失败
  names(r_era5_curr) <- gsub("_\\d+$", "", names(r_era5_curr)) 
  
  # 创建时间常量图层
  r_year <- r_dem; values(r_year) <- year(curr_date); names(r_year) <- "Year"
  r_month <- r_dem; values(r_month) <- month(curr_date); names(r_month) <- "Month"
  
  # (B) 动态生成增强特征 (Raster计算)
  r_sin_mon <- sin(2 * pi * r_month / 12); names(r_sin_mon) <- "sin_mon"
  r_cos_mon <- cos(2 * pi * r_month / 12); names(r_cos_mon) <- "cos_mon"
  
  r_tp   <- r_era5_curr[["tp"]]
  r_soil <- r_era5_curr[["total_soil_mm"]]
  r_temp <- r_era5_curr[["stl1"]]
  
  r_Inter_TP_DEM   <- r_tp * r_dem;   names(r_Inter_TP_DEM)   <- "Inter_TP_DEM"
  r_Inter_Soil_DEM <- r_soil * r_dem; names(r_Inter_Soil_DEM) <- "Inter_Soil_DEM"
  r_Inter_TP_Temp  <- r_tp * r_temp;  names(r_Inter_TP_Temp)  <- "Inter_TP_Temp"
  
  # (C) 组装全维度 Stack (严格剔除 NDVI)
  full_stack <- c(r_era5_curr, r_dem, r_year, r_month,
                  r_sin_mon, r_cos_mon, 
                  r_Inter_TP_DEM, r_Inter_Soil_DEM, r_Inter_TP_Temp)
  
  # 按照 feature_names 的顺序提取变量，防止对齐错位
  pred_input <- full_stack[[feature_names]]
  
  # (D) 预测与导出
  r_pred <- predict(pred_input, model, fun = lgb_predict_wrapper, na.rm = TRUE)
  
  out_name <- paste0("Downscaled_TWSA_Sanjiangyuan_", curr_ym, "_01deg.tif")
  writeRaster(r_pred, file.path(out_tif_dir, out_name), overwrite = TRUE, 
              datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE"))
  
  setTxtProgressBar(pb, i)
}
close(pb)

cat(sprintf("\n\n>>> 降尺度生产全部完成！\n三江源高分辨率结果已保存至: %s\n", out_tif_dir))