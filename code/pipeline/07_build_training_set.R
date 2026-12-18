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
# R Script: 06_Build_LightGBM_Training_Set_Sanjiangyuan.R
# Description: 三江源地区专属训练集构建 (已剥离 NDVI，修复列名与路径)
# ==============================================================================

library(terra)
library(data.table)
library(lubridate)
library(stringr)

# 1. 路径设置 (统一使用全局根目录) ---------------------------------------------
output_root  <- DATA_ROOT

era5_nc_path <- file.path(output_root, "model_input/SJY_ERA5_Monthly_Combined.nc")
dem_path     <- file.path(output_root, "model_input/Static_DEM_01deg.tif")
grace_dir    <- file.path(output_root, "grace_twsa")
out_dir      <- file.path(output_root, "model_ready")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 读取基础数据 --------------------------------------------------------------
cat(">>> [Step 1] 读取三江源区域数据...\n")
r_era5_high <- rast(era5_nc_path)
r_dem_high  <- rast(dem_path)
grace_files <- sort(list.files(grace_dir, pattern = "GRACE_Ensemble_.*_mm\\.tif$", full.names = TRUE))

if (length(grace_files) == 0) stop("未找到 GRACE 数据，请检查 grace twsa 文件夹！")
r_grace_low <- rast(grace_files)

# 解析时间
grace_dates_str <- str_extract(basename(grace_files), "\\d{4}_\\d{2}")
grace_dates     <- as.Date(paste0(gsub("_", "-", grace_dates_str), "-01"))

# 3. 预处理静态变量 ------------------------------------------------------------
cat(">>> [Step 2] 预处理 DEM (聚合至 0.5 度)...\n")
r_dem_low <- aggregate(r_dem_high, fact = 5, fun = "mean", na.rm = TRUE)
names(r_dem_low) <- "DEM"

# 4. 循环构建训练集 (已剔除 NDVI) ----------------------------------------------
cat(">>> [Step 3] 循环构建训练样本...\n")

train_list <- list()
pb <- txtProgressBar(min = 0, max = length(grace_dates), style = 3)

for (i in seq_along(grace_dates)) {
  curr_date <- grace_dates[i]
  curr_ym   <- format(curr_date, "%Y-%m")
  
  # --- Y (GRACE) ---
  lyr_y <- r_grace_low[[i]]
  names(lyr_y) <- "Y_GRACE"
  
  # --- X_ERA5 ---
  era5_times <- time(r_era5_high)
  idx_era5   <- which(format(as.Date(era5_times), "%Y-%m") == curr_ym)
  
  if (length(idx_era5) == 0) next 
  
  lyr_era5_high <- r_era5_high[[idx_era5]]
  # 聚合
  lyr_era5_low  <- aggregate(lyr_era5_high, fact = 5, fun = "mean", na.rm = TRUE)
  
  # 强制重命名，去除 _4, _5 等聚合产生的随机后缀
  original_names <- names(lyr_era5_high)
  clean_names    <- gsub("_\\d+$", "", original_names) 
  clean_names    <- gsub("_\\d+$", "", clean_names)
  names(lyr_era5_low) <- clean_names
  
  # --- 对齐与堆叠 (剔除 NDVI) ---
  lyr_y_aligned  <- resample(lyr_y, lyr_era5_low, method = "bilinear")
  r_dem_aligned  <- resample(r_dem_low, lyr_era5_low, method = "bilinear")
  
  s_stack <- c(lyr_y_aligned, lyr_era5_low, r_dem_aligned)
  
  # --- 转表格 ---
  df_step <- as.data.frame(s_stack, xy = TRUE, na.rm = TRUE)
  
  if (nrow(df_step) > 0) {
    df_step$Year  <- year(curr_date)
    df_step$Month <- month(curr_date)
    train_list[[i]] <- df_step
  }
  
  setTxtProgressBar(pb, i)
}
close(pb)

# 5. 合并与保存 ----------------------------------------------------------------
cat("\n>>> [Step 4] 合并数据...\n")

df_train <- rbindlist(train_list)

cat("    最终特征列表 (已确认无 NDVI):\n")
print(names(df_train))

out_rds <- file.path(out_dir, "Train_Data_05deg_Final.rds")
saveRDS(df_train, out_rds)

cat(sprintf("\n>>> 训练集构建完成！三江源样本量: %d 行\n文件已保存至: %s\n", nrow(df_train), out_rds))