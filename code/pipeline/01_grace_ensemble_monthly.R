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
# Script Name: 01_GRACE_Ensemble_Processing_Final_MM.R
# Description: GRACE 三源集合平均处理 (单位转换版: cm -> mm)
# Author: PhD Candidate
# Date: 2025-12-18
# ==============================================================================

# 1. 环境配置与库加载 ----------------------------------------------------------
library(terra)
library(stringr)
if (!require("ncdf4")) install.packages("ncdf4")
library(ncdf4)

# 内存优化
terraOptions(memfrac = 0.8, progress = 3)

# 2. 定义文件路径 (确保路径正确) -----------------------------------------------
# (1) GRACE 数据源
f_csr  <- file.path(RAW_ROOT, "GRACE MASCON", "CSR MASCON", "CSR_GRACE_GRACE-FO_RL0603_Mascons_all-corrections.nc")
f_gsfc <- file.path(RAW_ROOT, "GRACE MASCON", "GSFC MASCON", "gsfc.glb_.200204_202505_rl06v2.0_obp-ice6gd_halfdegree.nc")
f_jpl  <- file.path(RAW_ROOT, "GRACE MASCON", "JPL MASCON", "GRCTellus.JPL.200204_202501.GLO.RL06.3M.MSCNv04CRI.nc")

# (2) Shapefile 路径 (中国省级边界)
shp_path <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")

# (3) 输出文件夹路径
output_dir <-  file.path(DATA_ROOT, "grace_twsa")

# 3. 读取原始数据 --------------------------------------------------------------
cat(">>> [Step 1] 正在加载 NetCDF 文件...\n")
r_csr  <- rast(f_csr, subds = "lwe_thickness")
r_gsfc <- rast(f_gsfc, subds = "lwe_thickness")
r_jpl  <- rast(f_jpl, subds = "lwe_thickness")

# 4. CSR 时间元数据修复 --------------------------------------------------------
cat(">>> [Step 2] 正在修复 CSR 数据时间格式...\n")
nc_csr <- nc_open(f_csr)
raw_time_csr <- ncvar_get(nc_csr, "time")
nc_close(nc_csr)

if (any(is.na(raw_time_csr))) stop("错误：无法读取 CSR 时间变量。")

real_dates_csr <- as.Date(raw_time_csr, origin = "2002-01-01")
time(r_csr) <- real_dates_csr
cat(sprintf("    CSR 时间修复完成: %s 至 %s\n", real_dates_csr[1], tail(real_dates_csr, 1)))

# 5. 时间解析与共同月份筛选 ----------------------------------------------------
cat(">>> [Step 3] 正在解析时间并寻找交集...\n")

parse_grace_time <- function(r) {
  t_val <- time(r)
  if (inherits(t_val, "Date") || inherits(t_val, "POSIXt")) {
    d <- as.Date(t_val)
  } else {
    d <- as.Date(t_val, origin = "2002-01-01")
  }
  return(format(d, "%Y-%m"))
}

dates_csr  <- format(real_dates_csr, "%Y-%m")
dates_gsfc <- parse_grace_time(r_gsfc)
dates_jpl  <- parse_grace_time(r_jpl)

common_months <- Reduce(intersect, list(dates_csr, dates_gsfc, dates_jpl))

if (length(common_months) == 0) {
  stop("错误：未找到共同时间段。")
} else {
  cat(sprintf("    成功匹配！共 %d 个月 (%s 至 %s)\n", 
              length(common_months), head(common_months, 1), tail(common_months, 1)))
}

# 6. 空间对齐与筛选 ------------------------------------------------------------
cat(">>> [Step 4] 空间重采样与图层筛选 (1:1 匹配)...\n")

r_csr_re <- resample(r_csr, r_jpl, method = "bilinear")

subset_layer <- function(r, dates_vec, target_months) {
  idx <- match(target_months, dates_vec)
  if(any(is.na(idx))) stop("逻辑错误：索引匹配失败。")
  return(r[[idx]])
}

r_csr_final  <- subset_layer(r_csr_re, dates_csr, common_months)
r_gsfc_final <- subset_layer(r_gsfc, dates_gsfc, common_months)
r_jpl_final  <- subset_layer(r_jpl, dates_jpl, common_months)

# 7. 计算集合平均 (Ensemble Mean) ----------------------------------------------
cat(">>> [Step 5] 计算三源集合平均 (单位仍为 cm)...\n")
r_ensemble <- (r_csr_final + r_gsfc_final + r_jpl_final) / 3

if (nlyr(r_ensemble) != length(common_months)) stop("维度不匹配检查失败。")
cat("    集合平均计算完成！\n")

# 8. 裁剪、单位转换并导出 (Clip & Convert & Export) ----------------------------
cat(">>> [Step 6] 准备导出数据到指定文件夹...\n")

# (1) 创建目录
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
  cat(sprintf("    新文件夹已创建: %s\n", output_dir))
} else {
  cat(sprintf("    目标文件夹已存在: %s\n", output_dir))
}

# (2) 加载 Shapefile
if (!file.exists(shp_path)) stop("错误：找不到 Shapefile 文件！")
china_vect <- vect(shp_path)

# (3) 自动坐标系转换
if (crs(china_vect) != crs(r_ensemble)) {
  cat("    注意：Shapefile 坐标系不一致，正在自动投影转换...\n")
  china_vect <- project(china_vect, crs(r_ensemble))
} else {
  cat("    坐标系一致 (WGS84)。\n")
}

# (4) 裁剪与掩膜
cat("    正在根据边界裁剪数据...\n")
r_china_exact <- crop(r_ensemble, china_vect, mask = TRUE)

# (5) 循环导出 (含单位转换)
cat("    开始批量保存 TIF 文件 (正在执行 cm -> mm 转换)...\n")

n_months <- nlyr(r_china_exact)
pb <- txtProgressBar(min = 0, max = n_months, style = 3)

for (i in 1:n_months) {
  # 1. 获取单层 (cm)
  r_single_month_cm <- r_china_exact[[i]]
  
  # 2. 【核心修改】单位转换: cm * 10 = mm
  r_single_month_mm <- r_single_month_cm * 10
  
  # 3. 构建文件名
  current_date <- common_months[i]
  # 加上 _mm 后缀，明确物理意义
  file_name <- paste0("GRACE_Ensemble_", gsub("-", "_", current_date), "_mm.tif")
  full_path <- file.path(output_dir, file_name)
  
  # 4. 保存
  writeRaster(r_single_month_mm, full_path, overwrite = TRUE)
  
  setTxtProgressBar(pb, i)
}

close(pb)
cat(sprintf("\n\n>>> SUCCESS! 全部完成！\n"))
cat(sprintf(">>> 数据已转换为毫米(mm)并保存至: %s\n", output_dir))