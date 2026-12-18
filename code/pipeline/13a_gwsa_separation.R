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
# R Script: 21_End_to_End_GWSA_Extraction_Sanjiangyuan.R
# Description: 从 ERA5-Land NC文件直接分离高分辨率地下水储量异常 (GWSA)
# Formula: GWSA = TWSA - SMSA - SWESA - CWSA
# Baseline: 2004.01 - 2009.12 (与 GRACE RL06 严格对齐)
# ==============================================================================

library(terra)
library(sf)
library(ncdf4)
library(stringr)

# 内存优化 (栅格运算容易爆内存)
terraOptions(memfrac = 0.8, progress = 3)

# 1. 路径配置 ------------------------------------------------------------------
output_root <- DATA_ROOT

# (1) 输入：最新下载的 ERA5-Land NC 文件
nc_path  <- file.path(RAW_ROOT, "ERA-5", "最新中国era5", "data_stream-moda.nc")
# (2) 输入：研究区矢量边界
shp_path <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
# (3) 输入：降尺度后的高分辨率 TWSA 目录 (0.1度)
twsa_dir <- file.path(output_root, "twsa_01deg")

# (4) 输出：最终 GWSA 保存目录
out_gwsa_dir <- file.path(output_root, "gwsa_01deg")
if (!dir.exists(out_gwsa_dir)) dir.create(out_gwsa_dir, recursive = TRUE)

# 2. 读取 TWSA 与时间提取 ------------------------------------------------------
cat(">>> [Step 1] 加载降尺度 TWSA 数据与时间轴...\n")
twsa_files <- sort(list.files(twsa_dir, pattern = "\\.tif$", full.names = TRUE))
twsa_dates <- str_extract(basename(twsa_files), "\\d{4}-\\d{2}")
r_twsa <- rast(twsa_files)
names(r_twsa) <- twsa_dates

# 3. 读取并处理 ERA5 组分 (绝对值, 单位: mm) -----------------------------------
cat(">>> [Step 2] 从 NC 文件提取气象水文组分并转换为 mm...\n")

# 解析 NC 文件的时间
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")
nc_close(nc)
era5_dates <- format(as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC"), "%Y-%m")

# 读取矢量边界用于裁剪
qp_boundary <- st_read(shp_path, quiet = TRUE)
if (is.na(st_crs(qp_boundary))) st_crs(qp_boundary) <- "EPSG:4326"

# 辅助函数：提取变量、裁剪并对齐到 TWSA 时间轴
extract_and_align <- function(var_name, multiplier = 1) {
  r <- rast(nc_path, subds = var_name)
  names(r) <- era5_dates
  
  # 只提取与 TWSA 时间重叠的月份
  idx <- match(twsa_dates, era5_dates)
  if (any(is.na(idx))) stop(sprintf("NC文件中缺失所需月份: %s", var_name))
  r_sub <- r[[idx]]
  
  # 裁剪到大致边界以节省内存
  qp_proj <- st_transform(qp_boundary, crs(r_sub))
  r_crop <- mask(crop(r_sub, qp_proj), qp_proj)
  
  # 乘法转换 (单位换算)
  return(r_crop * multiplier)
}

cat("    提取 冠层水 (CWSA 基础)...\n")
r_canopy_abs <- extract_and_align("src", multiplier = 1000)

cat("    提取 积雪水当量 (SWESA 基础)...\n")
r_snow_abs <- extract_and_align("sd", multiplier = 1000)

cat("    提取 土壤水 (SMSA 基础, 逐层物理累加)...\n")
depths_mm <- c(70, 210, 720, 1890) # ERA5-Land 四层土壤厚度
r_soil_abs <- extract_and_align("swvl1", multiplier = depths_mm[1]) +
  extract_and_align("swvl2", multiplier = depths_mm[2]) +
  extract_and_align("swvl3", multiplier = depths_mm[3]) +
  extract_and_align("swvl4", multiplier = depths_mm[4])

# 4. 空间重采样对齐 ------------------------------------------------------------
cat(">>> [Step 3] 空间对齐 (重采样至 0.1 度 TWSA 网格)...\n")
r_canopy_01 <- resample(r_canopy_abs, r_twsa, method = "bilinear")
r_snow_01   <- resample(r_snow_abs, r_twsa, method = "bilinear")
r_soil_01   <- resample(r_soil_abs, r_twsa, method = "bilinear")

# 5. 扣除基线，计算异常值 (Anomalies) ------------------------------------------
cat(">>> [Step 4] 计算基线 (2004.01-2009.12) 并转换为异常值...\n")

baseline_idx <- which(twsa_dates >= "2004-01" & twsa_dates <= "2009-12")
if(length(baseline_idx) != 72) warning("基线期不等于 72 个月，请检查时间序列！")

calc_anomaly <- function(r_abs) {
  baseline_mean <- mean(r_abs[[baseline_idx]], na.rm = TRUE)
  return(r_abs - baseline_mean)
}

r_cwsa  <- calc_anomaly(r_canopy_01)
r_swesa <- calc_anomaly(r_snow_01)
r_smsa  <- calc_anomaly(r_soil_01)

# 6. GWSA 终极物理分离与导出 ---------------------------------------------------
cat(">>> [Step 5] 执行物理方程: GWSA = TWSA - SMSA - SWESA - CWSA ...\n")

n_months <- nlyr(r_twsa)
pb <- txtProgressBar(min = 0, max = n_months, style = 3)

for (i in 1:n_months) {
  # 核心减法方程
  gwsa_m <- r_twsa[[i]] - r_smsa[[i]] - r_swesa[[i]] - r_cwsa[[i]]
  
  # 保存文件
  out_name <- paste0("GWSA_Sanjiangyuan_", twsa_dates[i], "_01deg.tif")
  out_path <- file.path(out_gwsa_dir, out_name)
  
  writeRaster(gwsa_m, out_path, overwrite = TRUE, 
              datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE"))
  
  setTxtProgressBar(pb, i)
}
close(pb)

cat(sprintf("\n\n>>> 完美！0.1度高分辨率 GWSA 物理分离成功！\n>>> 结果已保存在: %s\n", out_gwsa_dir))