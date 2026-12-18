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
# R Script: ERA5 Soil Moisture Processing (Physics Corrected & Optimized)
# ==============================================================================

# 加载必要的包
library(terra)
library(sf)
library(ncdf4)

# 1. 路径设置 (已替换为您提供的特定路径) ---------------------------------------
nc_path     <- file.path(RAW_ROOT, "ERA-5", "China_era5.nc") 
shp_path <-  file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
output_root <-  DATA_ROOT   # 根输出目录

# 2. 读取边界 & 坐标系处理 -----------------------------------------------------
cat(">>> [Step 1] 读取并处理 Shapefile...\n")
qp_boundary <- st_read(shp_path)

# 【安全检查】如果 Shapefile 读入后没有坐标系，强制指定 WGS84；如果有，则不做破坏性修改
if (is.na(st_crs(qp_boundary))) {
  st_crs(qp_boundary) <- "EPSG:4326"
  cat("    警告：Shapefile 缺失坐标系，已强制指定为 EPSG:4326\n")
} else {
  # 确保统一转换到 WGS84
  qp_boundary <- st_transform(qp_boundary, "EPSG:4326")
}

# 3. 准备输出目录 --------------------------------------------------------------
# 输出单位是 mm，文件夹名称也做相应标记
soil_output_dir <- file.path(output_root, "monthly_soil_moisture_total_mm")
if (!dir.exists(soil_output_dir)) dir.create(soil_output_dir, recursive = TRUE)

# 4. 核心处理：按层读取、物理转换、累加 (优化版) -------------------------------
cat(">>> [Step 2] 开始物理量计算 (体积含水量 -> 水深 mm)...\n")
cat("    策略：按变量循环 (读取4次)，而非按月循环 (避免重复IO)\n")

# ERA5-Land 定义的 4 层厚度 (单位: mm)
# Layer 1: 0-7cm = 70mm
# Layer 2: 7-28cm = 210mm
# Layer 3: 28-100cm = 720mm
# Layer 4: 100-289cm = 1890mm
depths_mm <- c(70, 210, 720, 1890)
vars      <- c("swvl1", "swvl2", "swvl3", "swvl4")

# 初始化总和容器 (Raster)
total_soil_mm <- NULL

for (i in 1:4) {
  var_name <- vars[i]
  d_mm     <- depths_mm[i]
  
  cat(sprintf("--- 正在处理第 %d 层: %s (物理厚度: %d mm) ---\n", i, var_name, d_mm))
  
  # (A) 读取该层所有时间步的数据
  r <- rast(nc_path, subds = var_name)
  
  # (B) 空间裁剪 (Crop & Mask)
  # 确保矢量投影与当前栅格一致
  qp_proj <- st_transform(qp_boundary, crs(r))
  r_crop  <- crop(r, qp_proj)
  r_mask  <- mask(r_crop, qp_proj)
  
  # (C) 【物理修正核心】体积含水量 (m3/m3) * 厚度 (mm) = 水深 (mm)
  r_mm <- r_mask * d_mm
  
  # (D) 累加到总和
  if (is.null(total_soil_mm)) {
    total_soil_mm <- r_mm
  } else {
    total_soil_mm <- total_soil_mm + r_mm
  }
  
  # 内存清理 (非常重要，防止爆内存)
  rm(r, r_crop, r_mask, r_mm)
  gc()
}

cat(">>> 物理计算完成！所有层已累加为总水深 (mm)。\n")

# 5. 获取正确的时间标签 (使用 ncdf4 防止 terra 读出 NA) ------------------------
cat(">>> [Step 3] 提取时间信息...\n")
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")
nc_close(nc)

# 转换为日期对象
time_stamps <- as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC")
file_labels <- format(time_stamps, "%Y-%m")

# 6. 按月导出数据 --------------------------------------------------------------
cat(">>> [Step 4] 开始按月导出 GeoTIFF 文件...\n")

n_layers <- nlyr(total_soil_mm)
pb <- txtProgressBar(min = 0, max = n_layers, style = 3)

for (i in 1:n_layers) {
  # 提取单月数据
  r_single <- total_soil_mm[[i]]
  
  # 获取日期标签
  date_str <- file_labels[i]
  
  # 构建文件名 (e.g., total_soil_moisture_2002-04_mm.tif)
  # 加上 _mm 后缀明确单位
  fname <- paste0("total_soil_moisture_", date_str, "_mm.tif")
  out_path <- file.path(soil_output_dir, fname)
  
  # 保存
  writeRaster(r_single, out_path, overwrite=TRUE, 
              datatype = "FLT4S", # 浮点型
              gdal=c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  
  setTxtProgressBar(pb, i)
}
close(pb)

# 7. 结果验证 ------------------------------------------------------------------
cat(sprintf("\n\n>>> 全部处理完成！\n"))
cat(sprintf("1. 输出目录: %s\n", soil_output_dir))
cat(sprintf("2. 文件数量: %d\n", n_layers))
cat(sprintf("3. 数据单位: mm (已正确按照 ERA5 4层厚度加权累加)\n"))

# 读取第一张图验证数值范围
test_r <- rast(file.path(soil_output_dir, paste0("total_soil_moisture_", file_labels[1], "_mm.tif")))
range_val <- minmax(test_r)
cat(sprintf("4. 示例数值范围 (%s): %.2f ~ %.2f mm\n", file_labels[1], range_val[1], range_val[2]))