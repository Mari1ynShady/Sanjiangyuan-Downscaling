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
# R Script: ERA5 Soil Moisture Processing (Verification Fixed)
# Description: 修复 extract 报错，采用直接索引提取像素值进行验证
# ==============================================================================

# 1. 加载包 --------------------------------------------------------------------
library(terra)
library(sf)
library(ncdf4)

# 2. 路径设置 (保持不变) -------------------------------------------------------
nc_path     <- file.path(RAW_ROOT, "ERA-5", "China_era5.nc") 
shp_path <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
output_dir <-  DATA_ROOT 

# 3. 准备输出目录 --------------------------------------------------------------
soil_output_dir <- file.path(output_root, "monthly_soil_moisture_total_mm")
if (!dir.exists(soil_output_dir)) dir.create(soil_output_dir, recursive = TRUE)

# 4. 读取与处理 Shapefile ------------------------------------------------------
cat(">>> [Step 1] 读取并处理中国边界 Shapefile...\n")
qp_boundary <- st_read(shp_path)

if (is.na(st_crs(qp_boundary))) {
  cat("    警告：Shapefile 缺失坐标系，强制指定为 EPSG:4326\n")
  st_crs(qp_boundary) <- "EPSG:4326"
} else {
  qp_boundary <- st_transform(qp_boundary, "EPSG:4326")
}

# 5. 核心处理：按层读取、物理转换、累加 ----------------------------------------
cat(">>> [Step 2] 开始物理量计算 (体积含水量 -> 水深 mm)...\n")

depths_mm <- c(70, 210, 720, 1890)
vars      <- c("swvl1", "swvl2", "swvl3", "swvl4")
total_soil_mm <- NULL

# ================= 【验证模块配置】 =================
check_month_idx  <- 1  
valid_cell_id    <- NULL 
manual_sum_check <- 0   
# ====================================================

for (i in 1:4) {
  var_name <- vars[i]
  d_mm     <- depths_mm[i]
  
  cat(sprintf("--- 正在处理第 %d 层: %s (物理厚度: %d mm) ---\n", i, var_name, d_mm))
  
  # (A) 读取
  r <- suppressWarnings(rast(nc_path, subds = var_name))
  
  # (B) 裁剪与掩膜
  qp_proj <- st_transform(qp_boundary, crs(r))
  r_crop  <- crop(r, qp_proj)
  r_mask  <- mask(r_crop, qp_proj)
  
  # (C) 物理修正
  r_mm <- r_mask * d_mm
  
  # ================= 【验证逻辑 (修复版)】 =================
  # 1. 寻找监控点 (只在第1层做一次)
  if (is.null(valid_cell_id)) {
    temp_layer <- r_mm[[check_month_idx]]
    # 找非 NA 值的格子 ID
    valid_cells <- which(!is.na(values(temp_layer)))
    if(length(valid_cells) > 5000) {
      valid_cell_id <- valid_cells[5000] 
    } else {
      valid_cell_id <- valid_cells[1] 
    }
    cat(sprintf("    [验证准备] 选中监控像素点 ID: %d\n", valid_cell_id))
  }
  
  # 2. 提取数值 (修复：使用 [ ] 而非 extract)
  # r_mm[[month]] 取出单层图，[id] 取出该格子的值(data.frame)，drop=TRUE 转为数值
  val_pixel <- r_mm[[check_month_idx]][valid_cell_id, drop=TRUE]
  
  # 确保是数字
  if(is.na(val_pixel) || length(val_pixel) == 0) {
    val_pixel <- NA
    warning("    验证点数值为 NA，可能处于边缘。")
  } else {
    val_pixel <- as.numeric(val_pixel)
  }
  
  cat(sprintf("    [验证追踪] 第 %d 层该点水深: %.4f mm\n", i, val_pixel))
  
  manual_sum_check <- manual_sum_check + ifelse(is.na(val_pixel), 0, val_pixel)
  # ==========================================================
  
  # (D) 累加
  if (is.null(total_soil_mm)) {
    total_soil_mm <- r_mm
  } else {
    total_soil_mm <- total_soil_mm + r_mm
  }
  
  rm(r, r_crop, r_mask, r_mm)
  gc()
}

cat(">>> 物理计算完成！\n")

# ================= 【验证对比 (修复版)】 =================
cat("\n==================== 验证报告 ====================\n")
# 提取最终结果的同一个点
final_calc_val <- total_soil_mm[[check_month_idx]][valid_cell_id, drop=TRUE]
final_calc_val <- as.numeric(final_calc_val)

cat(sprintf("监控点 (Cell ID: %d) 第 1 个月的数值对比：\n", valid_cell_id))
cat(sprintf("1. 逐层手算累加值 (Manual Sum) : %.4f mm\n", manual_sum_check))
cat(sprintf("2. 程序矩阵计算值 (Raster Sum) : %.4f mm\n", final_calc_val))

if (!is.na(final_calc_val) && abs(manual_sum_check - final_calc_val) < 0.001) {
  cat(">>> 结果一致！(误差 < 0.001) -> 物理累加逻辑 100% 正确 ✅\n")
} else {
  cat(">>> 警告：结果存在差异或为 NA，请检查是否有缺测值。\n")
}
cat("==================================================\n\n")

# 6. 获取时间标签 --------------------------------------------------------------
cat(">>> [Step 3] 提取时间信息...\n")
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")
nc_close(nc)

time_stamps <- as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC")
file_labels <- format(time_stamps, "%Y-%m")

# 7. 按月导出 ------------------------------------------------------------------
cat(">>> [Step 4] 开始按月导出 GeoTIFF 文件...\n")

n_layers <- nlyr(total_soil_mm)
pb <- txtProgressBar(min = 0, max = n_layers, style = 3)

for (i in 1:n_layers) {
  r_single <- total_soil_mm[[i]]
  date_str <- file_labels[i]
  fname <- paste0("total_soil_moisture_", date_str, "_mm.tif")
  out_path <- file.path(soil_output_dir, fname)
  
  writeRaster(r_single, out_path, overwrite=TRUE, 
              datatype = "FLT4S", 
              gdal=c("COMPRESS=DEFLATE", "PREDICTOR=3"))
  
  setTxtProgressBar(pb, i)
}
close(pb)

# 8. 结果验证 ------------------------------------------------------------------
cat(sprintf("\n\n>>> 全部处理完成！\n"))
cat(sprintf("1. 输出目录: %s\n", soil_output_dir))
test_r <- rast(file.path(soil_output_dir, paste0("total_soil_moisture_", file_labels[1], "_mm.tif")))
range_val <- minmax(test_r)
cat(sprintf("2. 整体数值范围验证 (%s): %.2f ~ %.2f mm\n", file_labels[1], range_val[1], range_val[2]))