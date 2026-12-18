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
# R Script: 04_Process_Static_DEM.R
# Description: 将 GEBCO DEM 重采样至 0.1度并与 ERA5 对齐
# ==============================================================================

library(terra)

# 1. 路径设置
output_root <- DATA_ROOT
dem_path    <- file.path(RAW_ROOT, "DEM_China", "GEBCO-DEM.tif")
# 去找第 05 步刚生成的 NC 文件做参考
ref_path    <- file.path(output_root, "model_input/SJY_ERA5_Monthly_Combined.nc")
# 输出到相同的准备文件夹
out_path    <- file.path(output_root, "model_input/Static_DEM_01deg.tif")

# 2. 读取数据
cat(">>> [Step 1] 读取数据...\n")
r_dem <- rast(dem_path)
r_ref <- rast(ref_path, lyrs=1) # 只读第1层做参考

cat(sprintf("    原始 DEM 分辨率: %.5f 度\n", res(r_dem)[1]))
cat(sprintf("    目标 ERA5 分辨率: %.5f 度\n", res(r_ref)[1]))

# 3. 重采样 (Resample) - 核心步骤
# 从 0.004 -> 0.1 是降采样，bilinear (双线性插值) 是最平滑科学的方法
cat(">>> [Step 2] 正在将 DEM 重采样至 0.1 度 (匹配 ERA5 网格)...\n")
cat("    (这一步可能需要一两分钟，因为原始图很大)...\n")

r_dem_01 <- project(r_dem, r_ref, method = "bilinear")

# 4. 掩膜 (Masking)
cat(">>> [Step 3] 去除背景与海洋...\n")
# 只有 ERA5 有值的地方，DEM 才保留值，确保形状一致
r_dem_01 <- mask(r_dem_01, r_ref)

# 5. 保存
cat(">>> [Step 4] 保存结果...\n")
names(r_dem_01) <- "DEM_Elevation"

writeRaster(r_dem_01, out_path, overwrite=TRUE, 
            datatype="FLT4S", 
            gdal=c("COMPRESS=DEFLATE", "PREDICTOR=3"))

cat(sprintf("\n>>> DEM 处理完成！已保存至: %s\n", out_path))