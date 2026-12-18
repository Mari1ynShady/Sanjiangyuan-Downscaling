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
# 加载必要的包 ----------------------------------------------------------------
library(terra)    # 栅格数据处理
library(sf)       # 矢量数据处理
library(ncdf4)    # NetCDF文件读取
library(lubridate) # 时间处理

# 路径设置 --------------------------------------------------------------------
nc_path <- file.path(RAW_ROOT, "ERA-5", "China_era5.nc")  # NC文件路径
shp_path <-  file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
output_root <-  DATA_ROOT   # 根输出目录

# 定义需要处理的变量类别 ------------------------------------------------------
# 其他独立处理的变量
other_vars <- c("stl1", "sd", "ro", "e")

# 读取研究区域边界 (你的数据自带 Lambert 投影，直接读取即可)
qp_boundary <- st_read(shp_path)
# 删掉了强行指定 CRS 的代码，后面的 st_transform 会自动把它从 Lambert 投影转换为 ERA5 的经纬度

# 读取NC文件的时间维度（所有变量共用同一时间维度） ------------------------------
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")  # 时间（秒 since 1970-01-01）
nc_close(nc)
time_stamps <- as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC")
month_labels <- format(time_stamps, "%Y-%m")  # 按月标签（如"2000-01"）
month_index <- as.integer(factor(month_labels, levels = unique(month_labels)))  # 月度索引

# 处理其他独立变量（保持原有逻辑） ----------------------------------------------
for (var in other_vars) {
  cat("\n===== 开始处理变量：", var, "=====\n")
  
  # 1. 读取变量的栅格数据 -----------------------------------------------------
  tryCatch({
    var_raster <- rast(nc_path, subds = var)  # 读取当前变量
  }, error = function(e) {
    stop("变量", var, "读取失败：", e$message)
  })
  
  # 2. 统一坐标系并裁剪 -------------------------------------------------------
  qp_boundary_crs <- st_transform(qp_boundary, crs = crs(var_raster))
  var_cropped <- crop(var_raster, ext(qp_boundary_crs))
  var_masked <- mask(var_cropped, vect(qp_boundary_crs))
  
  # 3. 按月聚合（计算月均值） -------------------------------------------------
  var_monthly <- tapp(var_masked, index = month_index, fun = mean, na.rm = TRUE)
  
  # 4. 单位转换（根据变量特性） -----------------------------------------------
  if (var == "stl1") {
    var_monthly <- var_monthly - 273.15
    units(var_monthly) <- "°C"
    unit_desc <- "degrees Celsius"
  } else if (var %in% c("sd", "ro", "e")) {
    var_monthly <- var_monthly * 1000
    units(var_monthly) <- "mm"
    unit_desc <- "millimeters"
  }
  
  # 5. 创建输出目录 -----------------------------------------------------------
  output_dir <- file.path(output_root, paste0("monthly_", var))
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    cat("创建输出目录：", output_dir, "\n")
  }
  
  # 6. 保存为逐月GeoTIFF ------------------------------------------------------
  output_files <- paste0(output_dir, "/", var, "_", unique(month_labels), ".tif")
  writeRaster(
    var_monthly,
    filename = output_files,
    overwrite = TRUE,
    datatype = "FLT4S",
    gdal = c(
      "COMPRESS=DEFLATE",
      "PREDICTOR=3",
      paste0("UNIT=", units(var_monthly)),
      paste0("DESCRIPTION=", var, " (monthly mean, ", unit_desc, ")")
    )
  )
  
  # 7. 验证输出 ---------------------------------------------------------------
  test <- rast(output_files[1])
  cat("变量", var, "处理完成，示例文件：", output_files[1], 
      "，数值范围：", minmax(test)[1], "~", minmax(test)[2], "\n")
}