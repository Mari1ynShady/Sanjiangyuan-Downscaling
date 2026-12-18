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
nc_path <- file.path(RAW_ROOT, "ERA-5", "China_era5(pre).nc")  # ERA5-Land数据路径
shp_path <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")  # 研究区域矢量图
output_root <- DATA_ROOT  # 输出目录

# 定义需要处理的变量 ----------------------------------------------------------
target_var <- "tp"  # 只处理tp变量（总降水量）

# 读取研究区域边界并统一坐标系 -------------------------------------------------
qp_boundary <- st_read(shp_path)
crs_qp <- st_crs(qp_boundary)  # 保存矢量原始坐标系

# 读取NC文件的时间维度（修正：使用正确的时间维度名称"valid_time"） ----------------
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")  # 读取"valid_time"维度（秒 since 1970-01-01）
time_units <- ncatt_get(nc, "valid_time", "units")$value  # 获取时间单位
nc_close(nc)

# 转换时间格式（根据文件信息，时间单位是"seconds since 1970-01-01"）
time_stamps <- as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC")
month_labels <- format(time_stamps, "%Y-%m")  # 按月标签（如"2000-01"）
month_index <- as.integer(factor(month_labels, levels = unique(month_labels)))  # 月度索引

# 处理tp变量 ------------------------------------------------------------------
cat("\n===== 开始处理变量：", target_var, "=====\n")

# 1. 读取tp变量的栅格数据 -----------------------------------------------------
tryCatch({
  var_raster <- rast(nc_path, subds = target_var)  # 读取tp变量
  cat("成功读取变量", target_var, "，共", nlyr(var_raster), "个时间步\n")
}, error = function(e) {
  stop("变量", target_var, "读取失败：", e$message)
})

# 2. 统一坐标系并裁剪（矢量适配栅格坐标系） -----------------------------------
qp_boundary_crs <- st_transform(qp_boundary, crs = crs(var_raster))  # 转换矢量坐标系
var_cropped <- crop(var_raster, ext(qp_boundary_crs))  # 裁剪至研究区范围
var_masked <- mask(var_cropped, vect(qp_boundary_crs))  # 掩膜保留研究区内部数据
cat("成功裁剪并掩膜变量至研究区域\n")

# 3. 按月聚合（计算月总降水量，tp为累积量，需用sum） ---------------------------
var_monthly <- tapp(var_masked, index = month_index, fun = sum, na.rm = TRUE)
cat("成功计算月总降水量，共", nlyr(var_monthly), "个月份\n")

# 4. 单位转换（将米[m]转换为毫米[mm]） ---------------------------------------
var_monthly <- var_monthly * 1000  # 1m = 1000mm
units(var_monthly) <- "mm"
unit_desc <- "millimeters"
cat("单位转换完成：m → mm\n")

# 5. 创建输出目录 -------------------------------------------------------------
output_dir <- file.path(output_root, paste0("monthly_", target_var))
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  cat("创建输出目录：", output_dir, "\n")
}

# 6. 保存为逐月GeoTIFF --------------------------------------------------------
output_files <- paste0(output_dir, "/", target_var, "_", unique(month_labels), ".tif")
writeRaster(
  var_monthly,
  filename = output_files,
  overwrite = TRUE,
  datatype = "FLT4S",  # 单精度浮点，节省空间
  gdal = c(
    "COMPRESS=DEFLATE",  # 压缩存储
    "PREDICTOR=3",      # 提升压缩效率
    paste0("UNIT=", units(var_monthly)),
    paste0("DESCRIPTION=Total precipitation (monthly sum, ", unit_desc, ")")
  )
)

# 7. 验证输出 -----------------------------------------------------------------
test <- rast(output_files[1])
cat("变量", target_var, "处理完成，示例文件：", output_files[1], 
    "，数值范围：", minmax(test)[1], "~", minmax(test)[2], "\n")

cat("\ntp变量处理完成！结果保存在：", output_dir, "\n")