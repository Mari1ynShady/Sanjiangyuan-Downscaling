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
# R Script: Multi-Variable TIFF to Single NetCDF (Fixed Time Mismatch)
# ==============================================================================
library(terra)
library(stringr) # 引入 stringr 处理文本更稳健

# 1. 路径设置
input_root  <- DATA_ROOT

# 创建一个 model_input 子文件夹来装打包好的 NC 文件
out_dir_nc  <- file.path(input_root, "model_input")
if (!dir.exists(out_dir_nc)) dir.create(out_dir_nc, recursive = TRUE)

output_nc   <- file.path(out_dir_nc, "SJY_ERA5_Monthly_Combined.nc")

# 定义需要打包的文件夹名称及其对应的变量名
var_map <- list(
  "e"                = "monthly_e",
  "ro"               = "monthly_ro",
  "sd"               = "monthly_sd",
  "stl1"             = "monthly_stl1",
  "tp"               = "monthly_tp",
  "total_soil_mm"    = "monthly_soil_moisture_total_mm"
)

cat(">>> [Step 1] 读取各变量 TIFF...\n")

combined_list <- list()
dates_list    <- list() # 用于记录每个变量的时间列表

for (var_name in names(var_map)) {
  folder_path <- file.path(input_root, var_map[[var_name]])
  
  # 获取该文件夹下所有 .tif 文件
  tif_files <- sort(list.files(folder_path, pattern = "\\.tif$", full.names = TRUE))
  
  if (length(tif_files) == 0) {
    cat(sprintf("    警告：文件夹 %s 为空，跳过。\n", var_map[[var_name]]))
    next
  }
  
  # 提取文件名中的年月 (例如 2002-01)
  dates_str <- str_extract(basename(tif_files), "\\d{4}-\\d{2}")
  dates_list[[var_name]] <- dates_str
  
  cat(sprintf("--- 发现变量 %s: 共 %d 个月 ---\n", var_name, length(tif_files)))
  
  # 创建栅格堆叠并重命名
  s <- rast(tif_files)
  names(s) <- rep(var_name, nlyr(s))
  combined_list[[var_name]] <- s
}

# 2. 自动寻找共同月份并对齐裁剪 (修复维度不匹配的核心)
cat("\n>>> [Step 2] 对齐时间轴 (自动裁剪多余月份)...\n")

# 取所有变量时间列表的交集
common_dates <- Reduce(intersect, dates_list)
common_dates <- sort(common_dates)
time_vals    <- as.Date(paste0(common_dates, "-01"))

cat(sprintf("    严格匹配的共同月份: %d 个 (%s 至 %s)\n", 
            length(common_dates), head(common_dates, 1), tail(common_dates, 1)))

for (var_name in names(var_map)) {
  # 找到交集月份在当前变量中的索引位置
  curr_dates <- dates_list[[var_name]]
  idx <- match(common_dates, curr_dates)
  
  # 裁剪栅格层，丢弃多余的月份 (比如 tp 多出来的那几十个月)
  combined_list[[var_name]] <- combined_list[[var_name]][[idx]]
  
  # 现在层数一致了，可以安全地写入时间属性了
  time(combined_list[[var_name]]) <- time_vals
}

# 3. 转换为多变量 NetCDF 并导出
cat("\n>>> [Step 3] 正在打包为 NetCDF 文件 (可能需要几分钟)... \n")

final_rast <- sds(combined_list)

writeCDF(final_rast, 
         filename  = output_nc, 
         overwrite = TRUE,
         unit      = "mm", 
         varname   = names(var_map),
         longname  = c("Evaporation", "Runoff", "Snow depth", "Soil temperature level 1", "Total precipitation", "Total soil moisture depth"),
         zname     = "time")

cat(sprintf("\n>>> SUCCESS! 处理完成！\n文件保存在: %s\n", output_nc))