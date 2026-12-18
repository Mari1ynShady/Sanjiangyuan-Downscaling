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
# Script: 01_Diagnose_1km_GW_Jump.R
# Purpose: 排查 1km 地下水数据集在 2017-2019 年异常暴涨 (+1000 m) 的原因
# ==============================================================================

library(terra)
library(stringr)
library(data.table)

# 路径配置
gw1km_dir   <- file.path(RAW_ROOT, "中国地下水水位1km数据集")
shp_sjy     <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
new_res_dir <- file.path(OUT_ROOT, "01_GW1km_Diagnosis")
if (!dir.exists(new_res_dir)) dir.create(new_res_dir, recursive = TRUE)

# 1. 扫描所有 TIF 文件
files <- sort(list.files(gw1km_dir, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE))
cat(sprintf(">>> 共找到 %d 个 1km 地下水 TIF 文件。\n", length(files)))

# 读取三江源边界
sjy <- vect(shp_sjy)
r_ref <- rast(files[1])
sjy_proj <- project(sjy, crs(r_ref))

# 2. 逐月提取基础统计量（重点检查 min, max, mean, median, 极端值比例）
cat(">>> 正在逐月诊断三江源范围内的数值分布...\n")
diag_list <- vector("list", length(files))
pb <- txtProgressBar(min = 0, max = length(files), style = 3)

for (i in seq_along(files)) {
  f <- files[i]
  ym <- str_extract(basename(f), "\\d{4}[-_]?\\d{2}")
  r <- rast(f)
  if (!same.crs(r, sjy_proj)) sjy_use <- project(sjy, crs(r)) else sjy_use <- sjy_proj
  r_crop <- mask(crop(r, sjy_use), sjy_use)
  vals <- values(r_crop, mat = FALSE)
  vals_ok <- vals[is.finite(vals)]
  
  diag_list[[i]] <- data.table(
    File = basename(f),
    YM = ym,
    N_Valid = length(vals_ok),
    Min = if (length(vals_ok)) min(vals_ok) else NA_real_,
    Q05 = if (length(vals_ok)) as.numeric(quantile(vals_ok, 0.05)) else NA_real_,
    Median = if (length(vals_ok)) median(vals_ok) else NA_real_,
    Mean = if (length(vals_ok)) mean(vals_ok) else NA_real_,
    Q95 = if (length(vals_ok)) as.numeric(quantile(vals_ok, 0.95)) else NA_real_,
    Max = if (length(vals_ok)) max(vals_ok) else NA_real_
  )
  setTxtProgressBar(pb, i)
}
close(pb)

dt_diag <- rbindlist(diag_list)
out_csv <- file.path(new_res_dir, "GW1km_Monthly_Diagnosis.csv")
fwrite(dt_diag, out_csv)

# 打印 2016-2019 年的关键诊断结果
cat("\n>>> [重点检查] 2016-2019 年逐月数值范围：\n")
print(dt_diag[grepl("^201[6789]", YM)])
cat(sprintf("\n>>> 完整诊断表已保存至: %s\n", out_csv))