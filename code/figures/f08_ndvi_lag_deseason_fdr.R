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
# Script: 08_NDVI_Lag_Deseason_FDR.R
# Purpose: 基于 GEE 导出的 2002-04 至 2024-12 月度 MOD13A3 NDVI (0.1°) 和 ERA5-Land NC，
#          计算去季节性+去趋势后的滞后偏相关 (lag 0-12m)，并进行 BH-FDR 校正
#          (直接回应 Reviewer 2 Comments #7, #10, #14)
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(patchwork)
library(stringr)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
output_root <- DATA_ROOT
twsa_dir    <- file.path(output_root, "twsa_01deg")
gwsa_dir    <- file.path(output_root, "gwsa_01deg")
ndvi_tif    <- file.path(RAW_ROOT, "NDVI", "SJY_MOD13A3_Monthly_NDVI_200204_202412_01deg.tif")
era5_nc     <- file.path(RAW_ROOT, "ERA-5", "data_stream-moda.nc")

shp_sjy     <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
shp_basin   <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

out_dir     <- file.path(OUT_ROOT, "NDVI_Lag_Deseason_FDR")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 读取并严格截断至 2002-04 至 2024-12 (273 个月)
read_monthly_stack <- function(dir_path, target_dates) {
  files <- sort(list.files(dir_path, pattern = "\\.tif$", full.names = TRUE))
  if (length(files) == 0) stop("文件夹内未找到 TIF 文件: ", dir_path)
  ym <- str_extract(basename(files), "\\d{4}[-_]?\\d{2}")
  ym <- gsub("_", "-", ym)
  ym <- ifelse(nchar(ym) == 6, paste0(substr(ym, 1, 4), "-", substr(ym, 5, 6)), ym)
  d  <- as.Date(paste0(ym, "-01"))
  idx <- match(target_dates, d)
  if (any(is.na(idx))) stop("缺少部分月份文件，请检查目录: ", dir_path)
  rast(files[idx])
}

read_era5_nc <- function(nc_path, var_name, target_dates) {
  r <- rast(nc_path, subds = var_name)
  if (crs(r) == "") crs(r) <- "EPSG:4326"
  t_vec <- time(r)
  d_nc  <- as.Date(paste0(format(t_vec, "%Y-%m"), "-01"))
  idx   <- match(target_dates, d_nc)
  if (any(is.na(idx))) {
    stop(sprintf("ERA5 NC 变量 %s 缺少部分目标月份，请检查时间范围！", var_name))
  }
  r[[idx]]
}

target_dates <- seq(as.Date("2002-04-01"), as.Date("2024-12-01"), by = "month")
n_time     <- length(target_dates) # 273 个月
months_vec <- as.integer(format(target_dates, "%m"))
time_idx   <- seq_len(n_time)

cat(">>> [Step 1] 读取并空间对齐 TWSA, GWSA, NDVI, tp, stl1 (273 个月)...\n")
r_twsa <- read_monthly_stack(twsa_dir, target_dates)
r_gwsa <- read_monthly_stack(gwsa_dir, target_dates)
r_tp   <- read_era5_nc(era5_nc, "tp",   target_dates)
r_stl1 <- read_era5_nc(era5_nc, "stl1", target_dates)
r_ndvi <- rast(ndvi_tif)

if (nlyr(r_ndvi) != n_time) stop("NDVI 波段数不是 273，实际为: ", nlyr(r_ndvi))

# 以 TWSA 0.1° 网格为统一基准，裁剪并掩膜到三江源
v_sjy   <- project(vect(shp_sjy), crs(r_twsa))
v_basin <- project(vect(shp_basin), crs(r_twsa))
r_tmpl  <- mask(crop(r_twsa[[1]], v_sjy), v_sjy)

align_to_tmpl <- function(r_in) {
  r_crop <- crop(r_in, ext(r_tmpl) + 0.5) # 先粗裁加速重采样
  r_res  <- resample(r_crop, r_tmpl, method = "bilinear")
  mask(r_res, v_sjy)
}

r_twsa <- align_to_tmpl(r_twsa)
r_gwsa <- align_to_tmpl(r_gwsa)
r_ndvi <- align_to_tmpl(r_ndvi)
r_tp   <- align_to_tmpl(r_tp)
r_stl1 <- align_to_tmpl(r_stl1)

# 提取像元矩阵 (行=像元, 列=273个月)
mat_twsa <- values(r_twsa)
mat_gwsa <- values(r_gwsa)
mat_ndvi <- values(r_ndvi)
mat_tp   <- values(r_tp)
mat_stl1 <- values(r_stl1)

valid_px <- which(
  rowSums(is.finite(mat_ndvi)) >= 200 &
    rowSums(is.finite(mat_twsa)) >= 200 &
    rowSums(is.finite(mat_gwsa)) >= 200 &
    rowSums(is.finite(mat_tp))   >= 200 &
    rowSums(is.finite(mat_stl1)) >= 200
)
cat(sprintf(">>> 有效参与计算的 0.1° 像元数: %d\n", length(valid_px)))

# 3. 去季节性 + 去线性趋势函数
deseason_detrend <- function(v) {
  out <- rep(NA_real_, length(v))
  ok <- is.finite(v)
  if (sum(ok) < 60) return(out)
  m_means <- tapply(v[ok], months_vec[ok], mean, na.rm = TRUE)
  anom <- v - as.numeric(m_means[as.character(months_vec)])
  fit <- lm.fit(x = cbind(1, time_idx[ok]), y = anom[ok])
  out[ok] <- fit$residuals
  out
}

# 单像元 0-12 月滞后偏相关 + BH-FDR 校正
calc_pixel_lag <- function(y, x, z1, z2, max_lag = 12) {
  r_vec <- rep(NA_real_, max_lag + 1)
  p_vec <- rep(NA_real_, max_lag + 1)
  
  for (k in 0:max_lag) {
    idx_y <- (k + 1):n_time
    idx_x <- 1:(n_time - k)
    
    yy <- y[idx_y]; xx <- x[idx_x]
    c1 <- z1[idx_y]; c2 <- z2[idx_y]
    ok <- is.finite(yy) & is.finite(xx) & is.finite(c1) & is.finite(c2)
    n_ok <- sum(ok)
    if (n_ok < 60) next
    
    Z <- cbind(1, c1[ok], c2[ok])
    ey <- lm.fit(Z, yy[ok])$residuals
    ex <- lm.fit(Z, xx[ok])$residuals
    
    if (sd(ey) == 0 || sd(ex) == 0) next
    r_val <- cor(ey, ex)
    df <- n_ok - 4
    t_stat <- r_val * sqrt(df / max(1e-12, 1 - r_val^2))
    p_val  <- 2 * pt(-abs(t_stat), df = df)
    
    r_vec[k + 1] <- r_val
    p_vec[k + 1] <- p_val
  }
  
  if (all(is.na(r_vec))) return(c(NA_real_, NA_real_, NA_real_, NA_real_))
  q_vec <- p.adjust(p_vec, method = "BH")
  best_i <- which.max(abs(r_vec))
  c(r_vec[best_i], best_i - 1, p_vec[best_i], q_vec[best_i])
}

# 4. 逐像元运行
cat(">>> [Step 2] 正在逐像元计算去季节性+去趋势滞后偏相关及 BH-FDR 校正...\n")
res_twsa <- matrix(NA_real_, nrow = ncell(r_tmpl), ncol = 4)
res_gwsa <- matrix(NA_real_, nrow = ncell(r_tmpl), ncol = 4)

for (px in valid_px) {
  y_d  <- deseason_detrend(mat_ndvi[px, ])
  t_d  <- deseason_detrend(mat_twsa[px, ])
  g_d  <- deseason_detrend(mat_gwsa[px, ])
  z1_d <- deseason_detrend(mat_tp[px, ])
  z2_d <- deseason_detrend(mat_stl1[px, ])
  
  res_twsa[px, ] <- calc_pixel_lag(y_d, t_d, z1_d, z2_d, max_lag = 12)
  res_gwsa[px, ] <- calc_pixel_lag(y_d, g_d, z1_d, z2_d, max_lag = 12)
}

# 写回栅格
make_res_rast <- function(mat4, prefix) {
  r_out <- rast(replicate(4, r_tmpl))
  values(r_out) <- mat4
  names(r_out) <- paste0(prefix, c("_r", "_lag", "_p", "_qFDR"))
  r_out
}

r_res_twsa <- make_res_rast(res_twsa, "TWSA")
r_res_gwsa <- make_res_rast(res_gwsa, "GWSA")
r_res_all  <- c(r_res_twsa, r_res_gwsa)
writeRaster(r_res_all, file.path(out_dir, "NDVI_Lag_Deseason_FDR_Results.tif"), overwrite = TRUE)

# 5. 汇总统计表
df_all <- as.data.table(as.data.frame(r_res_all, xy = TRUE, na.rm = TRUE))

summary_dt <- data.table(
  Metric = c(
    "Valid Pixels",
    "TWSA Significant (raw p < 0.05) %",
    "TWSA Significant (FDR q < 0.05) %",
    "TWSA Positive among FDR-sig %",
    "TWSA Median Lag (months, FDR-sig)",
    "GWSA Significant (raw p < 0.05) %",
    "GWSA Significant (FDR q < 0.05) %",
    "GWSA Negative among FDR-sig %",
    "GWSA Median Lag (months, FDR-sig)"
  ),
  Value = c(
    nrow(df_all),
    mean(df_all$TWSA_p < 0.05) * 100,
    mean(df_all$TWSA_qFDR < 0.05) * 100,
    mean(df_all[TWSA_qFDR < 0.05]$TWSA_r > 0) * 100,
    median(df_all[TWSA_qFDR < 0.05]$TWSA_lag, na.rm = TRUE),
    mean(df_all$GWSA_p < 0.05) * 100,
    mean(df_all$GWSA_qFDR < 0.05) * 100,
    mean(df_all[GWSA_qFDR < 0.05]$GWSA_r < 0) * 100,
    median(df_all[GWSA_qFDR < 0.05]$GWSA_lag, na.rm = TRUE)
  )
)
print(summary_dt)
fwrite(summary_dt, file.path(out_dir, "NDVI_Lag_Deseason_FDR_Summary.csv"))
cat(">>> 计算完成！结果已保存至:", out_dir, "\n")