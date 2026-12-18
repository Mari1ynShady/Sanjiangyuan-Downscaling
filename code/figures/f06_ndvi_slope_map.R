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
# Script: 06_NDVI_Slope_Map.R
# Purpose: 计算 2000-2024 年 NDVI Theil-Sen 趋势斜率与 MK 显著性
#          输出空间分布图 (含显著性打点) + 各流域均值与分级面积占比
#          (直接回应 Reviewer 2 Comments #6 & #13)
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(trend)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
ndvi_tif  <- file.path(OUT_ROOT, "ndvi", "SJY_MOD13A3_Annual_NDVI_2000_2024_01deg.tif")
shp_sjy   <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
shp_basin <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

out_dir   <- file.path(OUT_ROOT, "NDVI_Trend_Slope")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

if (!file.exists(ndvi_tif)) stop("找不到 NDVI TIF 文件，请确认已放入 NDVI_Data 文件夹！")

# 2. 读取与裁剪
cat(">>> [Step 1] 读取 2000-2024 年 NDVI 栅格并裁剪至三江源...\n")
r_ndvi  <- rast(ndvi_tif)
v_sjy   <- project(vect(shp_sjy), crs(r_ndvi))
v_basin <- project(vect(shp_basin), crs(r_ndvi))

r_ndvi_sjy <- mask(crop(r_ndvi, v_sjy), v_sjy)

# 3. 逐像元计算 Theil-Sen 斜率 (yr^-1) 与 Mann-Kendall 显著性
cat(">>> [Step 2] 逐像元计算 NDVI 趋势斜率与 MK 显著性...\n")
calc_ndvi_trend <- function(y) {
  ok <- is.finite(y)
  if (sum(ok) < 15) return(c(NA_real_, NA_real_))
  y_ok <- y[ok]
  sen  <- sens.slope(y_ok)$estimates
  pval <- mk.test(y_ok)$p.value
  return(c(as.numeric(sen), as.numeric(pval)))
}

r_trend <- app(r_ndvi_sjy, fun = calc_ndvi_trend)
names(r_trend) <- c("Slope", "Pval")
writeRaster(r_trend, file.path(out_dir, "NDVI_TheilSen_MK_2000_2024.tif"), overwrite = TRUE)

# 4. 分流域统计均值、显著性分类占比、增幅区间占比
cat(">>> [Step 3] 计算全区及三大子流域定量统计表...\n")
basin_col <- intersect(c("Basin", "NAME", "Name", "name"), names(v_basin))[1]
map_basin_name <- function(x) {
  x <- as.character(x)
  ifelse(x %in% c("长江源", "长江", "Yangtze River", "Yangtze River Basin"), "Source of the Yangtze River",
         ifelse(x %in% c("黄河源", "黄河", "Yellow River", "Yellow River Basin"),   "Source of the Yellow River",
                ifelse(x %in% c("澜沧江", "澜沧江源", "Lancang River", "Lancang River Basin"), "Source of the Lancang River", x)))
}

summarize_region <- function(r_sub, reg_name) {
  df <- as.data.table(as.data.frame(r_sub, na.rm = TRUE))
  n_tot <- nrow(df)
  data.table(
    Region               = reg_name,
    N_Pixels             = n_tot,
    Mean_Slope_1e3_yr    = mean(df$Slope) * 1000,
    Median_Slope_1e3_yr  = median(df$Slope) * 1000,
    SD_Slope_1e3_yr      = sd(df$Slope) * 1000,
    Pct_Sig_Inc          = mean(df$Slope > 0 & df$Pval < 0.05) * 100,
    Pct_NonSig_Inc       = mean(df$Slope > 0 & df$Pval >= 0.05) * 100,
    Pct_NonSig_Dec       = mean(df$Slope <= 0 & df$Pval >= 0.05) * 100,
    Pct_Sig_Dec          = mean(df$Slope <= 0 & df$Pval < 0.05) * 100,
    Pct_Slope_lt0        = mean(df$Slope < 0) * 100,
    Pct_Slope_0_to_1     = mean(df$Slope >= 0 & df$Slope < 0.001) * 100,
    Pct_Slope_1_to_2     = mean(df$Slope >= 0.001 & df$Slope < 0.002) * 100,
    Pct_Slope_2_to_3     = mean(df$Slope >= 0.002 & df$Slope < 0.003) * 100,
    Pct_Slope_gt3        = mean(df$Slope >= 0.003) * 100
  )
}

stat_list <- list()
stat_list[["All"]] <- summarize_region(r_trend, "Sanjiangyuan Region")
b_raw <- unique(as.character(v_basin[[basin_col]][[1]]))
for (b in b_raw) {
  sub_v <- v_basin[v_basin[[basin_col]][[1]] == b, ]
  r_sub <- mask(crop(r_trend, sub_v), sub_v)
  stat_list[[b]] <- summarize_region(r_sub, map_basin_name(b))
}

dt_stats <- rbindlist(stat_list)
print(dt_stats)
fwrite(dt_stats, file.path(out_dir, "NDVI_Trend_Slope_Summary.csv"))

# 5. 绘制 NDVI 趋势斜率空间分布图 (含 p < 0.05 显著性打点)
cat(">>> [Step 4] 绘制 NDVI 趋势斜率空间分布图...\n")
df_map <- as.data.table(as.data.frame(r_trend, xy = TRUE, na.rm = TRUE))
df_map[, Slope_1e3 := Slope * 1000]
df_sig <- df_map[Pval < 0.05]

# 修复：使用 terra::geom() 提取线要素坐标
basin_df <- as.data.frame(geom(as.lines(v_basin)))

lim_val <- quantile(abs(df_map$Slope_1e3), 0.99, na.rm = TRUE)
lim_val <- ceiling(lim_val * 2) / 2

p_ndvi <- ggplot() +
  geom_raster(data = df_map, aes(x = x, y = y, fill = Slope_1e3)) +
  geom_point(data = df_sig, aes(x = x, y = y), color = "black", size = 0.25, alpha = 0.55) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "#F7F7F7", high = "#1B7837",
    midpoint = 0,
    limits = c(-lim_val, lim_val),
    oob = scales::squish,
    name = expression(bold("NDVI Trend (" * 10^-3 ~ yr^-1 * ")"))
  ) +
  coord_fixed(expand = FALSE) +
  labs(
    x = "Longitude (°E)",
    y = "Latitude (°N)",
    caption = "Black dots indicate statistically significant trends (Mann-Kendall test, p < 0.05)."
  ) +
  theme_bw(base_family = my_font) +
  theme(
    axis.title = element_text(size = 15, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text  = element_text(size = 12),
    legend.position = "right",
    plot.caption = element_text(size = 11, hjust = 0),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9)
  )

out_png <- file.path(out_dir, "Fig9_NDVI_Trend_Slope_Map.png")
ggsave(out_png, plot = p_ndvi, width = 11.5, height = 6.2, dpi = 600, type = "cairo")
cat(sprintf(">>> NDVI 趋势斜率图已保存至: %s\n", out_png))