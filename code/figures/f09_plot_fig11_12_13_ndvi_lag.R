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
# Script: 09_Plot_Fig11_12_13_NDVI_Lag.R
# Purpose: 基于 08 脚本生成的 NDVI_Lag_Deseason_FDR_Results.tif，
#          输出 600 dpi 高清 PNG 版 Fig. 11, Fig. 12, Fig. 13 及主导因子统计表
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(patchwork)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
out_dir   <- file.path(OUT_ROOT, "NDVI_Lag_Deseason_FDR")
res_tif   <- file.path(out_dir, "NDVI_Lag_Deseason_FDR_Results.tif")
shp_basin <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

# 2. 读取栅格与流域边界
r_res    <- rast(res_tif)
v_basin  <- project(vect(shp_basin), crs(r_res))
basin_df <- as.data.frame(geom(as.lines(v_basin)))

df <- as.data.table(as.data.frame(r_res, xy = TRUE, na.rm = TRUE))

# 主导因子分类（严格基于 BH-FDR q < 0.05）
df[, Dom_Class := fifelse(
  TWSA_qFDR < 0.05 & GWSA_qFDR < 0.05, "Co-dominated",
  fifelse(TWSA_qFDR < 0.05 & GWSA_qFDR >= 0.05, "TWSA-dominated",
          fifelse(TWSA_qFDR >= 0.05 & GWSA_qFDR < 0.05, "GWSA-dominated",
                  "Non-significant"))
)]
df[, Dom_Class := factor(Dom_Class, levels = c(
  "TWSA-dominated", "Co-dominated", "GWSA-dominated", "Non-significant"
))]

# 打印并保存主导因子占比（含全部有效像元占比 & 仅显著像元内占比）
dom_stats <- df[, .(Count = .N), by = Dom_Class][order(Dom_Class)]
dom_stats[, Pct_All_Valid := Count / sum(Count) * 100]
sig_total <- sum(dom_stats[Dom_Class != "Non-significant"]$Count)
dom_stats[, Pct_Among_Sig := ifelse(Dom_Class == "Non-significant", NA_real_, Count / sig_total * 100)]
print(dom_stats)
fwrite(dom_stats, file.path(out_dir, "Fig13_Dominant_Class_Summary.csv"))

# 通用底图主题
base_map_theme <- theme_bw(base_family = my_font) +
  theme(
    plot.title   = element_text(size = 14, face = "bold", hjust = 0),
    axis.title   = element_text(size = 13, face = "bold"),
    axis.text    = element_text(size = 11, color = "black"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text  = element_text(size = 11),
    panel.grid   = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

# ==============================================================================
# Fig. 11: 去季节性+去趋势滞后偏相关系数空间分布 (黑点表示 BH-FDR q < 0.05)
# ==============================================================================
r_lim <- max(quantile(abs(c(df$GWSA_r, df$TWSA_r)), 0.995, na.rm = TRUE), 0.35)
r_lim <- ceiling(r_lim * 20) / 20

p11a <- ggplot() +
  geom_raster(data = df, aes(x = x, y = y, fill = GWSA_r)) +
  geom_point(data = df[GWSA_qFDR < 0.05], aes(x = x, y = y), color = "black", size = 0.25, alpha = 0.65) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
    midpoint = 0, limits = c(-r_lim, r_lim), oob = scales::squish,
    name = "Partial r"
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(a) NDVI vs. Generalized GWSA (dots: FDR q < 0.05)", x = NULL, y = "Latitude (°N)") +
  base_map_theme

p11b <- ggplot() +
  geom_raster(data = df, aes(x = x, y = y, fill = TWSA_r)) +
  geom_point(data = df[TWSA_qFDR < 0.05], aes(x = x, y = y), color = "black", size = 0.25, alpha = 0.65) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "#F7F7F7", high = "#2166AC",
    midpoint = 0, limits = c(-r_lim, r_lim), oob = scales::squish,
    name = "Partial r"
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(b) NDVI vs. Reconstructed TWSA (dots: FDR q < 0.05)", x = "Longitude (°E)", y = "Latitude (°N)") +
  base_map_theme

p11 <- p11a / p11b + plot_layout(guides = "collect")
ggsave(file.path(out_dir, "Fig11_Partial_Corr_Deseason_FDR.png"), p11, width = 11.2, height = 10.2, dpi = 600)

# ==============================================================================
# Fig. 12: 主导滞后期空间分布 (单位: months；仅彩色显示 FDR q < 0.05，其余浅灰)
# ==============================================================================
p12a <- ggplot() +
  geom_raster(data = df, aes(x = x, y = y), fill = "grey90") +
  geom_raster(data = df[GWSA_qFDR < 0.05], aes(x = x, y = y, fill = GWSA_lag)) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_distiller(
    palette = "YlGnBu", direction = 1, limits = c(0, 12), breaks = c(0, 3, 6, 9, 12),
    name = "Lag Time\n(months)"
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(a) Dominant lag time of NDVI response to Generalized GWSA (FDR q < 0.05)", x = NULL, y = "Latitude (°N)") +
  base_map_theme

p12b <- ggplot() +
  geom_raster(data = df, aes(x = x, y = y), fill = "grey90") +
  geom_raster(data = df[TWSA_qFDR < 0.05], aes(x = x, y = y, fill = TWSA_lag)) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_distiller(
    palette = "YlGnBu", direction = 1, limits = c(0, 12), breaks = c(0, 3, 6, 9, 12),
    name = "Lag Time\n(months)"
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(b) Dominant lag time of NDVI response to Reconstructed TWSA (FDR q < 0.05)", x = "Longitude (°E)", y = "Latitude (°N)") +
  base_map_theme

p12 <- p12a / p12b + plot_layout(guides = "collect")
ggsave(file.path(out_dir, "Fig12_Lag_Time_Deseason_FDR.png"), p12, width = 11.2, height = 10.2, dpi = 600)

# ==============================================================================
# Fig. 13: 主导水储量指标空间分布 (基于 FDR q < 0.05)
# ==============================================================================
p13 <- ggplot() +
  geom_raster(data = df, aes(x = x, y = y, fill = Dom_Class)) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.55) +
  scale_fill_manual(
    values = c(
      "TWSA-dominated"  = "#E6550D",
      "Co-dominated"    = "#FDAE6B",
      "GWSA-dominated"  = "#2171B5",
      "Non-significant" = "grey90"
    ),
    name = "Dominant Indicator\n(FDR q < 0.05)"
  ) +
  coord_fixed(expand = FALSE) +
  labs(x = "Longitude (°E)", y = "Latitude (°N)") +
  base_map_theme

ggsave(file.path(out_dir, "Fig13_Dominant_Factor_Deseason_FDR.png"), p13, width = 11.2, height = 5.8, dpi = 600)

cat(">>> 三张 600 dpi 高清 PNG 已全部生成并保存至:\n", out_dir, "\n")