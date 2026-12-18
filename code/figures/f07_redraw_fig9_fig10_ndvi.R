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
# Script: 07_Redraw_Fig9_Fig10_NDVI.R
# Purpose: 基于已算好的 NDVI_TheilSen_MK_2000_2024.tif 和统计表，
#          生成高颜值双联 Fig. 9 (斜率+分级空间图) 与双联 Fig. 10 (显著性+增幅区间柱状图)
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(patchwork)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
in_dir    <- file.path(OUT_ROOT, "NDVI_Trend_Slope")
trend_tif <- file.path(in_dir, "NDVI_TheilSen_MK_2000_2024.tif")
stat_csv  <- file.path(in_dir, "NDVI_Trend_Slope_Summary.csv")
shp_basin <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

# 2. 读取数据
r_trend  <- rast(trend_tif)
dt_stats <- fread(stat_csv)
v_basin  <- project(vect(shp_basin), crs(r_trend))
basin_df <- as.data.frame(geom(as.lines(v_basin)))

df_map <- as.data.table(as.data.frame(r_trend, xy = TRUE, na.rm = TRUE))
df_map[, Slope_1e3 := Slope * 1000]
df_map[, Class := fifelse(Slope > 0 & Pval < 0.05,  "Significant increase (p < 0.05)",
                          fifelse(Slope > 0 & Pval >= 0.05, "Non-significant increase",
                                  fifelse(Slope <= 0 & Pval >= 0.05, "Non-significant decrease",
                                          "Significant decrease (p < 0.05)")))]
df_map[, Class := factor(Class, levels = c(
  "Significant increase (p < 0.05)",
  "Non-significant increase",
  "Non-significant decrease",
  "Significant decrease (p < 0.05)"
))]
df_sig <- df_map[Pval < 0.05]

# ==============================================================================
# Fig. 9: 双联空间图 (a) 趋势斜率 + 显著性打点, (b) 显著性分级空间图
# ==============================================================================
lim_val <- ceiling(quantile(abs(df_map$Slope_1e3), 0.99, na.rm = TRUE) * 2) / 2

p9a <- ggplot() +
  geom_raster(data = df_map, aes(x = x, y = y, fill = Slope_1e3)) +
  geom_point(data = df_sig, aes(x = x, y = y), color = "black", size = 0.22, alpha = 0.5) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_gradient2(
    low = "#B2182B", mid = "#F7F7F7", high = "#1B7837",
    midpoint = 0, limits = c(-lim_val, lim_val), oob = scales::squish,
    name = expression(bold("Slope (" * 10^-3 ~ yr^-1 * ")"))
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(a) Spatial distribution of NDVI trend slope (dots: p < 0.05)", x = NULL, y = "Latitude (°N)") +
  theme_bw(base_family = my_font) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text  = element_text(size = 11, color = "black"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text  = element_text(size = 11),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

p9b <- ggplot() +
  geom_raster(data = df_map, aes(x = x, y = y, fill = Class)) +
  geom_path(data = basin_df, aes(x = x, y = y, group = interaction(geom, part)), color = "black", linewidth = 0.5) +
  scale_fill_manual(
    values = c(
      "Significant increase (p < 0.05)"  = "#1B7837",
      "Non-significant increase"         = "#A6DBA0",
      "Non-significant decrease"         = "#F4A582",
      "Significant decrease (p < 0.05)"  = "#B2182B"
    ),
    name = "Trend Class"
  ) +
  coord_fixed(expand = FALSE) +
  labs(title = "(b) Spatial distribution of NDVI trend significance classes", x = "Longitude (°E)", y = "Latitude (°N)") +
  theme_bw(base_family = my_font) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text  = element_text(size = 11, color = "black"),
    legend.title = element_text(size = 12, face = "bold"),
    legend.text  = element_text(size = 11),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  )

p9 <- p9a / p9b
ggsave(file.path(in_dir, "Fig9_NDVI_Spatial_TwoPanel.png"), p9, width = 11.5, height = 10.5, dpi = 600, type = "cairo")

# ==============================================================================
# Fig. 10: 双联柱状图 (a) 显著性分类占比, (b) 斜率增幅区间占比
# ==============================================================================
reg_levels <- c(
  "Sanjiangyuan Region",
  "Source of the Yangtze River",
  "Source of the Yellow River",
  "Source of the Lancang River"
)
reg_short <- c("Sanjiangyuan", "Yangtze\nSource", "Yellow\nSource", "Lancang\nSource")

dt_stats[, Region_Short := factor(Region, levels = reg_levels, labels = reg_short)]

# (a) 显著性分类长表
dt_sig_long <- melt(
  dt_stats,
  id.vars = "Region_Short",
  measure.vars = c("Pct_Sig_Inc", "Pct_NonSig_Inc", "Pct_NonSig_Dec", "Pct_Sig_Dec"),
  variable.name = "Class", value.name = "Pct"
)
dt_sig_long[, Class := factor(Class,
                              levels = c("Pct_Sig_Dec", "Pct_NonSig_Dec", "Pct_NonSig_Inc", "Pct_Sig_Inc"),
                              labels = c("Significant decrease", "Non-significant decrease", "Non-significant increase", "Significant increase")
)]

p10a <- ggplot(dt_sig_long, aes(x = Region_Short, y = Pct, fill = Class)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.35) +
  scale_fill_manual(values = c(
    "Significant increase"     = "#1B7837",
    "Non-significant increase" = "#A6DBA0",
    "Non-significant decrease" = "#F4A582",
    "Significant decrease"     = "#B2182B"
  ), name = NULL) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  labs(title = "(a) Trend significance classes", x = NULL, y = "Area Percentage (%)") +
  theme_bw(base_family = my_font) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text  = element_text(size = 11.5, color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 10.5),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  ) +
  guides(fill = guide_legend(nrow = 2))

# (b) 斜率区间长表
dt_mag_long <- melt(
  dt_stats,
  id.vars = "Region_Short",
  measure.vars = c("Pct_Slope_lt0", "Pct_Slope_0_to_1", "Pct_Slope_1_to_2", "Pct_Slope_2_to_3", "Pct_Slope_gt3"),
  variable.name = "Range", value.name = "Pct"
)
dt_mag_long[, Range := factor(Range,
                              levels = c("Pct_Slope_lt0", "Pct_Slope_0_to_1", "Pct_Slope_1_to_2", "Pct_Slope_2_to_3", "Pct_Slope_gt3"),
                              labels = c("< 0", "0 - 1", "1 - 2", "2 - 3", "> 3")
)]

p10b <- ggplot(dt_mag_long, aes(x = Region_Short, y = Pct, fill = Range)) +
  geom_col(width = 0.62, color = "black", linewidth = 0.35) +
  scale_fill_manual(values = c(
    "< 0"   = "#D6604D",
    "0 - 1" = "#D9F0D3",
    "1 - 2" = "#74C476",
    "2 - 3" = "#238B45",
    "> 3"   = "#00441B"
  ), name = expression(bold("Slope (" * 10^-3 ~ yr^-1 * ")"))) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 102)) +
  labs(title = "(b) Trend slope magnitude ranges", x = NULL, y = "Area Percentage (%)") +
  theme_bw(base_family = my_font) +
  theme(
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text  = element_text(size = 11.5, color = "black"),
    legend.position = "bottom",
    legend.title = element_text(size = 10.5, face = "bold"),
    legend.text  = element_text(size = 10.5),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.8)
  ) +
  guides(fill = guide_legend(nrow = 2))

p10 <- p10a + p10b
ggsave(file.path(in_dir, "Fig10_NDVI_Bars_TwoPanel.png"), p10, width = 12.5, height = 5.6, dpi = 600, type = "cairo")

cat(">>> 双联 Fig. 9 和 Fig. 10 已全部生成并保存至:\n", in_dir, "\n")