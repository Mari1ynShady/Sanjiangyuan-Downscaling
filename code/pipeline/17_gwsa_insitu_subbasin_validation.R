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
# R Script: 17_Sanjiangyuan_SubBasin_GWSA_Validation_Safe.R
# Description: 三江源三大子流域 GWSA 原位独立验证 (完美三联图)
#              (修复学术红线：采用双轴数学反转，拒绝篡改底层原始数据)
# ==============================================================================

library(terra)
library(tidyverse)
library(lubridate)
library(stringr)
library(patchwork)
library(trend)
library(extrafont)

# ------------------------ 1. 基础配置 ------------------------
loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

gwsa_dir   <- file.path(DATA_ROOT, "gwsa_01deg")
gw1km_dir  <- file.path(RAW_ROOT, "中国地下水水位1km数据集")
# 注意：这里用的是子流域的 Shapefile (Drainage_Basin.shp)
shp_path   <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")
out_folder <- p_out("validation_gwsa_subbasin")

if (!dir.exists(out_folder)) dir.create(out_folder, recursive = TRUE)

# ------------------------ 2. 数据读取与预处理 ------------------------
cat(">>> [Step 1] 正在读取全局数据...\n")

# 加载矢量边界
basin_shp <- vect(shp_path)
# 获取子流域名称 (根据你的shp文件属性，这里假设是以NAME等字段区分，若不同请自行修改)
# 假设你的矢量有三个多边形，分别对应长江、黄河、澜沧江
basin_names <- c("Yangtze River", "Yellow River", "Lancang River")

# 读取GWSA
gwsa_files <- sort(list.files(gwsa_dir, pattern = "\\.tif$", full.names = TRUE))
r_gwsa <- rast(gwsa_files)
dates_gwsa <- as.Date(paste0(str_extract(basename(gwsa_files), "\\d{4}-\\d{2}"), "-01"))
names(r_gwsa) <- format(dates_gwsa, "%Y-%m")

# 读取1km地下水
gw1km_files <- sort(list.files(gw1km_dir, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE))
r_1km <- rast(gw1km_files)
dates_1km <- as.Date(paste0(str_extract(basename(gw1km_files), "\\d{4}-\\d{2}"), "-01"))
names(r_1km) <- format(dates_1km, "%Y-%m")

# 统一坐标系
basin_shp_gwsa <- project(basin_shp, crs(r_gwsa))
basin_shp_1km  <- project(basin_shp, crs(r_1km))

# ------------------------ 3. 核心计算与绘图函数 ------------------------
validate_single_basin <- function(idx) {
  b_name <- basin_names[idx]
  cat(sprintf(">>> [Step 2] 正在处理: %s...\n", b_name))
  
  # 提取单个子流域的多边形
  single_shp_gwsa <- basin_shp_gwsa[idx, ]
  single_shp_1km  <- basin_shp_1km[idx, ]
  
  # 裁剪并计算均值
  gwsa_crop <- mask(crop(r_gwsa, single_shp_gwsa), single_shp_gwsa)
  gwsa_mean <- global(gwsa_crop, fun = "mean", na.rm = TRUE)$mean
  
  gw1km_crop <- mask(crop(r_1km, single_shp_1km), single_shp_1km)
  gw1km_mean <- global(gw1km_crop, fun = "mean", na.rm = TRUE)$mean
  
  # 合并数据并计算基线距平 (2005-2009)
  df <- data.frame(Date = dates_gwsa, GWSA = gwsa_mean) %>%
    inner_join(data.frame(Date = dates_1km, GW1km = gw1km_mean), by = "Date")
  
  base_idx <- which(year(df$Date) >= 2005 & year(df$Date) <= 2009)
  df$GWSA  <- df$GWSA - mean(df$GWSA[base_idx], na.rm = TRUE)
  df$GW1km <- df$GW1km - mean(df$GW1km[base_idx], na.rm = TRUE)
  
  # 统计检验
  r_val <- cor(df$GWSA, df$GW1km, use = "complete.obs")
  p_val_cor <- cor.test(df$GWSA, df$GW1km)$p.value
  trend_gwsa <- sens.slope(df$GWSA)
  trend_1km  <- sens.slope(df$GW1km)
  
  note_text <- sprintf(
    "Pearson R = %.2f (p %s)\nGWSA Trend: %.2f mm/yr (p %s)\nIn-situ GW Trend: %.3f m/yr (p %s)",
    r_val, ifelse(p_val_cor < 0.001, "< 0.001", sprintf("= %.3f", p_val_cor)),
    trend_gwsa$estimates * 12, ifelse(trend_gwsa$p.value < 0.001, "< 0.001", sprintf("= %.3f", trend_gwsa$p.value)),
    trend_1km$estimates * 12, ifelse(trend_1km$p.value < 0.001, "< 0.001", sprintf("= %.3f", trend_1km$p.value))
  )
  
  # 【核心安全双轴映射】
  coeff <- max(abs(df$GWSA), na.rm = TRUE) / max(abs(df$GW1km), na.rm = TRUE)
  if (r_val < 0) {
    df$Plot_Y <- -df$GW1km * coeff
    sec_axis_trans <- ~ . / -coeff
  } else {
    df$Plot_Y <- df$GW1km * coeff
    sec_axis_trans <- ~ . / coeff
  }
  
  # 绘制子图
  p <- ggplot(df, aes(x = Date)) +
    geom_hline(yintercept = 0, color = "black", linetype = "solid", linewidth = 0.8) +
    geom_line(aes(y = GWSA, color = "Downscaled GWSA (0.1°)"), linewidth = 1.2) +
    geom_line(aes(y = Plot_Y, color = "In-situ GW Level Dataset"), linewidth = 1.2, linetype = "twodash") +
    scale_color_manual(name = "colour", values = c("Downscaled GWSA (0.1°)" = "#D53E4F", "In-situ GW Level Dataset" = "#3288BD")) +
    scale_y_continuous(
      name = "Downscaled GWSA (mm)", 
      sec.axis = sec_axis(sec_axis_trans, name = "GW Level Anomaly (m)")
    ) +
    annotate("text", x = min(df$Date), y = max(df$GWSA, na.rm=T) * 1.15, 
             label = note_text, hjust = 0, vjust = 1, size = 5, family = my_font, fontface = "bold", color = "black") +
    labs(title = b_name) +
    theme_bw(base_family = my_font) +
    theme(
      plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
      axis.title.x = element_blank(),
      axis.title.y.left = element_text(size = 14, face = "bold", color = "#D53E4F"),
      axis.title.y.right = element_text(size = 14, face = "bold", color = "#3288BD"),
      axis.text = element_text(size = 12, color = "black"),
      panel.grid = element_blank(),
      panel.border = element_rect(color = "black", linewidth = 1.2)
    )
  
  return(p)
}

# ------------------------ 4. 批量执行与拼图 ------------------------
cat(">>> [Step 3] 批量处理三大流域并拼图...\n")

plot_list <- lapply(1:3, validate_single_basin)

# 使用 patchwork 垂直拼接
combined_plot <- wrap_plots(plot_list, ncol = 1) +
  plot_annotation(
    title = "Independent Validation of Downscaled Groundwater Storage Anomalies",
    subtitle = "Sanjiangyuan Region, 2005-01-01 to 2022-12-01",
    theme = theme(
      plot.title = element_text(face = "bold", size = 20, hjust = 0.5, family = my_font),
      plot.subtitle = element_text(size = 16, hjust = 0.5, family = my_font)
    )
  ) +
  plot_layout(guides = "collect") & # 收集公共图例放到底部
  theme(legend.position = "bottom", 
        legend.title = element_text(size = 16, face="bold", family = my_font), 
        legend.text = element_text(size=14, family = my_font))

# 输出 PNG
out_png <- file.path(out_folder, "Sanjiangyuan_SubBasin_Validation_Safe.png")
ggsave(out_png, plot = combined_plot, width = 12, height = 15, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 🎉 出图成功！三联图已保存至: \n%s\n", out_png))