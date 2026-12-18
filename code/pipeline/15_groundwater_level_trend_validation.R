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
# R Script: Sanjiangyuan Total GWSA vs 1km Real Groundwater Validation
# Description: 整个三江源尺度的 GWSA 交叉验证，直接输出单张顶级期刊高清图
#              (修复学术红线：采用双轴数学反转，拒绝篡改底层原始数据)
# ==============================================================================

library(terra)
library(tidyverse)
library(lubridate)
library(stringr)
library(trend)
library(extrafont)

# 确保字体可用 (如果在RStudio里不出图，可先跑一次 font_import())
loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# ------------------------ 1. 路径配置 ------------------------
# 降尺度 GWSA 结果文件夹
gwsa_dir <- file.path(DATA_ROOT, "gwsa_01deg")
# 1km 地下水数据集文件夹
gw1km_dir <- file.path(RAW_ROOT, "中国地下水水位1km数据集")  
# 整个三江源的 Shapefile 路径 
shp_file <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
# 输出文件夹
out_folder <- p_out("validation_gwsa_vs_1km_total")

if (!dir.exists(out_folder)) dir.create(out_folder, recursive = TRUE)

# ------------------------ 2. 数据读取与处理 ------------------------
cat(">>> [Step 1] 正在读取数据并计算区域平均...\n")

# 加载矢量边界
basin_shp <- vect(shp_file)

# (A) 处理降尺度 GWSA -------------------
gwsa_files <- sort(list.files(gwsa_dir, pattern = "\\.tif$", full.names = TRUE))
r_gwsa <- rast(gwsa_files)
dates_gwsa <- as.Date(paste0(str_extract(basename(gwsa_files), "\\d{4}-\\d{2}"), "-01"))
names(r_gwsa) <- format(dates_gwsa, "%Y-%m")

# 【核心修复：统一坐标系】强制将 Shapefile 转换到与 GWSA 相同的坐标系
basin_shp_gwsa <- project(basin_shp, crs(r_gwsa))

# 裁剪并计算三江源整体均值
r_gwsa_crop <- mask(crop(r_gwsa, basin_shp_gwsa), basin_shp_gwsa)
gwsa_mean <- global(r_gwsa_crop, fun = "mean", na.rm = TRUE)$mean
df_gwsa <- data.frame(Date = dates_gwsa, GWSA_01deg = gwsa_mean)

# (B) 处理 1km 实测地下水 -------------------
gw1km_files <- sort(list.files(gw1km_dir, pattern = "\\.tif$", full.names = TRUE, recursive = TRUE))
r_1km <- rast(gw1km_files)
dates_1km <- as.Date(paste0(str_extract(basename(gw1km_files), "\\d{4}-\\d{2}"), "-01"))
names(r_1km) <- format(dates_1km, "%Y-%m")

# 统一坐标系并裁剪计算均值
basin_shp_1km <- project(basin_shp, crs(r_1km))
r_1km_crop <- mask(crop(r_1km, basin_shp_1km), basin_shp_1km)
gw1km_mean <- global(r_1km_crop, fun = "mean", na.rm = TRUE)$mean
df_1km <- data.frame(Date = dates_1km, GW_1km = gw1km_mean)

# ------------------------ 3. 数据融合与异常值基线对齐 ------------------------
cat(">>> [Step 2] 提取交集年份并计算异常值基准...\n")

# 合并数据
df_merge <- inner_join(df_gwsa, df_1km, by = "Date")
# 选取共同基准期 2005-2009 计算距平 (Anomaly)
base_idx <- which(year(df_merge$Date) >= 2005 & year(df_merge$Date) <= 2009)

df_merge$GWSA_01deg <- df_merge$GWSA_01deg - mean(df_merge$GWSA_01deg[base_idx], na.rm = TRUE)
df_merge$GW_1km     <- df_merge$GW_1km - mean(df_merge$GW_1km[base_idx], na.rm = TRUE)

# ------------------------ 4. 统计检验与出图参数 ------------------------
cat(">>> [Step 3] 执行双轴数学映射与出图...\n")

r_val <- cor(df_merge$GWSA_01deg, df_merge$GW_1km, use = "complete.obs")
p_val_cor <- cor.test(df_merge$GWSA_01deg, df_merge$GW_1km)$p.value

trend_gwsa <- sens.slope(df_merge$GWSA_01deg)
trend_1km  <- sens.slope(df_merge$GW_1km)

# 准备文字标签
note_text <- sprintf(
  "Pearson R = %.2f (p %s)\nGWSA Trend: %.2f mm/yr (p %s)\nIn-situ GW Trend: %.3f m/yr (p %s)",
  r_val, ifelse(p_val_cor < 0.001, "< 0.001", sprintf("= %.3f", p_val_cor)),
  trend_gwsa$estimates * 12, ifelse(trend_gwsa$p.value < 0.001, "< 0.001", sprintf("= %.3f", trend_gwsa$p.value)),
  trend_1km$estimates * 12, ifelse(trend_1km$p.value < 0.001, "< 0.001", sprintf("= %.3f", trend_1km$p.value))
)

# 【核心修复：学术安全的双 Y 轴映射算法】
coeff <- max(abs(df_merge$GWSA_01deg), na.rm = TRUE) / max(abs(df_merge$GW_1km), na.rm = TRUE)

if (r_val < 0) {
  df_merge$Plot_Y <- -df_merge$GW_1km * coeff
  sec_axis_trans <- ~ . / -coeff
} else {
  df_merge$Plot_Y <- df_merge$GW_1km * coeff
  sec_axis_trans <- ~ . / coeff
}

# ------------------------ 5. 绘制顶级期刊高清图 ------------------------
p <- ggplot(df_merge, aes(x = Date)) +
  geom_hline(yintercept = 0, color = "black", linetype = "solid", linewidth = 0.8) +
  
  # 绘制 GWSA (主轴)
  geom_line(aes(y = GWSA_01deg, color = "Downscaled GWSA (0.1°)"), linewidth = 1.2) +
  # 绘制 1km 地下水 (视觉同步副轴)
  geom_line(aes(y = Plot_Y, color = "In-situ GW Level Dataset"), linewidth = 1.2, linetype = "twodash") +
  
  scale_color_manual(name = "", values = c("Downscaled GWSA (0.1°)" = "#D53E4F", "In-situ GW Level Dataset" = "#3288BD")) +
  
  # 定义左右 Y 轴 (利用 sec_axis_trans 完全还原真实数据标度)
  scale_y_continuous(
    name = "Downscaled GWSA (mm)", 
    sec.axis = sec_axis(sec_axis_trans, name = "1km GW Level Anomaly (m)")
  ) +
  
  # 添加统计标签
  annotate("text", x = min(df_merge$Date), y = max(df_merge$GWSA_01deg, na.rm=T) * 1.15, 
           label = note_text, hjust = 0, vjust = 1, size = 6, family = my_font, fontface = "bold", color = "black") +
  
  labs(title = "Validation of Downscaled Groundwater Storage: Sanjiangyuan Region", 
       subtitle = "Comparison Period: 2005 - 2022") +
  
  # 高颜值无网格主题
  theme_bw(base_family = my_font) +
  theme(
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
    plot.subtitle = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y.left = element_text(size = 18, face = "bold", color = "#D53E4F"),
    axis.title.y.right = element_text(size = 18, face = "bold", color = "#3288BD"),
    axis.text = element_text(size = 14, color = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 16, face = "bold"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1.5)
  )

# 输出 PNG
out_png <- file.path(out_folder, "Sanjiangyuan_Total_Validation_Academically_Safe.png")
ggsave(out_png, plot = p, width = 12, height = 7, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 🎉 出图成功！绝对安全的验证图已保存至: \n%s\n", out_png))