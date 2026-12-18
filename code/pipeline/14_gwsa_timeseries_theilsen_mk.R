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
# R Script: 25_GWSA_Trend_Analysis_Sanjiangyuan.R
# Description: GWSA 区域平均时序折线图 & Theil-Sen + Mann-Kendall 空间趋势分析
# ==============================================================================

# 如果没有这些包，请先运行: install.packages(c("trend", "data.table", "ggplot2", "extrafont"))
library(terra)
library(trend)
library(data.table)
library(ggplot2)
library(stringr)
library(extrafont)

# 加载 Windows 字体 (用于时代新罗马)
loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置 ------------------------------------------------------------------
output_root <- DATA_ROOT
gwsa_dir    <- file.path(output_root, "gwsa_01deg")

# 创建用于存放分析图表的输出文件夹
trend_out_dir <- file.path(output_root, "Analysis_Trend_Sanjiangyuan")
if (!dir.exists(trend_out_dir)) dir.create(trend_out_dir, recursive = TRUE)

# 2. 加载 GWSA 栅格时间序列 ----------------------------------------------------
cat(">>> [Step 1] 加载 GWSA 高分辨率时间序列...\n")
gwsa_files <- sort(list.files(gwsa_dir, pattern = "\\.tif$", full.names = TRUE))
if (length(gwsa_files) == 0) stop("未找到 GWSA 数据！请检查路径。")

r_gwsa <- rast(gwsa_files)
dates_str <- str_extract(basename(gwsa_files), "\\d{4}-\\d{2}")
dates_obj <- as.Date(paste0(dates_str, "-01"))
names(r_gwsa) <- dates_str

# ==============================================================================
# 模块 A：区域平均时序折线图 (Regional Average Time-Series)
# ==============================================================================
cat(">>> [Step 2] 计算三江源区域平均 GWSA 时序...\n")

# 计算每个月的空间平均值
regional_mean <- global(r_gwsa, fun = "mean", na.rm = TRUE)

# 构建用于画图的数据表
dt_ts <- data.table(
  Date = dates_obj,
  GWSA = regional_mean$mean
)

# 计算整体线性趋势 (Theil-Sen 斜率，用于在图上标注)
ts_sen <- sens.slope(dt_ts$GWSA)
ts_mk  <- mk.test(dt_ts$GWSA)
slope_yr <- ts_sen$estimates * 12 # 转换为 mm/yr
p_val    <- ts_mk$p.value

# 绘制顶级时序折线图
cat("    正在绘制时序折线图...\n")
p_ts <- ggplot(dt_ts, aes(x = Date, y = GWSA)) +
  # 0 刻度基准线
  geom_hline(yintercept = 0, linetype = "solid", color = "black", linewidth = 0.8) +
  # 真实波动折线
  geom_line(color = "#3288BD", linewidth = 1) +
  geom_point(color = "#3288BD", size = 1.5, alpha = 0.8) +
  # 拟合平滑趋势线 (LOESS)
  geom_smooth(method = "loess", span = 0.2, color = "#D53E4F", fill = "#FDAE61", alpha = 0.3, linewidth = 1.2) +
  # 标注趋势结果
  annotate("text", x = min(dt_ts$Date), y = max(dt_ts$GWSA, na.rm=TRUE) * 0.9, 
           label = sprintf("Regional Trend: %.2f mm/yr\nMann-Kendall p-value: %.3f", slope_yr, p_val),
           hjust = 0, vjust = 1, size = 6, family = my_font, fontface = "bold") +
  labs(title = "Regional Average Groundwater Storage Anomaly (GWSA)",
       subtitle = "Sanjiangyuan Region (2002 - 2024)",
       x = "Year", y = "GWSA (mm)") +
  scale_x_date(date_breaks = "2 years", date_labels = "%Y") +
  theme_bw() +
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
    plot.subtitle = element_text(size = 16, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    panel.grid.major.x = element_line(color = "grey80", linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1.2)
  )

out_ts_png <- file.path(trend_out_dir, "Regional_GWSA_TimeSeries.png")
ggsave(out_ts_png, plot = p_ts, width = 12, height = 6, dpi = 600, type = "cairo")
cat(sprintf(">>> 时序图已保存至: %s\n", out_ts_png))


# ==============================================================================
# 模块 B：Theil-Sen 斜率与 Mann-Kendall 空间显著性检验 (Spatial Trend)
# ==============================================================================
cat("\n>>> [Step 3] 正在逐像素执行 Theil-Sen & Mann-Kendall 检验...\n")
cat("    (包含数万个像元的时间序列计算，请耐心等待 1-3 分钟)...\n")

# 自定义函数：计算每个像素的 Sen 斜率(mm/yr) 和 MK p值
calc_trend <- function(y) {
  # 如果有效数据不足一半，跳过计算返回 NA
  if (sum(!is.na(y)) < length(y) * 0.5) return(c(NA, NA)) 
  
  # Theil-Sen 趋势估计
  sen <- sens.slope(y)
  # Mann-Kendall 显著性检验
  mk <- mk.test(y)
  
  # sen$estimates 是每月变化率，乘以 12 转为 每年变化率 (mm/yr)
  slope_annual <- sen$estimates * 12
  p_value <- mk$p.value
  
  return(c(slope_annual, p_value))
}

# 运用 terra::app 进行并行计算
r_trend <- app(r_gwsa, fun = calc_trend)
names(r_trend) <- c("Trend_mm_yr", "P_Value")

# 提取显著变化的区域 (例如 p < 0.05)
# 若 p < 0.05 保留斜率，否则设为 NA (也可设为保留所有，只是打点标记，这里用掩膜展示)
r_sig_trend <- ifel(r_trend[["P_Value"]] < 0.05, r_trend[["Trend_mm_yr"]], NA)
names(r_sig_trend) <- "Significant_Trend"

# 保存 TIF，方便你在 ArcGIS 中做更复杂的制图
writeRaster(r_sig_trend, file.path(trend_out_dir, "GWSA_Significant_Trend_05.tif"), overwrite=TRUE)

# 用 R 语言直接绘制顶级空间分布图
cat("    正在绘制空间显著性趋势地图...\n")
df_trend <- as.data.frame(r_sig_trend, xy = TRUE, na.rm = TRUE)

# 获取最大绝对值，用于对称红蓝色带
max_abs <- max(abs(df_trend$Significant_Trend), na.rm = TRUE)

p_map <- ggplot(df_trend, aes(x = x, y = y, fill = Significant_Trend)) +
  geom_raster() +
  # 经典的红白蓝水文色带：红色代表地下水枯竭，蓝色代表地下水增加
  scale_fill_gradientn(
    colors = c("#D73027", "#F46D43", "#FDAE61", "#FFFFFF", "#ABDDA4", "#74ADD1", "#4575B4"),
    values = scales::rescale(c(-max_abs, -max_abs/2, -max_abs/4, 0, max_abs/4, max_abs/2, max_abs)),
    name = "Trend (mm/yr)\np < 0.05",
    limits = c(-max_abs, max_abs)
  ) +
  labs(title = "Spatial Trend of Groundwater Storage Anomaly (GWSA)",
       subtitle = "Significant Theil-Sen Slopes (Mann-Kendall p < 0.05)",
       x = "Longitude", y = "Latitude") +
  coord_fixed() +
  theme_bw() +
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5),
    plot.subtitle = element_text(size = 16, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 14),
    legend.position = "right",
    legend.key.height = unit(1.5, "cm"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1.2)
  )

out_map_png <- file.path(trend_out_dir, "Spatial_Significant_Trend_Map.png")
ggsave(out_map_png, plot = p_map, width = 11, height = 7, dpi = 600, type = "cairo")
cat(sprintf(">>> 空间趋势图已保存至: %s\n", out_map_png))
cat("\n>>> 🎉 分析与出图全流程完毕！恭喜获得顶级图表！\n")