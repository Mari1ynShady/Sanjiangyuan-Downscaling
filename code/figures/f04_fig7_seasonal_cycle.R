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
# Script: 04_Seasonal_Cycle_Analysis.R
# Purpose: 计算三江源及三大子流域 TWSA 与广义 GWSA 的月气候态、季节振幅与相位差
#          (直接回应 Reviewer 2 Comment #5，严格截断至 2002-04 至 2024-12)
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(stringr)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
output_root <- DATA_ROOT
twsa_dir    <- file.path(output_root, "twsa_01deg")
gwsa_dir    <- file.path(output_root, "gwsa_01deg")
shp_sjy     <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
shp_basin   <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

out_dir     <- file.path(OUT_ROOT, "Seasonal_Cycle_Analysis")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 读取栅格与矢量
cat(">>> [Step 1] 读取 0.1° TWSA 和 广义 GWSA 栅格...\n")
twsa_files <- sort(list.files(twsa_dir, pattern = "\\.tif$", full.names = TRUE))
gwsa_files <- sort(list.files(gwsa_dir, pattern = "\\.tif$", full.names = TRUE))

r_twsa <- rast(twsa_files)
r_gwsa <- rast(gwsa_files)
dates_twsa <- as.Date(paste0(str_extract(basename(twsa_files), "\\d{4}-\\d{2}"), "-01"))
dates_gwsa <- as.Date(paste0(str_extract(basename(gwsa_files), "\\d{4}-\\d{2}"), "-01"))

v_sjy   <- project(vect(shp_sjy), crs(r_twsa))
v_basin <- project(vect(shp_basin), crs(r_twsa))

# 自动识别流域名称字段
basin_col <- intersect(c("Basin", "NAME", "Name", "name"), names(v_basin))[1]
if (is.na(basin_col)) stop("无法自动识别流域名称列，请检查 Drainage_Basin.shp 属性表。")

map_basin_name <- function(x) {
  x <- as.character(x)
  ifelse(x %in% c("长江源", "长江", "Yangtze River", "Yangtze River Basin"), "Source of the Yangtze River",
         ifelse(x %in% c("黄河源", "黄河", "Yellow River", "Yellow River Basin"),   "Source of the Yellow River",
                ifelse(x %in% c("澜沧江", "澜沧江源", "Lancang River", "Lancang River Basin"), "Source of the Lancang River", x)))
}

# 3. 提取各区域月度均值时序
extract_regional_ts <- function(r_stack, dates_vec, var_label) {
  res_list <- list()
  # 全区
  m_all <- global(mask(crop(r_stack, v_sjy), v_sjy), "mean", na.rm = TRUE)$mean
  res_list[["All"]] <- data.table(Region = "Sanjiangyuan Region", Date = dates_vec, Value = m_all, Variable = var_label)
  
  # 三大子流域
  b_raw <- unique(as.character(v_basin[[basin_col]][[1]]))
  for (b in b_raw) {
    sub_v <- v_basin[v_basin[[basin_col]][[1]] == b, ]
    m_sub <- global(mask(crop(r_stack, sub_v), sub_v), "mean", na.rm = TRUE)$mean
    res_list[[b]] <- data.table(Region = map_basin_name(b), Date = dates_vec, Value = m_sub, Variable = var_label)
  }
  rbindlist(res_list)
}

cat(">>> [Step 2] 计算各流域月度气候态与季节指标...\n")
dt_twsa <- extract_regional_ts(r_twsa, dates_twsa, "Reconstructed TWSA")
dt_gwsa <- extract_regional_ts(r_gwsa, dates_gwsa, "Generalized GWSA")
dt_all  <- rbindlist(list(dt_twsa, dt_gwsa))

# 严格截断至 2002-04 至 2024-12
dt_all  <- dt_all[Date >= as.Date("2002-04-01") & Date <= as.Date("2024-12-31")]
dt_all[, Month := as.integer(format(Date, "%m"))]

region_levels <- c(
  "Sanjiangyuan Region",
  "Source of the Yangtze River",
  "Source of the Yellow River",
  "Source of the Lancang River"
)
dt_all[, Region := factor(Region, levels = region_levels)]

# 月气候态统计 (均值与标准差)
dt_clim <- dt_all[, .(
  Mean = mean(Value, na.rm = TRUE),
  SD   = sd(Value, na.rm = TRUE)
), by = .(Region, Variable, Month)]

# 季节特征汇总表 (振幅、峰值月、谷值月)
dt_summary <- dt_clim[, .(
  Peak_Month    = Month[which.max(Mean)],
  Peak_Val_mm   = max(Mean),
  Trough_Month  = Month[which.min(Mean)],
  Trough_Val_mm = min(Mean),
  Amplitude_mm  = max(Mean) - min(Mean)
), by = .(Region, Variable)]

print(dt_summary)
fwrite(dt_clim,    file.path(out_dir, "Seasonal_Climatology_Monthly.csv"))
fwrite(dt_summary, file.path(out_dir, "Seasonal_Amplitude_Phase_Summary.csv"))

# 4. 绘制季节循环图 (2x2 分面，含 ±1 SD 阴影带)
panel_labels <- c(
  "Sanjiangyuan Region"         = "(a) Sanjiangyuan Region",
  "Source of the Yangtze River" = "(b) Source of the Yangtze River",
  "Source of the Yellow River"  = "(c) Source of the Yellow River",
  "Source of the Lancang River" = "(d) Source of the Lancang River"
)

p_season <- ggplot(dt_clim, aes(x = Month, y = Mean, color = Variable, fill = Variable)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
  geom_ribbon(aes(ymin = Mean - SD, ymax = Mean + SD), alpha = 0.16, color = NA) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 2.4) +
  scale_color_manual(values = c("Reconstructed TWSA" = "#D95F02", "Generalized GWSA" = "#1F78B4")) +
  scale_fill_manual(values  = c("Reconstructed TWSA" = "#D95F02", "Generalized GWSA" = "#1F78B4")) +
  scale_x_continuous(breaks = 1:12, labels = month.abb) +
  facet_wrap(~ Region, ncol = 2, scales = "free_y", labeller = labeller(Region = panel_labels)) +
  labs(
    x = "Month",
    y = "Water Storage Anomaly (mm)",
    color = NULL,
    fill = NULL
  ) +
  theme_bw(base_family = my_font) +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    strip.text = element_text(size = 14, face = "bold"),
    strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.8),
    legend.position = "bottom",
    legend.text = element_text(size = 14, face = "bold"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9)
  )

out_png <- file.path(out_dir, "Fig_Seasonal_Cycle_TWSA_GWSA.png")
ggsave(out_png, plot = p_season, width = 12.5, height = 8.5, dpi = 600, type = "cairo")
cat(sprintf(">>> 季节循环分析完成！图件已保存至: %s\n", out_png))