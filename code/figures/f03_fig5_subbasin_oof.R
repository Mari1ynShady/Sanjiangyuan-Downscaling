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
# Script: 03_Upgrade_Fig5_SubBasin_OOF.R
# Purpose: 使用留一年时间块交叉验证的样本外预测结果，进行三大子流域独立评估
#          (直接回应 R2 #9 关于子流域 NSE > 0.996 的质疑)
# ==============================================================================

library(data.table)
library(terra)
library(ggplot2)
library(scales)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 路径配置
output_root <- DATA_ROOT
loyo_rds    <- file.path(output_root, "Validation_Results_Sanjiangyuan/Strict_Time_Block_Validation/leave_one_year_predictions.rds")
shp_path    <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")
out_dir     <- file.path(OUT_ROOT, "Fig5_SubBasin_OOF")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 1. 读取留一年样本外预测结果
if (!file.exists(loyo_rds)) stop("找不到 leave_one_year_predictions.rds，请检查路径！")
dt_oof <- as.data.table(readRDS(loyo_rds))

# 2. 空间匹配三大子流域
v_basin <- vect(shp_path)
if (crs(v_basin) == "") crs(v_basin) <- "EPSG:4326"
v_basin <- project(v_basin, "EPSG:4326")

# 去重坐标加速空间匹配
uniq_xy <- unique(dt_oof[, .(x, y)])
pts <- vect(as.matrix(uniq_xy), crs = "EPSG:4326")
ext_df <- extract(v_basin, pts)

# 自动识别流域名称字段
basin_col <- intersect(c("Basin", "NAME", "Name", "name"), names(ext_df))[1]
if (is.na(basin_col)) stop("无法自动识别流域名称列，请检查 Shapefile 属性表: ", paste(names(ext_df), collapse = ", "))

uniq_xy[, Basin_Raw := as.character(ext_df[[basin_col]])]
dt_eval <- merge(dt_oof, uniq_xy, by = c("x", "y"), all.x = TRUE)
dt_eval <- dt_eval[!is.na(Basin_Raw)]

# 规范化英文流域名称（与 R1 #5 要求一致）
dt_eval[Basin_Raw %in% c("长江源", "长江", "Yangtze River", "Yangtze River Basin"), Basin := "Source of the Yangtze River"]
dt_eval[Basin_Raw %in% c("黄河源", "黄河", "Yellow River", "Yellow River Basin"),   Basin := "Source of the Yellow River"]
dt_eval[Basin_Raw %in% c("澜沧江", "澜沧江源", "Lancang River", "Lancang River Basin"), Basin := "Source of the Lancang River"]

dt_eval <- dt_eval[!is.na(Basin)]
dt_eval[, Basin := factor(Basin, levels = c(
  "Source of the Yangtze River",
  "Source of the Yellow River",
  "Source of the Lancang River"
))]

# 3. 计算三大子流域样本外指标
metrics_dt <- dt_eval[, .(
  N    = .N,
  R    = cor(Obs, Sim),
  RMSE = sqrt(mean((Obs - Sim)^2)),
  MAE  = mean(abs(Obs - Sim)),
  NSE  = 1 - sum((Obs - Sim)^2) / sum((Obs - mean(Obs))^2)
), by = Basin]

print(metrics_dt)
fwrite(metrics_dt, file.path(out_dir, "Fig5_SubBasin_OOF_Metrics.csv"))

metrics_dt[, Label := sprintf("R = %.3f\nRMSE = %.2f mm\nNSE = %.3f", R, RMSE, NSE)]

# 4. 绘图
climate_colors <- c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598",
                    "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142")

p_basin <- ggplot(dt_eval, aes(x = Obs, y = Sim)) +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 0.9) +
  geom_hex(bins = 75) +
  scale_fill_gradientn(
    colours = climate_colors,
    trans = "log10",
    name = "Count",
    breaks = c(1, 10, 100, 1000),
    labels = comma_format(accuracy = 1)
  ) +
  geom_label(
    data = metrics_dt,
    aes(label = Label, x = min(dt_eval$Obs), y = max(dt_eval$Sim)),
    hjust = 0, vjust = 1, size = 5.2, fontface = "bold", alpha = 0.85,
    family = my_font
  ) +
  facet_wrap(~ Basin, ncol = 3) +
  labs(
    x = expression("Observed GRACE/GRACE-FO TWSA (mm)"),
    y = expression("Out-of-Fold Predicted TWSA (mm)")
  ) +
  theme_bw() +
  theme(
    text = element_text(family = my_font),
    axis.title = element_text(size = 18, face = "bold"),
    axis.text = element_text(size = 14, color = "black"),
    strip.text = element_text(size = 16, face = "bold"),
    strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.9),
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9)
  )

out_png <- file.path(out_dir, "Fig5_SubBasin_OOF_Validation_Revised.png")
ggsave(out_png, plot = p_basin, width = 15, height = 5.8, dpi = 600, type = "cairo")
cat(sprintf(">>> Fig. 5 (样本外子流域验证) 已保存至: %s\n", out_png))