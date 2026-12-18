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
# Script: 05_Redraw_Fig7_TimeSeries.R
# Purpose: 高清重绘长期时序图 (补全 a-d 编号、解决文字与折线重叠、规范流域名称)
#          (直接回应 Scientific Editor 意见，严格截断至 2002-04 至 2024-12)
# ==============================================================================

library(terra)
library(data.table)
library(ggplot2)
library(stringr)
library(trend)
library(extrafont)

loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径配置
output_root <- DATA_ROOT
grace_dir   <- file.path(output_root, "grace_twsa")
twsa_dir    <- file.path(output_root, "twsa_01deg")
gwsa_dir    <- file.path(output_root, "gwsa_01deg")
shp_sjy     <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
shp_basin   <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

out_dir     <- file.path(OUT_ROOT, "Fig7_TimeSeries_Revised")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 读取数据
cat(">>> [Step 1] 读取 GRACE、降尺度 TWSA 与 广义 GWSA...\n")
grace_files <- sort(list.files(grace_dir, pattern = "\\.tif$", full.names = TRUE))
twsa_files  <- sort(list.files(twsa_dir,  pattern = "\\.tif$", full.names = TRUE))
gwsa_files  <- sort(list.files(gwsa_dir,  pattern = "\\.tif$", full.names = TRUE))

r_grace <- rast(grace_files)
r_twsa  <- rast(twsa_files)
r_gwsa  <- rast(gwsa_files)

dates_grace <- as.Date(paste0(gsub("_", "-", str_extract(basename(grace_files), "\\d{4}_\\d{2}")), "-01"))
dates_twsa  <- as.Date(paste0(str_extract(basename(twsa_files), "\\d{4}-\\d{2}"), "-01"))
dates_gwsa  <- as.Date(paste0(str_extract(basename(gwsa_files), "\\d{4}-\\d{2}"), "-01"))

v_sjy   <- vect(shp_sjy)
v_basin <- vect(shp_basin)
basin_col <- intersect(c("Basin", "NAME", "Name", "name"), names(v_basin))[1]

map_basin_name <- function(x) {
  x <- as.character(x)
  ifelse(x %in% c("长江源", "长江", "Yangtze River", "Yangtze River Basin"), "Source of the Yangtze River",
         ifelse(x %in% c("黄河源", "黄河", "Yellow River", "Yellow River Basin"),   "Source of the Yellow River",
                ifelse(x %in% c("澜沧江", "澜沧江源", "Lancang River", "Lancang River Basin"), "Source of the Lancang River", x)))
}

extract_ts <- function(r_stack, dates_vec, ds_label) {
  vs <- project(v_sjy, crs(r_stack))
  vb <- project(v_basin, crs(r_stack))
  res <- list()
  
  m_all <- global(mask(crop(r_stack, vs), vs), "mean", na.rm = TRUE)$mean
  res[["All"]] <- data.table(Region = "Sanjiangyuan Region", Date = dates_vec, Value = m_all, Dataset = ds_label)
  
  b_raw <- unique(as.character(vb[[basin_col]][[1]]))
  for (b in b_raw) {
    sub_v <- vb[vb[[basin_col]][[1]] == b, ]
    m_sub <- global(mask(crop(r_stack, sub_v), sub_v), "mean", na.rm = TRUE)$mean
    res[[b]] <- data.table(Region = map_basin_name(b), Date = dates_vec, Value = m_sub, Dataset = ds_label)
  }
  rbindlist(res)
}

dt_ts <- rbindlist(list(
  extract_ts(r_grace, dates_grace, "Original GRACE/GRACE-FO"),
  extract_ts(r_twsa,  dates_twsa,  "Reconstructed TWSA (0.1°)"),
  extract_ts(r_gwsa,  dates_gwsa,  "Generalized GWSA (0.1°)")
))

# 严格截断至 2002-04 至 2024-12
dt_ts <- dt_ts[Date >= as.Date("2002-04-01") & Date <= as.Date("2024-12-31")]

region_levels <- c(
  "Sanjiangyuan Region",
  "Source of the Yangtze River",
  "Source of the Yellow River",
  "Source of the Lancang River"
)
ds_levels <- c("Original GRACE/GRACE-FO", "Reconstructed TWSA (0.1°)", "Generalized GWSA (0.1°)")

dt_ts[, Region  := factor(Region,  levels = region_levels)]
dt_ts[, Dataset := factor(Dataset, levels = ds_levels)]
dt_ts[, YearNum := as.numeric(format(Date, "%Y")) + (as.numeric(format(Date, "%m")) - 0.5) / 12]

# 3. 计算线性趋势与 MK 显著性
cat(">>> [Step 2] 计算各流域线性趋势与显著性...\n")
trend_dt <- dt_ts[, {
  fit <- lm(Value ~ YearNum)
  slope <- coef(fit)[2]
  p_val <- mk.test(Value)$p.value
  sig <- ifelse(p_val < 0.001, "***", ifelse(p_val < 0.01, "**", ifelse(p_val < 0.05, "*", "")))
  .(Slope = slope, P_val = p_val, Sig = sig)
}, by = .(Region, Dataset)]

fwrite(trend_dt, file.path(out_dir, "Fig7_TimeSeries_Trends.csv"))
print(trend_dt)

# 生成右上/左上无遮挡标签
label_dt <- trend_dt[, .(
  Label = paste(sprintf("%s: %.2f mm/yr%s", Dataset, Slope, Sig), collapse = "\n")
), by = Region]

# 为每个分面计算顶部留白坐标，确保文字绝不遮挡折线
ylim_dt <- dt_ts[, .(
  Y_min = min(Value, na.rm = TRUE),
  Y_max = max(Value, na.rm = TRUE)
), by = Region]
ylim_dt[, Y_top := Y_max + (Y_max - Y_min) * 0.34]
label_dt <- merge(label_dt, ylim_dt, by = "Region")

panel_labels <- c(
  "Sanjiangyuan Region"         = "(a) Sanjiangyuan Region",
  "Source of the Yangtze River" = "(b) Source of the Yangtze River",
  "Source of the Yellow River"  = "(c) Source of the Yellow River",
  "Source of the Lancang River" = "(d) Source of the Lancang River"
)

# 4. 绘图
p_ts <- ggplot(dt_ts, aes(x = Date, y = Value, color = Dataset)) +
  geom_hline(yintercept = 0, color = "grey40", linewidth = 0.5) +
  geom_line(linewidth = 0.65, alpha = 0.9) +
  geom_smooth(method = "lm", se = FALSE, linetype = "dashed", linewidth = 0.75) +
  geom_blank(data = ylim_dt, aes(x = min(dt_ts$Date), y = Y_top), inherit.aes = FALSE) +
  geom_label(
    data = label_dt,
    aes(x = min(dt_ts$Date), y = Y_top, label = Label),
    inherit.aes = FALSE,
    hjust = 0, vjust = 1,
    size = 3.8, family = my_font, fontface = "bold",
    fill = alpha("white", 0.85), label.size = 0.3
  ) +
  scale_color_manual(values = c(
    "Original GRACE/GRACE-FO"   = "#4D4D4D",
    "Reconstructed TWSA (0.1°)" = "#D95F02",
    "Generalized GWSA (0.1°)"   = "#1F78B4"
  )) +
  scale_x_date(date_breaks = "4 years", date_labels = "%Y") +
  facet_wrap(~ Region, ncol = 2, scales = "free_y", labeller = labeller(Region = panel_labels)) +
  labs(
    x = "Year",
    y = "Water Storage Anomaly (mm)",
    color = NULL
  ) +
  theme_bw(base_family = my_font) +
  theme(
    axis.title = element_text(size = 16, face = "bold"),
    axis.text  = element_text(size = 12, color = "black"),
    strip.text = element_text(size = 14, face = "bold"),
    strip.background = element_rect(fill = "grey92", color = "black", linewidth = 0.8),
    legend.position = "bottom",
    legend.text = element_text(size = 13, face = "bold"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 0.9)
  )

out_png <- file.path(out_dir, "Fig7_TimeSeries_Revised.png")
ggsave(out_png, plot = p_ts, width = 13.5, height = 9.0, dpi = 600, type = "cairo")
cat(sprintf(">>> Fig. 7 重绘完成！已保存至: %s\n", out_png))