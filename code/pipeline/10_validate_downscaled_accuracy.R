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
# R Script: 14_Verify_Final_Sanjiangyuan.R
# Description: 验证三江源降尺度结果精度 (时间序列区域平均对比) - 放大字体&新罗马版&无网格
# ==============================================================================

library(terra)
library(ggplot2)
library(data.table)
library(stringr)
library(extrafont) # 引入字体库

# 加载 Windows 字体 (首次运行可能需要先执行 font_import())
loadfonts(device = "win", quiet = TRUE)

# 1. 路径设置 (统一全局目录) ---------------------------------------------------
output_root <- DATA_ROOT

grace_dir <- file.path(output_root, "grace_twsa")
down_dir  <- file.path(output_root, "twsa_01deg")
out_dir   <- file.path(output_root, "validation")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 读取文件列表 --------------------------------------------------------------
cat(">>> [Step 1] 读取文件列表...\n")
grace_files <- list.files(grace_dir, pattern = "\\.tif$", full.names = TRUE)
down_files  <- list.files(down_dir, pattern = "\\.tif$", full.names = TRUE)

cat(sprintf("    原始 GRACE 文件数: %d\n", length(grace_files)))
cat(sprintf("    三江源降尺度结果数: %d\n", length(down_files)))

# 3. 计算区域平均 --------------------------------------------------------------
cat(">>> [Step 2] 计算区域平均值 (面积加权)...\n")

calc_mean_series <- function(files, source_name) {
  results <- list()
  pb <- txtProgressBar(min = 0, max = length(files), style = 3)
  for (i in seq_along(files)) {
    f <- files[i]
    r <- rast(f)
    d_str <- str_extract(basename(f), "\\d{4}[_-]\\d{2}")
    date_val <- as.Date(paste0(gsub("_", "-", d_str), "-01"))
    
    w <- cellSize(r)
    mean_val <- global(r, "mean", weights = w, na.rm = TRUE)[1, 1]
    
    results[[i]] <- data.table(Date = date_val, Value = mean_val, Source = source_name)
    setTxtProgressBar(pb, i)
  }
  close(pb)
  return(rbindlist(results))
}

dt_grace <- calc_mean_series(grace_files, "Original GRACE (0.5°)")
dt_down  <- calc_mean_series(down_files, "Downscaled Sanjiangyuan (0.1°)")

# 4. 计算指标 ------------------------------------------------------------------
cat("\n>>> [Step 3] 计算精度指标...\n")
common_dates <- intersect(dt_grace$Date, dt_down$Date)
dt_compare <- merge(
  dt_grace[Date %in% common_dates, .(Date, Obs = Value)],
  dt_down[Date %in% common_dates, .(Date, Sim = Value)],
  by = "Date"
)

R_val    <- cor(dt_compare$Obs, dt_compare$Sim)
RMSE_val <- sqrt(mean((dt_compare$Obs - dt_compare$Sim)^2))
NSE_val  <- 1 - sum((dt_compare$Obs - dt_compare$Sim)^2) / sum((dt_compare$Obs - mean(dt_compare$Obs))^2)

cat(sprintf("\n========== 三江源降尺度验证报告 ==========\n"))
cat(sprintf("相关系数 (R) : %.4f\n", R_val))
cat(sprintf("均方根误差 (RMSE): %.4f mm\n", RMSE_val))
cat(sprintf("纳什系数 (NSE) : %.4f\n", NSE_val))
cat("========================================\n")

# 5. 绘图 (放大时代新罗马字体，去除网格) ---------------------------------------

# 定义字体变量
my_font <- "Times New Roman"

p <- ggplot(dt_compare, aes(x = Obs, y = Sim)) +
  geom_point(aes(color = abs(Obs - Sim)), size = 3, alpha = 0.8) +
  scale_color_viridis_c(option = "magma", direction = -1, name = "Abs Error") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 1) +
  
  # 标签字体设置
  annotate("label", x = min(dt_compare$Obs), y = max(dt_compare$Sim), 
           label = sprintf("Sanjiangyuan Metrics:\nR = %.4f\nRMSE = %.3f\nNSE = %.4f", R_val, RMSE_val, NSE_val),
           hjust = 0, vjust = 1, size = 6.5, fontface = "bold", 
           family = my_font) + 
  
  labs(title = "Validation: Sanjiangyuan TWSA Downscaling",
       subtitle = "Spatial Resolution: 0.1 Degree",
       x = "Observed TWSA (mm)", y = "Downscaled TWSA (mm)") +
  theme_bw() + 
  
  # 全局主题设置：加入 panel.grid.major/minor = element_blank()
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, family = my_font, hjust = 0.5), 
    plot.subtitle = element_text(size = 16, family = my_font, hjust = 0.5),             
    axis.title = element_text(size = 18, face = "bold", family = my_font),              
    axis.text = element_text(size = 14, color = "black", family = my_font),             
    legend.title = element_text(size = 16, face = "bold", family = my_font),            
    legend.text = element_text(size = 14, family = my_font),
    panel.grid.major = element_blank(),                                                 # 去除主网格线
    panel.grid.minor = element_blank(),                                                 # 去除次网格线
    panel.border = element_rect(color = "black", linewidth = 1)                         
  )

# 保存图片
out_png <- file.path(out_dir, "Validation_Scatter_Sanjiangyuan.png")
ggsave(out_png, plot = p, width = 8, height = 7, dpi = 600, device = "png", type = "cairo")

cat(sprintf(">>> 验证完成！无网格图片已保存至: %s\n", out_png))