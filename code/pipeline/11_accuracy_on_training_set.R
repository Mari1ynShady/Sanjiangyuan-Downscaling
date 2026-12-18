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
# R Script: 15_Check_Training_Metrics_Sanjiangyuan.R
# Description: 检查模型在三江源训练集上的拟合度 (防过拟合检查，高颜值地学出图)
#              - 放大字体 & 时代新罗马版 & 无网格
# ==============================================================================

library(lightgbm)
library(data.table)
library(ggplot2)
library(scales)
library(extrafont) # 引入字体库

# 加载 Windows 字体 (确保可以调用 Times New Roman)
loadfonts(device = "win", quiet = TRUE)

# 1. 路径设置 ------------------------------------------------------------------
output_root <- DATA_ROOT

train_path <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
model_path <- file.path(output_root, "model_ready/LightGBM_Model_Final_Sanjiangyuan.txt") 
out_dir    <- file.path(output_root, "validation")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 加载与复原 ----------------------------------------------------------------
cat(">>> [Step 1] 加载模型与数据...\n")
df_train <- readRDS(train_path)

if(!"sin_mon" %in% names(df_train)) {
  df_train$sin_mon <- sin(2 * pi * df_train$Month / 12)
  df_train$cos_mon <- cos(2 * pi * df_train$Month / 12)
}
if(! "Inter_TP_DEM" %in% names(df_train)) {
  df_train$Inter_TP_DEM   <- df_train$tp * df_train$DEM
  df_train$Inter_Soil_DEM <- df_train$total_soil_mm * df_train$DEM
  df_train$Inter_TP_Temp  <- df_train$tp * df_train$stl1
}

feature_names <- setdiff(names(df_train), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

cat(">>> [Step 2] 模型回测...\n")
model <- lgb.load(model_path)
y_pred <- predict(model, as.matrix(df_train[, ..feature_names]))
y_true <- df_train[[target_name]]
rm(df_train); gc()

# 3. 计算指标与绘图 ------------------------------------------------------------
R_val    <- cor(y_true, y_pred)
RMSE_val <- sqrt(mean((y_true - y_pred)^2))
NSE_val  <- 1 - sum((y_true - y_pred)^2) / sum((y_true - mean(y_true))^2)

plot_df <- data.frame(Obs = y_true, Sim = y_pred)
val_range <- range(c(plot_df$Obs, plot_df$Sim), na.rm = TRUE)
buffer <- diff(val_range) * 0.05
axis_lims <- c(val_range[1] - buffer, val_range[2] + buffer)

stats_label <- paste0("Training Fit\n", 
                      "R = ", sprintf("%.4f", R_val), 
                      "\nRMSE = ", sprintf("%.2f", RMSE_val), 
                      "\nNSE = ", sprintf("%.4f", NSE_val))

climate_colors <- c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598", 
                    "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142")

# 定义字体变量
my_font <- "Times New Roman"

p_clean <- ggplot(plot_df, aes(x = Obs, y = Sim)) +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + 
  geom_hex(bins = 120) +
  scale_fill_gradientn(colours = climate_colors, trans = "log10", name = "Count", labels = comma_format(accuracy = 1)) +
  
  # 调整图内统计指标
  annotate("text", x = axis_lims[1] + buffer, y = axis_lims[2] - buffer, 
           label = stats_label, hjust = 0, vjust = 1, 
           size = 6.5, family = my_font, fontface = "bold", color = "black") +
  
  labs(title = "Model Calibration: Pixel Scale Evaluation (Sanjiangyuan)", 
       x = expression("Observed TWSA (mm)"["GRACE"]), 
       y = expression("Simulated TWSA (mm)"["Model"])) +
  coord_fixed(ratio = 1, xlim = axis_lims, ylim = axis_lims) +
  theme_bw() + 
  
  # 全局主题设置：彻底去除主次网格线
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, family = my_font, hjust = 0.5), 
    axis.title = element_text(size = 18, face = "bold", family = my_font),              
    axis.text = element_text(size = 14, color = "black", family = my_font),             
    legend.title = element_text(size = 16, face = "bold", family = my_font),            
    legend.text = element_text(size = 14, family = my_font),                            
    panel.grid.major = element_blank(),                                                 # 去除主网格线
    panel.grid.minor = element_blank(),                                                 # 去除次网格线
    panel.border = element_rect(color = "black", linewidth = 1),                        
    legend.position = "right"
  )

# 保存图片
out_png_clean <- file.path(out_dir, "Training_Scatter_Sanjiangyuan.png")
ggsave(out_png_clean, plot = p_clean, width = 8, height = 7, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 高颜值地学风图片已保存至: %s\n", out_png_clean))