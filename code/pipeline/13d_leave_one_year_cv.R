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
"为了确保降尺度模型在时间序列上的物理稳健性（Robustness），本研究进行了严格的留一年代时间交叉验证（Leave-One-Year-Out Temporal CV）。
实验对比了直接预测绝对值、引入水文滞后记忆特征、以及异常值拟合法（Anomaly-based approach）。结果表明，直接预测绝对值容易受到静态空间基线特征的干扰；而加入滞后特征并未显著提升泛化能力，这可能与三江源地区高寒环境下较快的产汇流过程及当年气候强迫的直接驱动有关。
最终，异常值拟合法（Anomaly-based Downscaling） 表现出最佳的时间外推能力（R ≈ 0.63），成功剥离了空间异质性的干扰，被选定为本研究最终生成 0.1° 高分辨率 TWSA 历史数据集的核心方案。"

# ==============================================================================
# R Script: 20_Ultimate_Temporal_CV_Sanjiangyuan.R
# Description: 终极降尺度方案：【异常值分离】+【时滞累积特征】的时间交叉验证
#              高颜值地学出图 (大字体、无网格、时代新罗马)
# ==============================================================================

library(lightgbm)
library(data.table)
library(ggplot2)
library(scales)
library(extrafont)

# 加载 Windows 字体
loadfonts(device = "win", quiet = TRUE)

# 1. 路径设置 ------------------------------------------------------------------
output_root <- DATA_ROOT
train_path  <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
out_dir     <- file.path(output_root, "validation")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 数据准备与【气候态-异常值分离】 --------------------------------------------
cat(">>> [Step 1] 加载数据与执行异常值分离 (Anomaly Extraction)...\n")
df_all <- readRDS(train_path)

if (!"Date" %in% names(df_all)) {
  df_all$Date <- as.Date(paste(df_all$Year, df_all$Month, "01", sep="-"))
}
if (!"Year" %in% names(df_all)) {
  df_all$Year <- as.integer(format(as.Date(df_all$Date), "%Y"))
}

# 剔除空值确保计算准确
df_all <- na.omit(df_all)

# 计算各变量的多年平均气候态 (Climatology) 和异常值 (Anomaly)
cat("    正在计算每个像元在 1-12 月的多年平均基线与异常值...\n")
vars_to_anomaly <- c("Y_GRACE", "tp", "stl1") 

for (v in vars_to_anomaly) {
  clim_col <- paste0(v, "_clim")
  anom_col <- paste0(v, "_anom")
  df_all[, (clim_col) := mean(get(v), na.rm = TRUE), by = .(x, y, Month)]
  df_all[, (anom_col) := get(v) - get(clim_col)]
}

# 3. 构建【异常值的时滞与累积特征】 (Memory Features on Anomalies) -------------
cat("    正在按像元计算【异常值】的 1个月滞后 与 3个月累积 特征...\n")
# 必须严格排序！
setorder(df_all, x, y, Date)

# 计算【异常值】的前1个月滞后
df_all[, tp_anom_lag1   := shift(tp_anom, n=1, type="lag"), by = .(x, y)]
df_all[, stl1_anom_lag1 := shift(stl1_anom, n=1, type="lag"), by = .(x, y)]

# 计算【异常值】的过去3个月累计和平均 (表示持续的异常状态)
df_all[, tp_anom_sum3    := frollsum(tp_anom, n=3, align="right"), by = .(x, y)]
df_all[, stl1_anom_mean3 := frollmean(stl1_anom, n=3, align="right"), by = .(x, y)]

# 剔除因为滞后和滑动窗口产生的 NA 值
nrow_before <- nrow(df_all)
df_all <- na.omit(df_all)
cat(sprintf("    剔除缺少历史数据的月份: 移除了 %d 行。\n", nrow_before - nrow(df_all)))

# 基础季节性与异常地形交互
if(!"sin_mon" %in% names(df_all)) {
  df_all$sin_mon <- sin(2 * pi * df_all$Month / 12)
  df_all$cos_mon <- cos(2 * pi * df_all$Month / 12)
}
df_all$Inter_TP_anom_DEM <- df_all$tp_anom * df_all$DEM

# ⭐ 精心挑选输入特征：只喂异常值和静态属性，彻底阻断绝对值的基线干扰！
target_name <- "Y_GRACE_anom"
feature_names <- c("tp_anom", "stl1_anom", "tp_anom_lag1", "stl1_anom_lag1", 
                   "tp_anom_sum3", "stl1_anom_mean3", "Inter_TP_anom_DEM", 
                   "DEM", "total_soil_mm", "sin_mon", "cos_mon")

unique_years <- sort(unique(df_all$Year))

# 4. 时间交叉验证训练循环 (Leave-One-Year-Out) ---------------------------------
cat("\n>>> [Step 2] 开始终极【异常值+记忆特征】的 Leave-One-Year-Out 验证...\n")
cv_results <- list()

for (i in seq_along(unique_years)) {
  val_year <- unique_years[i]
  cat(sprintf("    [%d/%d] 正在训练... 测试年份: %d\n", i, length(unique_years), val_year))
  
  train_data <- df_all[Year != val_year]
  test_data  <- df_all[Year == val_year]
  
  dtrain <- lgb.Dataset(data = as.matrix(train_data[, ..feature_names]), 
                        label = train_data[[target_name]])
  
  # 保持较小的树复杂度以防止时序特征过拟合
  params <- list(objective = "regression", metric = "rmse", 
                 learning_rate = 0.05, num_leaves = 31, force_col_wise = TRUE)
  
  model_cv <- lgb.train(params = params, data = dtrain, nrounds = 1000, verbose = -1)
  
  # 预测异常值
  preds_anom <- predict(model_cv, as.matrix(test_data[, ..feature_names]))
  
  # 重构成绝对值
  preds_absolute <- preds_anom + test_data$Y_GRACE_clim
  
  cv_results[[i]] <- data.table(Obs = test_data$Y_GRACE,      
                                Sim = preds_absolute,         
                                Val_Year = val_year)
}

plot_df <- rbindlist(cv_results)

# 5. 计算 CV 整体指标与绘图 ----------------------------------------------------
cat("\n>>> [Step 3] 计算重构后的终极绝对精度指标并出图...\n")
R_val    <- cor(plot_df$Obs, plot_df$Sim)
RMSE_val <- sqrt(mean((plot_df$Obs - plot_df$Sim)^2))
NSE_val  <- 1 - sum((plot_df$Obs - plot_df$Sim)^2) / sum((plot_df$Obs - mean(plot_df$Obs))^2)

cat(sprintf("\n======= 终极时间交叉验证 (Ultimate Temporal CV) =======\n"))
cat(sprintf("重构后绝对相关系数 (R) : %.4f\n", R_val))
cat(sprintf("重构后绝对均方根误差 (RMSE): %.4f mm\n", RMSE_val))
cat(sprintf("重构后绝对纳什系数 (NSE) : %.4f\n", NSE_val))
cat("========================================================\n")

# 绘图准备
val_range <- range(c(plot_df$Obs, plot_df$Sim), na.rm = TRUE)
buffer <- diff(val_range) * 0.05
axis_lims <- c(val_range[1] - buffer, val_range[2] + buffer)

stats_label <- paste0("Ultimate Temporal CV\n(Anomaly + Memory)\n", 
                      "R = ", sprintf("%.4f", R_val), 
                      "\nRMSE = ", sprintf("%.2f", RMSE_val), 
                      "\nNSE = ", sprintf("%.4f", NSE_val))

climate_colors <- c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598", 
                    "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142")

my_font <- "Times New Roman"

p_cv <- ggplot(plot_df, aes(x = Obs, y = Sim)) +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + 
  geom_hex(bins = 120) +
  scale_fill_gradientn(colours = climate_colors, trans = "log10", name = "Count", labels = comma_format(accuracy = 1)) +
  
  # 调整图内统计指标
  annotate("text", x = axis_lims[1] + buffer, y = axis_lims[2] - buffer, 
           label = stats_label, hjust = 0, vjust = 1, 
           size = 6.5, family = my_font, fontface = "bold", color = "black") +
  
  labs(title = "Ultimate Temporal Cross-Validation (Sanjiangyuan)", 
       subtitle = "Anomaly Prediction with 3-Month Lag/Cumulative Features",
       x = expression("Observed Absolute TWSA (mm)"["GRACE"]), 
       y = expression("Reconstructed Absolute TWSA (mm)"["Model"])) +
  coord_fixed(ratio = 1, xlim = axis_lims, ylim = axis_lims) +
  theme_bw() + 
  
  # 全局主题设置：无网格、大字体、新罗马
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 18, family = my_font, hjust = 0.5), 
    plot.subtitle = element_text(size = 14, family = my_font, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold", family = my_font),              
    axis.text = element_text(size = 14, color = "black", family = my_font),             
    legend.title = element_text(size = 16, face = "bold", family = my_font),            
    legend.text = element_text(size = 14, family = my_font),                            
    panel.grid.major = element_blank(),                                                 
    panel.grid.minor = element_blank(),                                                 
    panel.border = element_rect(color = "black", linewidth = 1),                        
    legend.position = "right"
  )

# 保存图片
out_png_cv <- file.path(out_dir, "Ultimate_Temporal_CV_Sanjiangyuan.png")
ggsave(out_png_cv, plot = p_cv, width = 8, height = 7.5, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 终极验证出图已保存至: %s\n", out_png_cv))