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
# R Script: 16_Spatial_CV_Sanjiangyuan.R
# Description: 空间区块交叉验证 (Spatial Block CV) - 严格防过拟合检验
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

# 2. 数据准备与特征构建 --------------------------------------------------------
cat(">>> [Step 1] 加载数据...\n")
df_all <- readRDS(train_path)

if(!"sin_mon" %in% names(df_all)) {
  df_all$sin_mon <- sin(2 * pi * df_all$Month / 12)
  df_all$cos_mon <- cos(2 * pi * df_all$Month / 12)
}
if(! "Inter_TP_DEM" %in% names(df_all)) {
  df_all$Inter_TP_DEM   <- df_all$tp * df_all$DEM
  df_all$Inter_Soil_DEM <- df_all$total_soil_mm * df_all$DEM
  df_all$Inter_TP_Temp  <- df_all$tp * df_all$stl1
}

# 剔除空值
df_all <- na.omit(df_all)

feature_names <- setdiff(names(df_all), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

# 3. 空间区块划分 (Spatial Block Partitioning) ---------------------------------
cat(">>> [Step 2] 利用 K-Means 进行空间区块划分 (5 Folds)...\n")
set.seed(42) # 固定随机数种子保证可重复性
# 提取坐标进行空间聚类
coords <- df_all[, .(x, y)]
spatial_clusters <- kmeans(coords, centers = 5, nstart = 25)
df_all$Fold <- spatial_clusters$cluster

cat("各折(Fold)数据量统计:\n")
print(table(df_all$Fold))

# 4. 空间交叉验证训练循环 ------------------------------------------------------
cat("\n>>> [Step 3] 开始 5-Fold 空间交叉验证...\n")
cv_results <- list()

for (k in 1:5) {
  cat(sprintf("    正在训练 Fold %d / 5...\n", k))
  
  # 划分当前折的训练集和测试集 (空间留一法)
  train_data <- df_all[Fold != k]
  test_data  <- df_all[Fold == k]
  
  # 构建 LightGBM 数据集
  dtrain <- lgb.Dataset(data = as.matrix(train_data[, ..feature_names]), 
                        label = train_data[[target_name]])
  
  # 训练模型 (静默模式)
  params <- list(objective = "regression", metric = "rmse", 
                 learning_rate = 0.05, num_leaves = 80, force_col_wise = TRUE)
  model_cv <- lgb.train(params = params, data = dtrain, nrounds = 1000, verbose = -1)
  
  # 对从未见过的空间区块进行预测
  preds <- predict(model_cv, as.matrix(test_data[, ..feature_names]))
  
  # 存储结果
  cv_results[[k]] <- data.table(Obs = test_data[[target_name]], 
                                Sim = preds, 
                                Fold = paste("Fold", k))
}

# 合并所有预测结果 (Out-of-Fold Predictions)
plot_df <- rbindlist(cv_results)

# 5. 计算 CV 整体指标与绘图 ----------------------------------------------------
cat("\n>>> [Step 4] 计算严格交叉验证指标并出图...\n")
R_val    <- cor(plot_df$Obs, plot_df$Sim)
RMSE_val <- sqrt(mean((plot_df$Obs - plot_df$Sim)^2))
NSE_val  <- 1 - sum((plot_df$Obs - plot_df$Sim)^2) / sum((plot_df$Obs - mean(plot_df$Obs))^2)

cat(sprintf("\n======= 空间交叉验证 (Spatial CV) 最终报告 =======\n"))
cat(sprintf("独立空间相关系数 (R) : %.4f\n", R_val))
cat(sprintf("独立空间均方根误差 (RMSE): %.4f mm\n", RMSE_val))
cat(sprintf("独立空间纳什系数 (NSE) : %.4f\n", NSE_val))
cat("==================================================\n")

# 绘图准备
val_range <- range(c(plot_df$Obs, plot_df$Sim), na.rm = TRUE)
buffer <- diff(val_range) * 0.05
axis_lims <- c(val_range[1] - buffer, val_range[2] + buffer)

stats_label <- paste0("Spatial CV (Out-of-Fold)\n", 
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
  
  labs(title = "Strict Spatial Block Cross-Validation (Sanjiangyuan)", 
       x = expression("Observed TWSA (mm)"["GRACE"]), 
       y = expression("Simulated TWSA (mm)"["Model"])) +
  coord_fixed(ratio = 1, xlim = axis_lims, ylim = axis_lims) +
  theme_bw() + 
  
  # 全局主题设置：无网格、大字体、新罗马
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, family = my_font, hjust = 0.5), 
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
out_png_cv <- file.path(out_dir, "Spatial_CV_Scatter_Sanjiangyuan.png")
ggsave(out_png_cv, plot = p_cv, width = 8, height = 7, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 空间交叉验证出图已保存至: %s\n", out_png_cv))