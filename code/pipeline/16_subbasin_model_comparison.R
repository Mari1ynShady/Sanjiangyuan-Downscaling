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
# R Script: 17_SubBasin_Evaluation_Sanjiangyuan.R
# Description: 评估 LightGBM 在三大子流域 (长江源、黄河源、澜沧江源) 的独立精度
#              高颜值地学出图 (大字体、无网格、时代新罗马分面图、全英文排版)
# ==============================================================================

library(lightgbm)
library(data.table)
library(terra)
library(ggplot2)
library(scales)
library(extrafont)

# 加载 Windows 字体
loadfonts(device = "win", quiet = TRUE)
my_font <- "Times New Roman"

# 1. 路径设置 ------------------------------------------------------------------
output_root <- DATA_ROOT

# 输入文件
train_path <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
model_path <- file.path(output_root, "model_ready/LightGBM_Model_Final_Sanjiangyuan.txt") 
shp_path   <- file.path(DATA_ROOT, "boundary", "Drainage_Basin.shp")

# 输出目录
out_dir    <- file.path(output_root, "validation")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 加载与复原特征 ------------------------------------------------------------
cat(">>> [Step 1] 加载模型与训练数据...\n")
df_train <- readRDS(train_path)

# 复原增强特征 (保持与训练时严格一致)
if(!"sin_mon" %in% names(df_train)) {
  df_train$sin_mon <- sin(2 * pi * df_train$Month / 12)
  df_train$cos_mon <- cos(2 * pi * df_train$Month / 12)
}
if(! "Inter_TP_DEM" %in% names(df_train)) {
  df_train$Inter_TP_DEM   <- df_train$tp * df_train$DEM
  df_train$Inter_Soil_DEM <- df_train$total_soil_mm * df_train$DEM
  df_train$Inter_TP_Temp  <- df_train$tp * df_train$stl1
}

# 剔除空值
df_train <- na.omit(df_train)
feature_names <- setdiff(names(df_train), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

# 3. 空间匹配：为每个像元打上“子流域”标签 ------------------------------------
cat(">>> [Step 2] 读取流域 Shapefile 并进行空间点面相交运算...\n")
v_basin <- vect(shp_path)

# 强制统一坐标系为 WGS84
if (crs(v_basin) == "") crs(v_basin) <- "EPSG:4326"
v_basin <- project(v_basin, "EPSG:4326")

# 将数据框坐标转换为空间点
pts <- vect(as.matrix(df_train[, .(x, y)]), crs="EPSG:4326")

# 提取点所在的流域多边形属性
basin_extracted <- extract(v_basin, pts)

# 打印出 Shapefile 中的所有列名，方便你核对
cat("    Shapefile 的属性列名有:\n    ", paste(names(basin_extracted), collapse=", "), "\n")

# 【⚠️ 注意修改这里】：请将下面的 "NAME" 替换为你 Shapefile 中实际代表流域名称的列名
target_basin_column <- "NAME" 

if (!target_basin_column %in% names(basin_extracted)) {
  warning("未找到指定的流域名称列，请手动检查上一行打印的列名并修改代码中的 target_basin_column！")
} else {
  df_train$Basin <- basin_extracted[[target_basin_column]]
}

# 剔除不在三大流域内部的边界噪点
df_eval <- df_train[!is.na(Basin)]
cat(sprintf("    成功为 %d 个样本匹配了子流域标签。\n", nrow(df_eval)))

# 4. 模型预测 ------------------------------------------------------------------
cat(">>> [Step 3] 执行 LightGBM 预测...\n")
model <- lgb.load(model_path)
df_eval$Sim <- predict(model, as.matrix(df_eval[, ..feature_names]))
df_eval$Obs <- df_eval[[target_name]]

# ==============================================================================
# [核心修复] 在计算指标前，先将 Shapefile 的中文名称替换为标准英文，并转换为因子
# ==============================================================================
cat(">>> [Step 3.5] 规范化子流域英文名称...\n")
setDT(df_eval) # 确保数据是 data.table 格式
df_eval$Basin <- as.character(df_eval$Basin)

# 精准替换中文为英文 (若原始名字带有"源"字等差异，请用 %in% 兼容匹配)
df_eval[Basin %in% c("黄河源", "黄河"), Basin := "Yellow River Basin"]
df_eval[Basin %in% c("长江源", "长江"), Basin := "Yangtze River Basin"]
df_eval[Basin %in% c("澜沧江", "澜沧江源"), Basin := "Lancang River Basin"]

# 转换为 Factor 因子，控制分面图从左到右的严格排列顺序
df_eval$Basin <- factor(df_eval$Basin, 
                        levels = c("Yangtze River Basin", "Yellow River Basin", "Lancang River Basin"))
# ==============================================================================

# 5. 分流域计算指标 (此时按英文名称分组) ---------------------------------------
cat("\n>>> [Step 4] 计算三大子流域独立评估指标...\n")
metrics_dt <- df_eval[, .(
  R    = cor(Obs, Sim),
  RMSE = sqrt(mean((Obs - Sim)^2)),
  NSE  = 1 - sum((Obs - Sim)^2) / sum((Obs - mean(Obs))^2)
), by = Basin]

print(metrics_dt)

# 生成用于图上展示的文本标签
metrics_dt[, Label := sprintf("R = %.4f\nRMSE = %.2f\nNSE = %.4f", R, RMSE, NSE)]

# 6. 绘制高颜值分面散点图 ------------------------------------------------------
cat(">>> [Step 5] 正在绘制纯英文子流域精度分面图...\n")

climate_colors <- c("#5E4FA2", "#3288BD", "#66C2A5", "#ABDDA4", "#E6F598", 
                    "#FEE08B", "#FDAE61", "#F46D43", "#D53E4F", "#9E0142")

p_basin <- ggplot(df_eval, aes(x = Obs, y = Sim)) +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + 
  geom_hex(bins = 80) +
  scale_fill_gradientn(colours = climate_colors, trans = "log10", name = "Count", labels = comma_format(accuracy = 1)) +
  
  # 添加分流域的指标标签
  geom_label(data = metrics_dt, 
             aes(label = Label, x = min(df_eval$Obs), y = max(df_eval$Sim)), 
             hjust = 0, vjust = 1, size = 5.5, fontface = "bold", alpha = 0.85, 
             family = my_font) + 
  
  # 分面 (按照 Basin 英文名称分列)
  facet_wrap(~ Basin, ncol = 3) +
  
  labs(title = "Sub-basin Performance of the Downscaling Model", 
       subtitle = "Evaluation over the Yangtze, Yellow, and Lancang River Basins",
       x = expression("Observed TWSA (mm)"["GRACE"]), 
       y = expression("Simulated TWSA (mm)"["Model"])) +
  theme_bw() + 
  
  # 全局主题设置：无网格、大字体、新罗马
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, family = my_font, hjust = 0.5), 
    plot.subtitle = element_text(size = 16, family = my_font, hjust = 0.5), 
    axis.title = element_text(size = 18, face = "bold", family = my_font),              
    axis.text = element_text(size = 14, color = "black", family = my_font),             
    
    # 分面标题框的设置
    strip.text = element_text(size = 18, face = "bold", family = my_font), 
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 1),
    
    legend.title = element_text(size = 16, face = "bold", family = my_font),            
    legend.text = element_text(size = 14, family = my_font),                            
    panel.grid.major = element_blank(),                                                 
    panel.grid.minor = element_blank(),                                                 
    panel.border = element_rect(color = "black", linewidth = 1),                        
    legend.position = "right"
  )

# 保存图片 (.jpg 格式)
out_jpg <- file.path(out_dir, "SubBasin_Scatter_Evaluation.jpg")
ggsave(out_jpg, plot = p_basin, width = 14, height = 6, dpi = 600, type = "cairo")

cat(sprintf("\n>>> 🎉 大功告成！全英文子流域评估出图已保存至: %s\n", out_jpg))