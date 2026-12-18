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
# R Script: 20_SHAP_Analysis_and_Visualization.R
# Description: 基于 LightGBM V2 模型进行 SHAP 归因分析 (解释模型机制)
# Output: 特征重要性排序图、SHAP 蜂群图、依赖图
# ==============================================================================

# 1. 检查并安装必要包 ----------------------------------------------------------
# shapviz 是目前 R 语言里最优雅的 SHAP 可视化工具
if (!require("shapviz")) install.packages("shapviz")
if (!require("patchwork")) install.packages("patchwork") # 用于拼图
if (!require("viridis")) install.packages("viridis")

library(lightgbm)
library(data.table)
library(shapviz)
library(ggplot2)
library(patchwork)
library(viridis)

# 2. 路径设置 (严格对应你的 V2 生产环境) ---------------------------------------
train_path <- file.path(DATA_ROOT, "model_ready", "Train_Data_05deg_Final.rds")
model_path <- file.path(DATA_ROOT, "model_ready", "LightGBM_Model_Final_Sanjiangyuan.txt")
out_dir    <- p_out("shap")

if (!dir.exists(out_dir)) dir.create(out_dir)

# 3. 加载模型与数据 ------------------------------------------------------------
cat(">>> [Step 1] 加载 V2 模型与数据...\n")

if(!file.exists(model_path)) stop("错误：找不到 V2 模型文件！请先运行脚本 13。")
model <- lgb.load(model_path)
df_train <- readRDS(train_path)

# 4. 复原特征工程 (必须与 Script 13 完全一致！) --------------------------------
cat(">>> [Step 2] 复原特征工程 (Harmonics + Interactions)...\n")

# (A) 季节性谐波
if(!"sin_mon" %in% names(df_train)) {
  df_train$sin_mon <- sin(2 * pi * df_train$Month / 12)
  df_train$cos_mon <- cos(2 * pi * df_train$Month / 12)
}

# (B) 物理交互项
# 你的 V2 模型用了这些交互项，解释时必须加上，否则特征数量对不上会报错
if(! "Inter_TP_DEM" %in% names(df_train)) {
  df_train$Inter_TP_DEM   <- df_train$tp * df_train$DEM
  df_train$Inter_Soil_DEM <- df_train$total_soil_mm * df_train$DEM
  df_train$Inter_TP_Temp  <- df_train$tp * df_train$stl1
}

# 提取特征矩阵 (去除 Y 和 坐标列)
feature_names <- setdiff(names(df_train), c("Y_GRACE", "x", "y"))
X_data <- as.matrix(df_train[, ..feature_names])

cat(sprintf("    特征数量: %d (应为 15 个左右)\n", length(feature_names)))

# 5. 采样计算 (SHAP 计算较慢，采样 2万个点足够说明问题) ------------------------
cat(">>> [Step 3] 随机采样 20,000 个点进行 SHAP 解释...\n")
set.seed(2025) # 固定种子，保证图可复现
if(nrow(X_data) > 20000) {
  sample_idx <- sample(nrow(X_data), 20000)
  X_sample   <- X_data[sample_idx, ]
} else {
  X_sample <- X_data
}

# 6. 计算 SHAP 值 --------------------------------------------------------------
cat(">>> [Step 4] 计算 SHAP 值 (可能需要几秒钟)...\n")

# shapviz 会自动调用 LightGBM 的底层 C++ 接口 (predcontrib=TRUE)
shap_obj <- shapviz(model, X_pred = X_sample)

cat("    SHAP 计算完成！准备绘图...\n")

# 7. 生成图表 (修复版) ---------------------------------------------------------
cat(">>> [Step 5] 生成图表...\n")

# (A) 蜂群图 (Beeswarm Plot)
p1 <- sv_importance(shap_obj, kind = "beeswarm", max_display = 15, show_numbers = FALSE) +
  labs(title = "SHAP Summary Plot (Beeswarm)",
       subtitle = "Global Feature Importance & Directional Impact on TWSA") +
  theme_bw() +
  theme(plot.title = element_text(face="bold", size=14))

# (B) 重要性柱状图 (Bar Plot)
p2 <- sv_importance(shap_obj, kind = "bar", max_display = 15) +
  labs(title = "Global Feature Importance Ranking",
       subtitle = "Mean Absolute SHAP Value") +
  theme_bw()

# (C) 依赖图 (Dependence Plots) - 【关键修复】
# 1. 提取前4名特征
top_features_factor <- sv_importance(shap_obj, kind = "bar")$data$feature[1:4]
# 2. 【强制转换为字符串】，防止报错
top_features <- as.character(top_features_factor)

cat("    Top 4 驱动因子:", paste(top_features, collapse=", "), "\n")

# 3. 生成列表
plist <- lapply(top_features, function(f) {
  # 确保 v 参数传入的是纯字符串
  sv_dependence(shap_obj, v = f, color_var = "auto") +
    labs(y = paste0("SHAP value for\n", f)) +
    theme_bw()
})

# 4. 拼图
p3 <- (plist[[1]] + plist[[2]]) / (plist[[3]] + plist[[4]]) +
  plot_annotation(title = "Partial Dependence Plots (Top 4 Features)",
                  subtitle = "Non-linear Response Curves derived from SHAP")

# 8. 保存结果 ------------------------------------------------------------------
cat(">>> [Step 6] 保存图片...\n")

ggsave(file.path(out_dir, "SHAP_1_Beeswarm.png"), p1, width = 10, height = 8, dpi = 300)
ggsave(file.path(out_dir, "SHAP_2_Importance_Bar.png"), p2, width = 8, height = 6, dpi = 300)
ggsave(file.path(out_dir, "SHAP_3_Dependence_Top4.png"), p3, width = 12, height = 8, dpi = 300)

cat(sprintf(">>> 全部 SHAP 图表已保存至: %s\n", out_dir))

# 9. 自动生成论文分析文案 ------------------------------------------------------
cat("\n========== 📝 结果速读 (Results Interpretation) ==========\n")
cat(sprintf("1. 最重要的驱动因子是: %s (排名第一)。\n", top_features[1]))
cat("2. 请检查 Beeswarm 图中该因子的颜色分布：\n")
cat("   - 如果红色点主要在右侧 (>0)，说明该因子增加会导致 TWSA 增加 (正相关)。\n")
cat("   - 如果红色点主要在左侧 (<0)，说明该因子增加会导致 TWSA 减少 (负相关)。\n")