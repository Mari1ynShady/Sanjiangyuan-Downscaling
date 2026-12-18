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
# R Script: 19_Full_Benchmark_Sanjiangyuan.R
# Description: 6种机器学习模型在三江源数据集上的对比实验 
#              - 放大字体 & 时代新罗马 & 无网格版
# ==============================================================================

library(data.table)
library(ggplot2)
library(caret)
library(viridis)
library(gridExtra)

library(lightgbm)
library(ranger)   
library(xgboost)
library(nnet)     
library(e1071)    
library(extrafont) # 引入字体库

# 加载 Windows 字体
loadfonts(device = "win", quiet = TRUE)

# 1. 路径设置 ------------------------------------------------------------------
output_root <- DATA_ROOT
train_path  <- file.path(output_root, "model_ready/Train_Data_05deg_Final.rds")
out_dir     <- file.path(output_root, "validation")

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 2. 数据准备 ------------------------------------------------------------------
cat(">>> [Step 1] 加载与特征构建...\n")
if (!file.exists(train_path)) stop("找不到训练数据！")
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

df_all <- na.omit(df_all)
feature_names <- setdiff(names(df_all), c("Y_GRACE", "x", "y"))
target_name   <- "Y_GRACE"

set.seed(123)
sample_size <- min(50000, nrow(df_all)) # 防止数据少于5万条报错
if(nrow(df_all) > sample_size) {
  df_all <- df_all[sample(nrow(df_all), sample_size), ]
}

train_idx <- createDataPartition(df_all[[target_name]], p = 0.8, list = FALSE)
train_data <- df_all[train_idx, ]
test_data  <- df_all[-train_idx, ]
rm(df_all); gc()

preproc <- preProcess(train_data[, ..feature_names], method = c("center", "scale"))
train_data_norm <- predict(preproc, train_data)
test_data_norm  <- predict(preproc, test_data)

# 3. 模型训练 (静默运行以防刷屏) -----------------------------------------------
results_list <- list()

cat(">>> [Step 2] 正在训练 6 种机器学习模型 (大概需要 1-2 分钟)...\n")
cat("    1. Linear Regression\n")
fit_lm <- lm(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with=F])
results_list[["Linear Regression"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_lm, newdata = test_data_norm), Model = "Linear Regression")

cat("    2. ANN\n")
fit_ann <- nnet(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with=F], size = 20, linout = TRUE, trace = FALSE, maxit = 500, decay = 0.01)
results_list[["ANN"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_ann, newdata = test_data_norm)[,1], Model = "ANN")

cat("    3. SVM\n")
fit_svm <- svm(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with=F], type = "eps-regression", kernel = "radial")
results_list[["SVM"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_svm, newdata = test_data_norm), Model = "SVM")

cat("    4. Random Forest\n")
fit_rf <- ranger(as.formula(paste(target_name, "~ .")), data = train_data_norm[, c(target_name, feature_names), with=F], num.trees = 100, num.threads = 8)
results_list[["Random Forest"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_rf, data = test_data_norm)$predictions, Model = "Random Forest")

cat("    5. XGBoost\n")
dtrain_xgb <- xgb.DMatrix(data = as.matrix(train_data_norm[, ..feature_names]), label = train_data_norm[[target_name]])
fit_xgb <- xgb.train(data = dtrain_xgb, nrounds = 500, max_depth = 8, eta = 0.05, objective = "reg:squarederror", verbose = 0)
results_list[["XGBoost"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_xgb, xgb.DMatrix(data = as.matrix(test_data_norm[, ..feature_names]))), Model = "XGBoost")

cat("    6. LightGBM\n")
dtrain_lgb <- lgb.Dataset(data = as.matrix(train_data_norm[, ..feature_names]), label = train_data_norm[[target_name]])
fit_lgb <- lgb.train(params = list(objective="regression", metric="rmse", learning_rate=0.05, num_leaves=80, force_col_wise=TRUE), data = dtrain_lgb, nrounds = 1000, verbose = -1)
results_list[["LightGBM"]] <- data.table(Obs = test_data_norm[[target_name]], Sim = predict(fit_lgb, as.matrix(test_data_norm[, ..feature_names])), Model = "LightGBM")

# 4. 绘图 ----------------------------------------------------------------------
cat(">>> [Step 3] 正在生成对比全景图...\n")
plot_data <- rbindlist(results_list)
metrics_summary <- plot_data[, .(R = cor(Obs, Sim), RMSE = sqrt(mean((Obs - Sim)^2)), NSE = 1 - sum((Obs - Sim)^2) / sum((Obs - mean(Obs))^2)), by = Model]
metrics_summary[, Label := sprintf("R = %.3f\nRMSE = %.2f\nNSE = %.3f", R, RMSE, NSE)]
plot_data <- merge(plot_data, metrics_summary[, .(Model, Label)], by = "Model")
plot_data$Model <- factor(plot_data$Model, levels = c("Linear Regression", "ANN", "SVM", "Random Forest", "XGBoost", "LightGBM"))

# 定义全局字体
my_font <- "Times New Roman"

p <- ggplot(plot_data, aes(x = Obs, y = Sim)) +
  geom_hex(bins = 50) +
  scale_fill_viridis(option = "magma", trans = "log", name = "Count") +
  geom_abline(intercept = 0, slope = 1, color = "black", linetype = "dashed", linewidth = 1) + # 加粗1:1线
  
  # 标签框字体设置：应用新罗马并放大
  geom_label(data = unique(plot_data[, .(Model, Label)]), 
             aes(label = Label, x = min(plot_data$Obs), y = max(plot_data$Sim)), 
             hjust = 0, vjust = 1, size = 5.5, fontface = "bold", alpha = 0.85, 
             family = my_font) + 
  
  facet_wrap(~Model, ncol = 3) + 
  labs(title = "Benchmark: 6 Models Comparison (Sanjiangyuan Dataset)", 
       subtitle = "Test Set Evaluation (Standardized Inputs)", 
       x = "Observed TWSA (Standardized)", 
       y = "Simulated TWSA (Standardized)") +
  theme_bw() + 
  
  # 主题全面修改：放大字体、去除网格线
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 22, hjust = 0.5, family = my_font), # 放大居中标题
    plot.subtitle = element_text(size = 18, hjust = 0.5, family = my_font),
    axis.title = element_text(size = 18, face = "bold", family = my_font),
    axis.text = element_text(size = 14, color = "black", family = my_font),
    
    # 修改各子图的小标题(分面标签)外观
    strip.text = element_text(size = 18, face = "bold", family = my_font), 
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 1),
    
    legend.title = element_text(size = 16, face = "bold", family = my_font),
    legend.text = element_text(size = 14, family = my_font),
    legend.position = "right",
    
    # 核心：完全去除图内的背景网格线，保留外框
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  )

# 保存高分辨率图片，宽度调大至15确保6个子图不拥挤
out_file <- file.path(out_dir, "Final_Benchmark_6Models_Sanjiangyuan.png")
ggsave(out_file, plot = p, width = 15, height = 9, dpi = 600, type = "cairo")

cat(sprintf(">>> 全部完成！无网格、大字体的图片已保存至: %s\n", out_file))