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
# R Script: 24_Verify_Random30_AllMonths_GWSA.R
# Description: 随机抽取 30 个像素点，进行全时段 GWSA 物理分离结果的矩阵级验证
#              高颜值地学出图 (大字体、无网格、时代新罗马)
# ==============================================================================

library(terra)
library(stringr)
library(data.table)
library(ggplot2)
library(extrafont)

# 加载 Windows 字体
loadfonts(device = "win", quiet = TRUE)

# 1. 路径配置 ------------------------------------------------------------------
output_root <- DATA_ROOT

nc_path     <- file.path(RAW_ROOT, "ERA-5", "最新中国era5", "data_stream-moda.nc")
twsa_dir    <- file.path(output_root, "twsa_01deg")
gwsa_dir    <- file.path(output_root, "gwsa_01deg")
val_out_dir <- file.path(output_root, "validation")

if (!dir.exists(val_out_dir)) dir.create(val_out_dir, recursive = TRUE)

# 2. 随机抽取 30 个有效像素点 --------------------------------------------------
cat(">>> [Step 1] 读取数据并随机撒点...\n")

twsa_files <- sort(list.files(twsa_dir, pattern = "\\.tif$", full.names = TRUE))
gwsa_files <- sort(list.files(gwsa_dir, pattern = "\\.tif$", full.names = TRUE))
if(length(twsa_files) == 0 | length(gwsa_files) == 0) stop("未找到 TIFF 文件！")

twsa_dates <- str_extract(basename(twsa_files), "\\d{4}-\\d{2}")

# 读取第一张图作为空间模板，获取有效的非 NA 像元
r_template <- rast(twsa_files[1])
valid_cells <- which(!is.na(values(r_template)))

# 固定随机数种子，保证验证结果可复现
set.seed(2026) 
sample_cells <- sample(valid_cells, 30)

# 获取这 30 个点的经纬度并转为 SpatVector
pts_xy <- xyFromCell(r_template, sample_cells)
test_pts <- vect(pts_xy, crs = crs(r_template))

cat(sprintf("    成功在三江源随机抽取了 30 个有效像素点。\n"))

# 3. 提取已输出的 TWSA 和 GWSA 矩阵 --------------------------------------------
cat(">>> [Step 2] 提取 30个点 × 所有月份 的 TIF 输出结果...\n")
# 结果为 Matrix: 行=30个点，列=所有的月份
mat_twsa_out <- as.matrix(extract(rast(twsa_files), test_pts)[, -1]) 
mat_gwsa_out <- as.matrix(extract(rast(gwsa_files), test_pts)[, -1])

# 4. 提取原始 ERA5 组分矩阵 ----------------------------------------------------
cat(">>> [Step 3] 从原始 NC 文件中提取 ERA5 组分全序列...\n")
library(ncdf4)
nc <- nc_open(nc_path)
raw_time <- ncvar_get(nc, "valid_time")
nc_close(nc)
era5_dates <- format(as.POSIXct(raw_time, origin = "1970-01-01", tz = "UTC"), "%Y-%m")

extract_era5_matrix <- function(var_name, multiplier) {
  r <- rast(nc_path, subds = var_name)
  names(r) <- era5_dates
  val_mat <- as.matrix(extract(r, test_pts)[, -1])
  return(val_mat * multiplier)
}

mat_canopy_abs <- extract_era5_matrix("src", 1000)
mat_snow_abs   <- extract_era5_matrix("sd", 1000)
depths         <- c(70, 210, 720, 1890)
mat_soil_abs   <- extract_era5_matrix("swvl1", depths[1]) + 
  extract_era5_matrix("swvl2", depths[2]) + 
  extract_era5_matrix("swvl3", depths[3]) + 
  extract_era5_matrix("swvl4", depths[4])

# 5. 矩阵级：基线对齐与异常值计算 ----------------------------------------------
cat(">>> [Step 4] 执行矩阵级物理基线对齐与异常值分离...\n")

# 时间对齐
idx_era5       <- match(twsa_dates, era5_dates)
mat_canopy_abs <- mat_canopy_abs[, idx_era5]
mat_snow_abs   <- mat_snow_abs[, idx_era5]
mat_soil_abs   <- mat_soil_abs[, idx_era5]

# 提取基线期 (2004.01 - 2009.12)
baseline_mask <- (twsa_dates >= "2004-01" & twsa_dates <= "2009-12")

# 计算每个点(每行)在基线期的平均值
canopy_base <- rowMeans(mat_canopy_abs[, baseline_mask], na.rm = TRUE)
snow_base   <- rowMeans(mat_snow_abs[, baseline_mask], na.rm = TRUE)
soil_base   <- rowMeans(mat_soil_abs[, baseline_mask], na.rm = TRUE)

# 计算异常值 (绝对值矩阵 - 基线向量，按列做减法)
mat_canopy_anom <- mat_canopy_abs - canopy_base
mat_snow_anom   <- mat_snow_abs - snow_base
mat_soil_anom   <- mat_soil_abs - soil_base

# 6. 验证核心物理方程 ----------------------------------------------------------
cat(">>> [Step 5] 计算理论 GWSA 并进行 8000+ 次对点比对...\n")
# GWSA = TWSA - SMSA - SWESA - CWSA
mat_gwsa_math <- mat_twsa_out - mat_soil_anom - mat_snow_anom - mat_canopy_anom

# 计算绝对误差
mat_diff_err <- abs(mat_gwsa_math - mat_gwsa_out)
max_err      <- max(mat_diff_err, na.rm = TRUE)

cat("\n============================================================\n")
cat("          随机 30 点全时段 GWSA 溯源验证报告\n")
cat("============================================================\n")
cat(sprintf("验证点位数量 : 30 个随机像元\n"))
cat(sprintf("验证月份数量 : %d 个月 (%s 到 %s)\n", length(twsa_dates), head(twsa_dates, 1), tail(twsa_dates, 1)))
cat(sprintf("总计验证次数 : %d 次物理推算\n", 30 * length(twsa_dates)))
cat(sprintf("最大绝对误差 : %.10f mm\n", max_err))

if(max_err < 1e-4) {
  cat("\n>>> ✅ 完美通过！所有 30 个像素在所有月份的 GWSA 均精确吻合！\n")
} else {
  cat("\n>>> ❌ 存在较大误差，需检查代码逻辑。\n")
}
cat("============================================================\n")

# 7. 数据重塑与出图 ------------------------------------------------------------
cat(">>> [Step 6] 导出全量对比数据表与验证散点图...\n")

# 将矩阵拉平为长表 (Long Format Data.table)
dt_list <- list()
for (i in 1:30) {
  dt <- data.table(
    Point_ID    = i,
    Lon         = pts_xy[i, 1],
    Lat         = pts_xy[i, 2],
    Date_Str    = twsa_dates,
    Date_Actual = as.Date(paste0(twsa_dates, "-01")),
    TWSA        = as.numeric(mat_twsa_out[i, ]),
    GWSA_Output = as.numeric(mat_gwsa_out[i, ]),
    GWSA_Math   = as.numeric(mat_gwsa_math[i, ]),
    Diff_Error  = as.numeric(mat_diff_err[i, ])
  )
  dt_list[[i]] <- dt
}
dt_res <- rbindlist(dt_list)

# 保存 CSV
csv_out <- file.path(val_out_dir, "GWSA_Random30_Verification.csv")
fwrite(dt_res, csv_out)

# 绘制 1:1 散点验证图
my_font <- "Times New Roman"

p <- ggplot(dt_res, aes(x = GWSA_Math, y = GWSA_Output)) +
  geom_abline(slope = 1, intercept = 0, color = "black", linetype = "dashed", linewidth = 1) +
  geom_point(alpha = 0.6, color = "#3288BD", size = 2) +
  annotate("label", x = min(dt_res$GWSA_Math, na.rm=T), y = max(dt_res$GWSA_Output, na.rm=T),
           label = sprintf("Validation: 30 Random Pixels\nTotal Records: %d\nMax Absolute Error: %.8f mm", 
                           nrow(dt_res), max_err),
           hjust = 0, vjust = 1, size = 6.5, fontface = "bold", family = my_font) +
  labs(title = "Physical Separation Verification: GWSA",
       subtitle = "Manual Mathematical Calculation vs. Batch TIFF Output",
       x = "Theoretically Calculated GWSA (mm)", 
       y = "Output GWSA from TIFF (mm)") +
  coord_fixed(ratio = 1) +
  theme_bw() +
  theme(
    text = element_text(family = my_font),
    plot.title = element_text(face = "bold", size = 20, family = my_font, hjust = 0.5),
    plot.subtitle = element_text(size = 16, family = my_font, hjust = 0.5),
    axis.title = element_text(size = 18, face = "bold", family = my_font),
    axis.text = element_text(size = 14, color = "black", family = my_font),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", linewidth = 1)
  )

png_out <- file.path(val_out_dir, "GWSA_Random30_Scatter_Verification.png")
ggsave(png_out, plot = p, width = 8, height = 7.5, dpi = 600, type = "cairo")
cat(sprintf(">>> 高颜值 1:1 验证图已保存至: %s\n", png_out))