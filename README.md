# Sanjiangyuan-Downscaling

[![DOI](https://img.shields.io/badge/DOI-10.1007%2Fs11629--026--1204--5-blue.svg)](https://doi.org/10.1007/s11629-026-1204-5)
[![Journal](https://img.shields.io/badge/Journal-J.%20Mt.%20Sci.-4c7a5a.svg)](https://jms.imde.ac.cn/)
[![Code license](https://img.shields.io/badge/code%20license-MIT-yellow.svg)](LICENSE)
[![Data license](https://img.shields.io/badge/data%20license-CC%20BY%204.0-lightgrey.svg)](LICENSE-data)

Terrain–climate coupled LightGBM downscaling of GRACE/GRACE-FO terrestrial water storage to 0.1° over the Sanjiangyuan Region (Yellow River, Yangtze River and Lancang River source area, Qinghai–Tibet Plateau), with the derived generalized groundwater storage anomaly and its lagged association with vegetation.

Companion code and data for:

> Zhang H, Wang J, Li X, Zhang H, Yang Z, Huang C, Ma X (2026) Terrain-climate coupled LightGBM reconstruction of high-resolution terrestrial water storage and vegetation lag responses in the Sanjiangyuan Region. *Journal of Mountain Science*. https://doi.org/10.1007/s11629-026-1204-5

---

## 1. What is in this repository

```
Sanjiangyuan-Downscaling/
├── config.R                    central path configuration (no absolute paths anywhere else)
├── code/
│   ├── pipeline/               downscaling pipeline, steps 01-18
│   └── figures/                figure and analysis scripts, f01-f13
├── data/
│   ├── twsa_01deg/             282 monthly TWSA maps, 0.1°, 2002-01 to 2025-06
│   ├── gwsa_01deg/             282 monthly generalized GWSA maps, 0.1°
│   ├── stacks/                 273-band stacks used in the paper + band index
│   ├── grace_twsa/             GRACE/GRACE-FO ensemble means at 0.5°, 236 months
│   ├── model_ready/            training table (0.5° pixel-month samples)
│   ├── model_input/            static predictors (0.1° DEM)
│   └── boundary/               study area and sub-basin boundaries
├── data-raw/                   raw source data (not redistributed, see section 6)
└── outputs/                    generated figures and tables (git-ignored)
```

## 2. Data products

| File | Content | Size |
|---|---|---|
| `stacks/SJY_TWSA_01deg_273months_200204_202412.tif` | 273-band stack, terrestrial water storage anomaly, band 1 = 2002-04, band 273 = 2024-12 | 3.8 MB |
| `stacks/SJY_GWSA_01deg_273months_200204_202412.tif` | 273-band stack, generalized groundwater storage anomaly | 3.8 MB |
| `stacks/Band_Index_Month_Mapping.csv` | band number to calendar month | 8 KB |
| `twsa_01deg/Downscaled_TWSA_Sanjiangyuan_YYYY-MM_01deg.tif` | one file per month, 282 months | 4.5 MB total |
| `gwsa_01deg/GWSA_Sanjiangyuan_YYYY-MM_01deg.tif` | one file per month, 282 months | 4.5 MB total |
| `grace_twsa/GRACE_Ensemble_YYYY_MM_mm.tif` | ensemble mean of the three mascon solutions, 0.5° | 0.5 MB total |

**Grid and format.** 130 columns × 56 rows, 0.1° × 0.1°, WGS 84 geographic (EPSG:4326), extent 89.45–102.45°E / 31.55–37.15°N, Float32, NoData = NaN, anomalies in millimetres.

**TWSA** is downscaled from the ensemble mean of three mascon solutions (CSR RL06.3 at 0.25°, JPL RL06.3M MSCNv04, GSFC RL06v2.0, the latter two at 0.5°) driven by terrain and climate predictors.

**GWSA** is the residual of the water balance

```
GWSA = TWSA - SMSA - SWEA - CWSA
```

where SMSA, SWEA and CWSA are soil moisture, snow water equivalent and vegetation canopy water storage anomalies. Because the residual also contains unmasked glacier and permafrost mass changes, it is called *generalized* GWSA (gGWSA) and should be read as a subsurface storage residual, not as pure groundwater.

## 3. Method in brief

1. Three GRACE/GRACE-FO mascon solutions are resampled to a common 0.5° grid and averaged into a monthly ensemble (236 months with observations).
2. Predictors are ERA5-Land monthly aggregates (precipitation, air temperature, evapotranspiration, snow water equivalent, four-layer soil moisture, surface and subsurface runoff, canopy water), MOD13A3 NDVI and DEM-derived terrain variables, all aggregated to 0.1°.
3. LightGBM is trained on the 0.5° pixel-month samples and applied at 0.1° to produce monthly TWSA for 273 months (2002-04 to 2024-12).
4. Model skill is assessed with a random split (NSE 0.962) and with leave-one-year-out time-block validation (NSE 0.787 overall; 0.607–0.810 for the three headwater basins), which is the stricter test.
5. gGWSA is obtained by subtracting the storage components, and its association with NDVI is tested with lagged partial correlation after deseasonalization, with autocorrelation correction and FDR control.

## 4. Requirements

R ≥ 4.2. Package list:

```r
install.packages(c(
  "terra", "sf", "ncdf4", "data.table", "tidyverse", "lubridate", "stringr",
  "ggplot2", "scales", "gridExtra", "patchwork", "viridis", "extrafont",
  "lightgbm", "caret", "e1071", "nnet", "ranger", "xgboost",
  "shapviz", "trend", "ragg", "svglite", "jsonlite"
))
```

`lightgbm` needs a working compiler toolchain on Windows; install with
`install.packages("lightgbm")` or from the conda-forge package.

## 5. Running the code

All paths go through `config.R`, which resolves three roots:

| Variable | Default | Content |
|---|---|---|
| `SJY_DATA_ROOT` | `<repo>/data` | shipped data and pipeline products |
| `SJY_RAW_ROOT` | `<repo>/data-raw` | raw GRACE, ERA5, NDVI, DEM and groundwater files |
| `SJY_OUT_ROOT` | `<repo>/outputs` | figures and tables |

Defaults need no editing. To keep data on another disk, set the environment
variables in `.Renviron`:

```
SJY_DATA_ROOT = D:/sjy/data
SJY_RAW_ROOT  = D:/sjy/data-raw
SJY_OUT_ROOT  = D:/sjy/outputs
```

Then open the repository root as the working directory and run the scripts in
order. Every script locates `config.R` by walking up from its own location, so
`source("code/pipeline/01_grace_ensemble_monthly.R")` also works.

### Pipeline order

| Step | Script | Main input | Main output |
|---|---|---|---|
| 01 | `01_grace_ensemble_monthly.R` | raw CSR/JPL/GSFC mascons | `grace_twsa/` |
| 02a | `02a_era5_precip_clip.R` | ERA5-Land precipitation | `monthly_tp/` |
| 02b | `02b_era5_multivar_clip.R` | ERA5-Land temperature, ET, SWE, runoff, canopy water | `monthly_*/` |
| 03 | `03_era5_soil_moisture_clip.R` | ERA5-Land four-layer soil moisture | `monthly_soil_moisture_total_mm/` |
| 04 | `04_validate_soil_moisture.R` | soil moisture series | `monthly_soil_moisture_total_mm/` |
| 05 | `05_merge_era5_to_nc.R` | monthly rasters above | `model_input/SJY_ERA5_Monthly_Combined.nc` |
| 06 | `06_process_dem.R` | GEBCO DEM | `model_input/Static_DEM_01deg.tif` |
| 07 | `07_build_training_set.R` | ensemble TWSA, ERA5 nc, DEM, NDVI | `model_ready/Train_Data_05deg_Final.rds` |
| 08 | `08_fivefold_cv.R` | training table | CV metrics |
| 09 | `09_final_production_run.R` | training table + predictors | `twsa_01deg/` (273 months) |
| 10 | `10_validate_downscaled_accuracy.R` | `grace_twsa/`, `twsa_01deg/` | `validation/` |
| 11 | `11_accuracy_on_training_set.R` | training table + model | `validation/` |
| 12 | `12_model_comparison_5pct.R` | training table | six-model benchmark |
| 13a | `13a_gwsa_separation.R` | TWSA + storage components | `gwsa_01deg/` |
| 13b | `13b_gwsa_validation.R` | TWSA, GWSA | `validation/` |
| 13c | `13c_shap_analysis.R` | training table + model | SHAP figures |
| 13d | `13d_leave_one_year_cv.R` | training table | `validation/` |
| 13e | `13e_spatial_block_cv.R` | training table | `validation/` |
| 14 | `14_gwsa_timeseries_theilsen_mk.R` | `gwsa_01deg/` | `Analysis_Trend_Sanjiangyuan/` |
| 15 | `15_groundwater_level_trend_validation.R` | GWSA + 1 km groundwater depth | `outputs/validation_gwsa_vs_1km_total/` |
| 16 | `16_subbasin_model_comparison.R` | training table + model | `validation/` |
| 17 | `17_gwsa_insitu_subbasin_validation.R` | GWSA + groundwater depth | `outputs/validation_gwsa_subbasin/` |
| 18 | `18_strict_time_block_validation.R` | training table | `validation/Strict_Time_Block_Validation/` |

Steps 02–07 rebuild the predictor stack from raw ERA5-Land and are only needed
for a full reproduction; steps 09–18 can be run directly from the shipped data.

### Figures

`code/figures/` contains the scripts that produce the published figures. They
read the pipeline products and the intermediate rasters under
`data/Analysis_Trend_Sanjiangyuan/`, `outputs/`, and the raw NDVI and
groundwater series under `data-raw/`.

| Script | Figure |
|---|---|
| `f02_fig2_benchmark_6models.R` | Fig. 2, six-model benchmark |
| `f03_fig5_subbasin_oof.R` | Fig. 5, sub-basin leave-one-year-out skill |
| `f05_redraw_fig7_timeseries.R` | Fig. 6/7, regional time series and seasonal cycle |
| `f07_redraw_fig9_fig10_ndvi.R` | Fig. 9/10, NDVI trend maps and shares |
| `f08_ndvi_lag_deseason_fdr.R` | lagged partial correlation, main computation |
| `f09_plot_fig11_12_13_ndvi_lag.R` | Figs. 11–13 (deseasonalized, FDR) |
| `f10_ndvi_lag_autocorrelation_hac.R` | lag analysis with HAC correction |
| `f11_plot_fig11_12_13_hac.R` | Figs. 11–13 (HAC variant) |
| `f12_redraw_fig4_temporal_validation.R` | Fig. 4, temporal validation |
| `f13_verify_final_sanjiangyuan.R` | final consistency checks |

`f01`, `f06` are diagnostic scripts; `f04` reproduces the seasonal amplitude and
phase maps.

## 6. Raw data sources

Raw inputs are not redistributed here; download them from the providers and
place them under `data-raw/` using the layout below.

| Variable | Source | Expected path |
|---|---|---|
| GRACE/GRACE-FO mascons | CSR (https://www2.csr.utexas.edu/grace/RL06_mascons.html), JPL and GSFC via PO.DAAC (https://podaac.jpl.nasa.gov/GRACE) | `data-raw/GRACE MASCON/{CSR,JPL,GSFC} MASCON/` |
| ERA5-Land monthly | Copernicus CDS (https://cds.climate.copernicus.eu) | `data-raw/ERA-5/` |
| MOD13A3 NDVI | NASA LP DAAC (https://lpdaac.usgs.gov/products/mod13a3v061/) | `data-raw/NDVI/` |
| DEM | GEBCO (https://www.gebco.net/) | `data-raw/DEM_China/` |
| 1 km groundwater depth | as described in the paper | `data-raw/中国地下水水位1km数据集/` |

## 7. Notes and limitations

- The reconstruction is statistically constrained by GRACE/GRACE-FO at coarse
  resolution. It reproduces the large-scale water-storage signal; it is not an
  independent observation at the 0.1° pixel scale.
- gGWSA is a residual of four storage terms and inherits their errors, plus the
  unmodeled glacier and permafrost signal.
- The vegetation analysis reports statistical association, not proven
  hydrological causation.
- Files in `data/monthly_*/`, `data/validation/` and `outputs/` are generated by
  the scripts and are git-ignored.

## 8. Data availability and citation

This repository is the data and code record referenced in the Data Availability
section of the paper. The 0.1° monthly TWSA and gGWSA datasets (273 months,
April 2002 – December 2024) and the R code for downscaling, analysis and figure
reproduction are openly available here. Code is released under the MIT licence
and data under CC BY 4.0; both permit reuse with attribution.

If you use the code or data, please cite the paper above. For the dataset
specifically:

```
Zhang H, Wang J, Li X, et al. (2026) 0.1° monthly terrestrial water storage and
generalized groundwater storage anomalies for the Sanjiangyuan Region, 2002-2024
[Data set]. https://github.com/Mari1ynShady/Sanjiangyuan-Downscaling
```

A machine-readable record is provided in `CITATION.cff`.

## 9. License

Code: MIT (see `LICENSE`). Data: CC BY 4.0 (see `LICENSE-data`).

## 10. Contact

Xudong Ma, College of Earth and Environmental Sciences, Lanzhou University,
Lanzhou 730000, China.
