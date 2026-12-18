# Data directory

All rasters are 0.1° unless stated otherwise: 130 columns × 56 rows, extent
89.45–102.45°E / 31.55–37.15°N, WGS 84 (EPSG:4326), Float32, NoData = NaN.
TWSA and GWSA are anomalies in millimetres.

| Folder | Content | Files |
|---|---|---|
| `stacks/` | 273-band stacks used in the paper (band 1 = 2002-04, band 273 = 2024-12) and the band-to-month index | 3 |
| `twsa_01deg/` | monthly downscaled TWSA, `Downscaled_TWSA_Sanjiangyuan_YYYY-MM_01deg.tif`, 2002-01 to 2025-06 | 282 |
| `gwsa_01deg/` | monthly generalized GWSA, `GWSA_Sanjiangyuan_YYYY-MM_01deg.tif`, same months | 282 |
| `grace_twsa/` | GRACE/GRACE-FO ensemble mean at 0.5°, `GRACE_Ensemble_YYYY_MM_mm.tif`, months with observations only | 236 |
| `model_ready/` | `Train_Data_05deg_Final.rds`, the 0.5° pixel-month training table | 1 |
| `model_input/` | `Static_DEM_01deg.tif`, static predictor on the 0.1° grid | 1 |
| `boundary/` | study area outline (`Coundy_Sanjiangyuan.shp`) and the three headwater sub-basins (`Drainage_Basin.shp`) | 21 |

## Notes

- The two stacks are derived from `twsa_01deg/` and `gwsa_01deg/` by taking the
  273 months from 2002-04 to 2024-12. Band order is identical in both files and
  is listed in `stacks/Band_Index_Month_Mapping.csv`.
- `2002-01` to `2002-03` and `2025-01` to `2025-06` exist in the monthly series
  but lie outside the analysis window of the paper.
- `grace_twsa/` holds only months with valid mascon data; the monthly TWSA series
  is gap-free because the model fills the gap months.
- The trained LightGBM model (`LightGBM_Model_Final_Sanjiangyuan.txt`, 20 MB) is
  not committed. It is the direct output of step 09 and can be regenerated, or
  obtained from the corresponding author.
- `monthly_*/`, `validation/` and `Analysis_Trend_Sanjiangyuan/` are produced by
  the scripts at run time and are excluded by `.gitignore`.
