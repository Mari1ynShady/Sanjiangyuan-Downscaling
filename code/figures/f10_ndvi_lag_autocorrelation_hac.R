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
# NDVI lag analysis with calendar-time HAC, Holm, and map-wise BY
# In RStudio, open this script and click Source. Rscript FILE --self-test
# runs only synthetic checks. No figures or previous result files are overwritten.

p_month <- function(labels) {
  hit <- regexpr("[12][0-9]{3}[-_](0[1-9]|1[0-2])", labels, perl = TRUE)
  out <- rep(NA_character_, length(labels))
  have <- hit > 0
  out[have] <- gsub("_", "-", regmatches(labels, hit), fixed = TRUE)
  as.Date(paste0(out, "-01"), format = "%Y-%m-%d")
}

month_indices <- function(observed, target, label) {
  if (anyNA(observed)) stop(label, ": could not read all month labels.")
  if (anyDuplicated(observed)) stop(label, ": duplicate labelled months.")
  ix <- match(target, observed)
  if (anyNA(ix)) {
    stop(label, ": missing months: ", paste(format(target[is.na(ix)], "%Y-%m"),
                                          collapse = ", "))
  }
  ix
}

read_storage <- function(folder, target, label) {
  files <- list.files(folder, pattern = "\\.tif$", full.names = TRUE, ignore.case = TRUE)
  if (!length(files)) stop(label, ": no TIF files in ", folder)
  ix <- month_indices(p_month(basename(files)), target, label)
  list(raster = terra::rast(files[ix]), files = files[ix])
}

read_era <- function(nc, variable, target) {
  x <- terra::rast(nc, subds = variable)
  t <- terra::time(x)
  if (!inherits(t, c("Date", "POSIXt"))) {
    stop("ERA5 ", variable, ": dates are not available as a calendar.")
  }
  ix <- month_indices(as.Date(paste0(format(t, "%Y-%m", tz = "UTC"), "-01")),
                      target, paste("ERA5", variable))
  x[[ix]]
}

build_calendar_design <- function(response_dates) {
  month <- factor(format(response_dates, "%m"), levels = sprintf("%02d", 1:12))
  time_year <- (seq_along(response_dates) - mean(seq_along(response_dates))) / 12
  stats::model.matrix(~ month + time_year)
}

# Rows occupy real, consecutive calendar months. Scores for missing dates are
# zero, so a gap cannot become a lag-one pair after deleting observations.
bartlett_meat <- function(scores, bandwidths) {
  n <- nrow(scores)
  lag_month <- seq_len(max(bandwidths))
  if (n <= max(bandwidths)) stop("The HAC bandwidth exceeds the calendar window.")
  cov_sum <- matrix(0, nrow = length(lag_month), ncol = ncol(scores))
  for (h in lag_month) {
    cov_sum[h, ] <- colSums(scores[(h + 1L):n, , drop = FALSE] *
                            scores[seq_len(n - h), , drop = FALSE])
  }
  weights <- vapply(bandwidths, function(m) pmax(0, 1 - lag_month / (m + 1)),
                    numeric(length(lag_month)))
  sweep(2 * crossprod(weights, cov_sum), 2, colSums(scores^2), "+")
}

fit_pixel <- function(ndvi, twsa, gwsa, prcp, soil_temp, response_ix, lag_ix,
                      calendar, month_no, bandwidths, min_n, min_per_month) {
  n_resp <- length(response_ix)
  n_lag <- ncol(lag_ix)
  xx <- cbind(matrix(twsa[lag_ix], nrow = n_resp),
              matrix(gwsa[lag_ix], nrow = n_resp))
  climate <- cbind(prcp[response_ix], soil_temp[response_ix])
  yy <- ndvi[response_ix]
  ok <- is.finite(yy) & rowSums(is.finite(climate)) == 2L &
    rowSums(is.finite(xx)) == ncol(xx)
  keep <- which(ok)
  n <- length(keep)
  if (n < min_n || any(tabulate(month_no[keep], nbins = 12L) < min_per_month)) {
    return(list(status = "coverage", n = n, keep = keep))
  }

  climate <- climate[keep, , drop = FALSE]
  climate_sd <- apply(climate, 2, stats::sd)
  if (any(!is.finite(climate_sd) | climate_sd <= 0)) {
    return(list(status = "rank", n = n, keep = keep))
  }
  z <- cbind(calendar[keep, , drop = FALSE], scale(climate))
  qr_z <- qr(z)
  rank_z <- qr_z$rank
  if (rank_z < ncol(z) || n <= rank_z + 1L) {
    return(list(status = "rank", n = n, keep = keep))
  }

  # Frisch-Waugh-Lovell: residualize NDVI and all storage lags against the
  # same calendar-month factors, linear trend and response-month controls.
  yz <- qr.resid(qr_z, cbind(yy[keep], xx[keep, , drop = FALSE]))
  y <- yz[, 1L]
  x <- yz[, -1L, drop = FALSE]
  xx_ss <- colSums(x^2)
  yy_ss <- sum(y^2)
  if (!is.finite(yy_ss) || yy_ss <= 1e-12 ||
      any(!is.finite(xx_ss) | xx_ss <= 1e-12)) {
    return(list(status = "variance", n = n, keep = keep))
  }

  xy <- colSums(x * y)
  r <- pmin(1, pmax(-1, xy / sqrt(xx_ss * yy_ss)))
  beta <- xy / xx_ss
  err <- y - sweep(x, 2, beta, "*")
  score_calendar <- matrix(0, nrow = n_resp, ncol = ncol(x))
  score_calendar[keep, ] <- x * err

  # HAC variance for the single storage coefficient in each full regression.
  # Bartlett weights use actual calendar-month offsets. HC1-style scale
  # adjustment and asymptotic two-sided normal p-values are used.
  adjustment <- n / (n - rank_z - 1L)
  vc <- sweep(bartlett_meat(score_calendar, bandwidths) * adjustment,
              2, xx_ss^2, "/")
  if (any(!is.finite(vc) | vc <= 0)) {
    return(list(status = "variance", n = n, keep = keep))
  }
  se <- sqrt(vc)
  raw_p <- 2 * stats::pnorm(-abs(sweep(1 / se, 2, beta, "*")))
  # Requiring agreement across both bandwidths: combine the two raw p-values
  # at each lag BEFORE applying the spatial and lag multiplicity corrections.
  p <- cbind(raw_p[1L, ], raw_p[2L, ], pmax(raw_p[1L, ], raw_p[2L, ]))
  groups <- rep(seq_len(2L), each = n_lag)
  indices <- split(seq_along(r), groups)
  ph <- p
  for (g in indices) {
    ph[g, ] <- apply(p[g, , drop = FALSE], 2, stats::p.adjust,
                    method = "holm", n = n_lag)
  }
  peak_ix <- vapply(indices, function(g) g[which.max(abs(r[g]))], integer(1))
  result <- data.frame(
    Variable = rep(c("TWSA", "Generalized_GWSA"), each = n_lag),
    Lag_months = rep(seq_len(n_lag) - 1L, 2L), N = n, Partial_r = r,
    p_HAC12 = p[, 1L], p_HAC24 = p[, 2L], p_HAC_both = p[, 3L],
    p_Holm12 = ph[, 1L], p_Holm24 = ph[, 2L], p_Holm_both = ph[, 3L],
    stringsAsFactors = FALSE
  )

  # Descriptive residual lag-one correlation at each displayed peak.
  # Consecutive calendar months only, with no pairs crossing data gaps.
  consecutive <- which(diff(keep) == 1L)
  peak_ar1 <- vapply(peak_ix, function(j) {
    if (length(consecutive) < 3L) return(NA_real_)
    stats::cor(err[consecutive, j], err[consecutive + 1L, j])
  }, numeric(1))
  result$Peak <- seq_len(nrow(result)) %in% peak_ix
  list(status = "tested", n = n, keep = keep, tests = result, ar1 = peak_ar1)
}

add_map_adjustment <- function(peaks) {
  # Pool both variables and all tested cells. One pointwise Holm-adjusted
  # peak p-value per cell-variable family enters each map-wise BY correction.
  # The peak is descriptive. This is not a confidence set for its exact lag.
  peaks$q_BY12 <- stats::p.adjust(peaks$p_Holm12, method = "BY")
  peaks$q_BY24 <- stats::p.adjust(peaks$p_Holm24, method = "BY")
  peaks$q_BY_both <- stats::p.adjust(peaks$p_Holm_both, method = "BY")
  peaks
}

summarize_threshold <- function(peaks, field, alpha) {
  t <- peaks[peaks$Variable == "TWSA", , drop = FALSE]
  g <- peaks[peaks$Variable == "Generalized_GWSA", , drop = FALSE]
  stopifnot(identical(t$Cell, g$Cell))
  t_pass <- t[[field]] <= alpha
  g_pass <- g[[field]] <= alpha
  lag_mid <- function(v, pass) if (any(pass)) stats::median(v[pass]) else NA_real_
  pct <- function(v) 100 * mean(v)
  data.frame(
    Criterion = field, Tested_pixels = nrow(t),
    TWSA_pass_n = sum(t_pass), TWSA_pass_pct = pct(t_pass),
    GWSA_pass_n = sum(g_pass), GWSA_pass_pct = pct(g_pass),
    At_least_one_n = sum(t_pass | g_pass), At_least_one_pct = pct(t_pass | g_pass),
    TWSA_only_n = sum(t_pass & !g_pass), GWSA_only_n = sum(!t_pass & g_pass),
    Both_n = sum(t_pass & g_pass), Neither_n = sum(!t_pass & !g_pass),
    TWSA_peak_lag_median_months = lag_mid(t$Lag_months, t_pass),
    GWSA_peak_lag_median_months = lag_mid(g$Lag_months, g_pass),
    TWSA_positive_pct_among_pass = if (any(t_pass)) pct(t$Partial_r[t_pass] > 0) else NA_real_,
    GWSA_negative_pct_among_pass = if (any(g_pass)) pct(g$Partial_r[g_pass] < 0) else NA_real_
  )
}

make_lag_index <- function(n_months, max_lag) {
  response_ix <- seq.int(max_lag + 1L, n_months)
  list(response = response_ix, storage = outer(response_ix, 0:max_lag, "-"))
}

self_test <- function() {
  labelled <- p_month(c("NDVI_2002_04", "2024-12_water.tif", "bad"))
  stopifnot(identical(format(labelled), c("2002-04-01", "2024-12-01", NA_character_)))
  stopifnot(identical(month_indices(labelled[1:2], rev(labelled[1:2]), "test"), c(2L, 1L)))

  z <- matrix(0, nrow = 25L)
  z[c(1L, 2L, 14L, 16L), 1L] <- c(1, 2, 3, 4)
  stopifnot(isTRUE(all.equal(as.numeric(bartlett_meat(z, c(12L, 24L))),
                            c(54.9230769230769, 75.28), tolerance = 1e-12)))
  stopifnot(isTRUE(all.equal(stats::p.adjust(c(.001, .01, .04, rep(.5, 10)),
                                           method = "holm")[1:3],
                            c(.013, .12, .44))))

  set.seed(20261121L)
  n <- 240L
  dates <- seq(as.Date("2000-01-01"), by = "month", length.out = n)
  ix <- make_lag_index(n, 12L)
  mon <- as.integer(format(dates, "%m"))
  p <- rnorm(n)
  temp <- rnorm(n)
  ex <- rnorm(n)
  eg <- rnorm(n)
  t <- seq_len(n)
  xx <- ex + 2 * sin(2 * pi * mon / 12) + t / 50
  gg <- eg + 3 * cos(2 * pi * mon / 12) - t / 70
  yy <- c(rep(NA_real_, 7L), 1.8 * ex[4:(n - 4)] - 1.3 * eg[1:(n - 7)]) +
    5 * sin(2 * pi * mon / 12) + .4 * t / 20 + .5 * p - .3 * temp + rnorm(n, sd = .2)
  spec <- function(y, x, g) {
    fit_pixel(y, x, g, p, temp, ix$response, ix$storage,
              build_calendar_design(dates[ix$response]), mon[ix$response],
              c(12L, 24L), min_n = 180L, min_per_month = 5L)
  }
  a <- spec(yy, xx, gg)
  stopifnot(a$status == "tested")
  ap <- a$tests[a$tests$Peak, ]
  stopifnot(identical(ap$Lag_months, c(4L, 7L)), ap$Partial_r[1] > .75,
            ap$Partial_r[2] < -.50, all(ap$p_Holm_both < .05))
  plus <- spec(yy + mon^2 + t / 3, xx + mon, gg - mon^2)
  stopifnot(isTRUE(all.equal(a$tests$Partial_r, plus$tests$Partial_r,
                            tolerance = 1e-9)))
  xx[100] <- NA_real_
  yy[150] <- NA_real_
  hole <- spec(yy, xx, gg)
  stopifnot(hole$status == "tested", identical(ix$response[hole$keep],
              as.integer(setdiff(ix$response, c(100:112, 150L)))))
  stopifnot(all(hole$tests$N == length(hole$keep)),
            all(hole$tests$p_Holm_both >= hole$tests$p_Holm12),
            all(hole$tests$p_Holm_both >= hole$tests$p_Holm24))
  demo <- data.frame(p_Holm12 = c(.001, .01, .08, NA_real_),
                     p_Holm24 = c(.002, .02, .08, NA_real_),
                     p_Holm_both = c(.002, .02, .09, NA_real_))
  adjusted <- add_map_adjustment(demo)
  stopifnot(isTRUE(all.equal(adjusted$q_BY_both,
                            stats::p.adjust(demo$p_Holm_both, "BY"))))
  message("Synthetic checks passed: month matching, calendar HAC, lag sign, ",
          "season/trend invariance, common months, Holm and pooled BY.")
}

write_map <- function(template, peaks, status, out_dir, alpha) {
  t <- peaks[peaks$Variable == "TWSA", , drop = FALSE]
  g <- peaks[peaks$Variable == "Generalized_GWSA", , drop = FALSE]
  stopifnot(identical(t$Cell, g$Cell))
  nc <- terra::ncell(template)
  cols <- c("Partial_r", "Lag_months", "N", "Residual_AR1",
            "p_Holm12", "p_Holm24", "q_BY12", "q_BY24", "q_BY_both")
  m <- matrix(NA_real_, nrow = nc, ncol = 2L * length(cols) + 3L)
  m[t$Cell, seq_along(cols)] <- as.matrix(t[, cols])
  m[g$Cell, length(cols) + seq_along(cols)] <- as.matrix(g[, cols])
  # On tested cells: 0 = neither, 1 = TWSA only, 2 = GWSA only, 3 = both.
  m[t$Cell, 2L * length(cols) + 1L] <- (t$q_BY12 <= alpha) + 2L * (g$q_BY12 <= alpha)
  m[t$Cell, 2L * length(cols) + 2L] <- (t$q_BY_both <= alpha) + 2L * (g$q_BY_both <= alpha)
  m[status$Cell, 2L * length(cols) + 3L] <- as.integer(status$Status == "tested")
  out <- terra::rast(template, nlyrs = ncol(m))
  terra::values(out) <- m
  names(out) <- c(paste0("TWSA_", cols), paste0("GWSA_", cols),
                   "Association_Class_BY12", "Association_Class_BY_both",
                   "Tested_1_or_Unavailable_0")
  terra::writeRaster(out, file.path(out_dir, "NDVI_Lag_HAC_Peaks.tif"),
                    overwrite = FALSE, datatype = "FLT8S", gdal = "COMPRESS=LZW")
}

main <- function() {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("Install the terra package in R before running this analysis.")
  }
  project <- SJY_ROOT
  data_root <- RAW_ROOT
  result <- DATA_ROOT
  twsa_folder <- file.path(result, "twsa_01deg")
  gwsa_folder <- file.path(result, "gwsa_01deg")
  ndvi_file <- file.path(data_root, "NDVI", "SJY_MOD13A3_Monthly_NDVI_200204_202412_01deg.tif")
  era_file <- file.path(data_root, "ERA-5", "data_stream-moda.nc")
  boundary <- file.path(DATA_ROOT, "boundary", "Coundy_Sanjiangyuan.shp")
  needed <- c(twsa_folder, gwsa_folder, ndvi_file, era_file, boundary)
  if (any(!file.exists(needed))) {
    stop("Missing input: ", paste(needed[!file.exists(needed)], collapse = "\n"))
  }

  target <- seq(as.Date("2002-04-01"), as.Date("2024-12-01"), by = "month")
  max_lag <- 12L
  min_n <- 200L
  min_per_month <- 5L
  bandwidths <- c(12L, 24L)
  alpha <- .05
  ix <- make_lag_index(length(target), max_lag)
  response_dates <- target[ix$response]
  cal <- build_calendar_design(response_dates)
  month_no <- as.integer(format(response_dates, "%m"))

  message("[1/4] Checking monthly labels and reading TWSA, GWSA, NDVI, tp and stl1.")
  t <- read_storage(twsa_folder, target, "TWSA")
  g <- read_storage(gwsa_folder, target, "Generalized GWSA")
  n <- terra::rast(ndvi_file)
  if (terra::nlyr(n) != length(target)) stop("Expected 273 NDVI bands.")
  nb <- month_indices(p_month(names(n)), target, "NDVI band descriptions")
  ndvi_bands <- names(n)[nb]
  n <- n[[nb]]
  p <- read_era(era_file, "tp", target)
  s <- read_era(era_file, "stl1", target)

  rasters <- list(NDVI = n, TWSA = t$raster, GWSA = g$raster,
                   Precipitation = p, Soil_temperature = s)
  for (label in names(rasters)) {
    if (!nzchar(terra::crs(rasters[[label]]))) stop(label, ": missing raster CRS.")
  }
  v <- terra::vect(boundary)
  if (!nzchar(terra::crs(v))) stop("The Sanjiangyuan boundary has no CRS.")
  v <- terra::project(v, terra::crs(t$raster))
  template <- terra::crop(t$raster[[1L]], v, snap = "out")
  template <- terra::mask(terra::init(template, 1), v)
  domain <- which(is.finite(terra::values(template, mat = FALSE)))
  if (!length(domain)) stop("No cells in the Sanjiangyuan study-area mask.")

  align <- function(x, label) {
    if (!terra::same.crs(x, template)) {
      x <- terra::project(x, template, method = "bilinear")
    } else {
      direct <- terra::crop(x, template, snap = "near")
      if (terra::compareGeom(direct, template, stopOnError = FALSE)) {
        x <- direct
      } else {
        x <- terra::resample(terra::crop(x, terra::ext(template) + .5),
                             template, method = "bilinear")
      }
    }
    if (terra::nlyr(x) != length(target)) stop(label, ": unexpected band count after alignment.")
    terra::values(x, mat = TRUE)[domain, , drop = FALSE]
  }
  message("[2/4] Aligning inputs to the TWSA grid.")
  data <- lapply(names(rasters), function(k) {
    message("  ", k)
    align(rasters[[k]], k)
  })
  names(data) <- names(rasters)
  ndvi_values <- data$NDVI[is.finite(data$NDVI)]
  if (!length(ndvi_values) || min(ndvi_values) < -.2001 || max(ndvi_values) > 1.0001) {
    stop("NDVI is outside the expected [-0.2, 1] range. Check scale and nodata.")
  }

  out_parent <- file.path(OUT_ROOT, "NDVI_Lag_HAC_Holm_BY")
  dir.create(out_parent, recursive = TRUE, showWarnings = FALSE)
  run_stamp <- paste0(format(Sys.time(), "%Y%m%d_%H%M%S"), "_", Sys.getpid())
  out <- file.path(out_parent, run_stamp)
  if (!dir.create(out)) stop("Could not create a new result directory: ", out)
  manifest <- data.frame(Month = format(target, "%Y-%m"), NDVI_band = ndvi_bands,
                         TWSA_file = t$files, GWSA_file = g$files,
                         Common_response_candidate = seq_along(target) %in% ix$response)
  utils::write.csv(manifest, file.path(out, "Input_Months.csv"), row.names = FALSE,
                   fileEncoding = "UTF-8")

  message("[3/4] Fitting 13 lags for each of two indicators. Giving progress every 250 cells.")
  coords <- terra::xyFromCell(template, domain)
  grid <- data.frame(Cell = domain, Longitude = coords[, 1L], Latitude = coords[, 2L],
                     N_complete = NA_integer_, Status = NA_character_)
  pixels <- vector("list", length(domain))
  peaks <- vector("list", length(domain))
  for (i in seq_along(domain)) {
    a <- fit_pixel(data$NDVI[i, ], data$TWSA[i, ], data$GWSA[i, ],
                   data$Precipitation[i, ], data$Soil_temperature[i, ],
                   ix$response, ix$storage, cal, month_no, bandwidths, min_n, min_per_month)
    grid$N_complete[i] <- a$n
    grid$Status[i] <- a$status
    if (a$status == "tested") {
      pixels[[i]] <- data.frame(
        Cell = grid$Cell[i],
        Longitude = grid$Longitude[i],
        Latitude = grid$Latitude[i],
        a$tests,
        row.names = NULL,
        check.names = FALSE
      )
      peaks[[i]] <- pixels[[i]][pixels[[i]]$Peak, , drop = FALSE]
      peaks[[i]]$Residual_AR1 <- a$ar1
    }
    if (i %% 250L == 0L || i == length(domain)) message("  ", i, " / ", length(domain))
  }
  utils::write.csv(grid, file.path(out, "Pixel_Eligibility.csv"), row.names = FALSE)
  tested <- sum(grid$Status == "tested")
  if (!tested) stop("No eligible cells. Inspect Pixel_Eligibility.csv in ", out)

  message("[4/4] Applying map-wise adjustment and saving results.")
  tests <- do.call(rbind, pixels)
  peaks <- add_map_adjustment(do.call(rbind, peaks))
  stopifnot(nrow(tests) == tested * 2L * (max_lag + 1L), nrow(peaks) == tested * 2L)
  fields <- c("p_Holm12", "p_Holm24", "p_Holm_both", "q_BY12", "q_BY24", "q_BY_both")
  summary <- do.call(rbind, lapply(fields, function(k) summarize_threshold(peaks, k, alpha)))
  utils::write.csv(tests, file.path(out, "NDVI_Lag_HAC_All_Lags.csv"), row.names = FALSE)
  utils::write.csv(peaks, file.path(out, "NDVI_Lag_HAC_Peaks.csv"), row.names = FALSE)
  utils::write.csv(summary, file.path(out, "NDVI_Lag_HAC_Summary.csv"), row.names = FALSE)
  write_map(template, peaks, grid, out, alpha)

  map_summary <- summary[summary$Criterion %in% c("q_BY12", "q_BY24", "q_BY_both"), ]
  compact <- map_summary[, c("Criterion", "Tested_pixels", "TWSA_pass_pct",
                             "GWSA_pass_pct", "At_least_one_pct",
                             "TWSA_peak_lag_median_months", "GWSA_peak_lag_median_months")]
  output_text <- c(
    "NDVI time-lag reanalysis, ready for review",
    paste("Output folder:", out),
    paste("Input months:", format(min(target), "%Y-%m"), "to", format(max(target), "%Y-%m"), length(target)),
    paste("Candidate response months:", format(min(response_dates), "%Y-%m"), "to",
          format(max(response_dates), "%Y-%m"), length(response_dates)),
    paste("Study-area pixels:", length(domain), "| Tested jointly:", tested),
    paste("Eligibility:", paste(names(table(grid$Status)), table(grid$Status), collapse = "; ")),
    paste("Actual complete months (min/median/max):",
          paste(range(grid$N_complete[grid$Status == "tested"])[1L],
                stats::median(grid$N_complete[grid$Status == "tested"]),
                range(grid$N_complete[grid$Status == "tested"])[2L], sep = " / ")),
    "Lag k compares NDVI(t) with storage(t-k). All lags and both indices use identical months within a pixel.",
    "Calendar-month factors, linear time, and concurrent tp and stl1 enter each regression.",
    "Primary: HAC12 + within-family Holm + pooled map-wise BY. HAC24 is a bandwidth sensitivity.",
    "Both = max(p_HAC12, p_HAC24) at each individual lag followed by Holm and BY.",
    "BY pools selected-peak Holm p-values from both variables and all tested pixels.",
    "The peak is the strongest sample absolute partial correlation. Its lag is descriptive.",
    "Percentages count valid grid cells, not physical area. NA lag medians mean no passing grid cells.",
    "Raster association classes: 0 neither; 1 TWSA only; 2 generalized GWSA only; 3 both.",
    "Pixels excluded from testing have NA association classes.",
    "HAC uses approximate inference. These are conditional associations.",
    "",
    capture.output(print(compact, row.names = FALSE, digits = 4)),
    "",
    "Input paths:",
    paste("  NDVI", ndvi_file), paste("  ERA5", era_file), paste("  TWSA", twsa_folder),
    paste("  GWSA", gwsa_folder), paste("  Boundary", boundary),
    paste("R", getRversion(), "| terra", as.character(utils::packageVersion("terra")))
  )
  writeLines(enc2utf8(output_text), file.path(out, "00_运行结果发给我.txt"), useBytes = TRUE)
  cat(output_text[seq_len(22L)], sep = "\n")
  message("\nFinished. Please send the report named 00_运行结果发给我.txt in: ", out)
}

if ("--self-test" %in% commandArgs(trailingOnly = TRUE)) {
  self_test()
} else {
  main()
}
