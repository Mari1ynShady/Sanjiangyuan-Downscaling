## config.R -------------------------------------------------------------------
## Central path configuration for the Sanjiangyuan downscaling repository.
## Every script in code/ sources this file, so no absolute path is stored in
## any individual script.
##
## Defaults assume the repository layout:
##   <repo>/data       shipped data      (twsa_01deg, gwsa_01deg, stacks, ...)
##   <repo>/data-raw   raw source data   (GRACE mascons, ERA5, DEM, NDVI, ...)
##   <repo>/outputs    generated products
##
## To use data stored elsewhere, set the environment variables below before
## running a script, e.g. in .Rprofile or .Renviron:
##   SJY_DATA_ROOT = "D:/my_data/sjy_repo/data"
##   SJY_RAW_ROOT  = "D:/my_data/sjy_repo/data-raw"
##   SJY_OUT_ROOT  = "D:/my_data/sjy_repo/outputs"
## -----------------------------------------------------------------------------

if (!exists("SJY_ROOT")) {
  SJY_ROOT <- getwd()
}
SJY_ROOT <- normalizePath(SJY_ROOT, winslash = "/", mustWork = FALSE)

DATA_ROOT <- Sys.getenv("SJY_DATA_ROOT", unset = file.path(SJY_ROOT, "data"))
RAW_ROOT  <- Sys.getenv("SJY_RAW_ROOT",  unset = file.path(SJY_ROOT, "data-raw"))
OUT_ROOT  <- Sys.getenv("SJY_OUT_ROOT",  unset = file.path(SJY_ROOT, "outputs"))

for (.d in c(DATA_ROOT, RAW_ROOT, OUT_ROOT)) {
  dir.create(.d, showWarnings = FALSE, recursive = TRUE)
}
DATA_ROOT <- normalizePath(DATA_ROOT, winslash = "/", mustWork = FALSE)
RAW_ROOT  <- normalizePath(RAW_ROOT,  winslash = "/", mustWork = FALSE)
OUT_ROOT  <- normalizePath(OUT_ROOT,  winslash = "/", mustWork = FALSE)
rm(.d)

## Convenience helpers ---------------------------------------------------------
p_data <- function(...) file.path(DATA_ROOT, ...)
p_raw  <- function(...) file.path(RAW_ROOT, ...)

## p_out() returns a path under OUT_ROOT and creates it as a directory.
p_out <- function(...) {
  p <- file.path(OUT_ROOT, ...)
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}
