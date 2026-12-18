## =====================================================================
## d00b_patch_oisst_ncei.R
## Step 0b: rebuild the OISST years that the ERDDAP aggregate serves
## incompletely, from NOAA NCEI's daily file archive.
## Run order for Level 3: d00a_download_oisst.R -> d00b_patch_oisst_ncei.R -> d01 -> ...
##
## Adapted for release from patch_oisst_ncei.R (PhD project, August 2026). Changes:
## paths come from environment variables, the years to rebuild are listed as used
## for the manuscript's archive, the grid reference year is 2020 instead of 2024
## (2024 is itself rebuilt; all 44 years share one grid, so the output grid is the
## same), and comments unrelated to this archive were removed.
## The requests, grid matching and file format are unchanged.
##
## Why: when the archive was built (4 August 2026), the CoastWatch ERDDAP aggregate
## ncdcOisst21Agg returned roughly alternate days for 1992 to 1998 and 2023 (a request
## for January 1995 returned 15 of 31 days); no request shape retrieved the missing
## days. The file attributes of the archive used in the manuscript show that
## 1992 to 1998 and 2021 to 2025 were rebuilt with this script; the reason for
## 2021, 2022, 2024 and 2025 was not recorded beyond incomplete ERDDAP coverage.
##
## Source: https://www.ncei.noaa.gov/data/sea-surface-temperature-optimum-interpolation/
##         v2.1/access/avhrr/YYYYMM/oisst-avhrr-v02r01.YYYYMMDD.nc
## These are the v2.1 final daily files (product version v02r01). Each global daily
## file is about 1.6 MB, so one year is about 600 MB of transfer for about 14 MB kept.
## The grid is copied from an ERDDAP-sourced year (REFERENCE_YEAR), so rebuilt years
## stack exactly with the downloaded ones. Run this only after d00a has produced a
## verified REFERENCE_YEAR file.
##
## RUN:
##   source("code/d00b_patch_oisst_ncei.R")
##   patch_years(PATCH_YEARS)
##   grid_check(); na_day_report()      # must print "No all-NA days"; if it lists days,
##                                      # run topup_years(<those years>) and na_day_report() again until it does
##   source("code/d00a_download_oisst.R"); check_complete()   # must report ARCHIVE COMPLETE before d01
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OUTDIR      <- Sys.getenv("EXPOSURE_OISST_DIR", file.path(PROJECT_DIR, "raw", "noaa_oisst"))
LOGFILE     <- file.path(OUTDIR, "provenance_log.csv")
LON_MIN <- 108.0; LON_MAX <- 130.5
LAT_MIN <- -36.5; LAT_MAX <- -10.0
PATCH_YEARS    <- c(1992:1998, 2021:2025)   # years rebuilt for the manuscript's archive
REFERENCE_YEAR <- 2020                       # an ERDDAP-sourced year that verified cleanly
NCEI_BASE <- "https://www.ncei.noaa.gov/data/sea-surface-temperature-optimum-interpolation/v2.1/access/avhrr"
DAY_DELAY <- 0.2                             # pause between daily requests

if (!requireNamespace("ncdf4", quietly = TRUE)) stop("Package ncdf4 is required.")
if (!dir.exists(OUTDIR)) stop("Output directory not found: ", OUTDIR, ". Run d00a_download_oisst.R first.")

## verify_oisst() and log_row() come from d00a; source it if they are not loaded.
if (!exists("verify_oisst") || !exists("log_row")) {
  f <- file.path(PROJECT_DIR, "code", "d00a_download_oisst.R")
  if (!file.exists(f)) stop("Cannot find ", f)
  source(f)
}

## ---- 1. Helpers -------------------------------------------------------------
daily_url <- function(d) {
  ymd <- format(d, "%Y%m%d")
  sprintf("%s/%s/oisst-avhrr-v02r01.%s.nc", NCEI_BASE, substr(ymd, 1, 6), ymd)
}

## Target grid read from an ERDDAP-sourced file, so rebuilt years match exactly.
reference_grid <- function(year = REFERENCE_YEAR) {
  f <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  if (!file.exists(f)) stop("Reference file not found: ", f, ". Set REFERENCE_YEAR to a year that downloaded cleanly.")
  nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc), add = TRUE)
  list(lon = nc$dim$longitude$vals, lat = nc$dim$latitude$vals)
}

## Match reference coordinates onto the global 0.25 degree grid by nearest centre.
grid_idx <- function(vals, target) {
  i <- vapply(target, function(t) which.min(abs(vals - t)), integer(1))
  if (any(abs(vals[i] - target) > 1e-6)) stop("Reference grid does not align with the global OISST grid.")
  if (!all(diff(i) == 1)) stop("Reference coordinates are not contiguous.")
  c(start = min(i), count = length(i))
}

fetch_day <- function(d, ix, iy, attempts = 3L) {
  f <- tempfile(fileext = ".nc"); on.exit(unlink(f), add = TRUE)
  ok <- FALSE
  for (a in seq_len(attempts)) {
    ok <- tryCatch({
      utils::download.file(daily_url(d), f, mode = "wb", quiet = TRUE)
      file.exists(f) && file.size(f) > 5e5
    }, error = function(e) FALSE)
    if (ok) break
    Sys.sleep(1 * a)
  }
  if (!ok) return(NULL)
  nc <- tryCatch(ncdf4::nc_open(f), error = function(e) NULL)
  if (is.null(nc)) return(NULL)
  on.exit(ncdf4::nc_close(nc), add = TRUE)
  ## NCEI daily files are [lon, lat, zlev, time] with a single zlev and time.
  ncdf4::ncvar_get(nc, "sst", start = c(ix["start"], iy["start"], 1, 1), count = c(ix["count"], iy["count"], 1, 1))
}

## ---- 2. Rebuild one year ---------------------------------------------------
patch_year <- function(year, overwrite = FALSE) {
  dest <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  if (file.exists(dest) && !overwrite) stop("File already exists. Pass overwrite = TRUE to replace it: ", dest)
  dates <- seq(as.Date(sprintf("%d-01-01", year)), as.Date(sprintf("%d-12-31", year)), by = "day")

  message("Year ", year, ": reading grid from first day ...")
  f0 <- tempfile(fileext = ".nc")
  utils::download.file(daily_url(dates[1]), f0, mode = "wb", quiet = TRUE)
  nc0 <- ncdf4::nc_open(f0); glon <- nc0$dim$lon$vals; glat <- nc0$dim$lat$vals
  ncdf4::nc_close(nc0); unlink(f0)

  ref <- reference_grid(); ix <- grid_idx(glon, ref$lon); iy <- grid_idx(glat, ref$lat)
  lon <- ref$lon; lat <- ref$lat
  message("  grid: ", length(lon), " lon x ", length(lat), " lat  [", min(lon), " to ", max(lon), " / ",
          min(lat), " to ", max(lat), "]  (matched to ", REFERENCE_YEAR, ")")

  arr <- array(NA_real_, dim = c(length(lon), length(lat), length(dates))); got <- logical(length(dates))
  pb  <- utils::txtProgressBar(min = 0, max = length(dates), style = 3)
  for (i in seq_along(dates)) {
    x <- fetch_day(dates[i], ix, iy)
    if (!is.null(x)) { arr[, , i] <- x; got[i] <- TRUE }
    utils::setTxtProgressBar(pb, i); Sys.sleep(DAY_DELAY)
  }
  close(pb)
  n_missing <- sum(!got)
  message("  retrieved ", sum(got), " of ", length(dates), " days",
          if (n_missing) paste0("  MISSING: ", paste(format(dates[!got]), collapse = ", ")) else "")

  ## Same shape as the ERDDAP files: [longitude, latitude, zlev, time], seconds since 1970.
  arr4 <- array(arr, dim = c(length(lon), length(lat), 1, length(dates)))
  tsec <- as.numeric(as.POSIXct(paste(dates, "12:00:00"), tz = "UTC"))
  dlon <- ncdf4::ncdim_def("longitude", "degrees_east", lon)
  dlat <- ncdf4::ncdim_def("latitude", "degrees_north", lat)
  dzlv <- ncdf4::ncdim_def("zlev", "m", 0)
  dtim <- ncdf4::ncdim_def("time", "seconds since 1970-01-01T00:00:00Z", tsec, unlim = TRUE)
  vsst <- ncdf4::ncvar_def("sst", "degree_C", list(dlon, dlat, dzlv, dtim), missval = NA_real_, prec = "float")

  tmp <- paste0(dest, ".part")
  nc <- ncdf4::nc_create(tmp, vsst)
  ncdf4::ncvar_put(nc, vsst, arr4)
  ncdf4::ncatt_put(nc, 0, "source", "NOAA NCEI OISST v2.1 daily files")
  ncdf4::ncatt_put(nc, 0, "note", "Rebuilt from per-day NCEI files; the CoastWatch ERDDAP aggregate served this year incompletely")
  ncdf4::ncatt_put(nc, 0, "retrieved_utc", format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"))
  ncdf4::nc_close(nc)
  if (file.exists(dest)) unlink(dest)
  file.rename(tmp, dest)

  log_row(data.frame(
    retrieved_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    source = "NOAA NCEI daily files (patch)", dataset_id = "oisst-avhrr-v02r01", variable = "sst", year = year,
    lon_min = LON_MIN, lon_max = LON_MAX, lat_min = LAT_MIN, lat_max = LAT_MAX,
    file_mb = round(file.size(dest) / 1e6, 2), n_missing_days = n_missing,
    missing_dates = paste(format(dates[!got]), collapse = "|"), status = "ok", url = NCEI_BASE,
    stringsAsFactors = FALSE))
  message("  written: ", basename(dest), "  (", round(file.size(dest) / 1e6, 1), " MB)")
  invisible(dest)
}

patch_years <- function(years = PATCH_YEARS, overwrite = TRUE) {
  for (y in years) {
    message("\n==== ", y, " ====")
    tryCatch(patch_year(y, overwrite = overwrite), error = function(e) message("  ! ", y, ": ", conditionMessage(e)))
  }
}

## ---- 3. Checks after patching ----------------------------------------------
## Every yearly file must sit on one grid.
grid_check <- function() {
  fs <- sort(list.files(OUTDIR, pattern = "^oisst_\\d{4}\\.nc$", full.names = TRUE))
  info <- do.call(rbind, lapply(fs, function(f) {
    nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc), add = TRUE)
    data.frame(file = basename(f), nlon = nc$dim$longitude$len, nlat = nc$dim$latitude$len,
               lon1 = min(nc$dim$longitude$vals), lon2 = max(nc$dim$longitude$vals),
               lat1 = min(nc$dim$latitude$vals), lat2 = max(nc$dim$latitude$vals))
  }))
  key <- paste(info$nlon, info$nlat, info$lon1, info$lon2, info$lat1, info$lat2)
  if (length(unique(key)) == 1L) cat("All", nrow(info), "files share one grid:", info$nlon[1], "x", info$nlat[1], "\n") else {
    cat("GRID MISMATCH across files:\n"); print(info[key != names(sort(table(key), decreasing = TRUE))[1], ])
  }
  invisible(info)
}

## A day whose download failed occupies its slot filled with NA, which the date
## checks do not catch. These functions find and refetch such days.
all_na_days <- function(year) {
  f <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  if (!file.exists(f)) return(NULL)
  nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc), add = TRUE)
  x  <- ncdf4::ncvar_get(nc, "sst")
  tv <- as.Date(as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC"))
  tv[apply(x, length(dim(x)), function(sl) all(is.na(sl)))]
}

na_day_report <- function(years = NULL) {
  fs  <- sort(list.files(OUTDIR, pattern = "^oisst_\\d{4}\\.nc$"))
  yrs <- if (is.null(years)) as.integer(sub("oisst_(\\d{4})\\.nc", "\\1", fs)) else years
  out <- do.call(rbind, lapply(yrs, function(y) { d <- all_na_days(y); if (!length(d)) NULL else data.frame(year = y, date = d) }))
  if (is.null(out)) { cat("No all-NA days across", length(yrs), "years.\n"); return(invisible(NULL)) }
  cat(nrow(out), "all-NA day(s) across", length(unique(out$year)), "year(s):\n"); print(out, row.names = FALSE)
  invisible(out)
}

topup_year <- function(year) {
  bad <- all_na_days(year)
  if (!length(bad)) { message(year, ": nothing to top up"); return(invisible(0L)) }
  message(year, ": topping up ", length(bad), " day(s)")
  f  <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  nc <- ncdf4::nc_open(f, write = TRUE); on.exit(ncdf4::nc_close(nc), add = TRUE)
  tv <- as.Date(as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC"))
  nlon <- nc$dim$longitude$len; nlat <- nc$dim$latitude$len
  f0 <- tempfile(fileext = ".nc")
  utils::download.file(daily_url(bad[1]), f0, mode = "wb", quiet = TRUE)
  nc0 <- ncdf4::nc_open(f0)
  ix <- grid_idx(nc0$dim$lon$vals, nc$dim$longitude$vals); iy <- grid_idx(nc0$dim$lat$vals, nc$dim$latitude$vals)
  ncdf4::nc_close(nc0); unlink(f0)
  fixed <- 0L
  for (d in bad) {
    d <- as.Date(d, origin = "1970-01-01")
    x <- fetch_day(d, ix, iy, attempts = 5L)
    if (is.null(x)) { message("  ! still unavailable: ", format(d)); next }
    i <- which(tv == d)
    ncdf4::ncvar_put(nc, "sst", array(x, dim = c(nlon, nlat, 1, 1)), start = c(1, 1, 1, i), count = c(nlon, nlat, 1, 1))
    fixed <- fixed + 1L; Sys.sleep(DAY_DELAY)
  }
  message("  filled ", fixed, " of ", length(bad))
  invisible(fixed)
}

topup_years <- function(years) {
  for (y in years) tryCatch(topup_year(y), error = function(e) message("  ! ", y, ": ", conditionMessage(e)))
}
