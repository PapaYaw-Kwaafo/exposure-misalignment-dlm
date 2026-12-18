## =====================================================================
## d00a_download_oisst.R
## Step 0a: build the local NOAA OISST v2.1 archive used by d01 and d03.
## Run order for Level 3: d00a_download_oisst.R -> d00b_patch_oisst_ncei.R -> d01 -> ...
##
## Adapted for release from download_oisst.R (PhD project, August 2026), which built
## the archive used in the manuscript on 4 and 5 August 2026. Changes: paths come from
## environment variables instead of that project's configuration, the year range is
## the full 1982 to 2025, and comments unrelated to this archive were removed. The
## request, checks and file format are unchanged.
##
## Source: NOAA CoastWatch ERDDAP, dataset ncdcOisst21Agg, "SST, Daily Optimum
## Interpolation (OI), AVHRR Only, Version 2.1, Final, Global, 0.25 degree"
## (product version v02r01; doi:10.25921/RE9P-PT57). Subsetting is done by the
## server over plain HTTPS; no account is needed. One request per year.
##
## Output: EXPOSURE_OISST_DIR/oisst_YYYY.nc, one file per year, variable sst
## [longitude, latitude, zlev, time], time in seconds since 1970-01-01, cropped to
## the request box below (ERDDAP returns the enclosing grid centres, 108.125 to
## 130.625 E and 36.375 to 9.875 S). A provenance_log.csv is appended per request.
##
## Some years are served incompletely by the ERDDAP aggregate. Those years are
## rebuilt from NOAA NCEI's daily files by d00b_patch_oisst_ncei.R.
##
## RUN:
##   source("code/d00a_download_oisst.R")
##   run_oisst(dry_run = TRUE)      # shows the request URLs, downloads nothing
##   run_oisst()                    # download
##   then run d00b_patch_oisst_ncei.R, and afterwards:
##   source("code/d00a_download_oisst.R"); check_complete()   # must report ARCHIVE COMPLETE
##   (check_complete() runs verify_all() and gap_report(); proceed to d01 only if
##    all 44 years are present with no missing day)
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OUTDIR      <- Sys.getenv("EXPOSURE_OISST_DIR", file.path(PROJECT_DIR, "raw", "noaa_oisst"))
LOGFILE     <- file.path(OUTDIR, "provenance_log.csv")

LON_MIN <- 108.0; LON_MAX <- 130.5      # request box; grid centres sit at .125/.375/.625/.875
LAT_MIN <- -36.5; LAT_MAX <- -10.0
YEAR_START <- 1982
YEAR_END   <- 2025

ERDDAP   <- "https://coastwatch.pfeg.noaa.gov/erddap/griddap"
DATASET  <- "ncdcOisst21Agg"            # longitudes 0 to 360; this domain is positive
VARIABLE <- "sst"

## The aggregate occasionally omits a single day; such files are accepted with the
## gap recorded. A file fails if more than MAX_MISSING days are absent or if its
## first or last date is wrong (truncation).
MAX_MISSING <- 5L

## ERDDAP ends a connection after roughly 17 file requests, so requests are paced
## and retried with backoff.
DELAY_SEC    <- 4
MAX_ATTEMPTS <- 4L

## Wide plausibility bounds; they catch corruption, the date checks do the real work.
SST_MIN <- -3.5
SST_MAX <- 45.5

## ---- 1. Helpers -------------------------------------------------------------
build_url <- function(year) {
  ## Dimension order for this dataset: [time][zlev][latitude][longitude];
  ## zlev is a single surface level (0.0); latitude ascends.
  sprintf(
    "%s/%s.nc?%s[(%s-01-01T12:00:00Z):1:(%s-12-31T12:00:00Z)][(0.0):1:(0.0)][(%s):1:(%s)][(%s):1:(%s)]",
    ERDDAP, DATASET, VARIABLE, year, year, LAT_MIN, LAT_MAX, LON_MIN, LON_MAX)
}

expected_days <- function(year) {
  if ((year %% 4 == 0 && year %% 100 != 0) || year %% 400 == 0) 366L else 365L
}

log_row <- function(row) {
  new <- !file.exists(LOGFILE)
  utils::write.table(row, LOGFILE, sep = ",", row.names = FALSE,
                     col.names = new, append = !new, qmethod = "double")
}

## ---- 2. Verification ------------------------------------------------------
## deep = FALSE reads metadata only (dimensions and dates); deep = TRUE also reads values.
verify_oisst <- function(year, quiet = FALSE, deep = !quiet) {
  if (!requireNamespace("ncdf4", quietly = TRUE)) stop("Package ncdf4 is required.")
  f <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  if (!file.exists(f)) { if (!quiet) message("Not found: ", f); return(FALSE) }
  nc <- tryCatch(ncdf4::nc_open(f), error = function(e) NULL)
  if (is.null(nc)) { if (!quiet) message("Unreadable NetCDF: ", f); return(FALSE) }
  on.exit(ncdf4::nc_close(nc), add = TRUE)

  dims_ok <- all(c("time", "zlev", "latitude", "longitude") %in% names(nc$dim))
  vars_ok <- VARIABLE %in% names(nc$var)
  if (!dims_ok || !vars_ok) { if (!quiet) message("Missing expected dimensions or variable."); return(FALSE) }
  nt <- nc$dim$time$len; nz <- nc$dim$zlev$len
  ny <- nc$dim$latitude$len; nx <- nc$dim$longitude$len

  tv    <- as.POSIXct(nc$dim$time$vals, origin = "1970-01-01", tz = "UTC")
  first <- as.Date(min(tv)); last <- as.Date(max(tv))
  exp_first <- as.Date(sprintf("%d-01-01", year)); exp_last <- as.Date(sprintf("%d-12-31", year))
  dates_ok  <- identical(first, exp_first) && identical(last, exp_last)
  missing   <- as.Date(setdiff(as.character(seq(exp_first, exp_last, by = "day")), as.character(as.Date(tv))))
  n_missing <- length(missing)
  count_ok  <- n_missing <= MAX_MISSING
  shape_ok  <- nz == 1L && nx > 0L && ny > 0L

  values_ok <- TRUE; rng <- NULL; pna <- NULL
  if (deep) {
    x <- ncdf4::ncvar_get(nc, VARIABLE)
    rng <- range(x, na.rm = TRUE); pna <- 100 * mean(is.na(x))
    values_ok <- any(is.finite(x)) && rng[1] > SST_MIN && rng[2] < SST_MAX
  }
  ok <- dims_ok && vars_ok && count_ok && dates_ok && shape_ok && values_ok

  if (!quiet) {
    cat("File      :", basename(f), "\n")
    cat("Size (MB) :", round(file.size(f) / 1e6, 1), "\n")
    cat("Shape     : time", nt, "x zlev", nz, "x lat", ny, "x lon", nx, "\n")
    cat("Time steps:", nt, " expected:", expected_days(year),
        if (n_missing == 0L) " OK" else sprintf("  (%d missing: %s)", n_missing,
          paste(format(utils::head(missing, 10)), collapse = ", ")), "\n")
    cat("Date range:", format(first), "to", format(last), if (dates_ok) " OK" else "  <-- MISMATCH", "\n")
    cat("Longitude :", min(nc$dim$longitude$vals), "to", max(nc$dim$longitude$vals), "\n")
    cat("Latitude  :", min(nc$dim$latitude$vals), "to", max(nc$dim$latitude$vals), "\n")
    if (deep) cat("SST range :", paste(signif(rng, 5), collapse = " to "), "degC (", round(pna, 1), "% NA, land)\n")
    cat("STATUS    :", if (ok) "OK" else "FAILED", if (ok && n_missing > 0L) " (accepted with gaps)" else "", "\n")
  }
  attr(ok, "missing") <- missing
  ok
}

## ---- 3. Download ------------------------------------------------------------
fetch_year <- function(year, dry_run) {
  url  <- build_url(year)
  dest <- file.path(OUTDIR, sprintf("oisst_%d.nc", year))
  tmp  <- paste0(dest, ".part")
  ## A dry run reports what would happen and never modifies the archive.
  if (dry_run) {
    state <- if (!file.exists(dest)) "would download" else if (isTRUE(verify_oisst(year, quiet = TRUE, deep = FALSE)))
      "present and verified, would skip" else "present but fails verification, would refetch"
    message("  ", year, ": ", state, " | ", url); return(TRUE)
  }
  if (file.exists(dest)) {
    if (isTRUE(verify_oisst(year, quiet = TRUE, deep = FALSE))) {
      message("  ", year, " already present and verified, skipping"); return(TRUE)
    }
    message("  ", year, " exists but failed verification, refetching"); unlink(dest)
  }

  old_timeout <- getOption("timeout"); options(timeout = 1800)
  on.exit(options(timeout = old_timeout), add = TRUE)

  ## Download to .part and rename only on success; retry with backoff.
  status <- "FAILED: not attempted"
  for (attempt in seq_len(MAX_ATTEMPTS)) {
    status <- tryCatch({
      if (file.exists(tmp)) unlink(tmp)
      code <- utils::download.file(url, tmp, mode = "wb", quiet = TRUE)
      if (!identical(as.integer(code), 0L)) stop("download.file status ", code)
      if (!file.exists(tmp) || file.size(tmp) < 1e5) {
        ## ERDDAP answers a bad request with a small error page.
        msg <- if (file.exists(tmp)) paste(readLines(tmp, n = 5, warn = FALSE), collapse = " ") else "no file created"
        stop("server returned an error page: ", substr(msg, 1, 300))
      }
      file.rename(tmp, dest)
      if (!isTRUE(verify_oisst(year, quiet = TRUE, deep = FALSE))) stop("downloaded file failed verification")
      "ok"
    }, error = function(e) {
      if (file.exists(tmp)) unlink(tmp); if (file.exists(dest)) unlink(dest)
      paste("FAILED:", conditionMessage(e))
    })
    if (status == "ok") break
    if (attempt < MAX_ATTEMPTS) {
      wait <- DELAY_SEC * 2^(attempt - 1)
      message("    attempt ", attempt, " failed, retrying in ", wait, "s"); Sys.sleep(wait)
    }
  }
  Sys.sleep(DELAY_SEC)

  n_miss <- NA_integer_; miss_str <- ""
  if (status == "ok") {
    md <- attr(verify_oisst(year, quiet = TRUE, deep = FALSE), "missing")
    n_miss <- length(md)
    if (n_miss > 0L) { miss_str <- paste(format(md), collapse = "|")
      message("  ", year, ": accepted with ", n_miss, " missing day(s): ", miss_str) }
  }
  if (status != "ok") message("  ! ", year, ": ", status)

  log_row(data.frame(
    retrieved_utc = format(Sys.time(), tz = "UTC", "%Y-%m-%dT%H:%M:%SZ"),
    source = "NOAA CoastWatch ERDDAP", dataset_id = DATASET, variable = VARIABLE, year = year,
    lon_min = LON_MIN, lon_max = LON_MAX, lat_min = LAT_MIN, lat_max = LAT_MAX,
    file_mb = if (file.exists(dest)) round(file.size(dest) / 1e6, 2) else NA,
    n_missing_days = n_miss, missing_dates = miss_str, status = status, url = url,
    stringsAsFactors = FALSE))
  status == "ok"
}

run_oisst <- function(dry_run = FALSE) {
  dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
  message("Writing to: ", normalizePath(OUTDIR, "/", mustWork = FALSE))
  message("Dataset:    ", DATASET, "\n")
  ok <- 0L; fail <- 0L
  for (year in YEAR_START:YEAR_END) {
    if (!dry_run) message("  ", year, " ...")
    if (fetch_year(year, dry_run)) ok <- ok + 1L else fail <- fail + 1L
  }
  message("\nDone. ", ok, " succeeded, ", fail, " failed.")
  if (!dry_run) message("Provenance log: ", LOGFILE)
  invisible(list(ok = ok, failed = fail))
}

## ---- 4. Checks across all years -------------------------------------------
gap_report <- function() {
  yrs <- YEAR_START:YEAR_END
  out <- do.call(rbind, lapply(yrs, function(y) {
    md <- attr(verify_oisst(y, quiet = TRUE, deep = FALSE), "missing")
    if (is.null(md) || !length(md)) return(NULL)
    data.frame(year = y, date = md)
  }))
  if (is.null(out)) { cat("No missing days across", length(yrs), "years.\n"); return(invisible(NULL)) }
  cat(nrow(out), "missing day(s) across", length(unique(out$year)), "year(s):\n")
  print(out, row.names = FALSE)
  invisible(out)
}

verify_all <- function() {
  yrs <- YEAR_START:YEAR_END
  ok  <- vapply(yrs, function(y) isTRUE(verify_oisst(y, quiet = TRUE, deep = FALSE)), logical(1))
  if (any(!ok)) cat("FAILED or missing:", paste(yrs[!ok], collapse = ", "), "\n")
  cat(sum(ok), "of", length(yrs), "years complete.\n")
  invisible(data.frame(year = yrs, ok = ok))
}

## Final completeness check, run AFTER d00b_patch_oisst_ncei.R and before d01.
## verify_all() alone is not enough: its acceptance rule allows up to MAX_MISSING
## missing days per year. This requires every year present, verified, and with no
## missing day at all. (Days present but entirely NA are checked by d00b's na_day_report().)
check_complete <- function() {
  v   <- verify_all()
  gap <- gap_report()
  ok  <- all(v$ok) && is.null(gap)
  cat(if (ok) "ARCHIVE COMPLETE: all" else "ARCHIVE INCOMPLETE: do not run d01. Of", length(v$year),
      "years,", sum(v$ok), "verified;", if (is.null(gap)) 0L else nrow(gap), "missing day(s).\n")
  invisible(ok)
}
