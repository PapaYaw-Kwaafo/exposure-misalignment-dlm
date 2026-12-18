## =====================================================================
## d03e_mur_full_granule.R
## Empirical stage, step 3e.
## Completes the MUR record for the days NASA Harmony cannot subset (HTTP 500 in
## d03c and d03d). Instead of Harmony it downloads the full global MUR file for
## each still-missing date from the PO.DAAC archive and cuts out each cluster's
## box locally, writing a small file in the same format as the Harmony subsets.
## It first reconciles the d03d run, which was stopped before updating markers:
## any missing day whose file is now present and valid is counted as filled.
## Then: _done markers updated, affected cells.csv deleted. Rerun d03c afterwards
## to rebuild the merge (no Harmony downloads are repeated).
## Inputs:  raw/mur/<cluster>/<year>/_done, processed/mur_request_plan.csv,
##          earthdata_token.txt
## Outputs: raw/mur_full/<global file>.nc (kept unless KEEP_FULL = FALSE),
##          new subset files in raw/mur/<cluster>/<year>/, updated _done markers,
##          output/d03e_mur_full/d03e_log.txt, output/d03e_mur_full/gap_report.csv
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
TOKEN_FILE  <- file.path(PROJECT_DIR, "earthdata_token.txt")
RAW_DIR     <- file.path(PROJECT_DIR, "raw", "mur")
FULL_DIR    <- file.path(PROJECT_DIR, "raw", "mur_full")
PLAN_CSV    <- file.path(PROJECT_DIR, "processed", "mur_request_plan.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d03e_mur_full")
COLL_ID     <- "C1996881146-POCLOUD"
KEEP_FULL   <- TRUE          # keep the global files (a few hundred MB each) for provenance

for (p in c("httr2", "ncdf4", "data.table"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(httr2); library(data.table)
dir.create(FULL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
options(timeout = 3600)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d03e_log.txt"), split = TRUE)
tok <- trimws(readLines(TOKEN_FILE, warn = FALSE)[1])

## ---- 1. Missing days from the _done markers --------------------------------
done <- list.files(RAW_DIR, pattern = "^_done$", recursive = TRUE, all.files = TRUE, full.names = TRUE)
gaps <- rbindlist(lapply(done, function(f) {
  x <- readLines(f, warn = FALSE)
  m <- grep("^missing: ", x, value = TRUE)
  if (!length(m)) return(NULL)
  data.table(cluster = basename(dirname(dirname(f))), yr = as.integer(basename(dirname(f))),
             date = as.Date(trimws(strsplit(sub("^missing: ", "", m[1]), ",")[[1]])))
}))
cat("Missing cluster-days in markers:", nrow(gaps), "\n")
if (!nrow(gaps)) { sink(); stop("No missing days recorded; nothing to do") }
plan <- unique(fread(PLAN_CSV)[, .(cluster, lat0, lat1, lon0, lon1)])
gaps <- merge(gaps, plan, by = "cluster")

## ---- 2. Validation (as d03d) ---------------------------------------------
validate_file <- function(f, want) {
  tryCatch({
    nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
    if (!"analysed_sst" %in% names(nc$var)) stop("no analysed_sst")
    vd <- sapply(nc$var$analysed_sst$dim, `[[`, "name"); dt <- grep("time", vd, value = TRUE)[1]
    if (is.na(dt) || nc$dim[[dt]]$len != 1) stop("not exactly one time step")
    tu <- nc$dim[[dt]]$units
    if (!grepl("^seconds since", tu)) stop("time units ", tu)
    d <- as.Date(as.POSIXct(substr(sub(".*since ", "", tu), 1, 19), tz = "UTC") + nc$dim[[dt]]$vals, tz = "UTC")
    if (d != want) stop("file date ", d, " is not ", want)
    if (all(is.na(ncdf4::ncvar_get(nc, "analysed_sst")))) stop("all values missing")
    "ok"
  }, error = function(e) conditionMessage(e))
}
day_file <- function(dir_k, d) {
  f <- list.files(dir_k, pattern = sprintf("^%s.*\\.nc4?$", format(d, "%Y%m%d")), full.names = TRUE)
  if (length(f)) f[1] else NA_character_
}

## ---- 3. Reconcile the stopped d03d run -------------------------------------
gaps[, `:=`(result = NA_character_, detail = NA_character_)]
for (k in seq_len(nrow(gaps))) {
  g <- gaps[k]; f <- day_file(file.path(RAW_DIR, g$cluster, g$yr), g$date)
  if (!is.na(f)) {
    chk <- validate_file(f, g$date)
    if (chk == "ok") gaps[k, `:=`(result = "filled_harmony", detail = basename(f))]
    else { file.remove(f); cat("removed invalid", basename(f), ":", chk, "\n") }
  }
}
cat("Already filled by d03d:", sum(gaps$result == "filled_harmony", na.rm = TRUE), "\n")
todo_dates <- sort(unique(gaps[is.na(result), date]))
cat("Dates still missing:", length(todo_dates), ":", paste(format(todo_dates), collapse = ", "), "\n")

## ---- 4. Full global granule per date, cut boxes locally -------------------
## CMR lookup: returns list(status = "ok" | "none" | "cmr_error", url, msg)
granule_url <- function(d) {
  r <- tryCatch(
    request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
      req_url_query(collection_concept_id = COLL_ID,
                    temporal = sprintf("%sT00:00:00Z,%sT23:59:59Z", d, d), page_size = 10) |>
      req_timeout(60) |> req_retry(max_tries = 3) |> req_perform() |> resp_body_json(),
    error = function(e) e)
  if (inherits(r, "error")) return(list(status = "cmr_error", url = NA, msg = conditionMessage(r)))
  if (!length(r$feed$entry)) return(list(status = "none", url = NA, msg = "no granule in CMR"))
  links <- r$feed$entry[[1]]$links
  href  <- vapply(links, function(l) as.character(l$href), "")
  rel   <- vapply(links, function(l) if (is.null(l$rel)) "" else as.character(l$rel), "")
  base  <- basename(sub("\\?.*$", "", href))
  ok <- grepl("data#$", rel) & grepl("^https://", href) & grepl("\\.nc$", base) &
        !grepl("opendap|\\.dmrpp|\\.md5|\\.xml|s3://", href, ignore.case = TRUE)
  if (!any(ok)) return(list(status = "cmr_error", url = NA,
                            msg = paste("no https NetCDF data link among:", paste(base, collapse = ", "))))
  list(status = "ok", url = href[ok][1], msg = base[ok][1])
}
## Confirm a downloaded global file is a readable MUR granule
check_full <- function(f) tryCatch({
  nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
  if (!"analysed_sst" %in% names(nc$var)) stop("no analysed_sst")
  "ok"
}, error = function(e) conditionMessage(e))
## Cut one cluster box from a global file; dimension names and longitude
## convention are read from the file, not assumed
cut_box <- function(full, g) {
  nc <- ncdf4::nc_open(full); on.exit(ncdf4::nc_close(nc))
  vd <- sapply(nc$var$analysed_sst$dim, `[[`, "name")
  dn <- grep("^lon", vd, ignore.case = TRUE, value = TRUE)[1]
  dl <- grep("^lat", vd, ignore.case = TRUE, value = TRUE)[1]
  dt <- grep("time", vd, ignore.case = TRUE, value = TRUE)[1]
  if (anyNA(c(dn, dl, dt)) || length(vd) != 3) stop("unexpected dimensions: ", paste(vd, collapse = ", "))
  la <- nc$dim[[dl]]$vals; lo <- nc$dim[[dn]]$vals
  lon0 <- g$lon0; lon1 <- g$lon1
  if (max(lo) > 180 && lon0 < 0) { lon0 <- lon0 + 360; lon1 <- lon1 + 360 }   # 0..360 grid
  ii <- which(lo >= lon0 & lo <= lon1); jj <- which(la >= g$lat0 & la <= g$lat1)
  if (!length(ii) || !length(jj)) stop("box outside the grid")
  if (any(diff(ii) != 1) || any(diff(jj) != 1)) stop("box indices not contiguous")
  idx <- setNames(c(min(ii), min(jj), 1), c(dn, dl, dt))
  cnt <- setNames(c(length(ii), length(jj), 1), c(dn, dl, dt))
  v <- ncdf4::ncvar_get(nc, "analysed_sst", start = idx[vd], count = cnt[vd], collapse_degen = FALSE)
  v <- aperm(array(v, dim = cnt[vd]), match(c(dn, dl, dt), vd))          # to lon, lat, time
  list(v = v, lo = lo[ii], la = la[jj], u = ncdf4::ncatt_get(nc, "analysed_sst", "units")$value,
       tu = nc$dim[[dt]]$units, tv = nc$dim[[dt]]$vals)
}
write_subset <- function(b, out) {
  dl <- ncdf4::ncdim_def("lon", "degrees_east", b$lo)
  da <- ncdf4::ncdim_def("lat", "degrees_north", b$la)
  dt <- ncdf4::ncdim_def("time", b$tu, b$tv)
  vv <- ncdf4::ncvar_def("analysed_sst", b$u, list(dl, da, dt), missval = -999, prec = "double")
  nc <- ncdf4::nc_create(out, list(vv), force_v4 = TRUE)
  ncdf4::ncvar_put(nc, vv, b$v)
  ncdf4::ncatt_put(nc, 0, "source", "MUR v4.1 full granule from PO.DAAC, subset locally by d03e_mur_full_granule.R")
  ncdf4::nc_close(nc)
}

first_logged <- FALSE
for (ds in format(todo_dates, "%Y-%m-%d")) {
  d  <- as.Date(ds)
  gu <- granule_url(d)
  if (gu$status == "none") {
    gaps[date == d & is.na(result), `:=`(result = "source_gap", detail = gu$msg)]
    cat(ds, ": no MUR granule in CMR; cannot be filled from MUR\n"); next
  }
  if (gu$status == "cmr_error") {
    gaps[date == d & is.na(result), `:=`(result = "failed", detail = paste("CMR:", gu$msg))]
    cat(ds, ": CMR lookup failed:", gu$msg, "\n"); next
  }
  full <- file.path(FULL_DIR, gu$msg)
  if (file.exists(full) && check_full(full) != "ok") file.remove(full)       # stale or partial
  if (!file.exists(full)) {
    cat(ds, ": downloading", gu$msg, "\n")
    err <- tryCatch({ request(gu$url) |> req_auth_bearer_token(tok) |> req_retry(max_tries = 3) |>
                        req_timeout(3600) |> req_perform(path = full); check_full(full) },
                    error = function(e) conditionMessage(e))
    if (err != "ok") {
      if (file.exists(full)) file.remove(full)
      gaps[date == d & is.na(result), `:=`(result = "failed", detail = paste("download:", substr(err, 1, 200)))]
      cat("  download failed or file unreadable:", err, "\n"); next
    }
  }
  cat(ds, ": global file", round(file.size(full) / 1e6), "MB\n")
  if (!first_logged) {                       # record the real structure once
    nc <- ncdf4::nc_open(full)
    cat("  dims of analysed_sst:", paste(sapply(nc$var$analysed_sst$dim, function(z) sprintf("%s(%d)", z$name, z$len)), collapse = ", "),
        "; lon range", paste(round(range(nc$dim[[grep("^lon", names(nc$dim), value = TRUE)[1]]]$vals), 3),
                             collapse = " to "), "\n")
    ncdf4::nc_close(nc); first_logged <- TRUE
  }
  for (k in which(gaps$date == d & is.na(gaps$result))) {
    g <- gaps[k]; dir_k <- file.path(RAW_DIR, g$cluster, g$yr)
    out <- file.path(dir_k, sprintf("%s090000-JPL-L4_GHRSST-SSTfnd-MUR-GLOB-v02.0-fv04_analysed_sst_subsetted.nc4",
                                    format(d, "%Y%m%d")))
    res <- tryCatch({
      if (file.exists(out)) stop("destination already exists")
      b <- cut_box(full, g)
      if (all(is.na(b$v))) stop("all values missing in box: granule unusable here")
      tmp <- paste0(out, ".tmp"); write_subset(b, tmp)
      chk <- validate_file(tmp, d)
      if (chk != "ok") { file.remove(tmp); stop("validation: ", chk) }
      if (!file.rename(tmp, out)) stop("could not save ", out)
      "ok"
    }, error = function(e) conditionMessage(e))
    gaps[k, `:=`(result = if (res == "ok") "filled_full_granule" else "failed",
                 detail = if (res == "ok") basename(out) else res)]
    cat("  ", g$cluster, g$yr, ":", if (res == "ok") "filled" else paste("FAILED:", res), "\n")
  }
  if (!KEEP_FULL) file.remove(full)
}

## ---- 5. Update markers and invalidate cell tables --------------------------
filled <- gaps[result %in% c("filled_harmony", "filled_full_granule")]
for (cy in unique(filled[, paste(cluster, yr)])) {
  cl <- sub(" .*", "", cy); yy <- as.integer(sub(".* ", "", cy))
  dir_k <- file.path(RAW_DIR, cl, yy)
  still <- gaps[cluster == cl & yr == yy & !result %in% c("filled_harmony", "filled_full_granule"), date]
  x <- readLines(file.path(dir_k, "_done"), warn = FALSE)
  n_files <- length(list.files(dir_k, pattern = "^[0-9]{8}.*\\.nc4?$"))
  x[1] <- sub("missing_days=[0-9]+", sprintf("missing_days=%d", length(still)), x[1])
  x[1] <- sub("valid=[0-9]+", sprintf("valid=%d", n_files), x[1])
  if (!grepl("links_original_job=", x[1])) x[1] <- sub("links=", "links_original_job=", x[1], fixed = TRUE)
  x <- x[!grepl("^missing: ", x)]
  if (length(still)) x <- c(x, paste("missing:", paste(format(still), collapse = ", ")))
  x <- c(x, sprintf("gaps filled %s by d03d/d03e", format(Sys.Date())))
  writeLines(x, file.path(dir_k, "_done"))
  cf <- file.path(dir_k, "cells.csv"); if (file.exists(cf)) file.remove(cf)
}
fwrite(gaps[, .(cluster, yr, date, result, detail)], file.path(OUT_DIR, "gap_report.csv"))
cat("\nSummary:\n"); print(gaps[, .N, by = result])
cat("Cluster-years updated:", uniqueN(filled[, paste(cluster, yr)]), "\n")
sink()
cat("\nIf any days were filled, rerun d03c_mur_extract.R to rebuild the merge (no Harmony downloads).\n")
