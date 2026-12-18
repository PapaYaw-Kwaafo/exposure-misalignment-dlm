## =====================================================================
## d03c_mur_extract.R
## Empirical stage, step 3c.
## Production extraction of JPL MUR v4.1 (0.01 deg) through NASA Harmony,
## validated in d03b. Two stages, controlled by SELECT_ONLY:
##   SELECT_ONLY = TRUE : choose site-years from QC-accepted logger nights (d02),
##                        group nearby sites into request boxes, write the
##                        selection and the request plan. NO downloads.
##   SELECT_ONLY = FALSE: download one Harmony job per (cluster, year), cached
##                        and resumable; choose ONE MUR cell per site for all
##                        years; append product "mur" to the processed tables.
## MUR files are stamped 09:00 UTC; dates are converted explicitly to the UTC
## calendar date (checked against the file name) before matching.
## Inputs:  processed/aims_wa_deployments.csv (d01), processed/product_cells.csv,
##          processed/products_wa_daily.csv (d03), earthdata_token.txt
## Outputs: processed/mur_selection.csv, processed/mur_request_plan.csv,
##          raw/mur/<cluster>/<year>/*.nc4, mur rows added to the processed
##          tables (previous versions backed up), output/d03c_mur/d03c_log.txt
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
SELECT_ONLY  <- FALSE       # TRUE: selection and plan only, no downloads
TOKEN_FILE   <- file.path(PROJECT_DIR, "earthdata_token.txt")
WA_DEP       <- file.path(PROJECT_DIR, "processed", "aims_wa_deployments.csv")
LOGGER_CSV   <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")      # d02 output
CELLS_CSV    <- file.path(PROJECT_DIR, "processed", "product_cells.csv")
DAILY_CSV    <- file.path(PROJECT_DIR, "processed", "products_wa_daily.csv")
RAW_DIR      <- file.path(PROJECT_DIR, "raw", "mur")
OUT_DIR      <- file.path(PROJECT_DIR, "output", "d03c_mur")
COLL_ID      <- "C1996881146-POCLOUD"     # from CMR in d03b
YEARS        <- 2003:2025                 # years shared by OISST, CoralTemp and MUR
MIN_DAYS_YR  <- 180                       # minimum QC-accepted logger nights for a site-year
CLUSTER_DEG  <- 0.3                       # max extent of a site group (complete linkage)
BOX_PAD      <- 0.03                      # padding around each group, deg (3 MUR cells)
MUR_RES      <- 0.01
MIN_VALID    <- 0.8                       # as d03: valid share over logger nights
POLL_S       <- 30                        # seconds between status checks (no time limit per job)
RETRIES      <- 3           # download/validation attempts per finished job
MAX_NEW_JOBS <- Inf         # cluster-years to complete in this run (finished ones don't count); Inf = all
MAX_CONCURRENT <- 16        # Harmony jobs running at the same time
DL_PARALLEL  <- 16          # simultaneous file downloads per finished job

for (p in c("httr2", "ncdf4", "data.table"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(httr2); library(data.table)
if (packageVersion("httr2") < "1.1.0") stop("httr2 >= 1.1.0 needed for parallel downloads; run install.packages('httr2')")
dir.create(RAW_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, if (SELECT_ONLY) "d03c_select_log.txt" else "d03c_log.txt"), split = TRUE)

## ---- 1. Site-year selection from ACTUAL QC-accepted logger days ------------
## A logger-day is a subsite-date with a QC-accepted night mean (night_ok, flags 1
## and 2; d02), at any depth. This is a superset of the step 4 series, which may
## restrict depth further. Deployment dates are no longer used for selection.
dep <- fread(WA_DEP)
loc <- dep[, .(site = site[1], lat = lat[1], lon = lon[1]), by = subsite_id]
aw  <- fread(LOGGER_CSV, select = c("subsite_id", "date", "night_ok"))
obs_days <- unique(aw[!is.na(night_ok), .(subsite_id, date = as.Date(date))], by = c("subsite_id", "date"))
obs_days[, yr := as.integer(format(date, "%Y"))]
dep_days <- obs_days            # name kept: cell validity below is judged on these days
sy  <- obs_days[yr %in% YEARS, .(n_days = .N), by = .(subsite_id, yr)]
sel <- merge(sy[n_days >= MIN_DAYS_YR], loc, by = "subsite_id")
sel[, region := fcase(lat > -19, "North (Kimberley, offshore reefs)",
                      lat > -24, "Pilbara and Ningaloo",
                      lat > -28, "Gascoyne and Shark Bay",
                      default  = "South-west")]
cat("Site-years with >=", MIN_DAYS_YR, "QC-accepted logger nights in", min(YEARS), "to", max(YEARS), ":",
    nrow(sel), "of", nrow(sy), "\n")
print(sel[, .(sites = uniqueN(subsite_id), site_years = .N, days = sum(n_days)), by = region][order(region)])

## Group nearby sites so one request box serves several loggers
sites <- unique(sel[, .(subsite_id, site, lat, lon)])
if (nrow(sites) > 1) {
  xy <- cbind(sites$lon * cos(mean(sites$lat) * pi / 180), sites$lat)
  sites[, cluster := cutree(hclust(dist(xy), method = "complete"), h = CLUSTER_DEG)]
} else sites[, cluster := 1L]
sites[, cluster := sprintf("c%02d", cluster)]
sel <- merge(sel, sites[, .(subsite_id, cluster)], by = "subsite_id")
boxes <- sites[, .(lat0 = min(lat) - BOX_PAD, lat1 = max(lat) + BOX_PAD,
                   lon0 = min(lon) - BOX_PAD, lon1 = max(lon) + BOX_PAD,
                   n_sites = .N, sites = paste(unique(site), collapse = "; ")), by = cluster]
plan <- merge(unique(sel[, .(cluster, yr)]), boxes, by = "cluster")
plan[, cells_per_day := round((lat1 - lat0) / MUR_RES + 1) * round((lon1 - lon0) / MUR_RES + 1)]
setorder(plan, cluster, yr)
fwrite(sel,  file.path(PROJECT_DIR, "processed", "mur_selection.csv"))
fwrite(plan, file.path(PROJECT_DIR, "processed", "mur_request_plan.csv"))
cat("\nSites:", nrow(sites), " clusters:", nrow(boxes), " Harmony jobs (cluster-years):", nrow(plan), "\n")
cat("Expected daily files: about 365 per job,", nrow(plan) * 365, "in total;",
    "largest box", max(plan$cells_per_day), "cells per day\n")
print(boxes[, .(cluster, n_sites, lat0 = round(lat0, 2), lat1 = round(lat1, 2),
                lon0 = round(lon0, 2), lon1 = round(lon1, 2), sites)])

if (SELECT_ONLY) {
  sink()
  cat("\nSelection written. Review processed/mur_selection.csv and mur_request_plan.csv,",
      "then set SELECT_ONLY <- FALSE to download.\n")
} else {   # ---- download stage: everything below runs only when SELECT_ONLY is FALSE

## ---- 2. Harmony jobs, cached and resumable ---------------------------------
tok <- trimws(readLines(TOKEN_FILE, warn = FALSE)[1])
auth_if_nasa <- function(r, href) if (grepl("earthdata\\.nasa\\.gov", href)) req_auth_bearer_token(r, tok) else r

submit_job <- function(p) {
  url <- sprintf("https://harmony.earthdata.nasa.gov/%s/ogc-api-coverages/1.0.0/collections/analysed_sst/coverage/rangeset", COLL_ID)
  request(url) |>
    req_url_query(`subset` = sprintf("lat(%.4f:%.4f)", p$lat0, p$lat1),
                  `subset` = sprintf("lon(%.4f:%.4f)", p$lon0, p$lon1),
                  `subset` = sprintf('time("%d-01-01T00:00:00Z":"%d-12-31T23:59:59Z")', p$yr, p$yr),
                  format = "application/x-netcdf4",
                  skipPreview = "true",          # large jobs otherwise pause after a preview
                  .multi = "explode") |>
    req_auth_bearer_token(tok) |> req_timeout(300) |> req_perform() |> resp_body_json()
}
## Returns one row per file: ok, reason, date (UTC calendar date of the 09:00 stamp)
validate_files <- function(fs) {
  rbindlist(lapply(fs, function(f) {
    out <- tryCatch({
      if (!file.exists(f) || file.size(f) == 0) stop("missing or empty")
      nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
      if (!"analysed_sst" %in% names(nc$var)) stop("no analysed_sst")
      vd <- sapply(nc$var$analysed_sst$dim, `[[`, "name"); dt <- grep("time", vd, value = TRUE)[1]
      if (is.na(dt) || nc$dim[[dt]]$len != 1) stop("not exactly one time step")
      tu <- nc$dim[[dt]]$units
      if (!grepl("^seconds since", tu)) stop("time units ", tu)
      d <- as.Date(as.POSIXct(substr(sub(".*since ", "", tu), 1, 19), tz = "UTC") + nc$dim[[dt]]$vals, tz = "UTC")
      dn <- as.Date(substr(basename(f), 1, 8), "%Y%m%d")
      if (!is.na(dn) && dn != d) stop("file-name date differs from NetCDF date")
      data.table(file = f, ok = TRUE, why = "", date = d)
    }, error = function(e) data.table(file = f, ok = FALSE, why = conditionMessage(e), date = as.Date(NA)))
    out
  }))
}
read_mur <- function(f, members) {
  nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
  vd <- sapply(nc$var$analysed_sst$dim, `[[`, "name")
  dl <- grep("^lat", vd, value = TRUE)[1]; dn <- grep("^lon", vd, value = TRUE)[1]; dt <- grep("time", vd, value = TRUE)[1]
  la <- nc$dim[[dl]]$vals; lo <- nc$dim[[dn]]$vals
  tu <- nc$dim[[dt]]$units; tv <- nc$dim[[dt]]$vals
  u  <- ncdf4::ncatt_get(nc, "analysed_sst", "units")$value
  v  <- ncdf4::ncvar_get(nc, "analysed_sst", collapse_degen = FALSE)
  perm <- c(match(dn, vd), match(dl, vd), match(dt, vd))
  v <- aperm(array(v, dim = dim(v)), perm)
  if (dim(v)[3] != 1) stop("More than one time step in ", basename(f))
  v <- v[, , 1]; dim(v) <- c(length(lo), length(la))
  if (grepl("^K$|kelvin", u, ignore.case = TRUE)) v <- v - 273.15 else if (!grepl("C", u)) stop("Unknown units ", u)
  ## explicit UTC date: origin from units, then the UTC calendar day of the 09:00 stamp
  if (!grepl("^seconds since", tu)) stop("Unexpected time units ", tu)
  origin <- as.POSIXct(substr(sub(".*since ", "", tu), 1, 19), tz = "UTC")
  ts <- origin + tv
  d  <- as.Date(ts, tz = "UTC")
  d_name <- as.Date(substr(basename(f), 1, 8), "%Y%m%d")
  if (!is.na(d_name) && d != d_name) stop("Date mismatch in ", basename(f), ": time ", format(ts), " vs name")
  hh <- as.integer(format(ts, "%H", tz = "UTC"))
  rbindlist(lapply(seq_len(nrow(members)), function(m) {
    i <- which.min(abs(lo - members$lon[m])); j <- which.min(abs(la - members$lat[m]))
    ii <- max(1, i - 1):min(length(lo), i + 1); jj <- max(1, j - 1):min(length(la), j + 1)
    g <- CJ(a = ii, b = jj)
    data.table(subsite_id = members$subsite_id[m], date = d, utc_hour = hh,
               cell_lat = la[g$b], cell_lon = lo[g$a], sst = v[cbind(g$a, g$b)])
  }))
}
## Reduce one cluster-year to the 3 x 3 cells around each member site and save it,
## so the final merge never has to open all ~57,000 files at once.
extract_cells <- function(p) {
  dir_k <- file.path(RAW_DIR, p$cluster, p$yr)
  fs <- list.files(dir_k, pattern = "\\.nc4?$", full.names = TRUE)
  members <- sites[cluster == p$cluster]
  out <- rbindlist(lapply(fs, read_mur, members = members))
  fwrite(out, file.path(dir_k, "cells.csv"))
  invisible(nrow(out))
}
job_links <- function(job) {                       # all data links, following pagination
  out <- list(); repeat {
    out <- c(out, Filter(function(l) identical(l$rel, "data"), job$links))
    nxt <- Filter(function(l) identical(l$rel, "next"), job$links)
    if (length(nxt) == 0) break
    job <- request(nxt[[1]]$href) |> req_auth_bearer_token(tok) |> req_perform() |> resp_body_json()
  }
  vapply(out, `[[`, "", "href")
}

## Download, validate and mark one finished job. Returns NULL on success, else an error message.
finish_job <- function(p, job) {
  dir_k <- file.path(RAW_DIR, p$cluster, p$yr)
  tryCatch({
    hrefs <- job_links(job)                     # fresh links from the latest job status
    if (length(hrefs) == 0) stop("job returned no data links")
    fnames <- basename(sub("\\?.*$", "", hrefs))
    ## parallel downloads (the serial version took about 11 min per cluster-year)
    need <- which(!file.exists(file.path(dir_k, fnames)))
    if (length(need)) {
      reqs <- lapply(need, function(h) auth_if_nasa(request(hrefs[h]), hrefs[h]) |> req_timeout(300))
      paths <- file.path(dir_k, fnames[need])
      resps <- req_perform_parallel(reqs, paths = paths, on_error = "continue",
                                    max_active = DL_PARALLEL, progress = FALSE)
      ## a failed transfer can come back as an error object or as NULL (request not
      ## performed); also require a successful HTTP status for real responses
      failed <- vapply(resps, function(r) is.null(r) || inherits(r, "condition") ||
                         (inherits(r, "httr2_response") && resp_status(r) >= 400), logical(1))
      if (any(failed)) {                         # remove partial files so the retry refetches them
        file.remove(paths[failed][file.exists(paths[failed])])
        first <- resps[[which(failed)[1]]]
        stop(sum(failed), " of ", length(need), " parallel downloads failed",
             if (inherits(first, "condition")) paste0(" (e.g. ", conditionMessage(first), ")") else "")
      }
    }
    ## a partly written file from a failed transfer is caught by validation below
    ## validate before marking done: every link downloaded, every file readable,
    ## one time step each, file-name date equals NetCDF date, no duplicate dates
    v <- validate_files(file.path(dir_k, fnames))
    bad <- v[ok == FALSE]
    if (nrow(bad)) { file.remove(bad$file[file.exists(bad$file)])
                     stop(nrow(bad), " unreadable or inconsistent files removed: ", paste(unique(bad$why), collapse = "; ")) }
    if (anyDuplicated(v$date)) stop("duplicate dates among downloaded files")
    expected <- seq(max(as.Date(sprintf("%d-01-01", p$yr)), as.Date("2002-06-01")),
                    as.Date(sprintf("%d-12-31", p$yr)), by = "day")
    missing <- as.Date(setdiff(expected, v$date), origin = "1970-01-01")
    extract_cells(p)                           # cell table first: _done implies it exists
    writeLines(c(sprintf("status=%s links=%d valid=%d missing_days=%d", job$status, length(hrefs), nrow(v), length(missing)),
                 if (length(missing)) paste("missing:", paste(format(missing), collapse = ", "))),
               file.path(dir_k, "_done"))
    vf <- file.path(RAW_DIR, "validation.csv")
    fwrite(data.table(cluster = p$cluster, yr = p$yr, job = job$jobID, status = job$status, links = length(hrefs),
                      valid_files = nrow(v), missing_days = length(missing), checked = format(Sys.time())),
           vf, append = file.exists(vf))
    sz <- sum(file.size(list.files(dir_k, full.names = TRUE))) / 1e6
    cat(sprintf("  DONE %s %d: %s, %d valid files, %d missing days, %.1f MB\n",
                p$cluster, p$yr, job$status, nrow(v), length(missing), sz))
    if (length(missing)) cat("   missing:", paste(format(missing), collapse = ", "), "\n")
    NULL
  }, error = function(e) conditionMessage(e))
}

## Job registry: lets a rerun pick up jobs already running at NASA instead of resubmitting
REG_FILE <- file.path(RAW_DIR, "jobs.csv")
reg <- if (file.exists(REG_FILE)) fread(REG_FILE, colClasses = list(character = "job")) else
         data.table(cluster = character(), yr = integer(), job = character(), submitted = character())
save_reg <- function() fwrite(reg, REG_FILE)
job_url  <- function(id) sprintf("https://harmony.earthdata.nasa.gov/jobs/%s", id)
get_job  <- function(id) request(job_url(id)) |> req_auth_bearer_token(tok) |> req_timeout(120) |> req_perform() |> resp_body_json()

todo  <- plan[!file.exists(file.path(RAW_DIR, cluster, yr, "_done"))]
queue <- head(todo, MAX_NEW_JOBS)
cat(sprintf("\nJobs still to complete: %d of %d. This run: %d, with up to %d running at once.\n",
            nrow(todo), nrow(plan), nrow(queue), MAX_CONCURRENT))
active <- list(); qi <- 0; t_run <- Sys.time(); n_done <- 0; n_failed <- 0

repeat {
  ## fill free slots: reuse a registered NASA job if one exists, otherwise submit
  while (length(active) < MAX_CONCURRENT && qi < nrow(queue)) {
    qi <- qi + 1; p <- queue[qi]; key <- paste(p$cluster, p$yr)
    dir.create(file.path(RAW_DIR, p$cluster, p$yr), recursive = TRUE, showWarnings = FALSE)
    id <- reg[cluster == p$cluster & yr == p$yr, job]
    st <- if (length(id)) tryCatch(get_job(tail(id, 1))$status, error = function(e) "unknown") else "none"
    if (st == "unknown") {        # status check failed: never resubmit a registered job blindly
      cat("  cannot check existing job", key, "- skipped this run to avoid a duplicate submission\n")
      n_failed <- n_failed + 1; next
    }
    if (st %in% c("none", "failed", "canceled")) {
      j <- tryCatch(submit_job(p), error = function(e) { cat("  submit failed", key, ":", conditionMessage(e), "\n"); NULL })
      if (is.null(j)) { n_failed <- n_failed + 1; next }
      id <- j$jobID
      reg <- rbind(reg, data.table(cluster = p$cluster, yr = p$yr, job = id, submitted = format(Sys.time())))
      save_reg(); cat("  submitted", key, "job", id, "\n")
    } else { id <- tail(id, 1); cat("  resuming tracking of", key, "job", id, "(", st, ")\n") }
    active[[key]] <- list(p = p, id = id, last = "", tries = 0, t0 = Sys.time())
  }
  if (length(active) == 0) break
  Sys.sleep(POLL_S)

  for (key in names(active)) {
    a <- active[[key]]
    job <- tryCatch(get_job(a$id), error = function(e) NULL)
    if (is.null(job)) next                                   # transient; try next poll
    if (job$status == "paused") {
      tryCatch(request(paste0(job_url(a$id), "/resume")) |> req_auth_bearer_token(tok) |> req_perform(),
               error = function(e) NULL)
    }
    msg <- sprintf("%s %s%%", job$status, job$progress)
    if (msg != a$last) { cat("  ", format(Sys.time(), "%H:%M"), key, msg, "\n"); active[[key]]$last <- msg }
    if (job$status %in% c("successful", "complete_with_errors")) {
      err <- finish_job(a$p, job)
      if (is.null(err)) {
        cat(sprintf("   (%s took %.1f min)\n", key, as.numeric(difftime(Sys.time(), a$t0, units = "mins"))))
        n_done <- n_done + 1; active[[key]] <- NULL
      } else {
        active[[key]]$tries <- a$tries + 1
        cat("  finish failed", key, "(try", a$tries + 1, "):", err, "\n")
        if (a$tries + 1 >= RETRIES) { cat("  FAILED", key, "- rerun to retry\n"); n_failed <- n_failed + 1; active[[key]] <- NULL }
      }
    } else if (job$status %in% c("failed", "canceled")) {
      cat("  FAILED", key, "job status", job$status, "- rerun to resubmit\n")
      n_failed <- n_failed + 1; active[[key]] <- NULL
    }
  }
}
n_new <- n_done
done <- sum(file.exists(file.path(RAW_DIR, plan$cluster, plan$yr, "_done")))
cat(sprintf("\nThis run: %d new jobs in %.1f min. Completed jobs: %d of %d\n",
            n_new, as.numeric(difftime(Sys.time(), t_run, units = "mins")), done, nrow(plan)))
if (done < nrow(plan)) {
  sink()
  cat("Not all jobs complete; processed tables NOT updated. Rerun (raise MAX_NEW_JOBS) to continue.\n")
} else {   # ---- read and merge only once every job is complete

## ---- 3. Read files: 3 x 3 cells around each member site --------------------
## Per cluster-year cell tables are written as each job finishes (cells.csv), so the
## merge only combines small tables; any missing table is built here from the files.
x <- rbindlist(lapply(seq_len(nrow(plan)), function(k) {
  p <- plan[k]; cf <- file.path(RAW_DIR, p$cluster, p$yr, "cells.csv")
  if (!file.exists(cf)) extract_cells(p)
  fread(cf)[, date := as.Date(date)]
}))
cat("\nMUR rows read:", nrow(x), "; stamp hours (UTC):", paste(names(table(x$utc_hour)), collapse = ", "), "\n")
x[, utc_hour := NULL]

## ---- 4. One cell per site (same rule as d03), geometry, merge -------------
cell_info <- function(lat, lon, clat, clon, res) {
  px <- (lon - clon) / res + 0.5; py <- (lat - clat) / res + 0.5
  data.table(cell_lat = clat, cell_lon = clon, pos_x = px, pos_y = py,
             in_cell = px >= 0 & px <= 1 & py >= 0 & py <= 1,
             dist_km = sqrt(((lon - clon) * 111.32 * cos(lat * pi / 180))^2 + ((lat - clat) * 110.57)^2))
}
cells <- list(); daily <- list()
for (sid in unique(x$subsite_id)) {
  L <- loc[subsite_id == sid]
  days <- dep_days[subsite_id == sid & yr %in% sel[subsite_id == sid]$yr]$date
  xs <- x[subsite_id == sid]
  cs <- xs[date %in% days, .(frac = sum(!is.na(sst)) / length(days)), by = .(cell_lat, cell_lon)]
  cs[, d := (cell_lat - L$lat)^2 + ((cell_lon - L$lon) * cos(L$lat * pi / 180))^2]
  ok <- cs[frac >= MIN_VALID][order(d)]
  if (!nrow(ok)) { cat("no valid MUR cell for subsite", sid, "\n"); next }
  ch <- ok[1]
  cells[[length(cells) + 1]] <- cbind(product = "mur", subsite_id = sid, site = L$site, lat = L$lat, lon = L$lon,
    cell_info(L$lat, L$lon, ch$cell_lat, ch$cell_lon, MUR_RES), frac_valid = ch$frac,
    nearest_was_valid = ch$d == min(cs$d))
  daily[[length(daily) + 1]] <- unique(xs[cell_lat == ch$cell_lat & cell_lon == ch$cell_lon,
                                          .(product = "mur", subsite_id = sid, date, sst)])
}
cells <- rbindlist(cells); daily <- rbindlist(daily)

## Back up, then replace any previous mur rows and keep OISST and CoralTemp unchanged
stamp <- format(Sys.time(), "%Y%m%d_%H%M")
for (f in c(CELLS_CSV, DAILY_CSV)) file.copy(f, sub("\\.csv$", paste0("_backup_", stamp, ".csv"), f))
old_cells <- fread(CELLS_CSV); old_daily <- fread(DAILY_CSV)
n_before <- old_daily[product != "mur", .N]
new_cells <- rbind(old_cells[product != "mur"], cells, fill = TRUE)
new_daily <- rbind(old_daily[product != "mur"], daily[, date := as.IDate(date)], fill = TRUE)
stopifnot(new_daily[product != "mur", .N] == n_before)
fwrite(new_cells, CELLS_CSV); fwrite(new_daily, DAILY_CSV)

cat("\nMUR cells chosen:", nrow(cells), " in_cell:", sum(cells$in_cell),
    " moved from nearest:", sum(!cells$nearest_was_valid),
    " distance to centre km median", round(median(cells$dist_km), 2), "max", round(max(cells$dist_km), 2), "\n")
cat("MUR daily rows:", nrow(daily), " SST range", round(min(daily$sst, na.rm = TRUE), 2), "to",
    round(max(daily$sst, na.rm = TRUE), 2), "C\n")
cat("Rows by product after merge:\n"); print(new_daily[, .N, by = product])
sink()
cat("Done. Backups of the previous processed tables carry the suffix _backup_", stamp, "\n", sep = "")
}   # end of read-and-merge (all jobs complete)
}   # end of download stage
