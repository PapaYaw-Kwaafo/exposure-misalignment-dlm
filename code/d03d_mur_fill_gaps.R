## =====================================================================
## d03d_mur_fill_gaps.R
## Empirical stage, step 3d.
## Re-requests the MUR days recorded as missing in the _done markers (step 3c).
## For each missing date it first asks NASA CMR whether the MUR granule exists:
##   granule exists  -> the gap was a processing failure; re-request that one
##                      day for the cluster's box through Harmony
##   no granule      -> the day is absent from MUR itself; it cannot be filled
##                      from MUR and is reported as a source gap
## Filled days are validated exactly as in d03c, the cluster-year's _done marker
## is rewritten and its cells.csv deleted. Rerunning d03c afterwards skips all
## downloads (every job is done) and redoes only the merge.
## Inputs:  raw/mur/<cluster>/<year>/_done, processed/mur_request_plan.csv,
##          earthdata_token.txt
## Outputs: new .nc4 files in raw/mur/<cluster>/<year>/, updated _done markers,
##          output/d03d_mur_gaps/d03d_log.txt, output/d03d_mur_gaps/gap_report.csv
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
TOKEN_FILE  <- file.path(PROJECT_DIR, "earthdata_token.txt")
RAW_DIR     <- file.path(PROJECT_DIR, "raw", "mur")
PLAN_CSV    <- file.path(PROJECT_DIR, "processed", "mur_request_plan.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d03d_mur_gaps")
COLL_ID     <- "C1996881146-POCLOUD"
POLL_S      <- 20
POLL_MAX    <- 90            # up to 30 min for a one-day job
RETRIES     <- 3

for (p in c("httr2", "ncdf4", "data.table"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(httr2); library(data.table)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d03d_log.txt"), split = TRUE)
tok <- trimws(readLines(TOKEN_FILE, warn = FALSE)[1])

## ---- 1. Missing days from the _done markers --------------------------------
done <- list.files(RAW_DIR, pattern = "^_done$", recursive = TRUE, all.files = TRUE, full.names = TRUE)
gaps <- rbindlist(lapply(done, function(f) {
  x <- readLines(f, warn = FALSE)
  m <- grep("^missing: ", x, value = TRUE)
  if (!length(m)) return(NULL)
  ds <- trimws(strsplit(sub("^missing: ", "", m[1]), ",")[[1]])
  data.table(cluster = basename(dirname(dirname(f))), yr = as.integer(basename(dirname(f))),
             date = as.Date(ds))
}))
cat("Missing cluster-days:", nrow(gaps), " unique dates:", uniqueN(gaps$date), "\n")
if (!nrow(gaps)) { sink(); stop("No missing days recorded; nothing to do") }
plan <- fread(PLAN_CSV)
gaps <- merge(gaps, unique(plan[, .(cluster, lat0, lat1, lon0, lon1)]), by = "cluster")

## ---- 2. Does the MUR granule exist for each date? (CMR, no login needed) ---
granule_exists <- function(d) {
  r <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
    req_url_query(collection_concept_id = COLL_ID,
                  temporal = sprintf("%sT00:00:00Z,%sT23:59:59Z", d, d), page_size = 10) |>
    req_timeout(60) |> req_retry(max_tries = 3) |> req_perform() |> resp_body_json()
  as.integer(length(r$feed$entry))
}
dates <- sort(unique(gaps$date))
cmr <- data.table(date = dates, n_granules = vapply(dates, granule_exists, integer(1)))
cat("\nCMR granules per missing date:\n"); print(cmr)
gaps <- merge(gaps, cmr, by = "date")

## ---- 3. Re-request granule-present days through Harmony -------------------
validate_file <- function(f, want) {
  tryCatch({
    nc <- ncdf4::nc_open(f); on.exit(ncdf4::nc_close(nc))
    if (!"analysed_sst" %in% names(nc$var)) stop("no analysed_sst")
    vd <- sapply(nc$var$analysed_sst$dim, `[[`, "name"); dt <- grep("time", vd, value = TRUE)[1]
    if (is.na(dt) || nc$dim[[dt]]$len != 1) stop("not exactly one time step")
    tu <- nc$dim[[dt]]$units
    if (!grepl("^seconds since", tu)) stop("time units ", tu)
    d <- as.Date(as.POSIXct(substr(sub(".*since ", "", tu), 1, 19), tz = "UTC") + nc$dim[[dt]]$vals, tz = "UTC")
    if (d != want) stop("file date ", d, " is not the requested ", want)
    v <- ncdf4::ncvar_get(nc, "analysed_sst")
    if (all(is.na(v))) stop("all values missing")
    "ok"
  }, error = function(e) conditionMessage(e))
}
job_ids <- list()      # key -> Harmony job id, so a retry polls the same job instead of resubmitting
key_of  <- function(g) sprintf("%s %d %s", g$cluster, g$yr, g$date)   # same key as the main loop
one_day <- function(g, key) {
  dir_k <- file.path(RAW_DIR, g$cluster, g$yr)
  tmp <- file.path(dir_k, sprintf("_fill_%s.nc4", format(g$date, "%Y%m%d")))
  if (!is.null(job_ids[[key]])) {                       # earlier attempt timed out: keep polling it
    self <- sprintf("https://harmony.earthdata.nasa.gov/jobs/%s", job_ids[[key]])
    job  <- request(self) |> req_auth_bearer_token(tok) |> req_perform() |> resp_body_json()
    if (job$status %in% c("failed", "canceled")) job_ids[[key]] <<- NULL else return(finish_day(g, job, self, tmp, dir_k))
  }
  url <- sprintf("https://harmony.earthdata.nasa.gov/%s/ogc-api-coverages/1.0.0/collections/analysed_sst/coverage/rangeset", COLL_ID)
  resp <- request(url) |>
    req_url_query(`subset` = sprintf("lat(%.4f:%.4f)", g$lat0, g$lat1),
                  `subset` = sprintf("lon(%.4f:%.4f)", g$lon0, g$lon1),
                  `subset` = sprintf('time("%sT00:00:00Z":"%sT23:59:59Z")', g$date, g$date),
                  format = "application/x-netcdf4", skipPreview = "true", .multi = "explode") |>
    req_auth_bearer_token(tok) |> req_timeout(300) |> req_error(is_error = function(r) FALSE) |> req_perform()
  if (resp_status(resp) >= 400) stop("HTTP ", resp_status(resp), ": ", gsub("\\?[^[:space:]\"']*", "?[removed]", substr(resp_body_string(resp), 1, 300)))
  if (grepl("json", resp_content_type(resp))) {
    job <- resp_body_json(resp); self <- sprintf("https://harmony.earthdata.nasa.gov/jobs/%s", job$jobID)
    job_ids[[key]] <<- job$jobID
    return(finish_day(g, job, self, tmp, dir_k))
  }
  final <- file.path(dir_k, sprintf("%s090000-JPL-L4_GHRSST-SSTfnd-MUR-GLOB-v02.0-fv04_analysed_sst_subsetted.nc4",
                                    format(g$date, "%Y%m%d")))
  writeBin(resp_body_raw(resp), tmp)
  save_day(g, tmp, final)
}
## Poll a submitted job to completion, then download and save its one file
finish_day <- function(g, job, self, tmp, dir_k) {
  for (i in seq_len(POLL_MAX)) {
    if (job$status %in% c("successful", "complete_with_errors", "failed", "canceled")) break
    if (job$status == "paused") request(paste0(self, "/resume")) |> req_auth_bearer_token(tok) |> req_perform()
    Sys.sleep(POLL_S)
    job <- request(self) |> req_auth_bearer_token(tok) |> req_perform() |> resp_body_json()
  }
  if (!job$status %in% c("successful", "complete_with_errors", "failed", "canceled"))
    stop("job still ", job$status, " after polling; the retry continues polling the same job")
  if (job$status %in% c("failed", "canceled")) {          # stop now; the retry submits a fresh job
    job_ids[[key_of(g)]] <<- NULL
    msg <- if (length(job$errors)) paste(vapply(job$errors, function(e) as.character(e$message), ""), collapse = "; ") else ""
    stop("Harmony job ", job$status, if (nzchar(msg)) paste0(": ", substr(msg, 1, 300)))
  }
  links <- Filter(function(l) identical(l$rel, "data"), job$links)
  if (!length(links)) {
    msg <- if (length(job$errors)) paste(vapply(job$errors, function(e) as.character(e$message), ""), collapse = "; ") else ""
    stop("job ", job$status, ", no data returned", if (nzchar(msg)) paste0(": ", substr(msg, 1, 300)))
  }
  h <- links[[1]]$href
  r2 <- request(h); if (grepl("earthdata\\.nasa\\.gov", h)) r2 <- req_auth_bearer_token(r2, tok)
  invisible(req_perform(r2 |> req_retry(max_tries = 3), path = tmp))
  save_day(g, tmp, file.path(dir_k, basename(sub("\\?.*$", "", h))))
}
save_day <- function(g, tmp, final) {
  chk <- validate_file(tmp, g$date)
  if (chk != "ok") { file.remove(tmp); stop("validation: ", chk) }
  if (file.exists(final)) { file.remove(tmp); stop("Destination already exists: ", final) }
  if (!file.rename(tmp, final)) stop("Could not save recovered file: ", final)
  basename(final)
}

gaps[, `:=`(result = NA_character_, detail = NA_character_)]
for (k in seq_len(nrow(gaps))) {
  g <- gaps[k]; key <- sprintf("%s %d %s", g$cluster, g$yr, g$date)
  if (g$n_granules == 0) {
    gaps[k, `:=`(result = "source_gap", detail = "no MUR granule in CMR")]
    cat(key, ": no MUR granule exists; cannot be filled from MUR\n"); next
  }
  for (attempt in seq_len(RETRIES)) {
    out <- tryCatch(list(ok = TRUE, msg = one_day(g, key)), error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
    if (out$ok) break
    cat(key, ": attempt", attempt, "failed:", out$msg, "\n"); Sys.sleep(20 * attempt)
  }
  gaps[k, `:=`(result = if (out$ok) "filled" else "failed", detail = out$msg)]
  cat(key, ":", if (out$ok) paste("filled", out$msg) else "FAILED", "\n")
}

## ---- 4. Update markers and invalidate cell tables --------------------------
for (cy in unique(gaps[result == "filled", .(cluster, yr)])[, paste(cluster, yr)]) {
  cl <- sub(" .*", "", cy); yy <- as.integer(sub(".* ", "", cy))
  dir_k <- file.path(RAW_DIR, cl, yy)
  still <- gaps[cluster == cl & yr == yy & result != "filled", date]
  x <- readLines(file.path(dir_k, "_done"), warn = FALSE)
  n_files <- length(list.files(dir_k, pattern = "^[0-9]{8}.*\\.nc4?$"))      # valid daily files now present
  x[1] <- sub("missing_days=[0-9]+", sprintf("missing_days=%d", length(still)), x[1])
  x[1] <- sub("valid=[0-9]+", sprintf("valid=%d", n_files), x[1])
  x[1] <- sub("links=", "links_original_job=", x[1], fixed = TRUE)
  x <- x[!grepl("^missing: ", x)]
  if (length(still)) x <- c(x, paste("missing:", paste(format(still), collapse = ", ")))
  x <- c(x, sprintf("filled %s by d03d", format(Sys.Date())))
  writeLines(x, file.path(dir_k, "_done"))
  cf <- file.path(dir_k, "cells.csv"); if (file.exists(cf)) file.remove(cf)
}
fwrite(gaps[, .(cluster, yr, date, n_granules, result, detail)], file.path(OUT_DIR, "gap_report.csv"))
cat("\nSummary:\n"); print(gaps[, .N, by = result])
sink()
cat("\nIf any days were filled, rerun d03c_mur_extract.R: it skips all downloads and only redoes the merge.\n")
