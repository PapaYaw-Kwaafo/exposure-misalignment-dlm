## =====================================================================
## d03b_mur_test.R
## Empirical stage, step 3b (test only).
## Tests NASA access to JPL MUR v4.1 (1 km SST) for ONE day at Clerke Reef,
## using NASA Harmony subsetting (only a small box is downloaded, not the
## global daily file). Requires a free NASA Earthdata login and token.
##   1. Create an account at https://urs.earthdata.nasa.gov
##   2. Profile -> Generate Token; copy it into a plain text file at TOKEN_FILE
## Outputs: raw/mur_test/*.nc, output/d03b_mur_test/d03b_log.txt
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
TOKEN_FILE  <- file.path(PROJECT_DIR, "earthdata_token.txt")   # keep out of any shared folder
OUT_RAW     <- file.path(PROJECT_DIR, "raw", "mur_test")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d03b_mur_test")
SHORT_NAME  <- "MUR-JPL-L4-GLOB-v4.1"
PROVIDER    <- "POCLOUD"
TEST_DATE   <- as.Date("2020-01-15")
SITE        <- list(name = "Clerke Reef", subsite_id = 3675, lat = -17.2838, lon = 119.3704)
HALF_BOX    <- 0.03                   # degrees each side (about 3 cells of 0.01 deg)
POLL_MAX    <- 30                     # async job polls (10 s apart)

for (p in c("httr2", "jsonlite", "ncdf4", "data.table"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(httr2)
dir.create(OUT_RAW, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d03b_log.txt"), split = TRUE)

## ---- 1. Collection id from NASA CMR (no login needed; tests network) ------
cmr <- request("https://cmr.earthdata.nasa.gov/search/collections.json") |>
  req_url_query(short_name = SHORT_NAME, provider = PROVIDER) |>
  req_timeout(60) |> req_perform() |> resp_body_json()
if (length(cmr$feed$entry) == 0) stop("CMR found no collection ", SHORT_NAME)
coll_id <- cmr$feed$entry[[1]]$id
cat("CMR reachable. Collection:", SHORT_NAME, "id", coll_id, "\n")

## ---- 2. Token -------------------------------------------------------------
if (!file.exists(TOKEN_FILE)) stop("Token file not found: ", TOKEN_FILE,
  "\nCreate a token at https://urs.earthdata.nasa.gov (Generate Token) and save it there.")
tok <- trimws(readLines(TOKEN_FILE, warn = FALSE)[1])

## ---- 3. Harmony subset request (one day, small box) -----------------------
lat0 <- SITE$lat - HALF_BOX; lat1 <- SITE$lat + HALF_BOX
lon0 <- SITE$lon - HALF_BOX; lon1 <- SITE$lon + HALF_BOX
## In Harmony's OGC Coverages API the segment after /collections/ names the
## variable(s) to return, or "all". Try the single variable first, then "all".
harmony_req <- function(var_seg) {
  url <- sprintf(paste0("https://harmony.earthdata.nasa.gov/%s/ogc-api-coverages/1.0.0/",
                        "collections/%s/coverage/rangeset"), coll_id, var_seg)
  request(url) |>
    req_url_query(`subset` = sprintf("lat(%.4f:%.4f)", lat0, lat1),
                  `subset` = sprintf("lon(%.4f:%.4f)", lon0, lon1),
                  `subset` = sprintf('time("%sT00:00:00Z":"%sT23:59:59Z")', TEST_DATE, TEST_DATE),
                  format = "application/x-netcdf4", .multi = "explode") |>
    req_auth_bearer_token(tok) |> req_timeout(300) |> req_error(is_error = function(r) FALSE)
}
for (var_seg in c("analysed_sst", "all")) {
  cat("Requesting Harmony subset for", SITE$name, "on", as.character(TEST_DATE),
      "(variable segment:", var_seg, ")\n")
  resp <- req_perform(harmony_req(var_seg))
  cat("HTTP status:", resp_status(resp), " content type:", resp_content_type(resp), "\n")
  if (resp_status(resp) < 400) break
  cat("Body:\n"); cat(gsub("\\?[^[:space:]\"']*", "?[removed]", substr(resp_body_string(resp), 1, 1000)), "\n")   # query strings removed: signed URLs never logged
}

nc_file <- file.path(OUT_RAW, sprintf("mur_%s_%d.nc", TEST_DATE, SITE$subsite_id))
if (resp_status(resp) >= 400) {
  sink(); stop("Harmony request failed for both variable segments; send the log")
}
if (grepl("json", resp_content_type(resp))) {
  ## asynchronous job: poll until done, then download the first result
  job <- resp_body_json(resp)
  cat("Async job:", job$jobID, "status:", job$status, "\n")
  for (k in seq_len(POLL_MAX)) {
    if (job$status %in% c("successful", "complete_with_errors", "failed", "canceled")) break
    Sys.sleep(10)
    self <- Filter(function(l) identical(l$rel, "self"), job$links)[[1]]$href
    job  <- request(self) |> req_auth_bearer_token(tok) |> req_perform() |> resp_body_json()
    cat("  poll", k, "status:", job$status, job$progress, "%\n")
  }
  if (job$status != "successful") { sink(); stop("Harmony job ended with status ", job$status) }
  data_links <- Filter(function(l) identical(l$rel, "data"), job$links)
  href <- data_links[[1]]$href
  cat("Downloading job result\n")
  r2 <- request(href)
  if (grepl("^https://harmony|earthdata", href)) r2 <- req_auth_bearer_token(r2, tok)
  invisible(req_perform(r2, path = nc_file))   # never print the response (signed URL)
} else {
  writeBin(resp_body_raw(resp), nc_file)
}
cat("Saved", nc_file, round(file.size(nc_file) / 1e3, 1), "kB\n")

## ---- 4. Read and check -----------------------------------------------------
## Inspect the structure first; do not assume names or dimension order
nc <- ncdf4::nc_open(nc_file)
cat("Variables:", paste(names(nc$var), collapse = ", "), "\n")
cat("Dimensions:", paste(sprintf("%s(%d)", names(nc$dim), sapply(nc$dim, `[[`, "len")), collapse = ", "), "\n")
if (!"analysed_sst" %in% names(nc$var)) { ncdf4::nc_close(nc); sink(); stop("analysed_sst not in returned file") }
vdims <- sapply(nc$var$analysed_sst$dim, `[[`, "name")
cat("analysed_sst dimension order:", paste(vdims, collapse = ", "), "\n")
d_lat <- grep("^lat", vdims, ignore.case = TRUE, value = TRUE)[1]
d_lon <- grep("^lon", vdims, ignore.case = TRUE, value = TRUE)[1]
d_t   <- grep("time",  vdims, ignore.case = TRUE, value = TRUE)[1]
if (is.na(d_lat) || is.na(d_lon)) { ncdf4::nc_close(nc); sink(); stop("Could not identify lat/lon dimensions") }
la <- nc$dim[[d_lat]]$vals; lo <- nc$dim[[d_lon]]$vals
v  <- ncdf4::ncvar_get(nc, "analysed_sst", collapse_degen = FALSE)   # scale/offset applied by ncdf4
u  <- ncdf4::ncatt_get(nc, "analysed_sst", "units")$value
if (!is.na(d_t)) cat("Time units:", nc$dim[[d_t]]$units, " values:", nc$dim[[d_t]]$vals, "\n")
ncdf4::nc_close(nc)
## index by name, whatever the order: move lon and lat to the first two positions
perm <- c(match(d_lon, vdims), match(d_lat, vdims), setdiff(seq_along(vdims), match(c(d_lon, d_lat), vdims)))
v <- aperm(array(v, dim = dim(v)), perm)
if (length(v) != length(lo) * length(la)) {
  sink()
  stop("Expected one time step; received ", length(v) / (length(lo) * length(la)), " time steps")
}
v <- matrix(v, nrow = length(lo), ncol = length(la))                  # single time step
cat("Grid:", length(lo), "lon x", length(la), "lat; spacing",
    signif(diff(lo[1:2]), 3), signif(diff(la[1:2]), 3), "\n")
cat("analysed_sst units:", u, "\n")
if (grepl("^K$|kelvin", u, ignore.case = TRUE)) v <- v - 273.15
cat("SST (Celsius) in box: min", round(min(v, na.rm = TRUE), 2), " max", round(max(v, na.rm = TRUE), 2),
    " missing cells", sum(is.na(v)), "of", length(v), "\n")
i <- which.min(abs(lo - SITE$lon)); j <- which.min(abs(la - SITE$lat))
cat("Nearest cell to", SITE$name, ":", round(la[j], 3), round(lo[i], 3), " SST", round(v[i, j], 2), "C\n")

## Compare with CoralTemp for the same site and day, if available
ct <- tryCatch(data.table::fread(file.path(PROJECT_DIR, "processed", "products_wa_daily.csv")),
               error = function(e) NULL)
if (!is.null(ct)) {
  cv <- ct[product == "coraltemp" & subsite_id == SITE$subsite_id & date == TEST_DATE, sst]
  cat("CoralTemp same day:", if (length(cv)) round(cv, 2) else "not available", "C\n")
}
sink()
cat("Done. Send output/d03b_mur_test/d03b_log.txt\n")
