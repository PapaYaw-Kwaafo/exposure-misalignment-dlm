## =====================================================================
## d03_products_extract.R
## Project 1, empirical stage, step 3.
## For every WA AIMS location (unique subsite lat/lon), extracts daily SST
## from three gridded products over the years the loggers were deployed:
##   OISST v2.1  0.25 deg  (local yearly NetCDF archive)
##   CoralTemp   0.05 deg  (ERDDAP NOAA_DHW, CRW_SST)
##   MUR v4.1    0.01 deg  (ERDDAP jplMURSST41, analysed_sst; checked first)
## For each location and product it picks the nearest grid cell with at
## least MIN_VALID of days present (handles land-masked coastal cells) and
## records where the site sits inside that cell (needed for Stage B lambda).
## ERDDAP requests are cached per location and year, so re-running resumes.
## Inputs:  processed/aims_wa_deployments.csv (from d01), OISST_DIR
## Outputs: processed/product_cells.csv, processed/products_wa_daily.csv,
##          output/d03_products/d03_log.txt
## Notes: notes/d00_data_plan.md
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OISST_DIR   <- Sys.getenv("EXPOSURE_OISST_DIR", file.path(PROJECT_DIR, "raw", "noaa_oisst"))
CACHE_DIR   <- file.path(PROJECT_DIR, "raw", "erddap_cache")
WA_DEP      <- file.path(PROJECT_DIR, "processed", "aims_wa_deployments.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d03_products")
## Each product lists ERDDAP servers to try in order; the first that answers the
## metadata check within NET_TIMEOUT seconds is used for every request.
PRODUCTS <- list(
  coraltemp = list(res = 0.05, start = as.Date("1985-04-01"), servers = list(
    list(base = "https://coastwatch.pfeg.noaa.gov/erddap", id = "NOAA_DHW",        var = "CRW_SST"),
    list(base = "https://upwell.pfeg.noaa.gov/erddap",     id = "NOAA_DHW",        var = "CRW_SST"),
    list(base = "https://coastwatch.noaa.gov/erddap",      id = "noaacrwsstDaily", var = "analysed_sst"))),
  mur       = list(res = 0.01, start = as.Date("2002-06-01"), servers = list(
    list(base = "https://coastwatch.pfeg.noaa.gov/erddap", id = "jplMURSST41",     var = "analysed_sst"),
    list(base = "https://upwell.pfeg.noaa.gov/erddap",     id = "jplMURSST41",     var = "analysed_sst"),
    list(base = "https://polarwatch.noaa.gov/erddap",      id = "jplMURSST41",     var = "analysed_sst"),
    list(base = "https://erddap.marine.usf.edu/erddap",    id = "jplMURSST41",     var = "analysed_sst"),
    list(base = "https://gcoos5.geos.tamu.edu/erddap",     id = "jplMURSST41",     var = "analysed_sst"))))
## Test request used to accept a server: one day, one point (Clerke Reef area).
## Accepting on metadata alone is not enough: a mirror can answer metadata but
## redirect data requests to an unreachable server.
TEST_DATE <- as.Date("2020-01-15"); TEST_LAT <- -17.3; TEST_LON <- 119.4
NET_TIMEOUT <- 120        # seconds per request (d01 set 7200 for the AIMS download)
options(timeout = NET_TIMEOUT)
OISST_RES <- 0.25
MIN_VALID <- 0.8          # minimum share of non-missing days (over deployment days) for a cell
SLEEP_S   <- 0.5          # pause between ERDDAP requests
PILOT     <- FALSE         # TRUE: one location, one year, all products; set FALSE for the full run

for (p in c("data.table", "ncdf4")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table)
dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,   recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d03_log.txt"), split = TRUE)

## ---- 1. Locations and the years each needs ---------------------------------
dep <- fread(WA_DEP)
dep[, `:=`(from_date = as.Date(from_date), thru_date = as.Date(thru_date))]
loc <- dep[, .(site = site[1], lat = lat[1], lon = lon[1],
               y0 = as.integer(format(min(from_date, na.rm = TRUE), "%Y")),
               y1 = as.integer(format(max(thru_date, na.rm = TRUE), "%Y"))),
           by = subsite_id]
## Deployment days per location (deduplicated over overlapping deployments);
## cell validity is judged on these dates only, and only these years are requested.
dep_days <- unique(
  dep[!is.na(from_date) & !is.na(thru_date),
      .(date = seq(from_date, thru_date, by = "day")), by = .(subsite_id, deployment_id)
  ][, .(subsite_id, date)],
  by = c("subsite_id", "date"))
dep_days <- dep_days[date <= Sys.Date() - 30]                    # inside the served product range
loc_years <- unique(dep_days[, .(subsite_id, yr = as.integer(format(date, "%Y")))])
if (PILOT) {
  ## pilot: the location with the most deployment days, and its most recent year with
  ## deployment days inside the period shared by all three products (MUR from 2002-06)
  ## latest year covered by the local OISST archive, so all three products overlap
  oisst_last <- max(as.integer(sub("oisst_(\\d{4})\\.nc", "\\1",
                    list.files(OISST_DIR, pattern = "^oisst_\\d{4}\\.nc$"))))
  best <- dep_days[date >= as.Date("2003-01-01") & as.integer(format(date, "%Y")) <= oisst_last,
                   .N, by = subsite_id][order(-N)][1, subsite_id]
  yr_p <- max(loc_years[subsite_id == best & yr >= 2003 & yr <= oisst_last]$yr)
  loc  <- loc[subsite_id == best]
  dep_days  <- dep_days[subsite_id == best & format(date, "%Y") == as.character(yr_p)]
  loc_years <- data.table(subsite_id = best, yr = yr_p)
  OUT_DIR  <- file.path(OUT_DIR, "pilot"); dir.create(OUT_DIR, showWarnings = FALSE)
  sink(); sink(file.path(OUT_DIR, "d03_pilot_log.txt"), split = TRUE)
  cat("PILOT RUN: subsite", best, "(", loc$site, ") year", yr_p,
      "; deployment days in that year:", nrow(dep_days), "\n")
}
cat("Locations:", nrow(loc), "  location-years requested:", nrow(loc_years),
    " (full span would be", sum(loc$y1 - loc$y0 + 1), ")\n")

## Cell geometry: cell centre and the site's position relative to the cell (0..1 each
## axis when inside). in_cell = FALSE means the logger lies outside the chosen cell
## (nearest cell was land or sparse); its position is extrapolated and is NOT a
## within-cell position in the sense of Stage B.
cell_info <- function(lat, lon, clat, clon, res) {
  px <- (lon - clon) / res + 0.5; py <- (lat - clat) / res + 0.5
  data.table(cell_lat = clat, cell_lon = clon, pos_x = px, pos_y = py,
             in_cell = px >= 0 & px <= 1 & py >= 0 & py <= 1,
             dist_km = sqrt(((lon - clon) * 111.32 * cos(lat * pi / 180))^2 + ((lat - clat) * 110.57)^2))
}

## Choose ONE cell per location and product, used for all years: the nearest cell
## with at least MIN_VALID of the deployment days present.
## x has cols date, cell_lat, cell_lon, sst; days = deployment dates for this location
choose_cell <- function(x, lat, lon, days) {
  x  <- x[date %in% days]
  if (nrow(x) == 0) return(NULL)
  cs <- x[, .(frac = sum(!is.na(sst)) / length(days)), by = .(cell_lat, cell_lon)]
  cs[, d := (cell_lat - lat)^2 + ((cell_lon - lon) * cos(lat * pi / 180))^2]
  ok <- cs[frac >= MIN_VALID][order(d)]
  if (nrow(ok) == 0) return(NULL)
  ok[1]
}

## ---- 2. OISST from local yearly files -------------------------------------
cat("\n== OISST (local) ==\n")
oisst_years <- sort(unique(loc_years$yr))                      # only years with deployment days
oi_list <- list(); oi_cells <- list()
for (yr in oisst_years) {
  f <- file.path(OISST_DIR, sprintf("oisst_%d.nc", yr))
  if (!file.exists(f)) { cat("missing", basename(f), "\n"); next }
  nc  <- ncdf4::nc_open(f)
  la  <- ncdf4::ncvar_get(nc, "latitude"); lo <- ncdf4::ncvar_get(nc, "longitude")
  tv  <- ncdf4::ncvar_get(nc, "time"); tu <- ncdf4::ncatt_get(nc, "time", "units")$value
  sst <- ncdf4::ncvar_get(nc, "sst", collapse_degen = TRUE)      # lon x lat x time
  su  <- ncdf4::ncatt_get(nc, "sst", "units")$value
  ncdf4::nc_close(nc)
  ## validate time units explicitly before using them
  if (!grepl("^(seconds|days) since ", tu)) stop("Unexpected OISST time units in ", basename(f), ": ", tu)
  origin <- as.POSIXct(substr(gsub("T", " ", sub(".*since ", "", tu)), 1, 19), tz = "UTC")
  dates  <- as.Date(if (grepl("^days", tu)) origin + tv * 86400 else origin + tv)
  if (!all(format(dates, "%Y") == as.character(yr)) || anyDuplicated(dates))
    stop("OISST dates in ", basename(f), " do not match year ", yr, " (units: ", tu, ")")
  if (yr == oisst_years[1]) cat("OISST time units:", tu, "; first file dates", format(range(dates)), "\n")
  if (yr == oisst_years[1]) cat("OISST sst units:", su, "\n")
  if (grepl("^K$|kelvin|degree_K", su, ignore.case = TRUE)) sst <- sst - 273.15
  for (i in which(loc$subsite_id %in% loc_years$subsite_id[loc_years$yr == yr])) {
    L  <- loc[i]
    il <- which(abs(lo - L$lon) <= 1.5 * OISST_RES); jl <- which(abs(la - L$lat) <= 1.5 * OISST_RES)
    x  <- rbindlist(lapply(il, function(a) rbindlist(lapply(jl, function(b)
            data.table(cell_lat = la[b], cell_lon = lo[a], date = dates, sst = sst[a, b, ])))))
    oi_list[[length(oi_list) + 1]] <- cbind(subsite_id = L$subsite_id, x)
  }
}
oi_all <- rbindlist(oi_list)

## ---- 3. ERDDAP products ----------------------------------------------------
## Returns the units string if the server/dataset passes all checks, NULL otherwise
check_dataset <- function(base, id, var) {
  u  <- sprintf("%s/info/%s/index.csv", base, id)
  cat("Trying", u, "\n")
  ii <- tryCatch(read.csv(u, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(ii)) { cat("  not reachable within", NET_TIMEOUT, "s\n"); return(NULL) }
  dims <- ii$Variable.Name[ii$Row.Type == "dimension"]
  vars <- ii$Variable.Name[ii$Row.Type == "variable"]
  cat("  dimensions:", paste(dims, collapse = ", "), "\n")
  if (!var %in% vars) { cat("  variable", var, "absent; variables are:", paste(vars, collapse = ", "), "\n"); return(NULL) }
  if (!identical(dims, c("time", "latitude", "longitude"))) { cat("  unexpected dimensions\n"); return(NULL) }
  units <- ii$Value[ii$Variable.Name == var & ii$Attribute.Name == "units"]
  ## data test: one day, one point, both latitude orders
  tq <- function(a, b) sprintf("%s/griddap/%s.csv?%s[(%sT12:00:00Z)][(%.2f):1:(%.2f)][(%.2f):1:(%.2f)]",
                               base, id, var, TEST_DATE, a, b, TEST_LON, TEST_LON + 0.02)
  td <- tryCatch(read.csv(tq(TEST_LAT, TEST_LAT + 0.02), skip = 2, header = FALSE), error = function(e) NULL)
  if (is.null(td)) td <- tryCatch(read.csv(tq(TEST_LAT + 0.02, TEST_LAT), skip = 2, header = FALSE), error = function(e) NULL)
  if (is.null(td) || nrow(td) == 0) { cat("  metadata OK but data request failed (redirect or outage)\n"); return(NULL) }
  cat("  OK.", var, "units:", units, "; test value", td[1, 4], "\n")
  units
}
to_celsius <- function(v, units) if (grepl("^K$|kelvin|degree_K", units, ignore.case = TRUE)) v - 273.15 else v
erddap_box <- function(pr, lat, lon, yr) {
  cf <- file.path(CACHE_DIR, sprintf("%s_%.4f_%.4f_%d.csv", pr$id, lat, lon, yr))
  if (file.exists(cf)) return(fread(cf))
  t0 <- max(as.Date(sprintf("%d-01-01", yr)), pr$start)
  t1 <- min(as.Date(sprintf("%d-12-31", yr)), Sys.Date() - 30)   # stay inside the served range
  if (t0 > t1) return(NULL)
  h <- 1.5 * pr$res
  mk <- function(lat_a, lat_b) sprintf("%s/griddap/%s.csv?%s[(%sT12:00:00Z):1:(%sT12:00:00Z)][(%.4f):1:(%.4f)][(%.4f):1:(%.4f)]",
                                       pr$base, pr$id, pr$var, t0, t1, lat_a, lat_b, lon - h, lon + h)
  rd <- function(u) tryCatch(read.csv(u, skip = 2, header = FALSE,
                    col.names = c("time", "latitude", "longitude", "sst")), error = function(e) NULL)
  out <- NULL
  for (attempt in 1:2) {                                # ascending, then descending latitude
    out <- rd(mk(lat - h, lat + h)); if (is.null(out)) out <- rd(mk(lat + h, lat - h))
    if (!is.null(out)) break
    Sys.sleep(5 * attempt)
  }
  Sys.sleep(SLEEP_S)
  if (is.null(out)) { cat("  failed:", pr$id, lat, lon, yr, "\n"); return(NULL) }
  out <- data.table(date = as.Date(substr(out$time, 1, 10)), cell_lat = out$latitude,
                    cell_lon = out$longitude, sst = suppressWarnings(as.numeric(out$sst)))
  fwrite(out, cf); out
}

pr_all <- list()
for (nm in names(PRODUCTS)) {
  pr <- PRODUCTS[[nm]]
  cat("\n==", nm, "==\n")
  pr_units <- NULL
  for (sv in pr$servers) {
    pr_units <- check_dataset(sv$base, sv$id, sv$var)
    if (!is.null(pr_units)) { pr$base <- sv$base; pr$id <- sv$id; pr$var <- sv$var; break }
  }
  if (is.null(pr_units)) { cat("No working server for", nm, "- skipped\n"); next }
  cat("Using", pr$base, pr$id, "\n")
  for (i in seq_len(nrow(loc))) {
    L <- loc[i]
    yrs <- loc_years[subsite_id == L$subsite_id & yr >= as.integer(format(pr$start, "%Y"))]$yr
    if (length(yrs) == 0) next
    x <- rbindlist(lapply(yrs, function(yr) erddap_box(pr, L$lat, L$lon, yr)))
    if (nrow(x)) {
      x[, sst := to_celsius(sst, pr_units)]                      # explicit unit conversion
      pr_all[[length(pr_all) + 1]] <- cbind(product = nm, subsite_id = L$subsite_id, x)
    }
    cat(sprintf("  %s %d/%d done\n", nm, i, nrow(loc)))
  }
}
if (nrow(oi_all) > 0) pr_all <- c(list(cbind(product = "oisst", oi_all)), pr_all)
if (length(pr_all) == 0) stop("No product data extracted; see messages above")
pr_all <- rbindlist(pr_all, use.names = TRUE)
cat("\nRows extracted by product:\n"); print(pr_all[, .N, by = product])

## ---- 4. Choose cells, record geometry, write ------------------------------
res_of <- c(oisst = OISST_RES, coraltemp = PRODUCTS$coraltemp$res, mur = PRODUCTS$mur$res)
cells <- list(); daily <- list()
for (nm in unique(pr_all$product)) for (sid in unique(pr_all[product == nm]$subsite_id)) {
  x <- pr_all[product == nm & subsite_id == sid]
  L <- loc[subsite_id == sid]
  st <- if (nm == "oisst") as.Date("1981-09-01") else PRODUCTS[[nm]]$start
  days <- dep_days[subsite_id == sid & date >= st & date <= Sys.Date() - 30]$date
  ch <- choose_cell(x, L$lat, L$lon, days)
  if (is.null(ch)) { cat("no valid cell:", nm, sid, "\n"); next }
  cells[[length(cells) + 1]] <- cbind(product = nm, subsite_id = sid, site = L$site, lat = L$lat, lon = L$lon,
    cell_info(L$lat, L$lon, ch$cell_lat, ch$cell_lon, res_of[[nm]]), frac_valid = ch$frac,
    nearest_was_valid = ch$d == min((x$cell_lat - L$lat)^2 + ((x$cell_lon - L$lon) * cos(L$lat * pi / 180))^2))
  daily[[length(daily) + 1]] <- x[cell_lat == ch$cell_lat & cell_lon == ch$cell_lon,
                                  .(product = nm, subsite_id = sid, date, sst)]
}
cells <- rbindlist(cells); daily <- unique(rbindlist(daily))
save_dir <- if (PILOT) OUT_DIR else file.path(PROJECT_DIR, "processed")   # pilot never overwrites processed/
fwrite(cells, file.path(save_dir, "product_cells.csv"))
fwrite(daily, file.path(save_dir, "products_wa_daily.csv"))

cat("\nCells chosen by product:\n"); print(cells[, .N, by = product])
cat("Share of locations where the nearest cell was land or sparse:\n")
print(cells[, .(share_moved = mean(!nearest_was_valid)), by = product])
cat("Loggers inside their chosen cell (in_cell) and distance to cell centre, by product:\n")
print(cells[, .(n = .N, in_cell = sum(in_cell), dist_km_med = median(dist_km), dist_km_max = max(dist_km)), by = product])
cat("Celsius sanity check, SST range by product:\n")
print(daily[, .(min = min(sst, na.rm = TRUE), max = max(sst, na.rm = TRUE)), by = product])
if (PILOT) { cat("\nPilot cells:\n"); print(cells); cat("\nPilot series head:\n"); print(daily[, head(.SD, 3), by = product]) }
sink()
cat("Saved processed/product_cells.csv and processed/products_wa_daily.csv\n")
