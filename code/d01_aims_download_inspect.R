## =====================================================================
## d01_aims_download_inspect.R
## Empirical stage, step 1.
## Downloads the AIMS temperature logger archives, inspects their
## structure, and writes the Western Australian deployment table.
## Nothing is analysed here. The output tells us the file layout so that
## step 2 (logger daily series + OISST/CoralTemp/MUR extraction) can be
## written against the real column names.
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
RAW_DIR     <- file.path(PROJECT_DIR, "raw", "aims")
PROC_DIR    <- file.path(PROJECT_DIR, "processed")
OISST_DIR   <- Sys.getenv("EXPOSURE_OISST_DIR", file.path(PROJECT_DIR, "raw", "noaa_oisst"))   # existing local OISST (read in step 2)
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d01_aims_inspect")

URL_DEPLOY <- "https://apps.aims.gov.au/data/temperature-loggers/temp-logger-deployments.zip"
URL_DATA   <- "https://apps.aims.gov.au/data/temperature-loggers/temp-logger-data.zip"
DOWNLOAD_DATA_ZIP <- TRUE      # > 1 GB; set FALSE to inspect deployments only

## Western Australia bounding box (decimal degrees)
WA_LON <- c(112, 129.5)
WA_LAT <- c(-36, -12)

dir.create(RAW_DIR,  recursive = TRUE, showWarnings = FALSE)
dir.create(PROC_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT_DIR,  recursive = TRUE, showWarnings = FALSE)
options(timeout = 7200)        # allow up to 2 h for the large archive

while (sink.number() > 0) sink()   # clear any sink left by an earlier failed run
log_file <- file.path(OUT_DIR, "inspection_log.txt")
sink(log_file, split = TRUE)   # everything printed is also saved

## ---- 1. Download ----------------------------------------------------------
fetch <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 0) {
    cat("Already present:", basename(dest), round(file.size(dest) / 1e6, 1), "MB\n")
  } else {
    cat("Downloading", basename(dest), "...\n")
    download.file(url, dest, mode = "wb", quiet = FALSE)
    cat("Done:", round(file.size(dest) / 1e6, 1), "MB\n")
  }
  dest
}
zip_deploy <- fetch(URL_DEPLOY, file.path(RAW_DIR, "temp-logger-deployments.zip"))
zip_data   <- if (DOWNLOAD_DATA_ZIP) fetch(URL_DATA, file.path(RAW_DIR, "temp-logger-data.zip")) else NA

## ---- 2. Deployments archive -----------------------------------------------
cat("\n==== Deployments archive contents ====\n")
dl <- unzip(zip_deploy, list = TRUE); print(dl)
unzip(zip_deploy, exdir = file.path(RAW_DIR, "deployments"))
dep_files <- list.files(file.path(RAW_DIR, "deployments"), recursive = TRUE, full.names = TRUE)
dep_csv   <- dep_files[grepl("\\.csv$", dep_files, ignore.case = TRUE)]
if (length(dep_csv) == 0) stop("No CSV in deployments archive; send me the listing above.")
dep <- read.csv(dep_csv[1], stringsAsFactors = FALSE, check.names = FALSE)
cat("\nDeployments file:", basename(dep_csv[1]), " rows:", nrow(dep), "\n")
cat("Columns:\n"); print(names(dep))
cat("\nFirst rows:\n"); print(head(dep, 5))

## Identify coordinate columns by name (reported, not assumed silently)
nm  <- tolower(names(dep))
lat_col <- names(dep)[grep("lat", nm)][1]
lon_col <- names(dep)[grep("lon", nm)][1]
cat("\nUsing latitude column:", lat_col, " longitude column:", lon_col, "\n")
if (is.na(lat_col) || is.na(lon_col)) stop("Could not identify lat/lon columns; send me the column list above.")

wa <- dep[!is.na(dep[[lat_col]]) & !is.na(dep[[lon_col]]) &
          dep[[lon_col]] >= WA_LON[1] & dep[[lon_col]] <= WA_LON[2] &
          dep[[lat_col]] >= WA_LAT[1] & dep[[lat_col]] <= WA_LAT[2], ]
cat("\nWA deployments:", nrow(wa), "of", nrow(dep), "\n")
site_col <- names(dep)[grep("site", nm)][1]
if (!is.na(site_col)) {
  cat("WA deployments by site (", site_col, "):\n", sep = "")
  print(sort(table(wa[[site_col]]), decreasing = TRUE))
}
write.csv(wa, file.path(PROC_DIR, "aims_wa_deployments.csv"), row.names = FALSE)

## ---- 3. Data archive: structure only (no full extraction) -----------------
if (DOWNLOAD_DATA_ZIP) {
  cat("\n==== Data archive contents ====\n")
  zl <- unzip(zip_data, list = TRUE)
  cat("Files:", nrow(zl), "  total uncompressed:", round(sum(zl$Length) / 1e9, 2), "GB\n")
  print(head(zl[order(-zl$Length), ], 15))
  first_csv <- zl$Name[grepl("\\.csv$", zl$Name, ignore.case = TRUE)][1]
  if (!is.na(first_csv)) {
    cat("\nFirst 8 lines of", first_csv, ":\n")
    con <- unz(zip_data, first_csv); print(readLines(con, n = 8)); close(con)
  }
}

## ---- 4. Local OISST archive: structure only -------------------------------
cat("\n==== Local OISST archive:", OISST_DIR, "====\n")
of <- list.files(OISST_DIR, recursive = TRUE)
cat("Files:", length(of), "\n"); print(head(of, 5)); print(tail(of, 5))
nc1 <- file.path(OISST_DIR, of[grepl("\\.nc$", of)][1])
if (length(of) > 0 && file.exists(nc1) && requireNamespace("ncdf4", quietly = TRUE)) {
  nc <- ncdf4::nc_open(nc1)
  cat("\nFirst NetCDF file:", basename(nc1), "\nDimensions:\n")
  for (d in names(nc$dim)) cat("  ", d, "length", nc$dim[[d]]$len,
                               "range", paste(range(nc$dim[[d]]$vals), collapse = " to "), "\n")
  cat("Variables:", paste(names(nc$var), collapse = ", "), "\n")
  ncdf4::nc_close(nc)
} else cat("No .nc file found, or package ncdf4 not installed.\n")

sink()
cat("\nLog saved to", log_file, "\nWA deployments saved to",
    file.path(PROC_DIR, "aims_wa_deployments.csv"), "\n")
