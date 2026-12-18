## =====================================================================
## d02_aims_wa_daily.R
## Empirical stage, step 2.
## Streams the 43 GB AIMS logger CSV straight out of the zip (no full
## extraction), keeps WA deployments only, and aggregates to daily values
## per deployment: all-day mean (UTC date), local-night mean (dated by the
## WA evening the night began), min, max, counts, split by QC flag. Runtime is long (roughly 1 to 3 hours); progress is printed.
## Inputs:  raw/aims/temp-logger-data.zip, processed/aims_wa_deployments.csv (from d01)
## Outputs: processed/aims_wa_daily.csv, output/d02_aims_daily/d02_log.txt
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
ZIP_DATA    <- file.path(PROJECT_DIR, "raw", "aims", "temp-logger-data.zip")
CSV_IN_ZIP  <- "temp-logger-data.csv"
WA_DEP      <- file.path(PROJECT_DIR, "processed", "aims_wa_deployments.csv")
OUT_CSV     <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d02_aims_daily")
CHUNK       <- 2e6               # lines per read
UTC_OFFSET  <- 8                 # WA local time = UTC + 8
NIGHT_HOURS <- c(22, 23, 0:5)    # local hours treated as night
QC_OK       <- c(1, 2)           # accepted qc_flag values; flags 4 and NA excluded from every
                                 # summary. Confirm against the AIMS QC document
                                 # (Current-Temperature-Logger-QC_2024.pdf) before final use.

for (p in c("data.table")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d02_log.txt"), split = TRUE)

## ---- 1. WA deployment ids -------------------------------------------------
wa  <- fread(WA_DEP)
ids <- as.character(unique(wa$deployment_id))
cat("WA deployments to keep:", length(ids), "\n")

## ---- 2. Stream, filter, aggregate -----------------------------------------
con    <- unz(ZIP_DATA, CSV_IN_ZIP, open = "r")
header <- readLines(con, n = 1)
acc    <- list(); n_read <- 0; n_kept <- 0; t0 <- Sys.time()
flag_acc <- list(); acc_nt <- list(); bad_acc <- list()

repeat {
  lines <- readLines(con, n = CHUNK)
  if (length(lines) == 0) break
  n_read <- n_read + length(lines)
  keep <- lines[sub(",.*$", "", lines) %in% ids]
  if (length(keep) > 0) {
    n_kept <- n_kept + length(keep)
    dt <- fread(text = c(header, keep),
                select = c("deployment_id", "time", "qc_val", "qc_flag"),
                colClasses = list(character = "time"))
    dt[, tt := as.POSIXct(substr(time, 1, 19), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")]
    dt[, date := as.Date(tt)]                                   # UTC calendar day (matches satellite products)
    lt <- dt$tt + UTC_OFFSET * 3600                             # WA local clock time
    dt[, night := as.integer(format(lt, "%H", tz = "UTC")) %in% NIGHT_HOURS]
    ## local date of the evening the night began: 22:00 to 23:59 minus 12 h stays on
    ## the same date; 00:00 to 05:59 minus 12 h falls on the previous (evening) date
    dt[, night_date := as.Date(lt - 12 * 3600, tz = "UTC")]
    flag_acc[[length(flag_acc) + 1]] <- dt[, .N, by = qc_flag]
    dt <- dt[!is.na(qc_val)]                                    # missing temperatures never enter min/max
    bad_acc[[length(bad_acc) + 1]] <- dt[!(qc_flag %in% QC_OK), .(n_bad = .N), by = .(deployment_id, date)]
    dt <- dt[qc_flag %in% QC_OK]                                # every summary uses accepted flags only
    if (nrow(dt) == 0) next
    acc[[length(acc) + 1]] <- dt[, .(
      sum_ok = sum(qc_val), n_ok = .N,
      sum_f1 = sum(qc_val[qc_flag == 1]), n_f1 = sum(qc_flag == 1),
      tmin = min(qc_val), tmax = max(qc_val)),
      by = .(deployment_id, date)]
    acc_nt[[length(acc_nt) + 1]] <- dt[night == TRUE, .(
      sum_nt_ok = sum(qc_val), n_nt_ok = .N,
      sum_nt_f1 = sum(qc_val[qc_flag == 1]), n_nt_f1 = sum(qc_flag == 1)),
      by = .(deployment_id, date = night_date)]
  }
  cat(sprintf("read %.0fM lines, kept %.2fM, elapsed %.1f min\n",
              n_read / 1e6, n_kept / 1e6, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
close(con)

## ---- 3. Combine partial days across chunks and write ----------------------
## Day rows: UTC calendar date. Night rows: WA local date of the evening the
## night began (22:00 to 05:59 local), so one night is never split across dates.
## The two share the column `date` but cover DIFFERENT windows: mean_ok, mean_f1,
## tmin, tmax refer to the UTC day; night_ok, night_f1 to the local night beginning
## on that local evening. Analyses must not treat them as the same 24 h period.
## _ok = flags in QC_OK; _f1 = flag 1 only; n_bad = records with other flags (excluded).
daily <- rbindlist(acc)[, .(
  sum_ok = sum(sum_ok), n_ok = sum(n_ok), sum_f1 = sum(sum_f1), n_f1 = sum(n_f1),
  tmin = min(tmin), tmax = max(tmax)),
  by = .(deployment_id, date)]
nightly <- rbindlist(acc_nt)[, .(sum_nt_ok = sum(sum_nt_ok), n_nt_ok = sum(n_nt_ok),
                                 sum_nt_f1 = sum(sum_nt_f1), n_nt_f1 = sum(n_nt_f1)),
                             by = .(deployment_id, date)]
bad <- rbindlist(bad_acc)[, .(n_bad = sum(n_bad)), by = .(deployment_id, date)]
daily <- merge(daily, nightly, by = c("deployment_id", "date"), all = TRUE)
daily <- merge(daily, bad, by = c("deployment_id", "date"), all.x = TRUE)
daily[is.na(n_bad), n_bad := 0L]
daily[, `:=`(mean_ok     = fifelse(n_ok > 0, sum_ok / n_ok, NA_real_),
             mean_f1     = fifelse(n_f1 > 0, sum_f1 / n_f1, NA_real_),
             night_ok    = fifelse(n_nt_ok > 0, sum_nt_ok / n_nt_ok, NA_real_),
             night_f1    = fifelse(n_nt_f1 > 0, sum_nt_f1 / n_nt_f1, NA_real_))]
daily[, c("sum_ok", "sum_f1", "sum_nt_ok", "sum_nt_f1") := NULL]
meta  <- unique(wa[, .(deployment_id, site, site_id, subsite, subsite_id, depth, lat, lon)])
if (anyDuplicated(meta$deployment_id)) stop("Deployment metadata not unique per deployment_id; daily rows would duplicate")
cat("Deployments with missing depth:", sum(is.na(meta$depth)), "of", nrow(meta), "\n")
print(meta[is.na(depth), .N, by = site])
daily <- merge(daily, meta, by = "deployment_id", all.x = TRUE)
setorder(daily, subsite_id, depth, date)
fwrite(daily, OUT_CSV)

cat("\nLines read:", n_read, " WA lines kept:", n_kept, "\n")
cat("Daily rows:", nrow(daily), " deployments:", uniqueN(daily$deployment_id),
    " subsites:", uniqueN(daily$subsite_id), "\n")
cat("QC flag counts among WA records:\n"); print(rbindlist(flag_acc)[, .(N = sum(N)), by = qc_flag][order(qc_flag)])
cat("Depth distribution of WA daily rows:\n"); print(summary(daily$depth))
cat("Date range:", format(range(daily$date)), "\n")
sink()
cat("Saved", OUT_CSV, "\n")
