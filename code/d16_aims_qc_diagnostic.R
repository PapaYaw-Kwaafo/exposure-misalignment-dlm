## =====================================================================
## d16_aims_qc_diagnostic.R  (revision 4)
## Reporting diagnostic for Supplement S4.1 (no analysis is rerun or changed).
## Answers three questions from the ORIGINAL flagged AIMS records:
##   1. how many cold observations (below 16 C) were flagged 4 and excluded;
##   2. where (subsite) and when (local month, with denominators) they occur;
##   3. whether they fall in eligible logger-side deployment days of the
##      primary specification (shallowest deployment at 10 m or less with an
##      accepted night mean), identified before pairing with the products, so
##      not necessarily days that entered the final analysis.
## Temperature classes for flag 4 records (below 16 C, above 33 C, within
## 16 to 33 C) are classifications by value, NOT confirmed reasons for
## rejection: the AIMS quality control procedure flags
## duplicate time stamps and out of range values with the same flag 4, and a
## record can satisfy both.
## Inputs:  raw/aims/temp-logger-data.zip (streamed exactly as in d02)
##          processed/aims_wa_deployments.csv (d01)
##          processed/aims_wa_daily.csv (d02; used only to identify the
##            primary deployment days)
##          output/d04d_pooled/site_clusters.csv (the 77 analysis subsites)
## Outputs: output/d16_aims_qc/qc_by_subsite.csv
##          output/d16_aims_qc/qc_by_month.csv
##          output/d16_aims_qc/qc_summary.txt
## Runtime: similar to d02 (roughly 1 to 3 hours). Requires the AIMS download (Level 3).
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
ZIP_DATA    <- file.path(PROJECT_DIR, "raw", "aims", "temp-logger-data.zip")
CSV_IN_ZIP  <- "temp-logger-data.csv"
WA_DEP      <- file.path(PROJECT_DIR, "processed", "aims_wa_deployments.csv")
DAILY       <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")
CLUSTERS    <- file.path(PROJECT_DIR, "output", "d04d_pooled", "site_clusters.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d16_aims_qc")
CHUNK       <- 2e6               # lines per read, as in d02
UTC_OFFSET  <- 8                 # WA local time = UTC + 8, as in d02
NIGHT_HOURS <- c(22, 23, 0:5)    # local night window, as in d02
T_LOW       <- 16                # AIMS QC lower bound (C)
T_HIGH      <- 33                # AIMS QC upper bound (C)
YEARS       <- 2003:2025         # analysis period
MAX_DEPTH   <- 10                # primary specification: shallowest deployment at 10 m or less
DRY_RUN     <- FALSE             # TRUE: check the header and first chunk only, then stop

for (p in c("data.table")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table)
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "qc_summary.txt"), split = TRUE)

## ---- 1. WA deployments and primary deployment days -------------------------
stopifnot(file.exists(ZIP_DATA), file.exists(WA_DEP), file.exists(DAILY))
wa  <- fread(WA_DEP)
wa[, deployment_id := as.character(deployment_id)]
ids <- unique(wa$deployment_id)
cat("WA deployments:", length(ids), "\n")

## Eligible logger-side deployment days (before pairing with the products, so not
## necessarily days in the final analysis):
## for each subsite and night date, the shallowest deployment at 10 m or less
## with an accepted night mean. In d02, night_ok is the numeric mean of the accepted
## (flag 1 or 2) night records, NA when there are none, so !is.na(night_ok) selects
## exactly the days with an accepted night mean. Deployments at that depth on that date are all
## kept, matching the averaging rule. Deployments without recorded depth are
## not eligible, as in the primary specification.
daily <- fread(DAILY, select = c("deployment_id", "date", "night_ok", "depth", "subsite_id"))
daily[, deployment_id := as.character(deployment_id)]
daily[, date := as.IDate(date)]
cand <- daily[!is.na(night_ok) & !is.na(depth) & depth <= MAX_DEPTH &
              year(date) %in% YEARS]
cand[, min_depth := min(depth), by = .(subsite_id, date)]
prim <- unique(cand[depth == min_depth, .(deployment_id, night_date = date)])
prim[, primary := TRUE]
prim_dep <- unique(prim$deployment_id)
cat("Eligible logger-side deployment days:", nrow(prim), " deployments ever eligible:", length(prim_dep), "\n")
cat("Note: a day on which every night record was excluded has no accepted night mean and so\n",
    "cannot appear here; such days are counted under 'deployments ever eligible'.\n")

## ---- 2. Header checks against d02 -------------------------------------------
con    <- unz(ZIP_DATA, CSV_IN_ZIP, open = "r")
header <- readLines(con, n = 1)
cols   <- strsplit(gsub('"', "", header), ",")[[1]]
cat("\nColumns in the AIMS data file:\n"); print(cols)
if (cols[1] != "deployment_id")
  stop("First column is not deployment_id; the line filter used in d02 (text before the first comma) would fail.")
VAL_COL <- if ("cal_val" %in% cols) "cal_val" else "qc_val"
cat("Value column used for the temperature classes:", VAL_COL,
    if (VAL_COL == "cal_val") "(calibrated value; qc_val may be blank for rejected rows)" else "", "\n")
sel <- unique(c("deployment_id", "time", "qc_flag", VAL_COL))
if (!all(sel %in% cols)) stop("Missing columns: ", paste(setdiff(sel, cols), collapse = ", "))

## ---- 3. Stream and tabulate -----------------------------------------------
acc_dep <- list(); acc_mon <- list(); n_read <- 0; t0 <- Sys.time(); first <- TRUE
repeat {
  lines <- readLines(con, n = CHUNK)
  if (length(lines) == 0) break
  n_read <- n_read + length(lines)
  keep <- lines[sub(",.*$", "", lines) %in% ids]          # same filter as d02
  if (length(keep) > 0) {
    dt <- fread(text = c(header, keep), select = sel, colClasses = list(character = c("time", "deployment_id")))
    setnames(dt, VAL_COL, "val")
    dt[, tt := as.POSIXct(substr(time, 1, 19), format = "%Y-%m-%d %H:%M:%S", tz = "UTC")]   # as d02
    if (first) {
      cat("\nFirst parsed rows (check the time stamps and identifiers):\n")
      print(head(dt[, .(deployment_id, time, tt, qc_flag, val)], 5))
      cat("Unparsed time stamps in first chunk:", sum(is.na(dt$tt)), "of", nrow(dt), "\n")
      first <- FALSE
      if (DRY_RUN) { close(con); sink(); stop("Dry run finished: header and first chunk checked.") }
    }
    lt <- dt$tt + UTC_OFFSET * 3600
    dt[, year := as.integer(format(tt, "%Y", tz = "UTC"))]
    dt[, night := as.integer(format(lt, "%H", tz = "UTC")) %in% NIGHT_HOURS]
    dt[, night_date := as.IDate(as.Date(lt - 12 * 3600, tz = "UTC"))]                     # as d02
    dt[, month := as.integer(format(lt, "%m", tz = "UTC"))]                                # WA local month
    dt <- dt[year %in% YEARS]
    if (nrow(dt) > 0) {
      dt[, class := fcase(
        is.na(qc_flag),               "flag_missing",
        qc_flag == 1,                 "flag1",
        qc_flag == 2,                 "flag2",
        qc_flag == 4 & is.na(val),    "flag4_value_missing",
        qc_flag == 4 & val < T_LOW,   "flag4_below_16C",
        qc_flag == 4 & val > T_HIGH,  "flag4_above_33C",
        qc_flag == 4,                 "flag4_within_16_33C",
        default =                     "flag_other")]
      dt <- merge(dt, prim, by = c("deployment_id", "night_date"), all.x = TRUE)
      dt[is.na(primary), primary := FALSE]
      dt[, primary_day_night := primary & night]           # all records (accepted or rejected) in eligible night windows
      acc_dep[[length(acc_dep) + 1]] <- dt[, .N, by = .(deployment_id, class, night, primary_day_night)]
      acc_mon[[length(acc_mon) + 1]] <- dt[, .N, by = .(deployment_id, month, class, night)]
    }
  }
  cat(sprintf("read %.0fM lines, elapsed %.1f min\n", n_read / 1e6,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
close(con)

## ---- 4. Assemble ------------------------------------------------------------
meta <- unique(wa[, .(deployment_id, site, subsite, subsite_id, depth, lat, lon)])
an_ids <- NULL; key <- NA_character_
if (file.exists(CLUSTERS)) {
  cl <- fread(CLUSTERS)
  cat("\nColumns in site_clusters.csv:\n"); print(names(cl))
  key <- intersect(c("subsite_id", "subsite"), names(cl))[1]
  if (!is.na(key)) an_ids <- as.character(unique(cl[[key]]))
  else cat("No subsite column in site_clusters.csv; analysis subsite rows are skipped.\n")
}
dep <- rbindlist(acc_dep)[, .(N = sum(N)), by = .(deployment_id, class, night, primary_day_night)]
dep <- merge(dep, meta, by = "deployment_id", all.x = TRUE)
dep[, ever_primary := deployment_id %in% prim_dep]
dep[, analysis_subsite := if (is.null(an_ids)) NA else as.character(get(key)) %in% an_ids]

classes <- c("flag1", "flag2", "flag4_below_16C", "flag4_above_33C", "flag4_within_16_33C",
             "flag4_value_missing", "flag_missing", "flag_other")
tab <- function(x) {
  w <- dcast(x, subsite_id + subsite + site ~ class, value.var = "N", fun.aggregate = sum, fill = 0)
  for (r in classes) if (!r %in% names(w)) w[, (r) := 0]
  w[, n_total := rowSums(.SD), .SDcols = classes]
  w[, n_flag4 := flag4_below_16C + flag4_above_33C + flag4_within_16_33C + flag4_value_missing]
  w[, `:=`(pct_flag4 = 100 * n_flag4 / n_total, pct_below_16C = 100 * flag4_below_16C / n_total)]
  w
}
scopes <- list(
  all_hours_all_deployments   = dep,
  night_all_deployments       = dep[night == TRUE],
  night_ever_eligible_deps    = dep[night == TRUE & ever_primary == TRUE],
  night_eligible_days         = dep[primary_day_night == TRUE])
by_sub <- rbindlist(lapply(names(scopes), function(s) {
  w <- tab(scopes[[s]]); w[, scope := s]; w }), fill = TRUE)
by_sub[, analysis_subsite := if (is.null(an_ids)) NA else as.character(get(key)) %in% an_ids]
fwrite(by_sub, file.path(OUT_DIR, "qc_by_subsite.csv"))

mon <- rbindlist(acc_mon)[, .(N = sum(N)), by = .(deployment_id, month, class, night)]
mon <- merge(mon, meta[, .(deployment_id, subsite_id, subsite)], by = "deployment_id", all.x = TRUE)
mon_w <- dcast(mon, subsite_id + subsite + month + night ~ class, value.var = "N",
               fun.aggregate = sum, fill = 0)
for (r in classes) if (!r %in% names(mon_w)) mon_w[, (r) := 0]
mon_w[, n_total := rowSums(.SD), .SDcols = classes]             # denominator: all records in that month
mon_w[, pct_below_16C := 100 * flag4_below_16C / n_total]
fwrite(mon_w, file.path(OUT_DIR, "qc_by_month.csv"))

## ---- 5. Summary ------------------------------------------------------------
summ <- function(w, label) {
  cat("\n----", label, "----\n")
  cat("Subsites:", nrow(w), " records:", sum(w$n_total),
      sprintf(" flag 4: %d (%.3f%%)", sum(w$n_flag4), 100 * sum(w$n_flag4) / sum(w$n_total)),
      sprintf(" flag 4 below 16 C: %d (%.3f%%)\n", sum(w$flag4_below_16C),
              100 * sum(w$flag4_below_16C) / sum(w$n_total)))
  cat("Subsites with more than 1% of records flagged 4 below 16 C:", sum(w$pct_below_16C > 1), "\n")
  print(head(w[order(-pct_below_16C), .(subsite, site, n_total,
          pct_flag4 = round(pct_flag4, 3), pct_below_16C = round(pct_below_16C, 3))], 10))
}
for (s in names(scopes)) {
  w <- by_sub[scope == s]
  summ(w, paste(s, "(all WA subsites)"))
  if (!is.null(an_ids)) summ(w[analysis_subsite == TRUE], paste(s, "(77 analysis subsites)"))
}
cat("\nShare of night records flagged 4 below 16 C, by WA local month (all subsites; denominator = all night records):\n")
mm <- mon_w[night == TRUE, .(n_total = sum(n_total), below_16C = sum(flag4_below_16C)), by = month][order(month)]
mm[, pct_below_16C := round(100 * below_16C / n_total, 3)]
print(mm)
cat("\nTemperature classes are classifications by value, not confirmed reasons for rejection.\n")
cat("Eligible deployment days are identified on the logger side, before pairing with the products;\n",
    "they are not necessarily days that entered the final analysis.\n")
sink()
cat("Saved qc_by_subsite.csv, qc_by_month.csv and qc_summary.txt in", OUT_DIR, "\n")
