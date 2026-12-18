## =====================================================================
## d04c_bootstrap_noise.R
## Empirical stage, step 4c.
## Block bootstrap noise floor for the empirical lag operator of step 4b,
##     B = Sigma_W^{-1} Sigma_WX,  L = 42, Sigma_W from the paired days.
## Separates sampling noise in the estimated covariances from systematic
## redistribution and from genuine variation between sites.
## Resampling: calendar blocks of BLOCK days of the paired anomaly series are
## drawn with replacement, separately for each subsite. The same blocks are used
## for all three products at a subsite (the common sample has identical days),
## so product contrasts are paired. Resampled blocks are separated by L + 1
## empty days, so no lag pair crosses a block junction. Anomalies are those of
## d04 (harmonics fitted on each full series) and are not refitted.
## Inputs:  output/d04_error/paired_primary.csv (d04)
##          output/d04b_operator/curve_metrics.csv (d04b, consistency check)
## Outputs: output/d04c_bootstrap/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PAIRED_CSV  <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
D04B_CSV    <- file.path(PROJECT_DIR, "output", "d04b_operator", "curve_metrics.csv")
BLOCK       <- if (exists("BLOCK_SET")) BLOCK_SET else 120   # block length in calendar days; set BLOCK_SET before source() for sensitivity runs
OUT_DIR     <- file.path(PROJECT_DIR, "output", if (BLOCK == 120) "d04c_bootstrap" else sprintf("d04c_bootstrap_b%d", BLOCK))
FIG_DIR     <- file.path(OUT_DIR, "figures")

MIN_PAIRS   <- 180           # as d04 and d04b
MIN_LAG_N   <- 50            # as d04 and d04b
L           <- 42            # as d04b
COND_MAX    <- 1e6           # as d04b
BOOT_R      <- 200           # bootstrap replicates
MIN_BLOCKS  <- 8             # subsites with fewer non-empty blocks are flagged
SEED        <- 20261102
PRODUCTS    <- c("oisst", "coraltemp", "mur")
PROD_LABEL  <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")
CONTRASTS   <- list(c("coraltemp", "oisst"), c("mur", "oisst"), c("mur", "coraltemp"))
PLOT_LAGS   <- 25

jj  <- 0:L
nrm <- function(b) b / sum(b)
REF <- list(                                          # identical to d04b
  spike3  = nrm(as.numeric(jj == 3)),
  peak3   = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))),
  decay   = nrm(0.8^jj),
  delay10 = nrm(exp(-(jj - 10)^2 / (2 * 3^2))))
MET <- c("cum_ratio", "peak_shift", "centroid_shift", "overlap", "shape_tv", "neg_share", "d_lag0", "d_lag1")
MET_REF <- c(cum_ratio = 1, peak_shift = 0, centroid_shift = 0, overlap = 1,
             shape_tv = 0, neg_share = 0, d_lag0 = 0, d_lag1 = 0)   # value under no distortion

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d04c_log.txt"), split = TRUE)

## ---- 1. Functions ------------------------------------------------------------
## Cov(A_t, B_{t+h}) over positions with both present; same estimator as lag_cov in d04
lagcov_vec <- function(A, B, h) {
  n <- length(A)
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v)
  if (sum(ok) < MIN_LAG_N) return(NA_real_)
  u <- u[ok]; v <- v[ok]; mean((u - mean(u)) * (v - mean(v)))
}
build_B <- function(gw, gxw) {                        # identical to d04b
  Lw <- length(gw) - 1; Sw <- toeplitz(gw)
  hij <- outer(0:Lw, 0:Lw, function(i, j) j - i)
  Swx <- matrix(gxw[hij + Lw + 1], Lw + 1)
  ev <- eigen(Sw, symmetric = TRUE, only.values = TRUE)$values; mn <- min(ev); mx <- max(ev)
  ridge <- if (mn > 0 && mx / mn <= COND_MAX) 0 else (mx - COND_MAX * mn) / (COND_MAX - 1)
  solve(Sw + ridge * diag(Lw + 1), Swx)
}
## Operator from position-indexed vectors X and W (NA where absent)
op_from <- function(X, W) {
  X[is.na(W)] <- NA
  gw  <- vapply(0:L,  function(h) lagcov_vec(W, W, h), 0)
  gxw <- vapply(-L:L, function(h) lagcov_vec(X, W, h), 0)
  if (anyNA(gw) || anyNA(gxw)) return(NULL)
  build_B(gw, gxw)
}
## Metrics of one curve (same definitions as d04b, plus the lag 0 and lag 1 errors)
curve_vals <- function(B, beta) {
  b <- as.numeric(B %*% beta); i <- seq_along(beta) - 1; s <- sum(b)
  list(m = c(cum_ratio = s / sum(beta), peak_shift = i[which.max(b)] - i[which.max(beta)],
             centroid_shift = sum(i * abs(b)) / sum(abs(b)) - sum(i * beta) / sum(beta),
             overlap = sum(pmin(beta, pmax(b, 0))) / sum(beta),
             shape_tv = if (abs(s) > 1e-6) 0.5 * sum(abs(b / s - beta / sum(beta))) else NA_real_,
             neg_share = sum(pmax(-b, 0)) / sum(abs(b)),
             d_lag0 = b[1] - beta[1], d_lag1 = b[2] - beta[2]),
       b = b)
}
qlo <- function(x) quantile(x, 0.025, na.rm = TRUE, names = FALSE)
qhi <- function(x) quantile(x, 0.975, na.rm = TRUE, names = FALSE)

## ---- 2. Data -----------------------------------------------------------------
pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
grp   <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
sites <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
xa_t  <- unique(pp[subsite_id %in% sites, .(subsite_id, date, xa)])
if (nrow(xa_t[, .N, by = .(subsite_id, date)][N > 1])) stop("Logger anomaly not unique per subsite and date")
wide  <- dcast(pp[subsite_id %in% sites & product %in% PRODUCTS], subsite_id + date ~ product, value.var = "wa")
wide  <- merge(wide, xa_t, by = c("subsite_id", "date"))
setorder(wide, subsite_id, date)
cat("Subsites:", length(sites), "; replicates:", BOOT_R, "; block length:", BLOCK, "days\n")

## ---- 3. Original estimates and bootstrap replicates --------------------------
nS <- length(sites); nP <- length(PRODUCTS); nC <- length(REF); nM <- length(MET); nR <- BOOT_R + 1
M   <- array(NA_real_, c(nS, nP, nC, nM, nR), dimnames = list(sites, PRODUCTS, names(REF), MET, 0:BOOT_R))
EST <- array(NA_real_, c(nS, nP, nC, L + 1, nR))
SC  <- array(NA_real_, c(nS, nP, 2, nR), dimnames = list(sites, PRODUCTS, c("scalar_rel_dev", "cum_mean"), 0:BOOT_R))
nblk <- integer(nS)
## All metrics of one operator; assigned into the arrays at top level (in place, no copies)
all_vals <- function(B) {
  cv <- lapply(REF, function(beta) curve_vals(B, beta)); cst <- sum(diag(B)) / (L + 1)
  list(m = do.call(rbind, lapply(cv, `[[`, "m")), b = do.call(rbind, lapply(cv, `[[`, "b")),
       sc = c(norm(B - cst * diag(L + 1), "F") / norm(B, "F"), mean(colSums(B))))
}
t0 <- Sys.time()
for (si in seq_len(nS)) {
  d   <- wide[subsite_id == sites[si]]
  off <- as.integer(d$date - min(d$date))
  ## original: positions are calendar days, exactly as in d04b
  for (ip in seq_len(nP)) {
    X <- W <- rep(NA_real_, max(off) + 1); X[off + 1] <- d$xa; W[off + 1] <- d[[PRODUCTS[ip]]]
    B <- op_from(X, W)
    if (!is.null(B)) { v <- all_vals(B); M[si, ip, , , 1] <- v$m; EST[si, ip, , , 1] <- v$b; SC[si, ip, , 1] <- v$sc }
  }
  ## bootstrap: resample calendar blocks, separated by L + 1 empty days
  rows_by <- split(seq_len(nrow(d)), off %/% BLOCK); nb <- length(rows_by); nblk[si] <- nb
  set.seed(SEED + si)
  for (r in 2:nR) {
    k   <- sample.int(nb, nb, replace = TRUE)
    rr  <- unlist(rows_by[k], use.names = FALSE)
    pos <- rep((seq_len(nb) - 1L) * (BLOCK + L + 1L), lengths(rows_by[k])) + (off[rr] %% BLOCK) + 1L
    for (ip in seq_len(nP)) {
      X <- W <- rep(NA_real_, max(pos)); X[pos] <- d$xa[rr]; W[pos] <- d[[PRODUCTS[ip]]][rr]
      B <- op_from(X, W)
      if (!is.null(B)) { v <- all_vals(B); M[si, ip, , , r] <- v$m; EST[si, ip, , , r] <- v$b; SC[si, ip, , r] <- v$sc }
    }
  }
  if (si %% 10 == 0 || si == nS)
    cat(sprintf("  %d of %d subsites, %.1f min\n", si, nS, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
cat("Non-empty blocks per subsite: median", median(nblk), "range", min(nblk), "to", max(nblk),
    "; subsites with fewer than", MIN_BLOCKS, ":", sum(nblk < MIN_BLOCKS), "\n")
cat("Failed replicate operators (missing lag covariances):", sum(is.na(SC[, , 1, -1])), "of", length(SC[, , 1, -1]), "\n")

## ---- 4. Consistency with d04b ------------------------------------------------
orig <- data.table(expand.grid(subsite_id = sites, product = PRODUCTS, curve = names(REF), KEEP.OUT.ATTRS = FALSE,
                               stringsAsFactors = FALSE),
                   cum_ratio = as.vector(M[, , , "cum_ratio", 1]), shape_tv = as.vector(M[, , , "shape_tv", 1]))
b4 <- fread(D04B_CSV)[sigw == "paired"]
cmp <- merge(orig, b4[, .(subsite_id, product, curve, cr_b = cum_ratio, tv_b = shape_tv)],
             by = c("subsite_id", "product", "curve"))
err <- max(abs(c(cmp$cum_ratio - cmp$cr_b, cmp$shape_tv - cmp$tv_b)), na.rm = TRUE)
cat("\nConsistency with d04b (paired Sigma_W): rows matched", nrow(cmp), "of", nrow(orig), "; max |difference|", signif(err, 3), "\n")
if (nrow(cmp) != nrow(orig) || err > 1e-8) stop("Original estimates do not reproduce d04b; stopping")

## ---- 5. Site-level intervals and the variance decomposition ------------------
grid4 <- data.table(expand.grid(subsite_id = sites, product = PRODUCTS, curve = names(REF), metric = MET,
                                KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE))
Mb <- M[, , , , -1, drop = FALSE]
site_ci <- cbind(grid4, n_blocks = rep(nblk, nP * nC * nM),
                 est = as.vector(M[, , , , 1]), boot_mean = as.vector(apply(Mb, 1:4, mean, na.rm = TRUE)),
                 boot_sd = as.vector(apply(Mb, 1:4, sd, na.rm = TRUE)),
                 lo = as.vector(apply(Mb, 1:4, qlo)), hi = as.vector(apply(Mb, 1:4, qhi)))
site_ci[, ref := MET_REF[metric]]
site_ci[, excludes_ref := lo > ref | hi < ref]
fwrite(site_ci, file.path(OUT_DIR, "site_intervals.csv"))

vdec <- site_ci[!is.na(est), .(sites = .N, between_var = var(est), within_var = mean(boot_sd^2, na.rm = TRUE),
                                sites_excl_ref = sum(excludes_ref, na.rm = TRUE),
                                above_ref = sum(lo > ref, na.rm = TRUE), below_ref = sum(hi < ref, na.rm = TRUE)),
                by = .(product, curve, metric)]
vdec[, signal_share := pmax(0, 1 - within_var / between_var)]
fwrite(vdec, file.path(OUT_DIR, "variance_decomposition.csv"))
cat("\n== Share of between-site variance not explained by sampling noise (1 - within / between) ==\n")
print(dcast(vdec, curve + metric ~ product, value.var = "signal_share")[, (PRODUCTS) := lapply(.SD, round, 2), .SDcols = PRODUCTS])
cat("\n== Subsites whose 95% interval excludes the no-distortion value (above / below), of", nS, "==\n")
vdec[, ab := sprintf("%d / %d", above_ref, below_ref)]
print(dcast(vdec, curve + metric ~ product, value.var = "ab"))

## ---- 6. Systematic patterns: medians over sites, with bootstrap intervals ----
medM <- apply(M, c(2, 3, 4, 5), median, na.rm = TRUE)            # product x curve x metric x replicate
grid3 <- data.table(expand.grid(product = PRODUCTS, curve = names(REF), metric = MET, KEEP.OUT.ATTRS = FALSE,
                                stringsAsFactors = FALSE))
med_ci <- cbind(grid3, median = as.vector(medM[, , , 1]),
                lo = as.vector(apply(medM[, , , -1, drop = FALSE], 1:3, qlo)),
                hi = as.vector(apply(medM[, , , -1, drop = FALSE], 1:3, qhi)))
fwrite(med_ci, file.path(OUT_DIR, "median_metric_intervals.csv"))
cat("\n== Median over subsites, with 95% bootstrap interval ==\n")
med_ci[, txt := sprintf("%.3f [%.3f, %.3f]", median, lo, hi)]
print(dcast(med_ci, curve + metric ~ product, value.var = "txt"))

medE <- apply(EST, c(2, 3, 4, 5), median, na.rm = TRUE)          # product x curve x lag x replicate
grid_l <- data.table(expand.grid(product = PRODUCTS, curve = names(REF), lag = jj, KEEP.OUT.ATTRS = FALSE,
                                 stringsAsFactors = FALSE))
curve_ci <- cbind(grid_l, true = mapply(function(cv, l) REF[[cv]][l + 1], grid_l$curve, grid_l$lag),
                  median = as.vector(medE[, , , 1]),
                  lo = as.vector(apply(medE[, , , -1, drop = FALSE], 1:3, qlo)),
                  hi = as.vector(apply(medE[, , , -1, drop = FALSE], 1:3, qhi)),
                  site_q25 = as.vector(apply(EST[, , , , 1], 2:4, quantile, 0.25, na.rm = TRUE)),
                  site_q75 = as.vector(apply(EST[, , , , 1], 2:4, quantile, 0.75, na.rm = TRUE)))
fwrite(curve_ci, file.path(OUT_DIR, "median_curve_intervals.csv"))

## Operator-level scalars
sc_ci <- data.table(expand.grid(subsite_id = sites, product = PRODUCTS, stat = c("scalar_rel_dev", "cum_mean"),
                                KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE),
                    est = as.vector(SC[, , , 1]), boot_sd = as.vector(apply(SC[, , , -1, drop = FALSE], 1:3, sd, na.rm = TRUE)),
                    lo = as.vector(apply(SC[, , , -1, drop = FALSE], 1:3, qlo)),
                    hi = as.vector(apply(SC[, , , -1, drop = FALSE], 1:3, qhi)))
fwrite(sc_ci, file.path(OUT_DIR, "operator_scalar_intervals.csv"))
medS <- apply(SC, c(2, 3, 4), median, na.rm = TRUE)
cat("\n== Operator scalars: median over subsites [95% bootstrap interval]; signal share ==\n")
print(rbindlist(lapply(c("scalar_rel_dev", "cum_mean"), function(st) rbindlist(lapply(PRODUCTS, function(p) {
  x <- sc_ci[stat == st & product == p]
  data.table(stat = st, product = p,
             median = sprintf("%.3f [%.3f, %.3f]", medS[p, st, 1], qlo(medS[p, st, -1]), qhi(medS[p, st, -1])),
             signal_share = round(max(0, 1 - mean(x$boot_sd^2, na.rm = TRUE) / var(x$est, na.rm = TRUE)), 2),
             sites_excl_ref = if (st == "cum_mean") sum(x$hi < 1, na.rm = TRUE) else sum(x$lo > 0, na.rm = TRUE))
})))))

## ---- 7. Paired product contrasts ---------------------------------------------
con_items <- list(cum_mean = function(p) SC[, p, "cum_mean", ],
                  shape_tv_peak3 = function(p) M[, p, "peak3", "shape_tv", ],
                  d_lag0_peak3   = function(p) M[, p, "peak3", "d_lag0", ],
                  d_lag1_decay   = function(p) M[, p, "decay", "d_lag1", ])
con <- rbindlist(lapply(names(con_items), function(it) rbindlist(lapply(CONTRASTS, function(cc) {
  D <- con_items[[it]](cc[1]) - con_items[[it]](cc[2])          # sites x replicates
  md <- apply(D, 2, median, na.rm = TRUE)
  lo <- apply(D[, -1, drop = FALSE], 1, qlo); hi <- apply(D[, -1, drop = FALSE], 1, qhi)
  data.table(item = it, contrast = paste(cc, collapse = " - "),
             median_diff = sprintf("%.3f [%.3f, %.3f]", md[1], qlo(md[-1]), qhi(md[-1])),
             sites_pos = sum(lo > 0, na.rm = TRUE), sites_neg = sum(hi < 0, na.rm = TRUE), sites = sum(!is.na(D[, 1])))
}))))
fwrite(con, file.path(OUT_DIR, "product_contrasts.csv"))
cat("\n== Paired product contrasts: median difference over subsites [95% interval]; subsites with interval > 0 / < 0 ==\n")
print(con)

## ---- 8. Figures --------------------------------------------------------------
theme_set(theme_bw(base_size = 10))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]

## C1: median curves with the sampling interval of the median and the site IQR
c1 <- curve_ci[lag <= PLOT_LAGS]; plab(c1); c1[, curve := factor(curve, levels = names(REF))]
pC1 <- ggplot(c1, aes(lag)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = site_q25, ymax = site_q75), fill = "grey70", alpha = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.6) +
  geom_line(aes(y = median), colour = "steelblue4") +
  geom_line(aes(y = true), linetype = "dashed") +
  facet_grid(curve ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient",
       title = "Median expected estimate: 95% bootstrap interval of the median (blue), IQR over sites (grey), truth (dashed)")
ggsave(file.path(FIG_DIR, "figC1_median_curves_ci.png"), pC1, width = 11, height = 8, dpi = 200)

## C2: signal share of between-site variation
c2 <- copy(vdec); plab(c2); c2[, curve := factor(curve, levels = names(REF))]; c2[, metric := factor(metric, levels = rev(MET))]
pC2 <- ggplot(c2, aes(signal_share, metric, fill = plab)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) + facet_wrap(~ curve, nrow = 1) +
  scale_x_continuous(limits = c(0, 1)) +
  labs(x = "1 - (mean bootstrap variance / between-site variance)", y = NULL, fill = NULL,
       title = "How much of the between-site spread is beyond sampling noise")
ggsave(file.path(FIG_DIR, "figC2_signal_share.png"), pC2, width = 11, height = 4.5, dpi = 200)

## C3: site-level lag 0 error for the peaked curve, with intervals
c3 <- site_ci[curve == "peak3" & metric == "d_lag0" & !is.na(est)]; plab(c3)
c3[, rank := frank(est, ties.method = "first"), by = product]
pC3 <- ggplot(c3, aes(rank, est)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = excludes_ref)) + geom_point(size = 0.8) +
  scale_colour_manual(values = c(`TRUE` = "firebrick", `FALSE` = "grey60"), name = "Interval excludes 0") +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = "Subsite (ordered)", y = "Estimated minus true coefficient at lag 0",
       title = "Spurious immediate effect for the peak around lag 3, by subsite (95% bootstrap intervals)")
ggsave(file.path(FIG_DIR, "figC3_lag0_by_site.png"), pC3, width = 11, height = 4, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
