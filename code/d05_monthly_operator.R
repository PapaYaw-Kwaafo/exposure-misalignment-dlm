## =====================================================================
## d05_monthly_operator.R
## Empirical stage, step 5: monthly aggregation (secondary analysis).
## Question: when daily exposures are averaged to calendar months, how does the
## pooled lag operator B_M = Sigma_{W,M}^{-1} Sigma_{WX,M} change, for monthly lags
## 0..L (L = 12 primary, L = 6 pre-specified fallback)?
## Two monthly operators per product:
##   empirical : from covariances of calendar-month means of the paired daily
##               anomalies (months with >= MIN_DAYS paired days; 20 primary, 15 and
##               25 sensitivity), pooled across subsites as in d04d
##   implied   : from monthly covariances DERIVED from the pooled daily covariances,
##               assuming stationarity and complete 30-day months:
##               gamma_M(k) = n^-2 sum_{|u| < n} (n - |u|) gamma_d(n k + u), n = 30
## The projection does not commute with aggregation, so the daily B is never
## averaged. The two operators are differently constructed covariance estimands
## (the implied one also uses days outside valid months), so their difference is a
## descriptive discrepancy, not an isolated effect of any single cause.
## Monthly anomalies: the daily anomalies of d04 (harmonics fitted on each full
## series, identically for logger and product) are averaged within calendar months.
## Sensitivity: additionally remove each subsite's calendar-month mean from both series.
## Estimability rule (fixed before any result): L = 12 is used only if, for EVERY
## product at the primary threshold, (i) every lag 0..12 has at least EST_MIN_PAIRS
## pooled monthly pairs, (ii) Sigma_{W,M} is positive definite with condition
## number <= EST_COND_MAX, and (iii) in the bootstrap run, at least EST_MIN_BOOT_OK
## of cluster replicates give a positive definite Sigma_{W,M}. Otherwise L = 6 for all.
## Both L are computed in every run; the rule, not the results, picks the reported one.
## Run 1: deterministic (BOOT_R = 0). Run 2: set BOOT_SET <- 300 before source().
## Inputs:  output/d04_error/paired_primary.csv (d04)
##          output/d04d_pooled/site_clusters.csv (d04d clusters, reused unchanged)
##          output/d04d_pooled/pooled_metrics.csv (daily benchmark, for comparison)
## Outputs: output/d05_monthly/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PAIRED_CSV  <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
CLUS_CSV    <- file.path(PROJECT_DIR, "output", "d04d_pooled", "site_clusters.csv")
D04D_MET    <- file.path(PROJECT_DIR, "output", "d04d_pooled", "pooled_metrics.csv")
D04D_B_CSV  <- file.path(PROJECT_DIR, "output", "d04d_pooled", "B_pooled_long.csv")   # check of the daily covariances
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d05_monthly")
FIG_DIR     <- file.path(OUT_DIR, "figures")

MIN_PAIRS    <- 180          # daily pairs per subsite and product, as d04d (defines the 77 subsites)
MIN_DAYS_SET <- c(20, 15, 25)  # paired days for a valid month; first is primary
L_PRIMARY    <- 12
L_FALLBACK   <- 6
L_EXT        <- 24           # exploratory extension (added 3 November 2026 after the 12-month analysis):
                             # reported only if it passes the same three estimability conditions on its own;
                             # it never replaces the L = 12 / L = 6 decision
EST_MIN_PAIRS <- 500         # estimability (i)
EST_COND_MAX  <- 1e3         # estimability (ii)
EST_MIN_BOOT_OK <- 0.95      # estimability (iii), bootstrap run only
MIN_N_MONTH  <- 5            # a subsite's monthly lag covariance enters the pool if it has >= 5 pairs
MIN_N_DAY    <- 10           # as d04d, for the daily covariances behind the implied operator
N_DAYS_M     <- 30           # month length used for the implied operator
H_M          <- max(L_PRIMARY, L_FALLBACK, L_EXT)   # monthly lags computed
H_D          <- N_DAYS_M * (H_M + 1) + 10           # daily lags needed for the implied operator
BOOT_R       <- if (exists("BOOT_SET")) BOOT_SET else 0
SEED         <- 20261103
PRODUCTS     <- c("oisst", "coraltemp", "mur")
PROD_LABEL   <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")

## Monthly reference curves, each normalised to sum to one; defined for both windows
nrm <- function(b) b / sum(b)
REF_M <- function(Lm) { j <- 0:Lm
  dl <- if (Lm >= 24) 12 else if (Lm >= 12) 6 else 3; ds <- if (Lm >= 24) 3 else if (Lm >= 12) 1.5 else 1
  list(spike1 = nrm(as.numeric(j == 1)), peak2 = nrm(exp(-(j - 2)^2 / 2)),
       decay = nrm(0.6^j), delayed = nrm(exp(-(j - dl)^2 / (2 * ds^2)))) }
LS <- c(L_PRIMARY, L_FALLBACK, L_EXT)

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d05_log.txt"), split = TRUE)

## ---- 1. Functions ------------------------------------------------------------
lagstat <- function(A, B, h, minn) {                   # Cov(A_t, B_{t+h}) and pair count, as d04d
  n <- length(A); if (abs(h) >= n) return(c(NA_real_, 0))
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v); k <- sum(ok)
  if (k < minn) return(c(NA_real_, k))
  u <- u[ok]; v <- v[ok]; c(mean((u - mean(u)) * (v - mean(v))), k)
}
## Per-subsite lag statistics from position-indexed series (pos = month or day index)
site_stats <- function(tab, H, minn) {                 # tab: subsite_id, product, pos, xa, wa
  CW <- NW <- array(NA_real_, c(nS, nP, H + 1)); CX <- NX <- array(NA_real_, c(nS, nP, 2 * H + 1))
  for (si in seq_len(nS)) {
    d <- tab[subsite_id == sites[si]]; if (!nrow(d)) next
    p0 <- min(d$pos)
    for (ip in seq_len(nP)) {
      dd <- d[product == PRODUCTS[ip]]; if (!nrow(dd)) next
      n <- max(d$pos) - p0 + 1; X <- W <- rep(NA_real_, n)
      X[dd$pos - p0 + 1] <- dd$xa; W[dd$pos - p0 + 1] <- dd$wa; X[is.na(W)] <- NA
      for (h in 0:H)  { r <- lagstat(W, W, h, minn); CW[si, ip, h + 1] <- r[1]; NW[si, ip, h + 1] <- r[2] }
      for (h in -H:H) { r <- lagstat(X, W, h, minn); CX[si, ip, h + H + 1] <- r[1]; NX[si, ip, h + H + 1] <- r[2] }
    }
  }
  list(CW = CW, NW = NW, CX = CX, NX = NX, H = H)
}
## Pair-weighted pooling across subsites with multiplicities m (as d04d)
pool <- function(S, ip, m) {
  pl <- function(C, N) { bad <- is.na(C[, ip, ]); w <- m * N[, ip, ]; w[bad] <- 0
    list(v = colSums(w * ifelse(bad, 0, C[, ip, ])) / colSums(w), n = colSums(ifelse(bad, 0, m * N[, ip, ]))) }
  a <- pl(S$CW, S$NW); b <- pl(S$CX, S$NX)
  list(gw = a$v, nw = a$n, gxw = b$v, nxw = b$n, H = S$H)
}
## Operator for window Lm from pooled covariances (no ridge); diagnostics returned with it
op <- function(gw, gxw, H, Lm) {                      # gw: lags 0..H; gxw: lags -H..H
  g0 <- gw[1:(Lm + 1)]; gx <- gxw[(H + 1 - Lm):(H + 1 + Lm)]
  if (anyNA(g0) || anyNA(gx) || any(!is.finite(c(g0, gx)))) return(list(B = NULL, min_eig = NA, cond = NA))
  Sw <- toeplitz(g0); ev <- eigen(Sw, symmetric = TRUE, only.values = TRUE)$values
  hij <- outer(0:Lm, 0:Lm, function(i, j) j - i)
  B <- if (min(ev) > 0) solve(Sw, matrix(gx[hij + Lm + 1], Lm + 1)) else NULL
  list(B = B, min_eig = min(ev), cond = if (min(ev) > 0) max(ev) / min(ev) else Inf)
}
## Monthly covariances implied by daily ones (stationarity, complete n-day months)
implied <- function(pd, Lm) {                          # pd: pooled daily, lags to H_D
  u <- -(N_DAYS_M - 1):(N_DAYS_M - 1); wu <- (N_DAYS_M - abs(u)) / N_DAYS_M^2
  gwd  <- function(h) pd$gw[abs(h) + 1]; gxwd <- function(h) pd$gxw[h + pd$H + 1]
  gw  <- vapply(0:Lm,   function(k) sum(wu * gwd(N_DAYS_M * k + u)), 0)
  gxw <- vapply(-Lm:Lm, function(k) sum(wu * gxwd(N_DAYS_M * k + u)), 0)
  op(gw, gxw, Lm, Lm)
}
metrics <- function(B, Lm) {
  R <- REF_M(Lm)
  rbindlist(lapply(names(R), function(cv) { b <- as.numeric(B %*% R[[cv]])
    data.table(curve = cv, cum_ratio = sum(b), d_lag0 = b[1] - R[[cv]][1], d_lag1 = b[2] - R[[cv]][2]) }))
}
qlo <- function(x) quantile(x, 0.025, na.rm = TRUE, names = FALSE)
qhi <- function(x) quantile(x, 0.975, na.rm = TRUE, names = FALSE)

## ---- 2. Data: subsites, months, counts ---------------------------------------
pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
grp   <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
sites <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
pp <- pp[subsite_id %in% sites & product %in% PRODUCTS]
pp[, mon := as.integer(format(date, "%Y")) * 12L + as.integer(format(date, "%m")) - 1L]
nS <- length(sites); nP <- length(PRODUCTS)

monthly <- function(min_days, resid_adjust = FALSE) {
  m <- pp[, .(nd = .N, xa = mean(xa), wa = mean(wa)), by = .(subsite_id, product, mon)][nd >= min_days]
  keep <- m[, .(np = uniqueN(product)), by = .(subsite_id, mon)][np == nP, .(subsite_id, mon)]
  m <- m[keep, on = .(subsite_id, mon)]
  if (resid_adjust) m[, `:=`(xa = xa - mean(xa), wa = wa - mean(wa)), by = .(subsite_id, product, cm = mon %% 12L)]
  m[, pos := mon][]
}
VARS <- c(setNames(lapply(MIN_DAYS_SET, function(k) list(min_days = k, resid = FALSE)), paste0("days", MIN_DAYS_SET)),
          list(days20_resid = list(min_days = 20, resid = TRUE)))
MT <- lapply(VARS, function(v) monthly(v$min_days, v$resid))

cat("Subsites:", nS, "\n\n== Monthly counts by variant (months common to all three products) ==\n")
cnt <- rbindlist(lapply(names(MT), function(vn) { m <- MT[[vn]][product == PRODUCTS[1]]
  pm <- m[, .N, by = subsite_id]
  data.table(variant = vn, months = nrow(m), subsites = uniqueN(m$subsite_id),
             months_per_site_median = median(pm$N), months_per_site_min = min(pm$N), months_per_site_max = max(pm$N),
             days_per_month_median = median(m$nd)) }))
print(cnt); fwrite(cnt, file.path(OUT_DIR, "monthly_counts.csv"))
cat("\nResidual seasonal cycle after the daily harmonic fit (pooled mean monthly anomaly by calendar month, primary variant, OISST):\n")
print(MT[[1]][product == "oisst", .(logger = round(mean(xa), 3), product = round(mean(wa), 3), n = .N), by = .(month = mon %% 12L + 1L)][order(month)])

## ---- 3. Lag statistics -------------------------------------------------------
t0 <- Sys.time()
SM <- lapply(MT, function(m) site_stats(m[, .(subsite_id, product, pos, xa, wa)], H_M, MIN_N_MONTH))
## Daily positions: calendar-day numbers. site_stats() indexes each subsite from its own first
## day, exactly as d04d did, so vector lengths are the subsite's own span.
dl <- pp[, .(subsite_id, product, pos = as.integer(date), xa, wa)]
SD <- site_stats(dl, H_D, MIN_N_DAY)
cat(sprintf("\nLag statistics: %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

clus_tab <- fread(CLUS_CSV); clus <- clus_tab$cluster[match(sites, clus_tab$subsite_id)]
if (anyNA(clus)) stop("Subsites missing from the d04d cluster file; rerun d04d first")
nCl <- max(clus)

## Check: the daily covariances behind the implied operator reproduce the d04d pooled operator
## (same pairs, centring, pooling and alignment), at L = 42
b4 <- fread(D04D_B_CSV); h42 <- outer(0:42, 0:42, function(i, j) j - i)
errD <- max(sapply(seq_len(nP), function(ip) { pd <- pool(SD, ip, rep(1, nS))
  B <- solve(toeplitz(pd$gw[1:43]), matrix(pd$gxw[h42 + H_D + 1], 43)); x <- b4[product == PRODUCTS[ip]]
  max(abs(B[cbind(x$i + 1, x$j + 1)] - x$b)) }))
cat("Check: daily covariances against d04d pooled operator (L = 42), max |difference|:", signif(errD, 3), "\n")
if (errD > 1e-8) stop("Daily covariances do not reproduce d04d; stopping")

## ---- 4. Deterministic run: pair counts, diagnostics, estimability ------------
m1 <- rep(1, nS)
pc_tab <- rbindlist(lapply(names(SM), function(vn) rbindlist(lapply(seq_len(nP), function(ip) {
  pc <- pool(SM[[vn]], ip, m1)
  data.table(variant = vn, product = PRODUCTS[ip], lag = 0:H_M, pairs_w = pc$nw,
             pairs_xw_pos = pc$nxw[H_M + 1 + 0:H_M], pairs_xw_neg = pc$nxw[H_M + 1 - 0:H_M]) }))))
fwrite(pc_tab, file.path(OUT_DIR, "pair_counts_by_lag.csv"))
cat("\n== Pooled monthly pairs by lag (primary variant; minimum over W and the two cross directions) ==\n")
print(dcast(pc_tab[variant == names(SM)[1], .(product, lag, pairs = pmin(pairs_w, pairs_xw_pos, pairs_xw_neg))], lag ~ product, value.var = "pairs"))

diag <- list(); met <- list(); curves <- list(); cols <- list()
for (vn in c(names(SM), "implied")) for (ip in seq_len(nP)) for (Lm in LS) {
  if (vn == "implied") { o <- implied(pool(SD, ip, m1), Lm); minp <- NA_real_ }
  else { pc <- pool(SM[[vn]], ip, m1); o <- op(pc$gw, pc$gxw, H_M, Lm)
         minp <- min(pc$nw[1:(Lm + 1)], pc$nxw[(H_M + 1 - Lm):(H_M + 1 + Lm)]) }
  diag[[length(diag) + 1]] <- data.table(variant = vn, product = PRODUCTS[ip], L = Lm, min_pairs = minp,
                                         min_eig = o$min_eig, cond = o$cond, pd = !is.null(o$B))
  if (is.null(o$B)) next
  met[[length(met) + 1]] <- cbind(data.table(variant = vn, product = PRODUCTS[ip], L = Lm), metrics(o$B, Lm))
  R <- REF_M(Lm)
  curves[[length(curves) + 1]] <- rbindlist(lapply(names(R), function(cv) data.table(variant = vn, product = PRODUCTS[ip], L = Lm,
    curve = cv, lag = 0:Lm, true = R[[cv]], est = as.numeric(o$B %*% R[[cv]]))))
  cols[[length(cols) + 1]] <- data.table(variant = vn, product = PRODUCTS[ip], L = Lm, j = 0:Lm, colsum = colSums(o$B))
}
diag <- rbindlist(diag); met <- rbindlist(met); curves <- rbindlist(curves); cols <- rbindlist(cols)
fwrite(diag, file.path(OUT_DIR, "operator_diagnostics.csv")); fwrite(met, file.path(OUT_DIR, "monthly_metrics.csv"))
fwrite(curves, file.path(OUT_DIR, "monthly_curves.csv")); fwrite(cols, file.path(OUT_DIR, "monthly_column_sums.csv"))
cat("\n== Operator diagnostics (all variants, both windows) ==\n")
print(diag[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])

prim <- names(SM)[1]
est <- diag[variant == prim & L == L_PRIMARY, .(product, ok_pairs = min_pairs >= EST_MIN_PAIRS, ok_pd = pd, ok_cond = pd & cond <= EST_COND_MAX)]
L12_det_ok <- all(est$ok_pairs & est$ok_pd & est$ok_cond)
cat("\n== Estimability of L = 12 (deterministic conditions i and ii, primary variant) ==\n"); print(est)
cat("Deterministic conditions met for L = 12:", L12_det_ok, "\n")
estE <- diag[variant == prim & L == L_EXT, .(product, min_pairs, cond, ok_pairs = min_pairs >= EST_MIN_PAIRS, ok_pd = pd, ok_cond = pd & cond <= EST_COND_MAX)]
LEXT_det_ok <- all(estE$ok_pairs & estE$ok_pd & estE$ok_cond)
cat("\n== Exploratory extension L =", L_EXT, ": same conditions i and ii, applied separately ==\n"); print(estE)
cat("Deterministic conditions met for L =", L_EXT, ":", LEXT_det_ok, "\n")

cat("\n== Monthly metrics, primary variant and implied operator, both windows ==\n")
print(dcast(met[variant %in% c(prim, "implied")], product + L + curve ~ variant, value.var = c("cum_ratio", "d_lag0", "d_lag1"))[,
  lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n== Sensitivity: cumulative ratio and lag 0 error by variant (L = 12 and L = 6, decay curve) ==\n")
print(dcast(met[curve == "decay"], product + L ~ variant, value.var = "cum_ratio")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
print(dcast(met[curve == "decay"], product + L ~ variant, value.var = "d_lag0")[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])

if (file.exists(D04D_MET)) {
  dm <- fread(D04D_MET)[metric == "cum_ratio" & curve == "decay", .(product, daily_cum_ratio = round(pooled, 3))]
  mm <- met[variant %in% c(prim, "implied") & curve == "decay", .(product, variant, L, monthly_cum_ratio = round(cum_ratio, 3))]
  cat("\n== Cumulative ratio, daily (d04d pooled, decay curve) against monthly (decay curve) ==\n")
  print(merge(dcast(mm, product ~ variant + L, value.var = "monthly_cum_ratio"), dm, by = "product"))
}

## ---- 5. Cluster bootstrap (run 2) -------------------------------------------
if (BOOT_R > 0) {
  set.seed(SEED)
  bt <- list(); pdok <- list()
  for (r in seq_len(BOOT_R)) {
    k <- tabulate(sample.int(nCl, nCl, replace = TRUE), nCl); m <- k[clus]
    for (ip in seq_len(nP)) for (Lm in LS) {
      pc <- pool(SM[[prim]], ip, m); oe <- op(pc$gw, pc$gxw, H_M, Lm); oi <- implied(pool(SD, ip, m), Lm)
      pdok[[length(pdok) + 1]] <- data.table(r = r, product = PRODUCTS[ip], L = Lm, pd_emp = !is.null(oe$B), pd_imp = !is.null(oi$B))
      if (!is.null(oe$B)) bt[[length(bt) + 1]] <- cbind(data.table(r = r, product = PRODUCTS[ip], L = Lm, variant = "empirical"), metrics(oe$B, Lm))
      if (!is.null(oi$B)) bt[[length(bt) + 1]] <- cbind(data.table(r = r, product = PRODUCTS[ip], L = Lm, variant = "implied"), metrics(oi$B, Lm))
    }
    if (r %% 50 == 0) cat("  bootstrap", r, "of", BOOT_R, "\n")
  }
  bt <- rbindlist(bt); pdok <- rbindlist(pdok)
  okr <- pdok[, .(share_pd_empirical = mean(pd_emp), share_pd_implied = mean(pd_imp)), by = .(product, L)]
  cat("\n== Share of cluster replicates with a positive definite Sigma_W,M ==\n"); print(okr)
  L12_ok <- L12_det_ok && all(okr[L == L_PRIMARY, share_pd_empirical] >= EST_MIN_BOOT_OK)
  L_USE <- if (L12_ok) L_PRIMARY else L_FALLBACK
  cat("\n== ESTIMABILITY DECISION (pre-specified rule): reported window L =", L_USE, "==\n")
  LEXT_ok <- LEXT_det_ok && all(okr[L == L_EXT, share_pd_empirical] >= EST_MIN_BOOT_OK)
  cat("== Exploratory extension L =", L_EXT, "passes all three conditions:", LEXT_ok, "(reported only if TRUE) ==\n")
  ## Intervals, and the paired difference empirical minus implied
  long <- melt(bt, id.vars = c("r", "product", "L", "variant", "curve"), measure.vars = c("cum_ratio", "d_lag0", "d_lag1"))
  ci <- long[, .(lo = qlo(value), hi = qhi(value), n_ok = .N), by = .(product, L, variant, curve, variable)]
  w2 <- dcast(long, r + product + L + curve + variable ~ variant, value.var = "value")[!is.na(empirical) & !is.na(implied)]
  dci <- w2[, .(variant = "empirical_minus_implied", lo = qlo(empirical - implied), hi = qhi(empirical - implied), n_ok = .N),
            by = .(product, L, curve, variable)]
  pt <- melt(met[variant %in% c(prim, "implied")][, variant := ifelse(variant == prim, "empirical", "implied")],
             id.vars = c("variant", "product", "L", "curve"), measure.vars = c("cum_ratio", "d_lag0", "d_lag1"))
  ptd <- dcast(pt, product + L + curve + variable ~ variant, value.var = "value")[, .(product, L, curve, variable,
             variant = "empirical_minus_implied", value = empirical - implied)]
  ci <- merge(rbind(pt, ptd, use.names = TRUE), rbind(ci, dci, use.names = TRUE), by = c("product", "L", "variant", "curve", "variable"))
  ci[n_ok < EST_MIN_BOOT_OK * BOOT_R, `:=`(lo = NA_real_, hi = NA_real_)]
  fwrite(ci, file.path(OUT_DIR, "bootstrap_intervals.csv"))
  cat("\n== Reported window: estimate [95% cluster bootstrap], primary variant (empirical), implied, and their difference ==\n")
  ci[, txt := sprintf("%.3f [%.3f, %.3f]", value, lo, hi)]
  print(dcast(ci[L == L_USE], product + curve + variable ~ variant, value.var = "txt"))
  if (LEXT_ok) {
    cat("\n== Exploratory extension, L =", L_EXT, ": estimate [95% cluster bootstrap] ==\n")
    print(dcast(ci[L == L_EXT], product + curve + variable ~ variant, value.var = "txt"))
  }
}

## ---- 6. Figures (both windows; the reported one is set by the rule) ----------
theme_set(theme_bw(base_size = 10))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
for (Lm in LS) {
  cm <- curves[variant %in% c(prim, "implied") & L == Lm]; plab(cm)
  cm[, variant := factor(ifelse(variant == prim, "Empirical monthly", "Implied by daily covariances"))]
  tr <- unique(cm[, .(plab, curve, lag, true)])
  pM1 <- ggplot(cm, aes(lag, est, colour = variant)) + geom_hline(yintercept = 0, colour = "grey60") +
    geom_line(data = tr, aes(lag, true), inherit.aes = FALSE, linetype = "dashed") + geom_line() + geom_point(size = 1) +
    facet_grid(curve ~ plab, scales = "free_y") + labs(x = "Lag (months)", y = "Coefficient", colour = NULL,
      title = paste0("Monthly lag curves, L = ", Lm, ": truth (dashed), empirical and implied operators")) +
    theme(legend.position = "bottom")
  ggsave(file.path(FIG_DIR, sprintf("figM1_curves_L%d.png", Lm)), pM1, width = 11, height = 8, dpi = 200)
  cc <- cols[variant %in% c(prim, "implied") & L == Lm]; plab(cc)
  pM2 <- ggplot(cc, aes(j, colsum, colour = plab, linetype = variant)) + geom_hline(yintercept = 1, colour = "grey60") + geom_line() +
    labs(x = "True lag j (months)", y = "Column sum", colour = NULL, linetype = NULL,
         title = paste0("Monthly cumulative ratio for a unit effect at lag j, L = ", Lm))
  ggsave(file.path(FIG_DIR, sprintf("figM2_column_sums_L%d.png", Lm)), pM2, width = 8, height = 4.5, dpi = 200)
}
pcp <- pc_tab[, .(pairs = pmin(pairs_w, pairs_xw_pos, pairs_xw_neg)), by = .(variant, product, lag)]; plab(pcp)
pM3 <- ggplot(pcp, aes(lag, pairs, colour = variant)) + geom_hline(yintercept = EST_MIN_PAIRS, linetype = "dashed") +
  geom_line() + facet_wrap(~ plab, nrow = 1) + labs(x = "Monthly lag", y = "Pooled pairs (minimum over W and cross)",
  title = "Pooled monthly pairs by lag and variant (dashed: estimability threshold)")
ggsave(file.path(FIG_DIR, "figM3_pair_counts.png"), pM3, width = 11, height = 4, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
