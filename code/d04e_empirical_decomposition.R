## =====================================================================
## d04e_empirical_decomposition.R
## Empirical stage, step 4e.
## Applies the Stage C window identity (Proposition 5(a) of the manuscript)
## to the pooled covariances of step 4d, without fitting any smoothing kernel:
##     B_L beta = (g * beta)_{0..L} + A- (g * beta)_{<0} + A+ (g * beta)_{>L}
## where g is the interior (two-sided) filter of X on W. g is not identified by
## the 0..42 covariances alone, so it is estimated from pooled covariances to
## long lags, tapered to zero, under several settings, and every result is
## compared across settings. The decomposition is a mathematical partition of
## projection effects, not a causal attribution to physical mechanisms.
## Benchmark: the step 4d pooled operator (paired Sigma_W). Settings with a flat
## taper to lag 60 leave every covariance at lags <= 42 unchanged, so their B_L
## equals the benchmark exactly.
## Checks: (1) the benchmark reproduces d04d's B_pooled_long.csv; (2) flat-taper
## B_L equals the benchmark; (3) the estimation procedure applied to analytic
## covariances (Stage C models) recovers the exact decomposition; (4) the
## identity residual within each setting is reported for every result.
## Any ridge is added to gamma_W(0) (white noise added to W), so g, the window operator and the
## prediction weights describe one covariance process. Decompositions are flagged unreliable when the
## identity residual or the truncated tail of g exceeds a tolerance.
## Revised after the first run: tail-size gates replaced by an outer-band test and a horizon test
## (flat500, flat700 added); see the block above MAT_ABS.
## Uncertainty: cluster bootstrap for the primary setting (clusters as d04d), run only after the
## deterministic diagnostics have been reviewed (BOOT_R = 0 for the first run).
## Inputs:  output/d04_error/paired_primary.csv (d04)
##          processed/aims_wa_daily.csv (subsite coordinates, d02)
##          output/d04d_pooled/B_pooled_long.csv (d04d, check 1)
## Outputs: output/d04e_decomposition/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PAIRED_CSV  <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
LOGGER_CSV  <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")
D04D_B_CSV  <- file.path(PROJECT_DIR, "output", "d04d_pooled", "B_pooled_long.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d04e_decomposition")
FIG_DIR     <- file.path(OUT_DIR, "figures")

MIN_PAIRS   <- 180           # as d04 to d04d
POOL_MIN_N  <- 10            # as d04d
L           <- 42
CLUST_KM    <- 50            # as d04d
WIN_MULT    <- 3             # interior filter from the middle column of a window of WIN_MULT * H lags
COND_MAX    <- 1e8           # ridge on the long-window Sigma_W only if its condition number exceeds this
BOOT_R      <- if (exists("BOOT_SET")) BOOT_SET else 0   # cluster bootstrap replicates, primary setting only;
                             # 0 = deterministic run; set BOOT_SET <- 300 before source() for the bootstrap run
MIN_BOOT_OK <- 0.9           # intervals reported only if at least this share of replicates succeeds
## REVISED AFTER THE FIRST RUN (3 November 2026). The first run gated each decomposition on the size
## of the tail of g (endpoint value and outer-band share below 1e-3). Those thresholds were heuristic,
## not literature based, and do not bound the error in the parts; all 12 decompositions failed them while
## the parts barely moved across horizons. They are now WARNINGS. A part is instead judged insensitive to
## truncation by two direct tests of that purpose: (i) the outer-band test, removing g at |m| > 0.8 H with
## the covariance model and prediction operators held fixed; (ii) the horizon test, across flat tapers to
## lags 150 to 700. A change counts as immaterial if its absolute size is below MAT_ABS OR its size
## relative to the part is below MAT_REL; both are reported. MAT_ABS and MAT_REL are practical materiality
## thresholds, not guarantees; neither test proves the infinite tail negligible.
MAT_ABS     <- 0.005
MAT_REL     <- 0.10
RESID_TOL   <- 1e-3          # numerical gate: max |B_L beta - sum of parts| < RESID_TOL, and no ridge
GTAIL_TOL   <- 1e-3          # warning only: |g| at the truncation point |m| = H
TAILMASS_TOL <- 1e-3         # warning only: share of sum |g| lying at |m| > 0.8 H
PROC_TOL    <- 0.01          # check 3 flags settings whose parts differ from the exact ones by more than this
SEED        <- 20261103
PRODUCTS    <- c("oisst", "coraltemp", "mur")
PROD_LABEL  <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")

## Covariance settings: taper to zero at lag H. flat_cos is 1 up to lag `flat`, then a cosine
## bell to 0 at H (leaves lags <= 42 unchanged). parzen is the Parzen lag window (positive
## semidefinite, but it alters lags <= 42, so its B_L differs from the benchmark).
SETTINGS <- list(
  flat150   = list(type = "flat_cos", flat = 60, H = 150),
  flat250   = list(type = "flat_cos", flat = 60, H = 250),
  flat350   = list(type = "flat_cos", flat = 60, H = 350),
  flat500   = list(type = "flat_cos", flat = 60, H = 500),    # added after the first run (horizon test)
  flat700   = list(type = "flat_cos", flat = 60, H = 700),    # added after the first run (horizon test)
  parzen350 = list(type = "parzen",              H = 350))
PRIMARY_SET <- "flat250"
H_MAX <- max(sapply(SETTINGS, `[[`, "H"))

jj  <- 0:L
nrm <- function(b) b / sum(b)
REF <- list(                                          # as d04b to d04d
  spike3  = nrm(as.numeric(jj == 3)),
  peak3   = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))),
  decay   = nrm(0.8^jj),
  delay10 = nrm(exp(-(jj - 10)^2 / (2 * 3^2))))
QTY <- c("lag0_total", "lag0_interior", "lag0_fold_start", "lag0_fold_end",
         "lag1_total", "lag1_interior", "lag1_fold_start", "lag1_fold_end",
         "cum_total", "cum_interior_window", "cum_fold_start", "cum_fold_end", "A01", "A11")

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d04e_log.txt"), split = TRUE)

## ---- 1. Functions ------------------------------------------------------------
lagstat <- function(A, B, h) {                         # as d04d: Cov(A_t, B_{t+h}) and pair count
  n <- length(A)
  if (abs(h) >= n) return(c(NA_real_, 0))              # record shorter than the lag: no pairs
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v); k <- sum(ok)
  if (k < POOL_MIN_N) return(c(NA_real_, k))
  u <- u[ok]; v <- v[ok]; c(mean((u - mean(u)) * (v - mean(v))), k)
}
taper <- function(h, set) {
  if (is.null(set)) return(rep(1, length(h)))
  a <- abs(h)
  if (set$type == "flat_cos")
    return(ifelse(a <= set$flat, 1, ifelse(a >= set$H, 0, 0.5 * (1 + cos(base::pi * (a - set$flat) / (set$H - set$flat))))))
  u <- a / set$H
  ifelse(u <= 0.5, 1 - 6 * u^2 + 6 * u^3, ifelse(u <= 1, 2 * (1 - u)^3, 0))
}
## Covariance functions of a model: from pooled estimates (lags to H_MAX), tapered by a setting
mk_funs <- function(pc, set) list(
  gw  = function(h) { a <- abs(h); out <- numeric(length(h)); ok <- a <= H_MAX
                      out[ok] <- pc$gw[a[ok] + 1] * taper(a[ok], set); out },
  gxw = function(h) { out <- numeric(length(h)); ok <- abs(h) <= H_MAX
                      out[ok] <- pc$gxw[h[ok] + H_MAX + 1] * taper(h[ok], set); out })
## Interior filter g(m), |m| <= H, from the middle column of a long-window operator
interior_g <- function(F, H, ridge = NULL) {
  Lb <- WIN_MULT * H; c0 <- Lb %/% 2; Sw <- toeplitz(F$gw(0:Lb)); minev <- NA_real_
  if (is.null(ridge)) {
    ev <- range(eigen(Sw, symmetric = TRUE, only.values = TRUE)$values); minev <- ev[1]
    tc <- COND_MAX / 10                                   # target below the threshold, a margin for rounding
    ridge <- if (ev[1] > 0 && ev[2] / ev[1] <= COND_MAX) 0 else max(0, (ev[2] - tc * ev[1]) / (tc - 1))
  }
  R <- tryCatch(chol(Sw + ridge * diag(Lb + 1)), error = function(e) NULL)
  if (is.null(R)) return(NULL)
  b <- backsolve(R, forwardsolve(t(R), F$gxw(c0 - 0:Lb)))   # column c0 of Sigma_W^-1 Sigma_WX; (Sigma_WX)_{i,c0} = gxw(c0 - i)
  list(g = b[c0 + (-H:H) + 1], ridge = ridge, min_eig = minev)
}
## The ridge is added to gamma_W(0), i.e. white noise of variance `ridge` is added to W, so the
## interior filter, the window operator and the prediction weights all describe ONE covariance process
add_ridge <- function(F, rd) if (rd == 0) F else list(gw = function(h) F$gw(h) + rd * (h == 0), gxw = F$gxw)
## Window identity at L for every reference curve (Result C3)
decomp_all <- function(F, g, M) {
  Sw <- toeplitz(F$gw(0:L)); hij <- outer(jj, jj, function(i, j) j - i)
  BL <- solve(Sw, matrix(F$gxw(hij), L + 1))
  Am <- solve(Sw, outer(jj, 1:M, function(i, m) F$gw(i + m)))                 # predict W_{t+m}, m >= 1
  Ap <- solve(Sw, outer(jj, (L + 1):(L + M), function(i, m) F$gw(m - i)))     # predict W_{t-m}, m > L
  n_all <- -M:(L + M)
  out <- lapply(REF, function(beta) {
    gb <- vapply(n_all, function(n) { j <- jj[abs(n - jj) <= M]; sum(g[n - j + M + 1] * beta[j + 1]) }, 0)
    d  <- as.numeric(BL %*% beta)
    it <- gb[M + 1 + jj]; fs <- as.numeric(Am %*% gb[M + 1 - (1:M)]); fe <- as.numeric(Ap %*% gb[M + 1 + (L + 1):(L + M)])
    list(direct = d, resid = max(abs(d - (it + fs + fe))),
         q = c(lag0_total = d[1] - beta[1], lag0_interior = it[1] - beta[1], lag0_fold_start = fs[1], lag0_fold_end = fe[1],
               lag1_total = d[2] - beta[2], lag1_interior = it[2] - beta[2], lag1_fold_start = fs[2], lag1_fold_end = fe[2],
               cum_total = sum(d), cum_interior_window = sum(it), cum_fold_start = sum(fs), cum_fold_end = sum(fe),
               A01 = Am[1, 1], A11 = Am[2, 1]))
  })
  list(BL = BL, curves = out)
}
qlo <- function(x) quantile(x, 0.025, na.rm = TRUE, names = FALSE)
qhi <- function(x) quantile(x, 0.975, na.rm = TRUE, names = FALSE)
hav_km <- function(la1, lo1, la2, lo2) {
  r <- base::pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

## ---- 2. Check 3 first: does the procedure recover a known decomposition? -----
## Analytic Stage C models (phi_z = 0.95): exact decomposition from untapered covariances
## and a 1,600-lag window, against the procedure under each setting.
PHI_Z <- 0.95
an_model <- function(r, k, U) {
  gZ <- function(h) PHI_Z^abs(h)
  list(gw  = function(h) { out <- Reduce(`+`, lapply(U, function(u) u[2] * u[1]^abs(h)))
                           for (a in seq_along(k)) for (b in seq_along(k)) out <- out + k[a] * k[b] * gZ(h + r[a] - r[b]); out },
       gxw = function(h) { out <- 0 * h; for (a in seq_along(k)) out <- out + k[a] * gZ(h - r[a]); out })
}
AN <- list(none_fastU = an_model(0L, 1, list(c(0.5, 0.2))),
           lag2_light = an_model(0:1, c(0.7, 0.3), list(c(0, 0.005))),
           lag2_heavy = an_model(0:1, c(0.7, 0.3), list(c(0, 0.3))))
proc <- rbindlist(lapply(names(AN), function(nm) {
  Fx <- AN[[nm]]; gx <- interior_g(Fx, 533)               # exact: window 1,599 lags, |m| <= 533
  ex <- decomp_all(Fx, gx$g, 533)$curves
  rbindlist(lapply(names(SETTINGS), function(sn) {
    set <- SETTINGS[[sn]]; Ft <- list(gw = function(h) Fx$gw(h) * taper(h, set), gxw = function(h) Fx$gxw(h) * taper(h, set))
    gt <- interior_g(Ft, set$H); dt <- decomp_all(add_ridge(Ft, gt$ridge), gt$g, set$H)$curves
    data.table(model = nm, setting = sn,
               max_err_parts = max(sapply(names(REF), function(cv) max(abs(dt[[cv]]$q[QTY[1:12]] - ex[[cv]]$q[QTY[1:12]])))),
               identity_resid = max(sapply(dt, `[[`, "resid")), ridge = gt$ridge)
  }))
}))
proc[, within_tol := max_err_parts < PROC_TOL]
cat("Check 3 (descriptive, not enforced): bias of the procedure against the exact decomposition for analytic Stage C models,\n",
    "max |error| over lag 0, lag 1 and cumulative parts; within_tol = below", PROC_TOL, "\n")
print(proc[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
fwrite(proc, file.path(OUT_DIR, "procedure_test.csv"))

## ---- 3. Data and per-site lag statistics to H_MAX ----------------------------
pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
grp   <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
sites <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
xa_t  <- unique(pp[subsite_id %in% sites, .(subsite_id, date, xa)])
if (nrow(xa_t[, .N, by = .(subsite_id, date)][N > 1])) stop("Logger anomaly not unique per subsite and date")
wide <- merge(dcast(pp[subsite_id %in% sites & product %in% PRODUCTS], subsite_id + date ~ product, value.var = "wa"),
              xa_t, by = c("subsite_id", "date"))
setorder(wide, subsite_id, date)
nS <- length(sites); nP <- length(PRODUCTS)
CW <- NW <- array(NA_real_, c(nS, nP, H_MAX + 1)); CX <- NX <- array(NA_real_, c(nS, nP, 2 * H_MAX + 1))
t0 <- Sys.time()
for (si in seq_len(nS)) {
  d <- wide[subsite_id == sites[si]]; off <- as.integer(d$date - min(d$date))
  for (ip in seq_len(nP)) {
    X <- W <- rep(NA_real_, max(off) + 1); X[off + 1] <- d$xa; W[off + 1] <- d[[PRODUCTS[ip]]]; X[is.na(W)] <- NA
    for (h in 0:H_MAX)      { r <- lagstat(W, W, h); CW[si, ip, h + 1] <- r[1]; NW[si, ip, h + 1] <- r[2] }
    for (h in -H_MAX:H_MAX) { r <- lagstat(X, W, h); CX[si, ip, h + H_MAX + 1] <- r[1]; NX[si, ip, h + H_MAX + 1] <- r[2] }
  }
}
cat(sprintf("\nLag statistics to lag %d for %d subsites: %.1f min\n", H_MAX, nS, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
pool_cov <- function(ip, m) {
  pl <- function(C, N) { bad <- is.na(C[, ip, ]); w <- m * N[, ip, ]; w[bad] <- 0
    v <- colSums(w * ifelse(bad, 0, C[, ip, ])) / colSums(w); v[!is.finite(v)] <- 0; v }
  list(gw = pl(CW, NW), gxw = pl(CX, NX))
}
pairs_at <- sapply(seq_len(nP), function(ip) colSums(NW[, ip, ], na.rm = TRUE))
cat("Pooled pairs for gamma_W at lags 0, 100, 250, 350, 500, 700 (OISST):", pairs_at[c(1, 101, 251, 351, 501, 701), 1], "\n")

## Spatial clusters (as d04d)
co <- unique(fread(LOGGER_CSV)[subsite_id %in% sites, .(subsite_id, lat, lon)], by = "subsite_id")[match(sites, subsite_id)]
D  <- outer(seq_len(nS), seq_len(nS), function(i, j) hav_km(co$lat[i], co$lon[i], co$lat[j], co$lon[j]))
clus <- cutree(hclust(as.dist(D), method = "single"), h = CLUST_KM); nCl <- max(clus)

## ---- 4. Checks 1 and 2: benchmark operator ------------------------------------
m1 <- rep(1, nS)
PC <- lapply(seq_len(nP), function(ip) pool_cov(ip, m1)); names(PC) <- PRODUCTS
hij <- outer(jj, jj, function(i, j) j - i)
BENCH <- lapply(PC, function(pc) { F <- mk_funs(pc, NULL); solve(toeplitz(F$gw(0:L)), matrix(F$gxw(hij), L + 1)) })
b4 <- fread(D04D_B_CSV)
err1 <- max(sapply(PRODUCTS, function(p) { x <- b4[product == p]; max(abs(BENCH[[p]][cbind(x$i + 1, x$j + 1)] - x$b)) }))
cat("\nCheck 1, benchmark against d04d B_pooled_long.csv, max |difference|:", signif(err1, 3), "\n")
if (err1 > 1e-8) stop("Benchmark does not reproduce d04d; stopping")

## ---- 5. Decomposition under every setting --------------------------------------
res <- list(); gs <- list(); diag_set <- list(); outer_d <- list()
for (sn in names(SETTINGS)) for (p in PRODUCTS) {
  set <- SETTINGS[[sn]]; F <- mk_funs(PC[[p]], set); gi <- interior_g(F, set$H)
  if (is.null(gi)) { cat("Setting", sn, p, ": long-window Sigma_W not positive definite after ridge; skipped\n"); next }
  F <- add_ridge(F, gi$ridge)
  dc <- decomp_all(F, gi$g, set$H)
  ## Outer-band test: same covariance model F and prediction operators; only g is truncated at 0.8 H
  g_cut <- gi$g; g_cut[abs(-set$H:set$H) > 0.8 * set$H] <- 0
  dcc <- decomp_all(F, g_cut, set$H)
  for (cv in names(REF)) outer_d[[length(outer_d) + 1]] <- data.table(setting = sn, product = p, curve = cv,
    quantity = QTY, outer_delta = dc$curves[[cv]]$q[QTY] - dcc$curves[[cv]]$q[QTY])
  bench_dev <- max(abs(dc$BL - BENCH[[p]]))
  diag_set[[length(diag_set) + 1]] <- data.table(setting = sn, product = p, min_eig = gi$min_eig, ridge = gi$ridge,
    g_tail = max(abs(gi$g[c(1, length(gi$g))])),
    g_tailmass = sum(abs(gi$g[abs(-set$H:set$H) > 0.8 * set$H])) / sum(abs(gi$g)),   # share of |g| in the outer band
    g_sum = sum(gi$g), bench_dev = bench_dev,
    identity_resid = max(sapply(dc$curves, `[[`, "resid")))
  gs[[length(gs) + 1]] <- data.table(setting = sn, product = p, m = -set$H:set$H, g = gi$g)
  for (cv in names(REF)) res[[length(res) + 1]] <- data.table(setting = sn, product = p, curve = cv,
                                                              quantity = QTY, value = dc$curves[[cv]]$q[QTY])
}
diag_set <- rbindlist(diag_set); res <- rbindlist(res); gs <- rbindlist(gs)
outer_d <- rbindlist(outer_d)
diag_set[, `:=`(regularised = ridge > 0,
                numerically_ok = identity_resid < RESID_TOL & ridge == 0,
                tail_warning = g_tail >= GTAIL_TOL | g_tailmass >= TAILMASS_TOL)]
N_FLAT <- sum(grepl("^flat", names(SETTINGS)))
cat("\nNumerically acceptable flat-taper settings per product (identity residual below", RESID_TOL, "and no ridge; of", N_FLAT, "):\n")
print(diag_set[grepl("^flat", setting), .(n_ok = sum(numerically_ok), tail_warnings = sum(tail_warning)), by = product])
cat("\nCheck 2 and settings diagnostics (bench_dev = max |B_L - benchmark|, 0 expected for flat tapers;",
    "identity_resid = max |B_L beta - (interior + folds)|; g_tail = |g| at |m| = H):\n")
print(diag_set[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
if (any(diag_set[grepl("^flat", setting) & !regularised, bench_dev] > 1e-10)) stop("Flat-taper B_L differs from the benchmark; stopping")
cat("Regularised (ridge added, so B_L departs from the benchmark):", diag_set[regularised == TRUE, .N],
    "; not numerically acceptable:", diag_set[numerically_ok == FALSE, .N],
    "; tail warnings (diagnostic only):", diag_set[tail_warning == TRUE, .N], "of", nrow(diag_set), "\n")
fwrite(outer_d, file.path(OUT_DIR, "outer_band_test.csv"))
fwrite(diag_set, file.path(OUT_DIR, "settings_diagnostics.csv"))
fwrite(res, file.path(OUT_DIR, "decomposition_by_setting.csv"))
fwrite(gs, file.path(OUT_DIR, "interior_g.csv"))

w <- dcast(res, product + curve + quantity ~ setting, value.var = "value")
cat("\n== Lag 0 and lag 1 errors and their parts, by setting (interior + fold_start + fold_end = total within each setting) ==\n")
for (cv in c("peak3", "decay")) {
  cat("\n--", cv, "--\n")
  print(w[curve == cv & grepl("^lag", quantity)][order(product, quantity)][, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)])
}
cat("\n== Cumulative ratio and its parts (primary setting) ==\n")
print(dcast(res[setting == PRIMARY_SET & grepl("^cum", quantity)], product + curve ~ quantity, value.var = "value")[,
  lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)])
cat("\n== Prediction-weight diagnostics A-[0,1] and A-[1,1] (same for all curves; primary setting) ==\n")
print(res[setting == PRIMARY_SET & curve == "peak3" & quantity %in% c("A01", "A11"), .(product, quantity, value = round(value, 4))])
spread <- res[, .(min = min(value), max = max(value), range = max(value) - min(value)), by = .(product, curve, quantity)]
fwrite(spread, file.path(OUT_DIR, "sensitivity_range.csv"))
## Truncation sensitivity of each part (revised rule): horizon test across the flat settings, and
## outer-band test (largest change over the flat settings). Totals do not depend on g and are excluded.
ok_set <- diag_set[grepl("^flat", setting) & numerically_ok, .(setting, product)]
PARTS <- grep("_(interior|fold_start|fold_end|interior_window)$", QTY, value = TRUE)
rf <- merge(res[ok_set, on = .(setting, product)][quantity %in% PARTS], outer_d, by = c("setting", "product", "curve", "quantity"))
stab <- rf[, {
  ref <- value[setting == PRIMARY_SET]; ref <- if (length(ref)) ref else median(value)
  h_abs <- max(value) - min(value); o_abs <- max(abs(outer_delta))
  .(n_settings = .N, primary = ref, min = min(value), max = max(value),
    horizon_abs = h_abs, horizon_rel = h_abs / abs(ref), outer_abs = o_abs, outer_rel = o_abs / abs(ref),
    same_sign = all(value > 0) || all(value < 0))
}, by = .(product, curve, quantity)]
stab[, `:=`(horizon_ok = horizon_abs < MAT_ABS | horizon_rel < MAT_REL,
            outer_ok   = outer_abs   < MAT_ABS | outer_rel   < MAT_REL)]
stab[, insensitive := n_settings == N_FLAT & horizon_ok & outer_ok]
fwrite(stab, file.path(OUT_DIR, "truncation_sensitivity.csv"))
cat("\n== Truncation sensitivity of each part (revised rule; immaterial = absolute change <", MAT_ABS, "or relative change <", MAT_REL, ")",
    "\n   horizon = range over the", N_FLAT, "flat settings (lags 150 to 700); outer = largest change from removing g at |m| > 0.8 H ==\n")
print(stab[curve %in% c("peak3", "decay")][, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
cat("\nParts judged insensitive to truncation:", stab[insensitive == TRUE, .N], "of", nrow(stab),
    "; for lag 0 and lag 1 parts:", stab[insensitive == TRUE & grepl("^lag", quantity), .N], "of", stab[grepl("^lag", quantity), .N], "\n")
cat("Not insensitive:\n"); print(stab[insensitive == FALSE, .(product, curve, quantity, primary = signif(primary, 3),
  horizon_abs = signif(horizon_abs, 3), outer_abs = signif(outer_abs, 3))])

## ---- 6. Cluster bootstrap, primary setting ------------------------------------
if (BOOT_R > 0) {
  set.seed(SEED); setP <- SETTINGS[[PRIMARY_SET]]
  ridge0 <- setNames(diag_set[setting == PRIMARY_SET, ridge], diag_set[setting == PRIMARY_SET, product])
  BT <- array(NA_real_, c(nP, length(REF), length(QTY), BOOT_R), dimnames = list(PRODUCTS, names(REF), QTY, NULL))
  t0 <- Sys.time()
  for (r in seq_len(BOOT_R)) {
    k <- tabulate(sample.int(nCl, nCl, replace = TRUE), nCl); m <- k[clus]
    for (ip in seq_len(nP)) {
      F <- mk_funs(pool_cov(ip, m), setP); gi <- interior_g(F, setP$H, ridge = ridge0[[PRODUCTS[ip]]])
      if (is.null(gi)) next
      dc <- decomp_all(add_ridge(F, gi$ridge), gi$g, setP$H)
      for (ci in seq_along(REF)) BT[ip, ci, , r] <- dc$curves[[ci]]$q[QTY]
    }
    if (r %% 50 == 0) cat(sprintf("  bootstrap %d of %d, %.1f min\n", r, BOOT_R, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  n_ok <- sapply(PRODUCTS, function(p) sum(!is.na(BT[p, 1, 1, ])))
  cat("\nSuccessful bootstrap replicates by product:", paste(PRODUCTS, n_ok, sep = " ", collapse = "; "), "of", BOOT_R, "\n")
  ci_tab <- res[setting == PRIMARY_SET, .(product, curve, quantity, estimate = value)]
  ci_tab[, `:=`(lo = mapply(function(p, cv, q) qlo(BT[p, cv, q, ]), product, curve, quantity),
                hi = mapply(function(p, cv, q) qhi(BT[p, cv, q, ]), product, curve, quantity),
                failed = mapply(function(p, cv, q) sum(is.na(BT[p, cv, q, ])), product, curve, quantity))]
  ci_tab[failed > (1 - MIN_BOOT_OK) * BOOT_R, `:=`(lo = NA_real_, hi = NA_real_)]   # too many failures: no interval
  fwrite(ci_tab, file.path(OUT_DIR, "primary_intervals.csv"))
  cat("\n== Primary setting (", PRIMARY_SET, "): estimate [95% cluster bootstrap] ==\n")
  ci_tab[, txt := sprintf("%.4f [%.4f, %.4f]", estimate, lo, hi)]
  for (cv in c("peak3", "decay"))
    print(dcast(ci_tab[curve == cv & grepl("^lag", quantity)], quantity ~ product, value.var = "txt"))
  cat("Intervals withheld (fewer than", MIN_BOOT_OK * 100, "% successful replicates):", ci_tab[is.na(lo), uniqueN(product)], "products\n")
}

## ---- 6b. Bootstrap failure diagnostics (optional: set DIAG_SET <- TRUE before source()) ----
## Reproduces the cluster draws of section 6 exactly (same seed, same sampling calls) and, for each
## draw and product, records why the long-window Sigma_W is or is not positive definite:
##   min_eig_long / rel_min_eig_long : smallest eigenvalue (absolute, and relative to the largest) of the
##       tapered long-window Sigma_W actually used. Failure <=> min_eig_long <= 0 (no ridge in the bootstrap).
##       A relative value near -1e-15 would be rounding; values far from 0 mean the estimates themselves fail.
##   min_eig_short : smallest eigenvalue of the 43 x 43 window Sigma_W (lags 0..42, untouched by the taper)
##   min_eig_untapered_H : same for the UNtapered pooled sequence to lag H. If this is also negative, the
##       pooled estimates are not a valid covariance sequence; if not, the taper causes the failure.
##   spec_min, spec_min_period : the minimum over frequency of the spectral density implied by the tapered
##       sequence, and the period (days) where it occurs; spec_0 is its value at frequency 0.
## Then a leave-one-cluster-out run (13 fits, deterministic) shows which clusters drive the fragility.
if (exists("DIAG_SET") && isTRUE(DIAG_SET)) {
  setP <- SETTINGS[[PRIMARY_SET]]; Lb <- WIN_MULT * setP$H; hh <- 0:Lb
  om <- seq(0, base::pi, length.out = 1025); Cmat <- cos(outer(om, hh)); wts <- c(1, rep(2, Lb))
  diag_one <- function(pc) {
    Ft <- mk_funs(pc, setP); Fu <- mk_funs(pc, NULL)
    ev <- eigen(toeplitz(Ft$gw(hh)), symmetric = TRUE, only.values = TRUE)$values
    es <- eigen(toeplitz(Fu$gw(0:L)), symmetric = TRUE, only.values = TRUE)$values
    eu <- eigen(toeplitz(Fu$gw(0:setP$H)), symmetric = TRUE, only.values = TRUE)$values
    S  <- as.numeric(Cmat %*% (wts * Ft$gw(hh))); i <- which.min(S)
    c(min_eig_long = min(ev), rel_min_eig_long = min(ev) / max(ev), n_neg_eig_long = sum(ev <= 0),
      min_eig_short = min(es), min_eig_untapered_H = min(eu),
      spec_min = S[i], spec_min_period = if (om[i] > 0) 2 * base::pi / om[i] else Inf, spec_0 = S[1])
  }
  big <- which.max(tabulate(clus))                         # the 25-site cluster
  cat("\n== Bootstrap failure diagnostics (", PRIMARY_SET, ") ==\n")
  orig <- rbindlist(lapply(seq_len(nP), function(ip) data.table(product = PRODUCTS[ip], t(diag_one(PC[[ip]])))))
  cat("Original pooled covariances:\n"); print(orig[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
  R_D <- if (BOOT_R > 0) BOOT_R else 300
  set.seed(SEED)
  dg <- rbindlist(lapply(seq_len(R_D), function(r) {
    k <- tabulate(sample.int(nCl, nCl, replace = TRUE), nCl); m <- k[clus]
    rbindlist(lapply(seq_len(nP), function(ip) data.table(r = r, product = PRODUCTS[ip], t(diag_one(pool_cov(ip, m))),
      big_cluster_mult = k[big],
      pairs_ratio_250 = sum(m * NW[, ip, 251], na.rm = TRUE) / sum(m * NW[, ip, 1], na.rm = TRUE))))
  }))
  dg[, fails := min_eig_long <= 0]
  fwrite(dg, file.path(OUT_DIR, "bootstrap_failure_diagnostics.csv"))
  cat("\nPer product, over", R_D, "cluster draws:\n")
  print(dg[, .(fail_rate = mean(fails),
               rel_min_eig_failed_median = signif(median(rel_min_eig_long[fails]), 3),
               short_window_nonPD = sum(min_eig_short <= 0),
               untapered_nonPD_when_failed = sum(min_eig_untapered_H[fails] <= 0),
               neg_eigs_when_failed_median = median(n_neg_eig_long[fails]),
               spec_min_period_failed_median = signif(median(spec_min_period[fails]), 3),
               spec0_negative = sum(spec_0 <= 0)), by = product])
  cat("\nFailure rate by multiplicity of the largest cluster (", sum(clus == big), "sites) in the draw:\n")
  print(dcast(dg[, .(fail_rate = round(mean(fails), 2), n = .N), by = .(product, mult = pmin(big_cluster_mult, 3))],
              mult ~ product, value.var = "fail_rate"))
  cat("\nFailure rate by tercile of the pair ratio (lag 250 / lag 0; lower = more short-record weight at long lags):\n")
  dg[, ratio_tercile := cut(pairs_ratio_250, quantile(pairs_ratio_250, c(0, 1/3, 2/3, 1)), include.lowest = TRUE, labels = c("low", "mid", "high")), by = product]
  print(dcast(dg[, .(fail_rate = round(mean(fails), 2)), by = .(product, ratio_tercile)], ratio_tercile ~ product, value.var = "fail_rate"))

  ## Leave one cluster out
  loo <- rbindlist(lapply(seq_len(nCl), function(cl) {
    m <- as.numeric(clus != cl)
    rbindlist(lapply(seq_len(nP), function(ip) {
      pc <- pool_cov(ip, m); d <- diag_one(pc); F <- mk_funs(pc, setP)
      gi <- tryCatch(interior_g(F, setP$H, ridge = 0), error = function(e) NULL)
      q <- if (!is.null(gi)) { dc <- decomp_all(F, gi$g, setP$H)
        c(peak3_lag0_interior = dc$curves$peak3$q[["lag0_interior"]], peak3_lag0_fold = dc$curves$peak3$q[["lag0_fold_start"]],
          decay_lag1_interior = dc$curves$decay$q[["lag1_interior"]], decay_lag1_fold = dc$curves$decay$q[["lag1_fold_start"]])
      } else c(peak3_lag0_interior = NA_real_, peak3_lag0_fold = NA_real_, decay_lag1_interior = NA_real_, decay_lag1_fold = NA_real_)
      data.table(cluster_removed = cl, sites_removed = sum(clus == cl), product = PRODUCTS[ip], t(d), t(q))
    }))
  }))
  fwrite(loo, file.path(OUT_DIR, "leave_one_cluster_out.csv"))
  cat("\nLeave one cluster out (smallest relative eigenvalue of the long-window Sigma_W, and the main parts; NA = not positive definite):\n")
  print(loo[, .(cluster_removed, sites_removed, product, rel_min_eig_long = signif(rel_min_eig_long, 3),
                peak3_lag0_interior = round(peak3_lag0_interior, 4), peak3_lag0_fold = round(peak3_lag0_fold, 4),
                decay_lag1_interior = round(decay_lag1_interior, 4), decay_lag1_fold = round(decay_lag1_fold, 4))][order(product, cluster_removed)])
}

## ---- 7. Figures --------------------------------------------------------------
theme_set(theme_bw(base_size = 10))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
g1 <- gs[abs(m) <= 15]; plab(g1)
pE1 <- ggplot(g1, aes(m, g, colour = setting)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line() + geom_point(size = 0.8) +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = "Displacement m = estimated lag - true lag", y = "g(m)", colour = "Setting",
       title = "Empirical interior filter g by product and covariance setting")
ggsave(file.path(FIG_DIR, "figE1_interior_g.png"), pE1, width = 11, height = 4, dpi = 200)

e2 <- res[setting == PRIMARY_SET & grepl("^lag[01]_(interior|fold_start|fold_end)$", quantity)]
e2[, lag := sub("_.*", "", quantity)][, part := factor(sub("^lag[01]_", "", quantity), levels = c("interior", "fold_start", "fold_end"))]
tot <- res[setting == PRIMARY_SET & quantity %in% c("lag0_total", "lag1_total")][, lag := sub("_.*", "", quantity)]
plab(e2); plab(tot); e2[, curve := factor(curve, levels = names(REF))]; tot[, curve := factor(curve, levels = names(REF))]
pE2 <- ggplot(e2, aes(plab, value, fill = part)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_col(position = "stack", width = 0.6) + geom_point(data = tot, aes(plab, value), inherit.aes = FALSE, shape = 18, size = 2.5) +
  facet_grid(lag ~ curve, scales = "free_y") +
  scale_fill_manual(values = c(interior = "darkorange3", fold_start = "firebrick", fold_end = "grey50"), name = NULL) +
  labs(x = NULL, y = "Estimated minus true coefficient",
       title = paste0("Lag 0 and lag 1 errors split into interior and fold parts (", PRIMARY_SET, "; diamond = total)")) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figE2_lag01_parts.png"), pE2, width = 11, height = 6, dpi = 200)

e3 <- res[grepl("^lag[01]_(interior|fold_start|fold_end|total)$", quantity) & curve %in% c("peak3", "decay")]; plab(e3)
pE3 <- ggplot(e3, aes(setting, value, colour = plab, group = plab)) + geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point() + facet_grid(quantity ~ curve, scales = "free_y") +
  labs(x = "Covariance setting", y = NULL, colour = NULL, title = "Sensitivity of each part to the covariance setting") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG_DIR, "figE3_sensitivity.png"), pE3, width = 9, height = 11, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
