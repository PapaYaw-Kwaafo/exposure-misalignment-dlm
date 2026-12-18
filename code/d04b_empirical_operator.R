## =====================================================================
## d04b_empirical_operator.R
## Empirical stage, step 4b.
## Empirical distributed lag bias operator, estimated directly from the data
## without the classical/Berkson decomposition:
##     B_L = Sigma_W^{-1} Sigma_WX,   L = 42,
##     (Sigma_W)_ij  = Cov(W_{t-i}, W_{t-j}) = gamma_W(|i - j|)
##     (Sigma_WX)_ij = Cov(W_{t-i}, X_{t-j}) = gamma_XW(j - i),
##     gamma_XW(h)   = Cov(X_t, W_{t+h})   (same convention as d04)
## Working assumption: the logger X is the true exposure and the response is
## linear in its lag history, Y_t = sum_j beta_j X_{t-j} + e_t. Regressing Y on
## the product lags 0..L then estimates B beta. Column j of B shows where a true
## effect at lag j is placed when the product replaces the logger.
## Sigma_W comes from each product's full record (primary) or from the paired
## days only (sensitivity); Sigma_WX always from paired days. Anomalies are
## computed exactly as in d04 (harmonics fitted on each full series).
## Inputs:  processed/products_wa_daily.csv (d03, d03c)
##          output/d04_error/paired_primary.csv (d04, primary specification)
## Outputs: output/d04b_operator/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PROD_CSV    <- file.path(PROJECT_DIR, "processed", "products_wa_daily.csv")
PAIRED_CSV  <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d04b_operator")
FIG_DIR     <- file.path(OUT_DIR, "figures")

YEARS       <- 2003:2025     # as d04
MIN_PAIRS   <- 180           # as d04
MIN_LAG_N   <- 50            # as d04: minimum pairs for one lag covariance
MIN_SEASON  <- 365           # as d04
L           <- 42            # lag window, lags 0..L
COND_MAX    <- 1e6           # ridge added only if cond(Sigma_W) exceeds this
SIGW_SOURCES <- c("full", "paired")   # first is primary
PRODUCTS    <- c("oisst", "coraltemp", "mur")
PROD_LABEL  <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")
PLOT_LAGS   <- 25            # lags shown in the curve figures

## Reference true lag curves on lags 0..L, each normalised to sum to one
jj  <- 0:L
nrm <- function(b) b / sum(b)
REF <- list(
  spike3  = nrm(as.numeric(jj == 3)),                 # whole effect at lag 3
  peak3   = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))),      # short peaked effect around lag 3
  decay   = nrm(0.8^jj),                              # immediate effect decaying with lag
  delay10 = nrm(exp(-(jj - 10)^2 / (2 * 3^2))))       # delayed, broader effect around lag 10

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d04b_log.txt"), split = TRUE)

## ---- 1. Functions ------------------------------------------------------------
deseason <- function(y, date) {                     # identical to d04
  w <- 2 * pi * as.numeric(format(date, "%j")) / 365.25
  as.numeric(resid(lm(y ~ sin(w) + cos(w) + sin(2 * w) + cos(2 * w))))
}
lag_cov <- function(a, b, idx, h) {                 # identical to d04: Cov(a_t, b_{t+h})
  n <- max(idx); A <- B <- rep(NA_real_, n); A[idx] <- a; B[idx] <- b
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v)
  if (sum(ok) < MIN_LAG_N) return(c(NA_real_, sum(ok)))
  c(mean((u[ok] - mean(u[ok])) * (v[ok] - mean(v[ok]))), sum(ok))
}
## Operator from gamma_W(0..Lw) and gamma_XW(-Lw..Lw); ridge only if ill conditioned
build_B <- function(gw, gxw, transpose_cross = FALSE) {
  Lw  <- length(gw) - 1
  Sw  <- toeplitz(gw)
  hij <- outer(0:Lw, 0:Lw, function(i, j) j - i)   # (Sigma_WX)_ij = gamma_XW(j - i)
  if (transpose_cross) hij <- -hij                  # used only in the self-check
  Swx <- matrix(gxw[hij + Lw + 1], Lw + 1)
  ev  <- eigen(Sw, symmetric = TRUE, only.values = TRUE)$values
  mn  <- min(ev); mx <- max(ev)
  ridge <- if (mn > 0 && mx / mn <= COND_MAX) 0 else (mx - COND_MAX * mn) / (COND_MAX - 1)
  list(B = solve(Sw + ridge * diag(Lw + 1), Swx), min_eig = mn,
       cond = if (mn > 0) mx / mn else Inf, cond_used = (mx + ridge) / (mn + ridge), ridge = ridge)
}
## Distortion of one normalised true curve beta by B
curve_metrics <- function(B, beta) {
  b <- as.numeric(B %*% beta); i <- seq_along(beta) - 1; s <- sum(b)
  data.table(
    cum_ratio      = s / sum(beta),                                   # sum(B beta) / sum(beta)
    peak_true      = i[which.max(beta)], peak_est = i[which.max(b)],
    peak_shift     = i[which.max(b)] - i[which.max(beta)],
    centroid_shift = sum(i * abs(b)) / sum(abs(b)) - sum(i * beta) / sum(beta),
    overlap        = sum(pmin(beta, pmax(b, 0))) / sum(beta),          # true curve reproduced at its own lags
    shape_tv       = if (abs(s) > 1e-6) 0.5 * sum(abs(b / s - beta / sum(beta))) else NA_real_,  # shape error after rescaling
    neg_share      = sum(pmax(-b, 0)) / sum(abs(b)))                  # share of estimated mass with reversed sign
}

## ---- 2. Self-check of the construction ---------------------------------------
## (a) Exact: under the mixed model (W = Z + U, X = Z + V) build_B must equal
##     solve(Sigma_Z + Sigma_U, Sigma_Z), the Stage A operator.
## (b) Orientation: simulate a product that lags the point by one day,
##     W_t = Z_{t-1} + U_t, fit Y on the W lags by least squares, and check that
##     B beta from build_B matches the fitted coefficients, while the transposed
##     construction does not.
ar_g <- function(h, phi, s2) s2 * phi^abs(h)
Lc <- 10; hh <- 0:Lc
Bexact <- build_B(ar_g(hh, 0.9, 1) + ar_g(hh, 0.5, 0.6), ar_g(-Lc:Lc, 0.9, 1))$B
Bstage <- solve(toeplitz(ar_g(hh, 0.9, 1)) + toeplitz(ar_g(hh, 0.5, 0.6)), toeplitz(ar_g(hh, 0.9, 1)))
err_a  <- max(abs(Bexact - Bstage))

set.seed(20261102)
n  <- 2e5; phz <- 0.9; phu <- 0.5; su <- 0.6
z  <- as.numeric(stats::filter(rnorm(n), phz, method = "recursive"))
u  <- as.numeric(stats::filter(rnorm(n, sd = su), phu, method = "recursive"))
x  <- z + rnorm(n, sd = 0.5)
w  <- c(NA, z[-n]) + u
bt <- nrm(exp(-(hh - 4)^2 / 2))
Xl <- embed(x, Lc + 1); Wl <- embed(w, Lc + 1)              # columns are lags 0..Lc
y  <- as.numeric(Xl %*% bt) + rnorm(nrow(Xl))
ok <- complete.cases(Wl)
fit <- unname(coef(lm(y[ok] ~ Wl[ok, ]))[-1])
gz  <- function(h) ar_g(h, phz, 1 / (1 - phz^2))
gw_sim  <- gz(hh) + ar_g(hh, phu, su^2 / (1 - phu^2))
gxw_sim <- gz((-Lc:Lc) - 1)                                 # Cov(X_t, W_{t+h}) = gamma_Z(h - 1)
pred_ok <- as.numeric(build_B(gw_sim, gxw_sim)$B %*% bt)
pred_tr <- as.numeric(build_B(gw_sim, gxw_sim, transpose_cross = TRUE)$B %*% bt)
err_b <- max(abs(fit - pred_ok)); err_t <- max(abs(fit - pred_tr))
cat("Self-check (a) exact match to the Stage A operator, max error:", signif(err_a, 3), "\n")
cat("Self-check (b) orientation, product lagging the point by one day:\n")
print(data.table(lag = hh, true = round(bt, 3), ols_fit = round(fit, 3),
                 B_beta = round(pred_ok, 3), transposed = round(pred_tr, 3)))
cat("max |fit - B beta| =", signif(err_b, 3), "; max |fit - transposed| =", signif(err_t, 3), "\n")
if (err_a > 1e-10 || err_b > 0.05 || err_b > 0.5 * err_t) stop("Self-check failed; stopping")

## ---- 3. Data -----------------------------------------------------------------
pr <- fread(PROD_CSV)[product %in% PRODUCTS]
pr[, date := as.Date(date)]
pr <- pr[as.integer(format(date, "%Y")) %in% c(min(YEARS) - 1, YEARS, max(YEARS) + 1)]
if (nrow(pr[, .N, by = .(subsite_id, product, date)][N > 1])) stop("Duplicated subsite-product-date rows in ", PROD_CSV)
pa <- pr[!is.na(sst)][, n_ser := .N, by = .(subsite_id, product)][n_ser >= MIN_SEASON]
pa[, wa := deseason(sst, date), by = .(subsite_id, product)]
pa <- pa[as.integer(format(date, "%Y")) %in% YEARS]
setkey(pa, subsite_id, product)

pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
setkey(pp, subsite_id, product)
chk_w <- merge(pp[, .(subsite_id, product, date, wa)], pa[, .(subsite_id, product, date, wa_full = wa)],
               by = c("subsite_id", "product", "date"))
cat("\nConsistency of product anomalies with d04, max |difference|:", signif(max(abs(chk_w$wa - chk_w$wa_full)), 3), "\n")
if (max(abs(chk_w$wa - chk_w$wa_full)) > 1e-8) stop("Product anomalies differ from d04; rerun d04 first")

grp    <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
common <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
cat("Common sample: subsites with all", length(PRODUCTS), "products and >=", MIN_PAIRS, "pairs:", length(common), "\n")

## ---- 4. Site-level operators -------------------------------------------------
diag_rows <- list(); curve_rows <- list(); curve_long <- list(); B_long <- list(); cs_long <- list()
for (s in common) for (p in PRODUCTS) {
  d   <- pp[.(s, p)]; idx <- as.integer(d$date - min(d$date)) + 1L
  gxw <- vapply(-L:L, function(h) lag_cov(d$xa, d$wa, idx, h)[1], 0)
  f   <- pa[.(s, p), nomatch = NULL]
  if (nrow(f) < MIN_SEASON) f <- pa[0]
  idf <- if (nrow(f)) as.integer(f$date - min(f$date)) + 1L else integer(0)
  gws <- list(full   = if (nrow(f)) vapply(0:L, function(h) lag_cov(f$wa, f$wa, idf, h)[1], 0) else rep(NA_real_, L + 1),
              paired = vapply(0:L, function(h) lag_cov(d$wa, d$wa, idx, h)[1], 0))
  for (src in SIGW_SOURCES) {
    gw  <- gws[[src]]
    key <- data.table(sigw = src, subsite_id = s, product = p)
    if (anyNA(gw) || anyNA(gxw)) {
      diag_rows[[length(diag_rows) + 1]] <- cbind(key, status = "lag covariance missing", n_pairs = nrow(d), n_full = nrow(f))
      next
    }
    bb <- build_B(gw, gxw); B <- bb$B
    cst <- sum(diag(B)) / (L + 1)                             # best scalar multiple of I (Frobenius)
    cs  <- colSums(B)                                         # cumulative ratio for an effect at lag j
    diag_rows[[length(diag_rows) + 1]] <- cbind(key, status = "ok", n_pairs = nrow(d), n_full = nrow(f),
      lambda0 = gxw[L + 1] / gw[1], min_eig = bb$min_eig, cond = bb$cond, ridge = bb$ridge, cond_used = bb$cond_used,
      scalar_c = cst, scalar_rel_dev = norm(B - cst * diag(L + 1), "F") / norm(B, "F"),
      diag_mean = mean(diag(B)), colsum_0 = cs[1], colsum_mid = cs[L / 2 + 1], colsum_L = cs[L + 1],
      colsum_min = min(cs), colsum_max = max(cs))
    for (nm in names(REF)) {
      curve_rows[[length(curve_rows) + 1]] <- cbind(key, curve = nm, curve_metrics(B, REF[[nm]]))
      if (src == SIGW_SOURCES[1])
        curve_long[[length(curve_long) + 1]] <- cbind(key, curve = nm, lag = jj, true = REF[[nm]],
                                                      est = as.numeric(B %*% REF[[nm]]))
    }
    if (src == SIGW_SOURCES[1]) {
      B_long[[length(B_long) + 1]]   <- cbind(key, i = rep(jj, L + 1), j = rep(jj, each = L + 1), b = as.numeric(B))
      cs_long[[length(cs_long) + 1]] <- cbind(key, j = jj, colsum = cs, diag = diag(B))
    }
  }
}
dg <- rbindlist(diag_rows, fill = TRUE); cm <- rbindlist(curve_rows)
cl <- rbindlist(curve_long); Bl <- rbindlist(B_long); csl <- rbindlist(cs_long)
dg[, product := factor(product, levels = PRODUCTS)]; cm[, product := factor(product, levels = PRODUCTS)]
cl[, product := factor(product, levels = PRODUCTS)]; Bl[, product := factor(product, levels = PRODUCTS)]
csl[, product := factor(product, levels = PRODUCTS)]
fwrite(dg,  file.path(OUT_DIR, "operator_diagnostics.csv"))
fwrite(cm,  file.path(OUT_DIR, "curve_metrics.csv"))
fwrite(cl,  file.path(OUT_DIR, "curves_primary.csv"))
fwrite(Bl,  file.path(OUT_DIR, "B_primary_long.csv"))
fwrite(csl, file.path(OUT_DIR, "colsums_primary.csv"))

## ---- 5. Summaries (site-level first, then across sites) ----------------------
q <- function(x) sprintf("%.3f [%.3f, %.3f]", median(x, na.rm = TRUE),
                         quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
cat("\n== Operator diagnostics: median [IQR] across sites ==\n")
dsum <- dg[status == "ok", .(sites = .N, cond = q(cond), ridge_used = sum(ridge > 0),
                             lambda0 = q(lambda0), scalar_c = q(scalar_c), scalar_rel_dev = q(scalar_rel_dev),
                             colsum_0 = q(colsum_0), colsum_mid = q(colsum_mid), colsum_L = q(colsum_L)),
           by = .(sigw, product)][order(sigw, product)]
print(t(dsum), quote = FALSE)
cat("Site-products without an operator (missing lag covariances):", dg[status != "ok", .N], "\n")
fwrite(dsum, file.path(OUT_DIR, "summary_diagnostics.csv"))

cat("\n== Reference curves: median [IQR] across sites ==\n")
csum <- cm[, .(sites = .N, cum_ratio = q(cum_ratio), peak_shift = q(peak_shift),
               peak_moved = sum(peak_shift != 0), centroid_shift = q(centroid_shift),
               overlap = q(overlap), shape_tv = q(shape_tv), neg_share = q(neg_share)),
           by = .(sigw, curve, product)][order(sigw, curve, product)]
for (src in SIGW_SOURCES) { cat("\n-- Sigma_W from", src, "--\n"); print(csum[sigw == src], quote = FALSE) }
fwrite(csum, file.path(OUT_DIR, "summary_curves.csv"))

## ---- 6. Figures (primary: Sigma_W from the full record) ----------------------
theme_set(theme_bw(base_size = 10))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]

## B1: median operator, and its between-site IQR
Bm <- Bl[, .(med = median(b), iqr = IQR(b)), by = .(product, i, j)]; plab(Bm)
pB1 <- ggplot(Bm, aes(j, i, fill = med)) + geom_raster() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "median") +
  scale_y_reverse() + coord_equal() + facet_wrap(~ plab, nrow = 1) +
  labs(x = "True lag j", y = "Estimated lag i",
       title = "Empirical lag operator B = Sigma_W^-1 Sigma_WX: median over sites (column j = fate of an effect at lag j)")
ggsave(file.path(FIG_DIR, "figB1_operator_median.png"), pB1, width = 12, height = 4.5, dpi = 200)
pB1b <- ggplot(Bm, aes(j, i, fill = iqr)) + geom_raster() +
  scale_fill_viridis_c(name = "IQR") + scale_y_reverse() + coord_equal() + facet_wrap(~ plab, nrow = 1) +
  labs(x = "True lag j", y = "Estimated lag i", title = "Between-site variation of B: interquartile range")
ggsave(file.path(FIG_DIR, "figB1b_operator_iqr.png"), pB1b, width = 12, height = 4.5, dpi = 200)

## B2: reference curves, true against estimated (median and IQR over sites)
cs2 <- cl[lag <= PLOT_LAGS, .(med = median(est), lo = quantile(est, 0.25), hi = quantile(est, 0.75),
                               true = true[1]), by = .(product, curve, lag)]; plab(cs2)
cs2[, curve := factor(curve, levels = names(REF))]
pB2 <- ggplot(cs2, aes(lag)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "steelblue", alpha = 0.3) +
  geom_line(aes(y = med), colour = "steelblue4") +
  geom_line(aes(y = true), linetype = "dashed") +
  facet_grid(curve ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient",
       title = "True lag curve (dashed) and expected estimate with the product as exposure (median, IQR over sites)")
ggsave(file.path(FIG_DIR, "figB2_reference_curves.png"), pB2, width = 11, height = 8, dpi = 200)

## B3: site-level distortion metrics
cmm <- melt(cm[sigw == SIGW_SOURCES[1]], id.vars = c("sigw", "subsite_id", "product", "curve"),
            measure.vars = c("cum_ratio", "peak_shift", "centroid_shift", "shape_tv"))
plab(cmm); cmm[, curve := factor(curve, levels = names(REF))]
pB3 <- ggplot(cmm, aes(plab, value)) + geom_boxplot(outlier.size = 0.6) +
  facet_grid(variable ~ curve, scales = "free_y") +
  labs(x = NULL, y = NULL, title = "Site-level distortion of each reference curve") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(FIG_DIR, "figB3_curve_metrics.png"), pB3, width = 11, height = 8, dpi = 200)

## B4: column sums by true lag (empirical analogue of the Stage A column sums)
c4 <- csl[, .(med = median(colsum), lo = quantile(colsum, 0.25), hi = quantile(colsum, 0.75)), by = .(product, j)]; plab(c4)
pB4 <- ggplot(c4, aes(j, med, colour = plab, fill = plab)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_line() +
  labs(x = "True lag j", y = "Column sum of B", colour = NULL, fill = NULL,
       title = "Cumulative ratio for a unit effect at lag j (median, IQR over sites)")
ggsave(file.path(FIG_DIR, "figB4_column_sums.png"), pB4, width = 8, height = 4.5, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
