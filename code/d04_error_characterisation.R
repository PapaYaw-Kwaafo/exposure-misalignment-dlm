## =====================================================================
## d04_error_characterisation.R
## Empirical stage, step 4.
## Empirical characterisation of exposure error: logger point temperature X
## against gridded product W (OISST 25 km, CoralTemp 5 km, MUR 1 km).
## For each subsite x product x variant:
##   - empirical lambda = Cov(X, W) / Var(W) (slope of point on cell, Stage B)
##   - correlation, bias and SD of X - W
##   - autocovariances of X and W, cross-covariance of X and W (lags -H..H)
##   - persistence (AR(1) fit) of X, W and the difference X - W
##   - under the mixed model of v1 (an ASSUMPTION, see notes): implied
##     autocovariances of Z (shared), U (classical) and V (Berkson), their
##     AR(1) coefficients, and the Stage A quantities r(0), theta, D_L
## All covariances are computed on deseasonalised anomalies (annual and
## semiannual harmonics removed per subsite and series).
## Sensitivity analyses vary one factor at a time from the primary
## specification: value series, depth rule, QC, date shift, day sample.
## Inputs:  processed/aims_wa_daily.csv (d02), processed/products_wa_daily.csv,
##          processed/product_cells.csv (d03, d03c)
## Outputs: output/d04_error/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
LOGGER_CSV  <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")
PROD_CSV    <- file.path(PROJECT_DIR, "processed", "products_wa_daily.csv")
CELLS_CSV   <- file.path(PROJECT_DIR, "processed", "product_cells.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d04_error")
FIG_DIR     <- file.path(OUT_DIR, "figures")

MAX_DEPTH   <- 10            # metres; shallowest logger at or above this depth
YEARS       <- 2003:2025     # period shared by all three products
MIN_PAIRS   <- 180           # minimum paired days for a subsite x product x variant
MIN_LAG_N   <- 50            # minimum pairs for an individual lag covariance
MIN_SEASON  <- 365           # minimum days in a series to fit its seasonal harmonics
H_MAX       <- 30            # lags for auto and cross covariances
H_FIT       <- 10            # lags used in the AR(1) fits
L_STAGEA    <- 42            # lag window for the Stage A quantities (as v1)
PRODUCTS    <- c("oisst", "coraltemp", "mur")
PROD_LABEL  <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")

## Primary specification and one-at-a-time sensitivity variants
VARIANTS <- rbind(
  data.frame(variant = "primary",        value = "night_ok", depth = "known",         shift = 0,  sample = "common"),
  data.frame(variant = "value_mean_ok",  value = "mean_ok",  depth = "known",         shift = 0,  sample = "common"),
  data.frame(variant = "qc_flag1",       value = "night_f1", depth = "known",         shift = 0,  sample = "common"),
  data.frame(variant = "depth_plus_na",  value = "night_ok", depth = "known_plus_na", shift = 0,  sample = "common"),
  data.frame(variant = "depth_na_only",  value = "night_ok", depth = "na_only",       shift = 0,  sample = "own"),
  data.frame(variant = "shift_minus1",   value = "night_ok", depth = "known",         shift = -1, sample = "common"),
  data.frame(variant = "shift_plus1",    value = "night_ok", depth = "known",         shift = 1,  sample = "common"),
  data.frame(variant = "sample_own",     value = "night_ok", depth = "known",         shift = 0,  sample = "own"))
## shift s: logger value on date t is paired with the product on date t + s

for (p in c("data.table", "ggplot2", "maps"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d04_log.txt"), split = TRUE)

## ---- 1. Data ----------------------------------------------------------------
lg <- fread(LOGGER_CSV)
lg[, date := as.Date(date)]
lg <- lg[as.integer(format(date, "%Y")) %in% YEARS]
pr <- fread(PROD_CSV)[product %in% PRODUCTS]
pr[, date := as.Date(date)]
pr <- pr[as.integer(format(date, "%Y")) %in% c(min(YEARS) - 1, YEARS, max(YEARS) + 1)]  # +-1 yr margin for shifts
dup <- pr[, .N, by = .(subsite_id, product, date)][N > 1]
if (nrow(dup)) stop(nrow(dup), " duplicated subsite-product-date rows in ", PROD_CSV, "; resolve before step 4")
cells <- fread(CELLS_CSV)[product %in% PRODUCTS]
cells[, edge_dist := pmin(pos_x, 1 - pos_x, pos_y, 1 - pos_y)]   # 0 = cell edge, 0.5 = centre
site_meta <- unique(lg[, .(subsite_id, site, lat, lon)], by = "subsite_id")
site_meta[, region := fcase(lat > -19, "North", lat > -24, "Pilbara and Ningaloo",
                            lat > -28, "Gascoyne and Shark Bay", default = "South-west")]
cat("Logger daily rows (", min(YEARS), "to", max(YEARS), "):", nrow(lg), "; product rows:", nrow(pr), "\n")
cat("Deployment-days with missing depth:", lg[is.na(depth), .N], "\n")

## ---- 2. Logger series by depth rule and value column -----------------------
## One value per subsite and date: the shallowest eligible deployment (mean over
## deployments at that same depth). Records which depth was used.
logger_series <- function(value, depth_rule) {
  d <- lg[!is.na(get(value)), .(subsite_id, date, depth, x = get(value))]
  known <- d[!is.na(depth) & depth <= MAX_DEPTH]
  known <- known[, .SD[depth == min(depth), .(x = mean(x), depth = depth[1])], by = .(subsite_id, date)]
  if (depth_rule == "known") return(known[, depth_class := "known"])
  na <- d[is.na(depth), .(x = mean(x), depth = NA_real_), by = .(subsite_id, date)]
  if (depth_rule == "na_only") return(na[, depth_class := "missing"])
  ## known_plus_na: known depth preferred; missing-depth used only where no known value exists
  add <- na[!known, on = .(subsite_id, date)]
  rbind(known[, depth_class := "known"], add[, depth_class := "missing"])
}

## ---- 3. Statistics -----------------------------------------------------------
deseason <- function(y, date) {
  w <- 2 * pi * as.numeric(format(date, "%j")) / 365.25
  as.numeric(resid(lm(y ~ sin(w) + cos(w) + sin(2 * w) + cos(2 * w))))
}
## covariance of a_t and b_{t+h} over all t with both present (gappy daily series)
lag_cov <- function(a, b, idx, h) {
  n <- max(idx); A <- B <- rep(NA_real_, n); A[idx] <- a; B[idx] <- b
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v)
  if (sum(ok) < MIN_LAG_N) return(c(NA_real_, sum(ok)))
  c(mean((u[ok] - mean(u[ok])) * (v[ok] - mean(v[ok]))), sum(ok))
}
## AR(1) coefficient by least squares on the normalised autocovariance, lags 1..H_FIT
fit_ar1 <- function(g) {        # g: autocovariances at lags 0..H
  if (is.na(g[1]) || g[1] <= 0) return(NA_real_)
  r <- g[2:(H_FIT + 1)] / g[1]; h <- seq_len(H_FIT); ok <- !is.na(r)
  if (sum(ok) < 3) return(NA_real_)
  phis <- seq(0, 0.995, by = 0.005)
  phis[which.min(vapply(phis, function(p) sum((r[ok] - p^h[ok])^2), 0))]
}
## Stage A closed form (verified in v2A): r(0), theta, D_L for AR(1) Z and U
stageA <- function(L, phi_z, A, phi_u, C) {
  if (anyNA(c(phi_z, A, phi_u, C)) || A <= 0 || C <= 0 || phi_z >= 1 || phi_u >= 1)
    return(c(r0 = NA, theta = NA, D_L = NA))
  a <- A * (1 - phi_z^2); c <- C * (1 - phi_u^2)
  m0 <- a * (1 + phi_u^2) + c * (1 + phi_z^2); m1 <- -(a * phi_u + c * phi_z)
  rho <- -m1 / m0; theta <- if (rho == 0) 0 else (1 - sqrt(1 - 4 * rho^2)) / (2 * rho)
  VZ <- A * (1 + phi_z) / (1 - phi_z); VW <- VZ + C * (1 + phi_u) / (1 - phi_u)
  if (abs(phi_z - phi_u) < 1e-12) return(c(r0 = VZ / VW, theta = theta, D_L = 0))
  kap <- function(p) p / (p - theta) - p * theta^(L + 1) / (1 - p * theta)
  b <- (1 / VW) * (phi_z / (1 - phi_z) - phi_u / (1 - phi_u)) / (kap(phi_z) - kap(phi_u))
  c(r0 = VZ / VW, theta = theta, D_L = A * b * theta * (1 - phi_z^2) / ((theta - phi_z) * (1 - phi_z * theta)))
}

## Self-check of stageA() against direct solves of the Stage A operator
## (column sums of B = Sigma_W^-1 Sigma_Z), including equal persistence
sig <- function(L, phi, s2) s2 * phi^abs(outer(0:L, 0:L, "-"))
chk <- rbindlist(lapply(list(c(0.9, 1, 0, 1), c(0.3, 1, 0.98, 1), c(0.7, 1, 0.7, 0.5),
                             c(0.5, 2, 0.9, 0.3), c(0.95, 1, 0.5, 4), c(0, 1, 0.9, 1)), function(p) {
  Sz <- sig(L_STAGEA, p[1], p[2]); B <- solve(Sz + sig(L_STAGEA, p[3], p[4]), Sz)
  sA <- stageA(L_STAGEA, p[1], p[2], p[3], p[4]); j <- 0:L_STAGEA
  pred <- sA[["r0"]] + sA[["D_L"]] * (sA[["theta"]]^j + sA[["theta"]]^(L_STAGEA - j))
  data.table(phi_z = p[1], A = p[2], phi_u = p[3], C = p[4], r0 = sA[["r0"]], theta = sA[["theta"]],
             D_L = sA[["D_L"]], sign_ok = sign(round(sA[["D_L"]], 12)) == sign(round(p[3] - p[1], 12)),
             max_err = max(abs(colSums(B) - pred)))
}))
cat("stageA() self-check against direct solves:\n"); print(chk)
if (any(chk$max_err > 1e-9) || !all(chk$sign_ok)) stop("stageA() does not reproduce the Stage A operator; stopping")

pair_stats <- function(dt) {    # dt: date, x, w (one subsite, product, variant)
  dt <- dt[order(date)]                       # xa, wa are anomalies from the full series
  idx <- as.integer(dt$date - min(dt$date)) + 1L
  H <- 0:H_MAX
  gx  <- vapply(H, function(h) lag_cov(dt$xa, dt$xa, idx, h)[1], 0)
  gw  <- vapply(H, function(h) lag_cov(dt$wa, dt$wa, idx, h)[1], 0)
  gxw <- vapply(-H_MAX:H_MAX, function(h) lag_cov(dt$xa, dt$wa, idx, h)[1], 0)   # Cov(X_t, W_{t+h})
  dd  <- dt$xa - dt$wa
  gd  <- vapply(H, function(h) lag_cov(dd, dd, idx, h)[1], 0)
  pos <- gxw[(H_MAX + 1):(2 * H_MAX + 1)]; neg <- rev(gxw[1:(H_MAX + 1)])         # h >= 0 and -h
  gz  <- (pos + neg) / 2                                     # mixed model: Cov(X_t, W_t+h) = gamma_Z(h)
  gu  <- gw - gz; gv <- gx - gz
  lam <- gxw[H_MAX + 1] / gw[1]
  pk  <- (-3:3)[which.max(gxw[(H_MAX + 1 - 3):(H_MAX + 1 + 3)])]
  asym <- max(abs(pos[2:6] - neg[2:6]), na.rm = TRUE) / gz[1]
  ## validity: nonnegative variances and positive semidefinite implied covariance
  ## sequences (Toeplitz over lags 0..H_FIT); otherwise the decomposition is not
  ## interpreted and the AR(1) and Stage A quantities are not reported
  psd <- function(g) { gg <- g[1:(H_FIT + 1)]
    if (anyNA(gg) || gg[1] <= 0) return(FALSE)
    min(eigen(toeplitz(gg), symmetric = TRUE, only.values = TRUE)$values) >= -1e-8 * gg[1] }
  why <- character(0)
  if (is.na(gz[1]) || gz[1] <= 0) why <- c(why, "s2_z <= 0")
  if (is.na(gu[1]) || gu[1] < 0)  why <- c(why, "s2_u < 0")
  if (is.na(gv[1]) || gv[1] < 0)  why <- c(why, "s2_v < 0")
  if (!length(why)) {
    if (!psd(gz)) why <- c(why, "gamma_z not PSD")
    if (gu[1] > 0 && !psd(gu)) why <- c(why, "gamma_u not PSD")
    if (gv[1] > 0 && !psd(gv)) why <- c(why, "gamma_v not PSD")
  }
  valid <- !length(why)
  phi_z <- if (valid) fit_ar1(gz) else NA_real_
  phi_u <- if (valid && gu[1] > 0) fit_ar1(gu) else NA_real_
  phi_v <- if (valid && gv[1] > 0) fit_ar1(gv) else NA_real_
  sA <- if (valid) stageA(L_STAGEA, phi_z, gz[1], phi_u, gu[1]) else c(r0 = NA, theta = NA, D_L = NA)
  list(
    stats = data.table(n_pairs = nrow(dt), years = uniqueN(format(dt$date, "%Y")),
      bias = mean(dt$x - dt$w), sd_diff = sd(dt$x - dt$w),
      corr = cor(dt$xa, dt$wa), lambda = lam,
      var_x = gx[1], var_w = gw[1], cov_xw = gxw[H_MAX + 1],
      phi_x = fit_ar1(gx), phi_w = fit_ar1(gw), phi_diff = fit_ar1(gd),
      xcov_peak_lag = pk, xcov_asym = asym,
      s2_z = gz[1], s2_u = gu[1], s2_v = gv[1], phi_z = phi_z, phi_u = phi_u, phi_v = phi_v,
      decomp_valid = valid, decomp_issue = if (valid) "" else paste(why, collapse = "; "),
      classical_identified = valid && gu[1] > 0,
      r0 = sA[["r0"]], theta = sA[["theta"]], D_L = sA[["D_L"]]),
    acf = data.table(lag = H, g_x = gx, g_w = gw, g_z = gz, g_u = gu, g_v = gv, g_diff = gd),
    xcf = data.table(lag = -H_MAX:H_MAX, g_xw = gxw))
}

## ---- 4. Run all variants ----------------------------------------------------
## Product anomalies: seasonal harmonics fitted on each subsite-product's full
## record within YEARS (all its days, not only paired days)
pr_anom <- pr[!is.na(sst)][, n_ser := .N, by = .(subsite_id, product)][n_ser >= MIN_SEASON]
pr_anom[, `:=`(w = sst, wa = deseason(sst, date)), by = .(subsite_id, product)]
pr_anom <- pr_anom[as.integer(format(date, "%Y")) %in% c(min(YEARS) - 1, YEARS, max(YEARS) + 1)]
res_stats <- list(); res_acf <- list(); res_xcf <- list(); depth_use <- list()
for (vi in seq_len(nrow(VARIANTS))) {
  V <- VARIANTS[vi, ]
  ls <- logger_series(V$value, V$depth)
  depth_use[[V$variant]] <- ls[, .(variant = V$variant, n_days = .N, n_depths = uniqueN(depth),
                                   depth_min = suppressWarnings(min(depth, na.rm = TRUE)),
                                   share_missing_depth = mean(depth_class == "missing")), by = subsite_id]
  ## anomalies are fitted on each FULL series before pairing, so a sensitivity
  ## variant changes only which days are paired, not the seasonal reference
  ls <- ls[!is.na(x)][, n_ser := .N, by = subsite_id][n_ser >= MIN_SEASON][, xa := deseason(x, date), by = subsite_id]
  pw <- pr_anom[, .(subsite_id, product, date = date - V$shift, w, wa)]  # product on t + shift -> date t
  pairs <- merge(ls[, .(subsite_id, date, x, xa)], pw, by = c("subsite_id", "date"))
  pairs <- pairs[!is.na(x) & !is.na(w)]
  if (V$sample == "common") {
    keep <- pairs[, .(np = uniqueN(product)), by = .(subsite_id, date)][np == length(PRODUCTS)]
    pairs <- pairs[keep[, .(subsite_id, date)], on = .(subsite_id, date)]
  }
  if (V$variant == "primary") fwrite(pairs, file.path(OUT_DIR, "paired_primary.csv"))
  grp <- pairs[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
  cat(sprintf("%-15s pairs %8d  subsite-products with >= %d pairs: %d\n",
              V$variant, nrow(pairs), MIN_PAIRS, nrow(grp)))
  for (k in seq_len(nrow(grp))) {
    s <- tryCatch(pair_stats(pairs[subsite_id == grp$subsite_id[k] & product == grp$product[k],
                                   .(date, x, w, xa, wa)]), error = function(e) NULL)
    if (is.null(s)) next
    key <- data.table(variant = V$variant, subsite_id = grp$subsite_id[k], product = grp$product[k])
    res_stats[[length(res_stats) + 1]] <- cbind(key, s$stats)
    if (V$variant == "primary") {
      res_acf[[length(res_acf) + 1]] <- cbind(key, s$acf)
      res_xcf[[length(res_xcf) + 1]] <- cbind(key, s$xcf)
    }
  }
}
st <- rbindlist(res_stats)
st <- merge(st, site_meta, by = "subsite_id", all.x = TRUE)
st <- merge(st, cells[, .(subsite_id, product, in_cell, dist_km, edge_dist, pos_x, pos_y)],
            by = c("subsite_id", "product"), all.x = TRUE)
st[, product := factor(product, levels = PRODUCTS)]
fwrite(st, file.path(OUT_DIR, "site_metrics.csv"))
fwrite(rbindlist(res_acf), file.path(OUT_DIR, "acf_primary.csv"))
fwrite(rbindlist(res_xcf), file.path(OUT_DIR, "xcf_primary.csv"))
fwrite(rbindlist(depth_use), file.path(OUT_DIR, "depth_use.csv"))

## ---- 5. Summaries ------------------------------------------------------------
q <- function(x) sprintf("%.3f [%.3f, %.3f]", median(x, na.rm = TRUE),
                         quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
summ <- st[, .(sites = .N, pairs = sum(n_pairs), lambda = q(lambda), lambda_gt1 = sum(lambda > 1, na.rm = TRUE),
               corr = q(corr), bias = q(bias), sd_diff = q(sd_diff),
               phi_x = q(phi_x), phi_w = q(phi_w), phi_diff = q(phi_diff),
               phi_z = q(phi_z), phi_u = q(phi_u), u_over_z = q(s2_u / s2_z),
               decomp_valid = sum(decomp_valid, na.rm = TRUE),
               classical_ok = sum(classical_identified, na.rm = TRUE),
               r0 = q(r0), theta = q(theta), D_L = q(D_L),
               peak_lag0 = sum(xcov_peak_lag == 0, na.rm = TRUE)),
           by = .(variant, product)][order(variant, product)]
fwrite(summ, file.path(OUT_DIR, "summary_by_variant_product.csv"))
cat("\n== Primary specification, by product: median [IQR] ==\n")
print(t(summ[variant == "primary"]), quote = FALSE)

## Shift sensitivity: which alignment maximises the lag-0 correlation, per subsite-product
sh <- dcast(st[variant %in% c("primary", "shift_minus1", "shift_plus1")],
            subsite_id + product ~ variant, value.var = "corr")
sh[, best := c("shift -1", "shift 0", "shift +1")[max.col(cbind(shift_minus1, primary, shift_plus1), ties.method = "first")]]
cat("\n== Date-alignment sensitivity: best shift by product (count of subsites) ==\n")
print(dcast(sh[!is.na(best)], product ~ best, fun.aggregate = length))
fwrite(sh, file.path(OUT_DIR, "shift_sensitivity.csv"))

## Position in cell (Stage B): lambda by edge-distance tercile, primary
pb <- st[variant == "primary" & in_cell == TRUE]
pb[, edge_class := cut(edge_dist, c(-Inf, 1/6, 1/3, Inf), labels = c("near edge", "middle", "near centre"))]
pos_summ <- pb[, .(sites = .N, lambda = q(lambda)), by = .(product, edge_class)][order(product, edge_class)]
fwrite(pos_summ, file.path(OUT_DIR, "lambda_by_position.csv"))
cat("\n== Lambda by position within the cell (primary, loggers inside their cell) ==\n"); print(pos_summ)

## ---- 6. Figures --------------------------------------------------------------
theme_set(theme_bw(base_size = 10))
prim <- st[variant == "primary"]
prim[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]

pE1 <- ggplot(prim, aes(plab, lambda)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.5) +
  geom_jitter(aes(colour = region), width = 0.15, size = 1, alpha = 0.7) +
  labs(x = NULL, y = "Empirical lambda = Cov(X, W) / Var(W)", colour = "Region",
       title = "Slope of logger on product, by resolution (primary, common days)")
ggsave(file.path(FIG_DIR, "figE1_lambda_by_product.png"), pE1, width = 8, height = 4.5, dpi = 200)

acf <- rbindlist(res_acf)
acfl <- melt(acf, id.vars = c("variant", "subsite_id", "product", "lag"),
             measure.vars = c("g_x", "g_w", "g_z", "g_u", "g_diff"), variable.name = "series", value.name = "g")
acfl[, rho := g / g[lag == 0], by = .(subsite_id, product, series)]
acfm <- acfl[lag <= 20, .(rho = median(rho, na.rm = TRUE)), by = .(product, series, lag)]
acfm[, series := factor(series, levels = c("g_x", "g_w", "g_z", "g_u", "g_diff"),
                        labels = c("X logger", "W product", "Z shared (implied)", "U classical (implied)", "X - W"))]
acfm[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
pE2 <- ggplot(acfm, aes(lag, rho, colour = series)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = "Lag (days)", y = "Median autocorrelation", colour = NULL,
       title = "Persistence of exposure, product and error components (primary)")
ggsave(file.path(FIG_DIR, "figE2_acf_components.png"), pE2, width = 11, height = 3.8, dpi = 200)

xcf <- rbindlist(res_xcf)
xcf[, rho := g_xw / g_xw[lag == 0], by = .(subsite_id, product)]
xcfm <- xcf[abs(lag) <= 10, .(rho = median(rho, na.rm = TRUE)), by = .(product, lag)]
xcfm[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
pE3 <- ggplot(xcfm, aes(lag, rho, colour = plab)) +
  geom_vline(xintercept = 0, colour = "grey60") + geom_line() + geom_point(size = 1) +
  labs(x = "Lag h: Cov(X_t, W_t+h)", y = "Median, normalised to lag 0", colour = NULL,
       title = "Cross-covariance of logger and product: symmetry and timing (primary)")
ggsave(file.path(FIG_DIR, "figE3_cross_covariance.png"), pE3, width = 7, height = 4, dpi = 200)

pE4 <- ggplot(prim[in_cell == TRUE], aes(edge_dist, lambda)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_point(aes(colour = region), size = 1.2, alpha = 0.8) +
  geom_smooth(method = "loess", se = FALSE, colour = "black", linewidth = 0.5, formula = y ~ x) +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = "Distance from logger to nearest cell edge (0 = edge, 0.5 = centre)", y = "Empirical lambda",
       colour = "Region", title = "Lambda against position within the product cell (Stage B prediction)")
ggsave(file.path(FIG_DIR, "figE4_lambda_vs_position.png"), pE4, width = 11, height = 3.8, dpi = 200)

wa <- as.data.table(map_data("world", region = "Australia"))
pE5 <- ggplot() +
  geom_polygon(data = wa, aes(long, lat, group = group), fill = "grey85", colour = "grey50", linewidth = 0.2) +
  geom_point(data = prim, aes(lon, lat, colour = lambda), size = 1.6) +
  scale_colour_gradient2(midpoint = 1, low = "#2166AC", mid = "grey90", high = "#B2182B") +
  coord_quickmap(xlim = c(112, 129.5), ylim = c(-35.5, -12)) +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = NULL, y = NULL, colour = "lambda", title = "Empirical lambda at WA logger sites (primary)")
ggsave(file.path(FIG_DIR, "figE5_lambda_map.png"), pE5, width = 11, height = 5, dpi = 200)

vs <- st[, .(lambda = median(lambda, na.rm = TRUE), corr = median(corr, na.rm = TRUE),
             phi_u = median(phi_u, na.rm = TRUE)), by = .(variant, product)]
vs <- melt(vs, id.vars = c("variant", "product"))
vs[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
pE6 <- ggplot(vs, aes(value, factor(variant, levels = rev(VARIANTS$variant)), colour = plab)) +
  geom_point() + facet_wrap(~ variable, scales = "free_x") +
  labs(x = "Median across subsites", y = NULL, colour = NULL,
       title = "Sensitivity of key quantities to each specification choice")
ggsave(file.path(FIG_DIR, "figE6_sensitivity.png"), pE6, width = 11, height = 4.5, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
