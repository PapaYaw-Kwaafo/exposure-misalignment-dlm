## =====================================================================
## pop_bias_operator_v1.R
## Exposure misalignment and lag distortion
##
## Population level bias operator for linear distributed lag models
## under classical, Berkson and mixed exposure error with AR(1)
## components. All distortion results are exact population
## calculations (no sampling). Monte Carlo is used ONLY in Section 6
## to verify that the mixed error construction has the intended
## covariance structure.
##
## Companion notes: pop_bias_operator_v1_notes.md
## =====================================================================

## ---- 0. Configuration (edit PROJECT_DIR only) -----------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")   # project root
## Script lives in PROJECT_DIR/code, notes in PROJECT_DIR/notes
OUT_DIR      <- file.path(PROJECT_DIR, "output", "pop_bias_v1")
FIG_DIR      <- file.path(OUT_DIR, "figures")
SEED         <- 20261026

L_MAIN       <- 42                    # fitted maximum lag, main results
L_SWEEP      <- c(28, 42, 56, 84, 140)  # fitted maximum lags, finite window study
TRUE_SUPPORT <- 27                    # true lag function is zero beyond this lag
SPLINE_DF    <- c(5, 8)               # natural spline df for constrained fits

VAR_Z  <- 1                           # variance of latent common exposure Z
PHI_Z  <- c(0.3, 0.7, 0.9)            # AR(1) coefficient of Z
PHI_U  <- c(0, 0.5, 0.9, 0.98)        # AR(1) coefficient of classical error U
VAR_U  <- c(0.25, 1)                  # variance of U
PHI_V  <- c(0, 0.9)                   # AR(1) coefficient of Berkson error V
VAR_V  <- c(0.25, 1)                  # variance of V

N_FREQ      <- 8192                   # frequency grid for Toeplitz symbol
VERIFY_N    <- 2e5                    # series length for covariance check
VERIFY_LAGS <- 0:15
VERIFY_TOL  <- 0.06                   # absolute tolerance (about 4 MC s.e.)
VERIFY_SCEN <- data.frame(
  label = c("mixed_persistent", "mixed_white_classical"),
  phi_z = c(0.7, 0.9), phi_u = c(0.9, 0.0), var_u = c(1.0, 0.25),
  phi_v = c(0.9, 0.5), var_v = c(1.0, 0.5),
  stringsAsFactors = FALSE)

## ---- 1. Packages and folders ------------------------------------------
for (p in c("ggplot2")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}
library(ggplot2)
library(splines)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- 2. Building blocks -----------------------------------------------
## AR(1) autocovariance parameterised by marginal variance s2.
## phi = 0 gives white noise (R evaluates 0^0 as 1).
ar1_acvf <- function(h, phi, s2) s2 * phi^abs(h)

## (L+1) x (L+1) Toeplitz matrix, element [i, j] = f(i - j).
## Row/column index l = 0..L corresponds to the series at time t - l.
toep <- function(L, f) {
  idx <- 0:L
  outer(idx, idx, function(i, j) f(i - j))
}
sigma_ar1 <- function(L, phi, s2) {
  if (s2 == 0) return(matrix(0, L + 1, L + 1))
  toep(L, function(h) ar1_acvf(h, phi, s2))
}

## Mixed error model (nests classical and Berkson):
##   X = Z + V   true exposure at the point (Berkson component V)
##   W = Z + U   observed gridded exposure (classical component U)
## Z, U, V mutually independent stationary AR(1) processes.
## Classical: var_v = 0.  Berkson: var_u = 0.
cov_blocks <- function(L, phi_z, var_z, phi_u, var_u, phi_v, var_v) {
  Sz <- sigma_ar1(L, phi_z, var_z)
  Su <- sigma_ar1(L, phi_u, var_u)
  Sv <- sigma_ar1(L, phi_v, var_v)
  list(SWW = Sz + Su,   # Var(W lags)
       SWX = Sz,        # Cov(W lags, X lags), [i,j] = Cov(W_{t-i}, X_{t-j})
       SXX = Sz + Sv)   # Var(X lags)
}

## Population least squares of Y on lagged W, with Y = sum_l beta_l X_{t-l} + e:
##   beta_star = SWW^{-1} SWX beta = B beta
bias_operator <- function(cb) solve(cb$SWW, cb$SWX)

## Spline constrained fit, beta = C theta.
## Error fit:  C (C' SWW C)^{-1} C' SWX beta
## Oracle fit: same with SWW = SWX = SXX (true X observed)
lag_basis  <- function(L, df) ns(0:L, df = df, intercept = TRUE)
spline_fit <- function(S_ww, S_wx, beta, C) {
  theta <- solve(t(C) %*% S_ww %*% C, t(C) %*% S_wx %*% beta)
  as.vector(C %*% theta)
}

## True lag shapes on lags 0..L, zero beyond TRUE_SUPPORT, max |beta| = 1.
lag_shapes <- function(L) {
  l <- 0:L
  s <- list(
    decay    = exp(-l / 5),
    delayed  = exp(-(l - 10)^2 / (2 * 3^2)),
    wide     = plogis(l - 3) * plogis(20 - l),
    biphasic = exp(-l / 3) - 0.4 * exp(-(l - 12)^2 / (2 * 4^2))
  )
  lapply(s, function(b) {
    b[l > TRUE_SUPPORT] <- 0
    b / max(abs(b))
  })
}

## Shape summaries of a lag curve (definitions in the notes file).
lag_metrics <- function(b) {
  l <- seq_along(b) - 1
  a <- abs(b)
  m <- max(a)
  above <- l[a >= 0.5 * m]
  c(cumulative          = sum(b),
    peak_lag            = l[which.max(a)],
    peak_value          = b[which.max(a)],
    centroid            = sum(l * a) / sum(a),
    half_max_span       = max(above) - min(above) + 1,
    mass_beyond_support = sum(a[l > TRUE_SUPPORT]) / sum(a))
}

## AR(1) spectral density and the Toeplitz approximation of B.
## B ~ T(r), r(w) = f_Z(w) / (f_Z(w) + f_U(w)) for large L.
ar1_spec <- function(w, phi, s2) {
  s2 * (1 - phi^2) / (2 * pi * (1 - 2 * phi * cos(w) + phi^2))
}
symbol_toeplitz <- function(L, phi_z, var_z, phi_u, var_u, nfreq = N_FREQ) {
  w  <- 2 * pi * (0:(nfreq - 1)) / nfreq
  fz <- ar1_spec(w, phi_z, var_z)
  fu <- if (var_u > 0) ar1_spec(w, phi_u, var_u) else 0
  r  <- fz / (fz + fu)
  ck <- sapply(0:L, function(k) mean(r * cos(k * w)))   # Fourier coefficients
  toep(L, function(h) ck[abs(h) + 1])
}

## Long run (frequency zero) reliability of the classical component.
longrun_reliability <- function(phi_z, var_z, phi_u, var_u) {
  if (var_u == 0) return(1)
  fz0 <- var_z * (1 + phi_z) / (1 - phi_z)
  fu0 <- var_u * (1 + phi_u) / (1 - phi_u)
  fz0 / (fz0 + fu0)
}

## ---- 3. Scenario grid -------------------------------------------------
mk <- function(type, ...) {
  d <- expand.grid(..., KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  d$error_type <- type
  d
}
grid <- rbind(
  mk("classical", phi_z = PHI_Z, phi_u = PHI_U, var_u = VAR_U, phi_v = 0,     var_v = 0),
  mk("berkson",   phi_z = PHI_Z, phi_u = 0,     var_u = 0,     phi_v = PHI_V, var_v = VAR_V),
  mk("mixed",     phi_z = PHI_Z, phi_u = PHI_U, var_u = VAR_U, phi_v = PHI_V, var_v = VAR_V)
)
grid$scenario_id <- sprintf("S%03d", seq_len(nrow(grid)))
grid$reliability <- VAR_Z / (VAR_Z + grid$var_u)
grid$r0_longrun  <- mapply(longrun_reliability, grid$phi_z, VAR_Z, grid$phi_u, grid$var_u)
grid <- grid[, c("scenario_id", "error_type", "phi_z", "phi_u", "var_u",
                 "phi_v", "var_v", "reliability", "r0_longrun")]
write.csv(grid, file.path(OUT_DIR, "scenario_grid.csv"), row.names = FALSE)

## ---- 4. Main population calculations (L = L_MAIN) -----------------------
shapes <- lag_shapes(L_MAIN)
bases  <- setNames(lapply(SPLINE_DF, function(df) lag_basis(L_MAIN, df)),
                   paste0("df", SPLINE_DF))

curves  <- list()
metrics <- list()
B_store <- list()

for (i in seq_len(nrow(grid))) {
  g  <- grid[i, ]
  cb <- cov_blocks(L_MAIN, g$phi_z, VAR_Z, g$phi_u, g$var_u, g$phi_v, g$var_v)
  B  <- bias_operator(cb)
  B_store[[g$scenario_id]] <- B

  for (s in names(shapes)) {
    b    <- shapes[[s]]
    fits <- list(truth = b, unconstrained = as.vector(B %*% b))
    for (bn in names(bases)) {
      C <- bases[[bn]]
      fits[[paste0("spline_", bn, "_error")]]  <- spline_fit(cb$SWW, cb$SWX, b, C)
      fits[[paste0("spline_", bn, "_oracle")]] <- spline_fit(cb$SXX, cb$SXX, b, C)
    }
    m_truth <- lag_metrics(b)

    for (f in names(fits)) {
      curves[[length(curves) + 1]] <- data.frame(
        g[rep(1, L_MAIN + 1), ], shape = s, fit = f,
        lag = 0:L_MAIN, beta = fits[[f]], row.names = NULL)

      m   <- lag_metrics(fits[[f]])
      ref <- if (grepl("_error$", f)) lag_metrics(fits[[sub("_error$", "_oracle", f)]]) else m_truth
      metrics[[length(metrics) + 1]] <- data.frame(
        g, shape = s, fit = f, t(m),
        cum_ratio_vs_truth      = unname(m["cumulative"] / m_truth["cumulative"]),
        cum_ratio_vs_ref        = unname(m["cumulative"] / ref["cumulative"]),
        peak_shift_vs_truth     = unname(m["peak_lag"] - m_truth["peak_lag"]),
        peak_shift_vs_ref       = unname(m["peak_lag"] - ref["peak_lag"]),
        centroid_shift_vs_truth = unname(m["centroid"] - m_truth["centroid"]),
        centroid_shift_vs_ref   = unname(m["centroid"] - ref["centroid"]),
        span_change_vs_truth    = unname(m["half_max_span"] - m_truth["half_max_span"]),
        span_change_vs_ref      = unname(m["half_max_span"] - ref["half_max_span"]),
        row.names = NULL)
    }
  }
}
curves  <- do.call(rbind, curves)
metrics <- do.call(rbind, metrics)
write.csv(curves,  file.path(OUT_DIR, "lag_curves.csv"),  row.names = FALSE)
write.csv(metrics, file.path(OUT_DIR, "lag_metrics.csv"), row.names = FALSE)
saveRDS(B_store, file.path(OUT_DIR, "bias_operators_Lmain.rds"))

## ---- 5. Finite window study: exact B versus Toeplitz symbol T(r) --------
## Classical component only (V does not enter B; see notes).
fw <- list()
for (L in L_SWEEP) {
  shp  <- lag_shapes(L)
  edge <- c(1:3, (L - 1):(L + 1))                 # first and last three lags
  inti <- setdiff(seq_len(L + 1), edge)
  for (pz in PHI_Z) for (pu in PHI_U) for (vu in VAR_U) {
    cb  <- cov_blocks(L, pz, VAR_Z, pu, vu, 0, 0)
    B   <- bias_operator(cb)
    Tm  <- symbol_toeplitz(L, pz, VAR_Z, pu, vu)
    D   <- B - Tm
    rel_row <- sqrt(rowSums(D^2)) / sqrt(rowSums(B^2))
    for (s in names(shp)) {
      b  <- shp[[s]]
      ex <- as.vector(B %*% b)
      ap <- as.vector(Tm %*% b)
      fw[[length(fw) + 1]] <- data.frame(
        L = L, phi_z = pz, phi_u = pu, var_u = vu, shape = s,
        rel_frobenius    = norm(D, "F") / norm(B, "F"),
        row_err_edge     = mean(rel_row[edge]),
        row_err_interior = mean(rel_row[inti]),
        curve_err        = sqrt(sum((ex - ap)^2)) / sqrt(sum(b^2)),
        cum_ratio_exact  = sum(ex) / sum(b),
        cum_ratio_symbol = sum(ap) / sum(b),
        r0_longrun       = longrun_reliability(pz, VAR_Z, pu, vu))
    }
  }
}
fw <- do.call(rbind, fw)
write.csv(fw, file.path(OUT_DIR, "finite_window.csv"), row.names = FALSE)

## ---- 6. Verification of the mixed error construction (Monte Carlo) -----
sim_ar1 <- function(n, phi, s2, burn = 2000) {
  if (s2 == 0) return(numeric(n))
  e <- rnorm(n + burn, sd = sqrt(s2 * (1 - phi^2)))
  x <- stats::filter(e, phi, method = "recursive", init = rnorm(1, sd = sqrt(s2)))
  as.numeric(x)[-(1:burn)]
}
## Cov(a_t, b_{t+h}) for h >= 0
emp_ccov <- function(a, b, h) {
  n <- length(a); a <- a - mean(a); b <- b - mean(b)
  sapply(h, function(k) sum(a[1:(n - k)] * b[(1 + k):n]) / n)
}

set.seed(SEED)
cov_check <- list()
B_check   <- list()
h <- VERIFY_LAGS
for (j in seq_len(nrow(VERIFY_SCEN))) {
  v  <- VERIFY_SCEN[j, ]
  z  <- sim_ar1(VERIFY_N, v$phi_z, VAR_Z)
  u  <- sim_ar1(VERIFY_N, v$phi_u, v$var_u)
  e  <- sim_ar1(VERIFY_N, v$phi_v, v$var_v)   # Berkson error V
  x  <- z + e
  w  <- z + u
  gz <- ar1_acvf(h, v$phi_z, VAR_Z)
  gu <- ar1_acvf(h, v$phi_u, v$var_u)
  gv <- ar1_acvf(h, v$phi_v, v$var_v)
  zero <- rep(0, length(h))
  chk <- list(
    acvf_W           = list(emp_ccov(w, w, h), gz + gu),
    acvf_X           = list(emp_ccov(x, x, h), gz + gv),
    cov_Wt_Xlead     = list(emp_ccov(w, x, h), gz),
    cov_Xt_Wlead     = list(emp_ccov(x, w, h), gz),
    cov_Ut_Xlead     = list(emp_ccov(u, x, h), zero),
    cov_Xt_Ulead     = list(emp_ccov(x, u, h), zero),
    cov_Vt_Wlead     = list(emp_ccov(e, w, h), zero),   # Berkson condition
    cov_Wt_Vlead     = list(emp_ccov(w, e, h), zero),   # Berkson condition
    cov_Ut_Vlead     = list(emp_ccov(u, e, h), zero))
  for (q in names(chk)) {
    cov_check[[length(cov_check) + 1]] <- data.frame(
      scenario = v$label, quantity = q, lag = h,
      empirical = chk[[q]][[1]], theory = chk[[q]][[2]],
      abs_diff = abs(chk[[q]][[1]] - chk[[q]][[2]]),
      pass = abs(chk[[q]][[1]] - chk[[q]][[2]]) <= VERIFY_TOL)
  }
  ## End to end: empirical bias operator from lagged design matrices
  Wm  <- scale(embed(w, L_MAIN + 1), scale = FALSE)   # columns: lag 0..L
  Xm  <- scale(embed(x, L_MAIN + 1), scale = FALSE)
  Bh  <- solve(crossprod(Wm) / nrow(Wm), crossprod(Wm, Xm) / nrow(Wm))
  Bt  <- bias_operator(cov_blocks(L_MAIN, v$phi_z, VAR_Z, v$phi_u, v$var_u, v$phi_v, v$var_v))
  B_check[[j]] <- data.frame(
    scenario = v$label,
    rel_frobenius = norm(Bh - Bt, "F") / norm(Bt, "F"),
    max_abs_diff  = max(abs(Bh - Bt)))
  rm(Wm, Xm); invisible(gc())
}
cov_check <- do.call(rbind, cov_check)
B_check   <- do.call(rbind, B_check)
write.csv(cov_check, file.path(OUT_DIR, "covariance_check.csv"), row.names = FALSE)
write.csv(B_check,   file.path(OUT_DIR, "bias_operator_check.csv"), row.names = FALSE)

## ---- 7. Diagnostic figures ---------------------------------------------
theme_set(theme_bw(base_size = 10))
fit_cols <- c(truth = "black", unconstrained = "#D55E00",
              spline_df5_error = "#0072B2", spline_df5_oracle = "#009E73")
fit_ltys <- c(truth = "solid", unconstrained = "solid",
              spline_df5_error = "solid", spline_df5_oracle = "dashed")

## Fig 1: bias operator heatmaps, classical, phi_z = 0.7, var_u = 1
sel <- subset(grid, error_type == "classical" & phi_z == 0.7 & var_u == 1)
hm  <- do.call(rbind, lapply(seq_len(nrow(sel)), function(i) {
  B <- B_store[[sel$scenario_id[i]]]
  data.frame(phi_u = sel$phi_u[i],
             est_lag  = rep(0:L_MAIN, times = L_MAIN + 1),
             true_lag = rep(0:L_MAIN, each  = L_MAIN + 1),
             value = as.vector(B))
}))
p1 <- ggplot(hm, aes(true_lag, est_lag, fill = value)) +
  geom_raster() + scale_y_reverse() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0) +
  facet_wrap(~ phi_u, labeller = label_both, nrow = 1) +
  labs(x = "True lag contributing", y = "Estimated lag", fill = "B[i, j]",
       title = "Bias operator B, classical AR(1) error (phi_z = 0.7, var_u = 1)")
ggsave(file.path(FIG_DIR, "fig1_bias_operator_heatmaps.png"), p1, width = 11, height = 3.4, dpi = 200)

## Fig 2: distorted lag curves, classical, phi_z = 0.7, var_u = 1
c2 <- subset(curves, error_type == "classical" & phi_z == 0.7 & var_u == 1 &
               fit %in% names(fit_cols))
p2 <- ggplot(c2, aes(lag, beta, colour = fit, linetype = fit)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_vline(xintercept = TRUE_SUPPORT, colour = "grey70", linetype = "dotted") +
  geom_line() +
  scale_colour_manual(values = fit_cols) + scale_linetype_manual(values = fit_ltys) +
  facet_grid(shape ~ phi_u, scales = "free_y", labeller = labeller(phi_u = label_both)) +
  labs(x = "Lag", y = "Lag coefficient",
       title = "Classical error: truth, unconstrained and spline (df 5) population fits")
ggsave(file.path(FIG_DIR, "fig2_curves_classical.png"), p2, width = 11, height = 8, dpi = 200)

## Fig 3: Berkson, phi_z = 0.7, var_v = 1
c3 <- subset(curves, error_type == "berkson" & phi_z == 0.7 & var_v == 1 &
               fit %in% names(fit_cols))
p3 <- ggplot(c3, aes(lag, beta, colour = fit, linetype = fit)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_line() +
  scale_colour_manual(values = fit_cols) + scale_linetype_manual(values = fit_ltys) +
  facet_grid(shape ~ phi_v, scales = "free_y", labeller = labeller(phi_v = label_both)) +
  labs(x = "Lag", y = "Lag coefficient",
       title = "Berkson error: unconstrained fit equals truth; spline fits differ only in projection weight")
ggsave(file.path(FIG_DIR, "fig3_curves_berkson.png"), p3, width = 8, height = 8, dpi = 200)

## Fig 4: cumulative ratio versus phi_u (classical, unconstrained)
m4 <- subset(metrics, error_type == "classical" & fit == "unconstrained")
p4 <- ggplot(m4, aes(phi_u, cum_ratio_vs_truth, colour = factor(phi_z))) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_line() + geom_point() +
  facet_grid(var_u ~ shape, labeller = label_both, scales = "free_y") +
  labs(x = "Error autocorrelation phi_u", y = "Cumulative effect ratio (fit / truth)",
       colour = "phi_z", title = "Cumulative effect distortion, classical error, unconstrained")
ggsave(file.path(FIG_DIR, "fig4_cumulative_ratio.png"), p4, width = 11, height = 5.5, dpi = 200)

## Fig 5: cumulative ratio against long run reliability r(0)
p5 <- ggplot(m4, aes(r0_longrun, cum_ratio_vs_truth, colour = factor(phi_u),
                     shape = factor(phi_z))) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60") +
  geom_point(size = 2) +
  facet_wrap(~ shape, nrow = 1, scales = "free_y") +
  labs(x = "Long run reliability r(0)", y = "Cumulative effect ratio",
       colour = "phi_u", shape = "phi_z",
       title = "Does the cumulative ratio track r(0)? (identity line for reference, not assumed)")
ggsave(file.path(FIG_DIR, "fig5_cumulative_vs_r0.png"), p5, width = 11, height = 3.6, dpi = 200)

## Fig 6: peak and centroid shifts, classical, var_u = 1
m6 <- subset(metrics, error_type == "classical" & var_u == 1 &
               fit %in% c("unconstrained", "spline_df5_error"))
m6 <- rbind(
  data.frame(m6[, c("phi_z", "phi_u", "shape", "fit")], metric = "peak shift (lags)",
             value = m6$peak_shift_vs_truth),
  data.frame(m6[, c("phi_z", "phi_u", "shape", "fit")], metric = "centroid shift (lags)",
             value = m6$centroid_shift_vs_truth),
  data.frame(m6[, c("phi_z", "phi_u", "shape", "fit")], metric = "half max span change (lags)",
             value = m6$span_change_vs_truth))
p6 <- ggplot(m6, aes(phi_u, value, colour = factor(phi_z), linetype = fit)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_line() + geom_point(size = 1) +
  facet_grid(metric ~ shape, scales = "free_y") +
  labs(x = "Error autocorrelation phi_u", y = "Change relative to truth", colour = "phi_z",
       title = "Lag shape distortion, classical error, var_u = 1")
ggsave(file.path(FIG_DIR, "fig6_shape_shifts.png"), p6, width = 11, height = 7, dpi = 200)

## Fig 7: finite window, exact B versus Toeplitz symbol
f7 <- unique(subset(fw, var_u == 1)[, c("L", "phi_z", "phi_u", "rel_frobenius",
                                         "row_err_edge", "row_err_interior")])
p7a <- ggplot(f7, aes(L, rel_frobenius, colour = factor(phi_u))) +
  geom_line() + geom_point() + scale_y_log10() +
  facet_wrap(~ phi_z, labeller = label_both, nrow = 1) +
  labs(x = "Fitted maximum lag L", y = "||B - T(r)||_F / ||B||_F (log scale)",
       colour = "phi_u", title = "Finite window: exact bias operator versus Toeplitz symbol, var_u = 1")
ggsave(file.path(FIG_DIR, "fig7a_finite_window_frobenius.png"), p7a, width = 10, height = 3.6, dpi = 200)

f7b <- rbind(data.frame(f7[, c("L", "phi_z", "phi_u")], region = "edge rows",
                        err = f7$row_err_edge),
             data.frame(f7[, c("L", "phi_z", "phi_u")], region = "interior rows",
                        err = f7$row_err_interior))
p7b <- ggplot(f7b, aes(L, err, colour = factor(phi_u), linetype = region)) +
  geom_line() + scale_y_log10() +
  facet_wrap(~ phi_z, labeller = label_both, nrow = 1) +
  labs(x = "Fitted maximum lag L", y = "Mean relative row error (log scale)",
       colour = "phi_u", linetype = "", title = "Where the symbol approximation fails: edges versus interior")
ggsave(file.path(FIG_DIR, "fig7b_finite_window_edges.png"), p7b, width = 10, height = 3.6, dpi = 200)

## Fig 8: covariance verification
p8 <- ggplot(cov_check, aes(lag)) +
  geom_line(aes(y = theory), colour = "black") +
  geom_point(aes(y = empirical, colour = pass), size = 1.2) +
  scale_colour_manual(values = c(`TRUE` = "#009E73", `FALSE` = "#D55E00")) +
  facet_grid(scenario ~ quantity, scales = "free_y") +
  labs(x = "Lag h", y = "Covariance", colour = sprintf("within %.2f", VERIFY_TOL),
       title = "Mixed error construction: simulated (points) versus theoretical (lines) covariances")
ggsave(file.path(FIG_DIR, "fig8_covariance_check.png"), p8, width = 14, height = 4.5, dpi = 200)

## ---- 8. Console summary and session record ----------------------------
cat("\nCovariance check: ", sum(cov_check$pass), "of", nrow(cov_check),
    "within tolerance", VERIFY_TOL, "\n")
print(aggregate(abs_diff ~ scenario + quantity, cov_check, max))
cat("\nEmpirical versus theoretical bias operator:\n"); print(B_check)
cat("\nOutputs written to:", normalizePath(OUT_DIR), "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
