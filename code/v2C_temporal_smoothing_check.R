## =====================================================================
## v2C_temporal_smoothing_check.R
## Theory, Stage C: temporal smoothing and lag redistribution.
## Numerical verification of Supplement S3 under analytically
## specified covariance models (no data are used):
##   1. interior Wiener filter g: total, mean and second cumulant (Result C2)
##   2. finite-window identity: B_L beta = interior + folding terms (Result C3)
##   3. ARMA(1,1) prediction weights and the theta sign rule (Result C5)
##   4. centrosymmetry of B_L iff the cross-covariance is symmetric (Result C4)
##   5. orientation against a simulated least squares fit
##   6. scenario table (numerical illustration, not fitted to any product)
## Model: Z AR(1) with phi_z, unit variance; W_t = sum_r k_r Z_{t-r} + U_t,
## U a sum of independent AR(1) components (phi = 0 is white noise);
## X = Z + V with V independent, so Sigma_WX = Sigma_WZ.
## Convention: gxw(h) = Cov(X_t, W_{t+h}); (Sigma_WX)_ij = gxw(j - i).
## Outputs: output/v2C_temporal_smoothing/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "v2C_temporal_smoothing")
FIG_DIR     <- file.path(OUT_DIR, "figures")
L           <- 42            # lag window, as in the empirical steps
L_BIG       <- 1600          # window used to approximate the interior operator
M_G         <- 600           # interior filter g kept for |m| <= M_G
PHI_Z       <- 0.95          # persistence of the latent field (empirical phi_z about 0.96)
SEED        <- 20261102

## Scenarios: kernel offsets r (positive = past), weights k (sum 1), error components c(phi, variance)
SCEN <- list(
  none_fastU    = list(r = 0L,   k = 1,                   U = list(c(0.5, 0.2)),                    interior = TRUE),
  none_slowU    = list(r = 0L,   k = 1,                   U = list(c(0.99, 0.2)),                   interior = FALSE),
  lag2_light    = list(r = 0:1,  k = c(0.7, 0.3),         U = list(c(0, 0.005)),                    interior = TRUE),
  lag2_heavy    = list(r = 0:1,  k = c(0.7, 0.3),         U = list(c(0, 0.3)),                      interior = TRUE),
  lag2_strong   = list(r = 0:1,  k = c(0.3, 0.7),         U = list(c(0, 0.005)),                    interior = TRUE),
  sym3_light    = list(r = -1:1, k = c(0.2, 0.6, 0.2),    U = list(c(0, 0.005)),                    interior = TRUE),
  lag3_light    = list(r = 0:2,  k = c(0.4, 0.35, 0.25),  U = list(c(0, 0.005)),                    interior = TRUE),
  lag2_twoscale = list(r = 0:1,  k = c(0.7, 0.3),         U = list(c(0, 0.005), c(0.995, 0.05)),    interior = FALSE))
## interior = FALSE: error too persistent for the 1,601-lag interior approximation; window results only

jj  <- 0:L
nrm <- function(b) b / sum(b)
REF <- list(peak3 = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))), decay = nrm(0.8^jj))   # as in d04b to d04d

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "v2C_log.txt"), split = TRUE)

## ---- 1. Covariances and operators --------------------------------------------
ar_g <- function(h, phi, s2) s2 * phi^abs(h)                  # phi = 0: white noise (0^0 = 1)
gZ   <- function(h) ar_g(h, PHI_Z, 1)
gU   <- function(h, S) Reduce(`+`, lapply(S$U, function(u) ar_g(h, u[1], u[2])))
gW   <- function(h, S) {                                       # Cov(W_t, W_{t+h})
  out <- gU(h, S)
  for (a in seq_along(S$k)) for (b in seq_along(S$k)) out <- out + S$k[a] * S$k[b] * gZ(h + S$r[a] - S$r[b])
  out
}
gXW  <- function(h, S) {                                       # Cov(X_t, W_{t+h}) = sum_r k_r gamma_Z(h - r)
  out <- 0 * h
  for (a in seq_along(S$k)) out <- out + S$k[a] * gZ(h - S$r[a])
  out
}
build_B <- function(gw, gxw) {                                 # as d04b: (Sigma_WX)_ij = gxw(j - i)
  Lw <- length(gw) - 1
  hij <- outer(0:Lw, 0:Lw, function(i, j) j - i)
  solve(toeplitz(gw), matrix(gxw[hij + Lw + 1], Lw + 1))
}
B_of <- function(S, Lw) build_B(gW(0:Lw, S), gXW(-Lw:Lw, S))
interior_g <- function(S) {                                    # middle column of a long-window operator
  Bb <- B_of(S, L_BIG); c0 <- L_BIG / 2; m <- -M_G:M_G
  setNames(Bb[c0 + m + 1, c0 + 1], m)                          # g(m), m = estimated lag - true lag
}

## Spectral quantities at frequency 0 for AR(1) components (closed forms)
S0_ar <- function(phi, s2) s2 * (1 + phi) / (1 - phi)                     # S(0)   = sum_h gamma(h)
S2_ar <- function(phi, s2) -2 * s2 * phi * (1 + phi) / (1 - phi)^3        # S''(0) = -sum_h h^2 gamma(h)
pred_interior <- function(S) {
  SZ0 <- S0_ar(PHI_Z, 1); SZ2 <- S2_ar(PHI_Z, 1)
  SU0 <- sum(sapply(S$U, function(u) S0_ar(u[1], u[2]))); SU2 <- sum(sapply(S$U, function(u) S2_ar(u[1], u[2])))
  q0 <- SU0 / SZ0; q2 <- (SU2 * SZ0 - SU0 * SZ2) / (2 * SZ0^2)
  mu <- sum(S$r * S$k); s2k <- sum(S$r^2 * S$k) - mu^2
  c(total = SZ0 / (SZ0 + SU0), mean = -mu, kappa2 = (2 * q2 + s2k * (q0 - 1)) / (1 + q0),
    q0 = q0, q2 = q2, mu_k = mu, s2_k = s2k)
}
## Window identity (Result C3): direct B_L beta and its interior and folding parts
identity_parts <- function(S, beta, g) {
  M <- M_G; n_all <- -M:(L + M)
  gb <- vapply(n_all, function(n) { j <- jj[abs(n - jj) <= M]; sum(g[as.character(n - j)] * beta[j + 1]) }, 0)
  names(gb) <- n_all
  Sw <- toeplitz(gW(0:L, S))
  Am <- solve(Sw, outer(jj, 1:M, function(i, m) gW(i + m, S)))                 # predict W_{t+m}, m >= 1
  Ap <- solve(Sw, outer(jj, (L + 1):(L + M), function(i, m) gW(m - i, S)))     # predict W_{t-m}, m > L
  list(direct     = as.numeric(B_of(S, L) %*% beta),
       interior   = as.numeric(gb[as.character(jj)]),
       fold_start = as.numeric(Am %*% gb[as.character(-(1:M))]),
       fold_end   = as.numeric(Ap %*% gb[as.character((L + 1):(L + M))]))
}

## ---- 2. Check 1: interior moments (Result C2) --------------------------------
G <- list(); chk1 <- list()
for (nm in names(SCEN)[sapply(SCEN, `[[`, "interior")]) {
  S <- SCEN[[nm]]; g <- interior_g(S); G[[nm]] <- g; m <- as.numeric(names(g))
  pr <- pred_interior(S); sg <- sum(g); mg <- sum(m * g) / sg; vg <- sum((m - mg)^2 * g) / sg
  chk1[[nm]] <- data.table(scenario = nm, total = sg, total_pred = pr[["total"]], mean = mg, mean_pred = pr[["mean"]],
                           kappa2 = vg, kappa2_pred = pr[["kappa2"]], min_g = min(g), tail = max(abs(g[c(1, length(g))])))
}
chk1 <- rbindlist(chk1)
chk1[, err := pmax(abs(total - total_pred), abs(mean - mean_pred), abs(kappa2 - kappa2_pred))]
chk1[, implication_ok := !(kappa2_pred < 0) | (min_g < 0)]           # kappa2 < 0 must imply a negative entry
cat("Check 1, interior filter g against Result C2 (total, mean displacement, second cumulant):\n")
print(chk1[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 6) else x)])
if (any(chk1$err > 1e-6) || !all(chk1$implication_ok) || any(chk1$tail > 1e-10)) stop("Check 1 failed")

## ---- 3. Check 2: window identity (Result C3) ---------------------------------
chk2 <- list(); parts <- list()
for (nm in names(G)) for (cv in names(REF)) {
  ip <- identity_parts(SCEN[[nm]], REF[[cv]], G[[nm]])
  e  <- max(abs(ip$direct - (ip$interior + ip$fold_start + ip$fold_end)))
  chk2[[length(chk2) + 1]] <- data.table(scenario = nm, curve = cv, max_err = e)
  parts[[length(parts) + 1]] <- data.table(scenario = nm, curve = cv, lag = jj, true = REF[[cv]], direct = ip$direct,
                                           interior = ip$interior, fold_start = ip$fold_start, fold_end = ip$fold_end)
}
chk2 <- rbindlist(chk2); parts <- rbindlist(parts)
cat("\nCheck 2, B_L beta = interior + fold at lag 0 + fold at lag L (Result C3), max |difference|:", signif(max(chk2$max_err), 3), "\n")
if (max(chk2$max_err) > 1e-8) stop("Check 2 failed")
fwrite(parts, file.path(OUT_DIR, "window_decomposition.csv"))

## ---- 4. Check 3: ARMA(1,1) prediction weights (Result C5) --------------------
arma_check <- function(nm) {
  S <- SCEN[[nm]]; a <- S$k[2]; su2 <- S$U[[1]][2]; ph <- PHI_Z
  c0 <- ((1 - a)^2 + a^2) * (1 - ph^2) + su2 * (1 + ph^2)
  c1 <- a * (1 - a) * (1 - ph^2) - ph * su2                    # lag 1 autocovariance of (1 - phi B) W
  rho <- c1 / c0; th <- if (abs(rho) < 1e-14) 0 else (1 - sqrt(1 - 4 * rho^2)) / (2 * rho)
  Am <- solve(toeplitz(gW(0:L, S)), outer(jj, 1:6, function(i, m) gW(i + m, S)))
  data.table(scenario = nm, a = a, sigma_u2 = su2, c1 = c1, theta = th,
             err_weights = max(abs(Am[, 1] - (ph + th) * (-th)^jj)),                  # full vector
             err_excl_oldest = max(abs(Am[1:L, 1] - (ph + th) * (-th)^(0:(L - 1)))),     # oldest coefficient excluded
             theta_pow = abs(th)^(L + 1),                                              # expected size of the finite-window correction
             err_m_step  = max(abs(Am[, 2:6] - outer(Am[, 1], ph^(1:5)))),
             weight_lag0 = Am[1, 1], weight_lag1 = Am[2, 1], sign_ok = sign(Am[2, 1]) == -sign(c1))
}
chk3 <- rbindlist(lapply(c("lag2_light", "lag2_heavy", "lag2_strong"), arma_check))
cat("\nCheck 3, prediction weights of W_{t+1} on the window against the infinite-past formula (phi + theta)(-theta)^i;\n",
    "error over the full vector and with the oldest coefficient excluded; sign of lag 1 weight = -sign(c1):\n")
print(chk3[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 5) else x)])
if (any(chk3$err_weights > 1e-8) || any(chk3$err_m_step > 1e-8) || !all(chk3$sign_ok)) stop("Check 3 failed")

## ---- 5. Check 4: centrosymmetry (Result C4) ----------------------------------
Jm <- diag(L + 1)[(L + 1):1, ]
chk4 <- rbindlist(lapply(names(SCEN), function(nm) { S <- SCEN[[nm]]; B <- B_of(S, L)
  data.table(scenario = nm, centro_dev = max(abs(Jm %*% B %*% Jm - B)), xcov_asym = max(abs(gXW(1:L, S) - gXW(-(1:L), S)))) }))
chk4[, ok := (centro_dev < 1e-9) == (xcov_asym < 1e-12)]
cat("\nCheck 4, J B J = B exactly when gamma_XW is even (Result C4):\n")
print(chk4[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
if (!all(chk4$ok)) stop("Check 4 failed")

## ---- 6. Check 5: orientation by simulation -----------------------------------
set.seed(SEED)
Lc <- 10; hh <- 0:Lc; n <- 2e5
Ss <- list(r = 0:1, k = c(0.3, 0.7), U = list(c(0, 0.1)))
z <- as.numeric(stats::filter(rnorm(n, sd = sqrt(1 - PHI_Z^2)), PHI_Z, method = "recursive"))
w <- 0.3 * z + 0.7 * c(NA, z[-n]) + rnorm(n, sd = sqrt(0.1))
x <- z + rnorm(n, sd = 0.3)
bt <- nrm(exp(-(hh - 4)^2 / 2))
Xl <- embed(x, Lc + 1); Wl <- embed(w, Lc + 1)
y  <- as.numeric(Xl %*% bt) + rnorm(nrow(Xl))
ok <- complete.cases(Wl)
fit <- unname(coef(lm(y[ok] ~ Wl[ok, ]))[-1])
Bs  <- build_B(gW(hh, Ss), gXW(-Lc:Lc, Ss))
Bt  <- solve(toeplitz(gW(hh, Ss)), matrix(gXW(-Lc:Lc, Ss)[outer(hh, hh, function(i, j) i - j) + Lc + 1], Lc + 1))  # transposed
e_ok <- max(abs(fit - Bs %*% bt)); e_tr <- max(abs(fit - Bt %*% bt))
cat("\nCheck 5, simulated product with weight 0.7 on lag 1: max |fit - B beta| =", signif(e_ok, 3),
    "; transposed construction:", signif(e_tr, 3), "\n")
print(data.table(lag = hh, true = round(bt, 3), ols = round(fit, 3), B_beta = round(as.numeric(Bs %*% bt), 3)))
if (e_ok > 0.05 || e_ok > 0.5 * e_tr) stop("Check 5 failed")

## ---- 7. Scenario table (numerical) --------------------------------------------
tab <- rbindlist(lapply(names(SCEN), function(nm) {
  S <- SCEN[[nm]]; B <- B_of(S, L); pr <- pred_interior(S); cs <- colSums(B)
  rbindlist(lapply(names(REF), function(cv) {
    b <- as.numeric(B %*% REF[[cv]]); beta <- REF[[cv]]
    dec <- if (S$interior) parts[scenario == nm & curve == cv] else NULL
    data.table(scenario = nm, curve = cv, mu_k = pr[["mu_k"]], kappa2 = round(pr[["kappa2"]], 4),
               min_g = if (S$interior) signif(min(G[[nm]]), 3) else NA_real_,
               cum_ratio = round(sum(b), 3), d_lag0 = round(b[1] - beta[1], 4), d_lag1 = round(b[2] - beta[2], 4),
               lag0_interior = if (!is.null(dec)) round(dec$interior[1] - beta[1], 4) else NA_real_,
               lag0_fold     = if (!is.null(dec)) round(dec$fold_start[1] + dec$fold_end[1], 4) else NA_real_,
               lag1_interior = if (!is.null(dec)) round(dec$interior[2] - beta[2], 4) else NA_real_,
               lag1_fold     = if (!is.null(dec)) round(dec$fold_start[2] + dec$fold_end[2], 4) else NA_real_,
               colsum_0 = round(cs[1], 3), colsum_21 = round(cs[22], 3), colsum_42 = round(cs[43], 3))
  }))
}))
tab <- merge(tab, chk3[, .(scenario, theta = round(theta, 3))], by = "scenario", all.x = TRUE, sort = FALSE)
fwrite(tab, file.path(OUT_DIR, "scenario_table.csv"))
cat("\nScenario table (numerical illustration; parameters are not fitted to any product):\n")
print(tab)

## ---- 8. Figures --------------------------------------------------------------
theme_set(theme_bw(base_size = 10))
gl <- rbindlist(lapply(names(G), function(nm) data.table(scenario = nm, m = as.numeric(names(G[[nm]])), g = G[[nm]])))[abs(m) <= 8]
p1 <- ggplot(gl, aes(m, g)) + geom_hline(yintercept = 0, colour = "grey60") + geom_col(width = 0.7, fill = "steelblue4") +
  facet_wrap(~ scenario, nrow = 2, scales = "free_y") +
  labs(x = "Displacement m = estimated lag - true lag", y = "g(m)", title = "Interior redistribution filter g by scenario")
ggsave(file.path(FIG_DIR, "figV2C1_interior_g.png"), p1, width = 11, height = 5, dpi = 200)
pl <- melt(parts[lag <= 15], id.vars = c("scenario", "curve", "lag"), measure.vars = c("true", "direct", "interior", "fold_start"))
p2 <- ggplot(pl, aes(lag, value, colour = variable, linetype = variable)) + geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
  scale_colour_manual(values = c(true = "black", direct = "steelblue4", interior = "darkorange3", fold_start = "firebrick")) +
  scale_linetype_manual(values = c(true = "dashed", direct = "solid", interior = "dotted", fold_start = "dotdash")) +
  facet_grid(curve ~ scenario, scales = "free_y") +
  labs(x = "Lag", y = "Coefficient", colour = NULL, linetype = NULL,
       title = "Window estimate = interior part + fold across lag 0 (+ fold across lag L, negligible here)") +
  theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figV2C2_window_decomposition.png"), p2, width = 13, height = 6, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. All checks passed. Outputs in", OUT_DIR, "\n")
