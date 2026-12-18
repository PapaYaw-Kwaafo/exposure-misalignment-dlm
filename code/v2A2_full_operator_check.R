## =====================================================================
## v2A2_full_operator_check.R
## Version 2 Stage A2.
## Tests the conjecture B = T_inf + R for AR(1) exposure and AR(1)
## classical error:
##   T_inf Toeplitz with entries c0 (m = 0), K theta^(|m|-1) (m != 0)
##   R in span{theta^i, theta^(L-i), e_0, e_L}, rank(R) <= 2
##   (rank 2 when phi_z != phi_u, 0 when equal; proof in notes Section 2)
##   Section 5: closed-form B_ik = t_|i-k| + g_i theta^k + g_(L-i) theta^(L-k)
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "v2A2_full_operator")
FIG_DIR     <- file.path(OUT_DIR, "figures")

L_GRID <- c(5, 10, 28, 42, 84, 140)
PHI_Z  <- c(0, 0.3, 0.7, 0.9, 0.95)
PHI_U  <- c(0, 0.3, 0.5, 0.9, 0.98)
VAR_U  <- c(0.25, 1, 4)
VAR_Z  <- 1
N_FREQ <- 2^14          # frequency grid for numerical Fourier coefficients
TOL    <- 1e-9
RANK_TOL <- 1e-10       # relative singular value threshold
SIGN_TOL <- 1e-10       # treat |phi_z - phi_u| and |K| below this as zero

for (p in c("ggplot2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Building blocks ---------------------------------------------------
sigma_ar1 <- function(L, phi, s2) {
  idx <- 0:L
  s2 * phi^abs(outer(idx, idx, "-"))
}
params <- function(phi_z, A, phi_u, C) {
  a  <- A * (1 - phi_z^2); c <- C * (1 - phi_u^2)
  m0 <- a * (1 + phi_u^2) + c * (1 + phi_z^2)
  m1 <- -(a * phi_u + c * phi_z)
  rho   <- -m1 / m0
  theta <- if (rho == 0) 0 else (1 - sqrt(1 - 4 * rho^2)) / (2 * rho)
  s2    <- m0 / (1 + theta^2)                     # MA(1) innovation variance
  c0 <- (a / s2) * (1 - 2 * phi_u * theta + phi_u^2) / (1 - theta^2)
  K  <- (a / s2) * (theta - phi_u) * (1 - phi_u * theta) / (1 - theta^2)
  list(theta = theta, c0 = c0, K = K, a = a, c = c)
}
t_entry <- function(m, p) ifelse(m == 0, p$c0, p$K * p$theta^(abs(m) - 1))
T_inf <- function(L, p) {
  idx <- 0:L
  matrix(t_entry(outer(idx, idx, "-"), p), L + 1, L + 1)
}
## numerical Fourier coefficients of r(w) = f_Z / f_W
ar1_spec <- function(w, phi, s2) s2 * (1 - phi^2) / (2 * pi * (1 - 2 * phi * cos(w) + phi^2))
fourier_r <- function(mmax, phi_z, A, phi_u, C) {
  w  <- 2 * pi * (0:(N_FREQ - 1)) / N_FREQ
  fz <- ar1_spec(w, phi_z, A); fu <- ar1_spec(w, phi_u, C)
  r  <- fz / (fz + fu)
  sapply(0:mmax, function(m) mean(r * cos(m * w)))
}

## ---- 2. Grid check --------------------------------------------------------
grid <- expand.grid(L = L_GRID, phi_z = PHI_Z, phi_u = PHI_U, var_u = VAR_U)
out  <- vector("list", nrow(grid))
for (k in seq_len(nrow(grid))) {
  g  <- grid[k, ]
  L  <- g$L
  p  <- params(g$phi_z, VAR_Z, g$phi_u, g$var_u)
  Sz <- sigma_ar1(L, g$phi_z, VAR_Z)
  Sw <- Sz + sigma_ar1(L, g$phi_u, g$var_u)
  B  <- solve(Sw, Sz)
  Ti <- T_inf(L, p)
  R  <- B - Ti
  j  <- 0:L
  V  <- cbind(p$theta^j, p$theta^(L - j),
              as.numeric(j == 0), as.numeric(j == L))
  resid <- qr.resid(qr(V, tol = 1e-12), R)
  sv    <- svd(R, nu = 0, nv = 0)$d
  rk    <- sum(sv > max(1e-10, RANK_TOL * max(sv)))   # absolute and relative tolerance
  fr    <- fourier_r(min(L, 30), g$phi_z, VAR_Z, g$phi_u, g$var_u)
  sym_err <- max(abs(fr - t_entry(0:min(L, 30), p)))
  lag10 <- if (L >= 20) max(abs(R[11, ])) else NA
  out[[k]] <- data.frame(g, theta = p$theta, c0 = p$c0, K = p$K,
    symbol_err = sym_err,
    span_resid = max(abs(resid)),
    rank_R = rk,
    max_abs_R = max(abs(R)),
    max_abs_R_row_lag10 = lag10,
    sign_K_ok = if (abs(g$phi_z - g$phi_u) < SIGN_TOL) abs(p$K) < SIGN_TOL else
                  sign(p$K) == sign(g$phi_z - g$phi_u))
}
out <- do.call(rbind, out)
out$pass_span   <- out$span_resid < TOL
out$pass_symbol <- out$symbol_err < 1e-6       # limited by frequency grid
write.csv(out, file.path(OUT_DIR, "full_operator_check.csv"), row.names = FALSE)

## ---- 3. Figure: where R lives ---------------------------------------------
theme_set(theme_bw(base_size = 10))
sel <- data.frame(phi_z = c(0.9, 0.3), phi_u = c(0, 0.98), lab = c("rough error", "smooth error"))
Lf  <- 84
hm  <- do.call(rbind, lapply(seq_len(nrow(sel)), function(k) {
  p  <- params(sel$phi_z[k], VAR_Z, sel$phi_u[k], 1)
  Sz <- sigma_ar1(Lf, sel$phi_z[k], VAR_Z)
  B  <- solve(Sz + sigma_ar1(Lf, sel$phi_u[k], 1), Sz)
  R  <- B - T_inf(Lf, p)
  data.frame(case = sprintf("%s: phi_z %.1f, phi_u %.2f", sel$lab[k], sel$phi_z[k], sel$phi_u[k]),
             est_lag = rep(0:Lf, times = Lf + 1), true_lag = rep(0:Lf, each = Lf + 1),
             log10_absR = log10(pmax(abs(as.vector(R)), 1e-16)))
}))
pB1 <- ggplot(hm, aes(true_lag, est_lag, fill = log10_absR)) +
  geom_raster() + scale_y_reverse() +
  scale_fill_viridis_c(limits = c(-16, 0), oob = scales::squish) +
  facet_wrap(~ case) +
  labs(x = "True lag contributing", y = "Estimated lag", fill = "log10 |R|",
       title = "Boundary part R = B - T_inf (L = 84, var_u = 1)")
ggsave(file.path(FIG_DIR, "figB1_boundary_part.png"), pB1, width = 10, height = 4.5, dpi = 200)

## ---- 4. Console summary ----------------------------------------------------
cat("\nSpan residual < ", TOL, ": ", sum(out$pass_span), " of ", nrow(out),
    "; max ", signif(max(out$span_resid), 3), "\n", sep = "")
cat("Max rank of R:", max(out$rank_R), " (rank table below)\n"); print(table(out$rank_R))
cat("Symbol coefficients (c0, K) vs numerical Fourier: max error",
    signif(max(out$symbol_err), 3), "\n")
cat("Sign of K matches sign(phi_z - phi_u):", sum(out$sign_K_ok), "of", nrow(out), "\n")
cat("max |R| in row lag 10, by L (phi_z 0.9, phi_u 0, var_u 1):\n")
print(subset(out, phi_z == 0.9 & phi_u == 0 & var_u == 1 & L >= 28)[, c("L", "max_abs_R_row_lag10")])
cat("\nProportional cells (phi_z == phi_u): max_abs_R and rank\n")
print(subset(out, abs(phi_z - phi_u) < SIGN_TOL,
             select = c(L, phi_z, var_u, max_abs_R, rank_R)))

## ---- 5. Closed form for the full operator (Section 3 of notes) ------------
closed_B <- function(L, phi_z, A, phi_u, C) {
  p  <- params(phi_z, A, phi_u, C)
  Ti <- T_inf(L, p)
  if (abs(p$K) < 1e-14) return(list(B = Ti, D = 0))
  th <- p$theta; K <- p$K; j <- 0:L
  mu  <- function(phi) phi / (phi - th)
  nu  <- function(phi) phi * th^(L + 1) / (1 - phi * th)
  lam <- function(phi) K * phi / (1 - phi * th)
  dmu <- mu(phi_z) - mu(phi_u); dnu <- nu(phi_z) - nu(phi_u)
  dla <- lam(phi_z) - lam(phi_u)
  den <- dmu^2 - dnu^2
  pp <- dla * dmu / den
  qq <- dla * dnu / den
  ee <- lam(phi_z) - pp * mu(phi_z) + qq * nu(phi_z)
  ff <- pp * nu(phi_z) - qq * mu(phi_z)
  g  <- pp * th^j + qq * th^(L - j) + ee * (j == 0) + ff * (j == L)
  R  <- outer(g, th^j) + outer(rev(g), th^(L - j))
  list(B = Ti + R, D = sum(g) - K / (1 - th))
}
## Stage A1 boundary coefficient, for the consistency check
D_stageA1 <- function(L, phi_z, A, phi_u, C) {
  if (abs(phi_z - phi_u) < 1e-12) return(0)
  p  <- params(phi_z, A, phi_u, C); th <- p$theta
  VW <- A * (1 + phi_z) / (1 - phi_z) + C * (1 + phi_u) / (1 - phi_u)
  kap <- function(phi) phi / (phi - th) - phi * th^(L + 1) / (1 - phi * th)
  b <- (1 / VW) * (phi_z / (1 - phi_z) - phi_u / (1 - phi_u)) / (kap(phi_z) - kap(phi_u))
  A * b * th * (1 - phi_z^2) / ((th - phi_z) * (1 - phi_z * th))
}
cb_err <- numeric(nrow(grid)); dd_err <- numeric(nrow(grid))
for (k in seq_len(nrow(grid))) {
  g  <- grid[k, ]
  Sz <- sigma_ar1(g$L, g$phi_z, VAR_Z)
  B  <- solve(Sz + sigma_ar1(g$L, g$phi_u, g$var_u), Sz)
  cf <- closed_B(g$L, g$phi_z, VAR_Z, g$phi_u, g$var_u)
  cb_err[k] <- max(abs(B - cf$B))
  dd_err[k] <- abs(cf$D - D_stageA1(g$L, g$phi_z, VAR_Z, g$phi_u, g$var_u))
}
out$closed_B_err <- cb_err
out$D_consistency_err <- dd_err
write.csv(out, file.path(OUT_DIR, "full_operator_check.csv"), row.names = FALSE)
cat("\nClosed-form B vs direct solve:", sum(cb_err < TOL), "of", nrow(grid),
    "within", TOL, "; max error", signif(max(cb_err), 3), "\n")
cat("D_L from full operator vs Stage A1: max difference", signif(max(dd_err), 3), "\n")
cat("Corrected rank table:\n"); print(table(out$rank_R))

## Near equal persistence: numerical stability of the closed form
near <- expand.grid(L = c(28, 140), phi = c(0.3, 0.9), gap = c(1e-2, 1e-4, 1e-6, 1e-8),
                    side = c(-1, 1), var_u = 1)
near$phi_u <- near$phi + near$side * near$gap
near$closed_B_err <- sapply(seq_len(nrow(near)), function(k) {
  n  <- near[k, ]
  Sz <- sigma_ar1(n$L, n$phi, VAR_Z)
  B  <- solve(Sz + sigma_ar1(n$L, n$phi_u, n$var_u), Sz)
  max(abs(B - closed_B(n$L, n$phi, VAR_Z, n$phi_u, n$var_u)$B))
})
write.csv(near, file.path(OUT_DIR, "near_equal_stability.csv"), row.names = FALSE)
cat("\nNear equal persistence, max closed-form B error by gap:\n")
print(aggregate(closed_B_err ~ gap, near, max))

writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
