## =====================================================================
## v2A_column_sums_check.R
## Version 2 Stage A.
## Verifies the closed form for the column sums of the bias operator
##   s = t(B) %*% 1 = Sigma_Z Sigma_W^{-1} 1
##   s_j = r0 + D_L (theta^j + theta^(L - j)),  j = 0..L
## for AR(1) exposure and AR(1) classical error, against direct solves,
## and checks predicted cumulative ratios against v1 lag_metrics.csv.
## Derivation: Supplement S1.
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
V1_DIR      <- file.path(PROJECT_DIR, "output", "pop_bias_v1")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "v2A_column_sums")
FIG_DIR     <- file.path(OUT_DIR, "figures")

L_GRID   <- c(5, 10, 28, 42, 84, 140)
PHI_Z    <- c(0, 0.3, 0.7, 0.9, 0.95)
PHI_U    <- c(0, 0.3, 0.5, 0.9, 0.98)
VAR_U    <- c(0.25, 1, 4)
VAR_Z    <- 1
L_V1     <- 42                 # fitted lag in v1 main results
TRUE_SUPPORT <- 27             # as in v1
TOL      <- 1e-9               # pass threshold for closed form vs solve

for (p in c("ggplot2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Exact quantities by direct solve -----------------------------------
sigma_ar1 <- function(L, phi, s2) {
  idx <- 0:L
  s2 * phi^abs(outer(idx, idx, "-"))
}
exact_sums <- function(L, phi_z, A, phi_u, C) {
  Sz <- sigma_ar1(L, phi_z, A)
  Sw <- Sz + sigma_ar1(L, phi_u, C)
  B  <- solve(Sw, Sz)
  list(col = colSums(B), row = rowSums(B))
}

## ---- 2. Closed form ------------------------------------------------------
closed_form <- function(L, phi_z, A, phi_u, C) {
  a  <- A * (1 - phi_z^2); c <- C * (1 - phi_u^2)
  m0 <- a * (1 + phi_u^2) + c * (1 + phi_z^2)
  m1 <- -(a * phi_u + c * phi_z)
  rho   <- -m1 / m0
  theta <- if (rho == 0) 0 else (1 - sqrt(1 - 4 * rho^2)) / (2 * rho)
  VZ  <- A * (1 + phi_z) / (1 - phi_z)
  VW  <- VZ + C * (1 + phi_u) / (1 - phi_u)
  r0  <- VZ / VW
  tau <- 1 / VW
  j   <- 0:L
  if (abs(phi_z - phi_u) < 1e-12) {          # proportional case: D = 0
    D <- 0
  } else {
    kap <- function(phi) phi / (phi - theta) - phi * theta^(L + 1) / (1 - phi * theta)
    b <- tau * (phi_z / (1 - phi_z) - phi_u / (1 - phi_u)) / (kap(phi_z) - kap(phi_u))
    D <- A * b * theta * (1 - phi_z^2) / ((theta - phi_z) * (1 - phi_z * theta))
  }
  list(s = r0 + D * (theta^j + theta^(L - j)), r0 = r0, theta = theta, D = D)
}

## ---- 3. Grid check: closed form versus direct solve -------------------------
grid <- expand.grid(L = L_GRID, phi_z = PHI_Z, phi_u = PHI_U, var_u = VAR_U)
res  <- vector("list", nrow(grid))
for (k in seq_len(nrow(grid))) {
  g  <- grid[k, ]
  ex <- exact_sums(g$L, g$phi_z, VAR_Z, g$phi_u, g$var_u)
  cf <- closed_form(g$L, g$phi_z, VAR_Z, g$phi_u, g$var_u)
  res[[k]] <- data.frame(g, r0 = cf$r0, theta = cf$theta, D = cf$D,
    max_abs_err_col = max(abs(ex$col - cf$s)),
    max_abs_rowcol_gap = max(abs(ex$row - ex$col)),   # zero only if Sigma_Z, Sigma_U commute
    s0_exact = ex$col[1], s_mid_exact = ex$col[floor(g$L / 2) + 1])
}
res <- do.call(rbind, res)
res$pass <- res$max_abs_err_col < TOL
write.csv(res, file.path(OUT_DIR, "closed_form_check.csv"), row.names = FALSE)

## ---- 4. D_L convergence in L ------------------------------------------------
dconv <- unique(res[, c("L", "phi_z", "phi_u", "var_u", "D", "theta")])

## ---- 5. Cumulative ratios: prediction versus v1 output ----------------------
lag_shapes <- function(L) {
  l <- 0:L
  s <- list(decay = exp(-l / 5), delayed = exp(-(l - 10)^2 / (2 * 3^2)),
            wide = plogis(l - 3) * plogis(20 - l),
            biphasic = exp(-l / 3) - 0.4 * exp(-(l - 12)^2 / (2 * 4^2)))
  lapply(s, function(b) { b[l > TRUE_SUPPORT] <- 0; b / max(abs(b)) })
}
v1 <- read.csv(file.path(V1_DIR, "lag_metrics.csv"), stringsAsFactors = FALSE)
v1 <- subset(v1, error_type == "classical" & fit == "unconstrained")
shp <- lag_shapes(L_V1)
v1$cum_pred <- mapply(function(pz, pu, vu, sh) {
  cf <- closed_form(L_V1, pz, VAR_Z, pu, vu)
  b  <- shp[[sh]]
  sum(cf$s * b) / sum(b)
}, v1$phi_z, v1$phi_u, v1$var_u, v1$shape)
v1$abs_err <- abs(v1$cum_pred - v1$cum_ratio_vs_truth)
cum_check <- v1[, c("scenario_id", "phi_z", "phi_u", "var_u", "shape",
                    "r0_longrun", "cum_ratio_vs_truth", "cum_pred", "abs_err")]
write.csv(cum_check, file.path(OUT_DIR, "cumulative_prediction_check.csv"), row.names = FALSE)

## ---- 6. Figures -----------------------------------------------------------
theme_set(theme_bw(base_size = 10))

## Fig A1: exact column sums with closed form overlaid, L = 42, var_u = 1
sel <- expand.grid(phi_z = c(0.3, 0.9), phi_u = c(0, 0.5, 0.9, 0.98))
fa1 <- do.call(rbind, lapply(seq_len(nrow(sel)), function(k) {
  ex <- exact_sums(L_V1, sel$phi_z[k], VAR_Z, sel$phi_u[k], 1)
  cf <- closed_form(L_V1, sel$phi_z[k], VAR_Z, sel$phi_u[k], 1)
  data.frame(sel[k, ], j = 0:L_V1, exact = ex$col, closed = cf$s, row = ex$row, r0 = cf$r0)
}))
pA1 <- ggplot(fa1, aes(j)) +
  geom_hline(aes(yintercept = r0), colour = "grey60", linetype = "dashed") +
  geom_line(aes(y = row), colour = "#E69F00") +
  geom_point(aes(y = exact), size = 0.8) +
  geom_line(aes(y = closed), colour = "#0072B2") +
  facet_grid(phi_z ~ phi_u, labeller = label_both, scales = "free_y") +
  labs(x = "Lag j", y = "Sum of B",
       title = "Column sums: exact (points) and closed form (blue); row sums (orange); r(0) dashed")
ggsave(file.path(FIG_DIR, "figA1_column_sums.png"), pA1, width = 11, height = 5, dpi = 200)

## Fig A2: geometric decay of the lag 0 correction, L = 140
fa2 <- do.call(rbind, lapply(seq_len(nrow(sel)), function(k) {
  if (sel$phi_z[k] == sel$phi_u[k]) return(NULL)
  ex <- exact_sums(140, sel$phi_z[k], VAR_Z, sel$phi_u[k], 1)
  cf <- closed_form(140, sel$phi_z[k], VAR_Z, sel$phi_u[k], 1)
  j  <- 0:40
  data.frame(sel[k, ], j = j, dev = abs(ex$col[j + 1] - cf$r0),
             slope_line = abs(cf$D) * cf$theta^j)
}))
pA2 <- ggplot(fa2, aes(j)) +
  geom_point(aes(y = dev), size = 0.8) +
  geom_line(aes(y = slope_line), colour = "#0072B2") +
  scale_y_log10() +
  facet_grid(phi_z ~ phi_u, labeller = label_both) +
  labs(x = "Lag j", y = "|s_j - r(0)| (log scale)",
       title = "Lag 0 correction decays as |D| theta^j (blue), L = 140")
ggsave(file.path(FIG_DIR, "figA2_geometric_decay.png"), pA2, width = 11, height = 5, dpi = 200)

## Fig A3: D_L against L
pA3 <- ggplot(subset(dconv, var_u == 1 & phi_z != phi_u),
              aes(L, D, colour = factor(phi_u))) +
  geom_line() + geom_point() +
  facet_wrap(~ phi_z, labeller = label_both, nrow = 1, scales = "free_y") +
  labs(x = "Fitted maximum lag L", y = "D_L", colour = "phi_u",
       title = "Boundary coefficient D_L converges to a nonzero limit as L grows")
ggsave(file.path(FIG_DIR, "figA3_D_vs_L.png"), pA3, width = 11, height = 3.6, dpi = 200)

## ---- 7. Console summary ----------------------------------------------------
cat("\nClosed form vs direct solve:", sum(res$pass), "of", nrow(res),
    "within", TOL, "; max error", signif(max(res$max_abs_err_col), 3), "\n")
cat("Max cumulative prediction error vs v1:", signif(max(cum_check$abs_err), 3), "\n")
cat("Scenarios where row and column sums differ by > 1e-6:",
    sum(res$max_abs_rowcol_gap > 1e-6), "of", nrow(res), "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
