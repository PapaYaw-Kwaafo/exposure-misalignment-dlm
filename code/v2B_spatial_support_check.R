## =====================================================================
## v2B_spatial_support_check.R
## Version 2 Stage B.
## Lag distortion from spatial support mismatch: point exposure X versus
## cell-average exposure W, for a sum of separable space-time components
## (exponential in space, AR(1) in time), with optional AR(1) retrieval error.
## Checks Results B1 to B3 against direct solves and maps lambda_k.
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "v2B_spatial_support")
FIG_DIR     <- file.path(OUT_DIR, "figures")

N_QUAD     <- 50                       # quadrature points per side of the cell
RANGE_GRID <- c(0.1, 0.2, 0.3, 0.5, 1, 2, 4, 10)   # range / cell side
POSITIONS  <- data.frame(pos = c("centre", "edge", "corner"),
                         x = c(0.5, 0.5, 0.05), y = c(0.5, 0.05, 0.05))
L_MAIN       <- 42
TRUE_SUPPORT <- 27
TOL          <- 1e-9

## Section 3 scenario grid (two-scale field)
RHO1   <- 4;     PHI1 <- 0.97          # large scale: range in cells, AR(1)
RHO2   <- c(0.1, 0.3, 1)               # small scale range in cells
PHI2   <- c(0.5, 0.8)
SHARE2 <- c(0.1, 0.5)                  # sigma_2^2 / (sigma_1^2 + sigma_2^2)

for (p in c("ggplot2")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)

## ---- 1. Spatial weights by quadrature --------------------------------------
u  <- (seq_len(N_QUAD) - 0.5) / N_QUAD
P  <- as.matrix(expand.grid(x = u, y = u))           # quadrature nodes in unit cell
DP <- as.matrix(dist(P))                              # pairwise distances (reused)
spatial_weights <- function(rho, x0, y0) {
  abar <- mean(exp(-DP / rho))
  bbar <- mean(exp(-sqrt((P[, 1] - x0)^2 + (P[, 2] - y0)^2) / rho))
  c(abar = abar, bbar = bbar, lambda = bbar / abar)
}
sw <- do.call(rbind, lapply(seq_len(nrow(POSITIONS)), function(i) {
  do.call(rbind, lapply(RANGE_GRID, function(r) {
    w <- spatial_weights(r, POSITIONS$x[i], POSITIONS$y[i])
    data.frame(pos = POSITIONS$pos[i], range_over_cell = r, t(w))
  }))
}))
write.csv(sw, file.path(OUT_DIR, "spatial_weights.csv"), row.names = FALSE)

## ---- 2. Stage A machinery (verified closed form) ----------------------------
sigma_ar1 <- function(L, phi, s2) { idx <- 0:L; s2 * phi^abs(outer(idx, idx, "-")) }
params <- function(phi_z, A, phi_u, C) {
  a  <- A * (1 - phi_z^2); c <- C * (1 - phi_u^2)
  m0 <- a * (1 + phi_u^2) + c * (1 + phi_z^2)
  m1 <- -(a * phi_u + c * phi_z)
  rho   <- -m1 / m0
  theta <- if (rho == 0) 0 else (1 - sqrt(1 - 4 * rho^2)) / (2 * rho)
  s2 <- m0 / (1 + theta^2)
  list(theta = theta,
       c0 = (a / s2) * (1 - 2 * phi_u * theta + phi_u^2) / (1 - theta^2),
       K  = (a / s2) * (theta - phi_u) * (1 - phi_u * theta) / (1 - theta^2))
}
T_inf <- function(L, p) {
  idx <- 0:L; m <- outer(idx, idx, "-")
  matrix(ifelse(m == 0, p$c0, p$K * p$theta^(abs(m) - 1)), L + 1, L + 1)
}
B_A <- function(L, phi_z, A, phi_u, C) {        # Stage A closed form
  p  <- params(phi_z, A, phi_u, C); Ti <- T_inf(L, p)
  if (abs(p$K) < 1e-14) return(Ti)
  th <- p$theta; K <- p$K; j <- 0:L
  mu  <- function(phi) phi / (phi - th)
  nu  <- function(phi) phi * th^(L + 1) / (1 - phi * th)
  lam <- function(phi) K * phi / (1 - phi * th)
  dmu <- mu(phi_z) - mu(phi_u); dnu <- nu(phi_z) - nu(phi_u)
  dla <- lam(phi_z) - lam(phi_u); den <- dmu^2 - dnu^2
  pp <- dla * dmu / den; qq <- dla * dnu / den
  ee <- lam(phi_z) - pp * mu(phi_z) + qq * nu(phi_z)
  ff <- pp * nu(phi_z) - qq * mu(phi_z)
  g  <- pp * th^j + qq * th^(L - j) + ee * (j == 0) + ff * (j == L)
  Ti + outer(g, th^j) + outer(rev(g), th^(L - j))
}

## ---- 3. Direct construction and checks of B1, B2, B3 ------------------------
## comps: list of (sigma2, rho, phi); eps: c(sigma2, phi) or NULL
direct_B <- function(L, comps, pos, eps = NULL) {
  VW <- matrix(0, L + 1, L + 1); CWX <- VW; lam <- numeric(length(comps))
  for (k in seq_along(comps)) {
    w  <- spatial_weights(comps[[k]]["rho"], pos$x, pos$y)
    Sk <- sigma_ar1(L, comps[[k]]["phi"], 1)
    VW  <- VW  + comps[[k]]["sigma2"] * w["abar"] * Sk
    CWX <- CWX + comps[[k]]["sigma2"] * w["bbar"] * Sk
    lam[k] <- w["lambda"]
  }
  if (!is.null(eps)) VW <- VW + sigma_ar1(L, eps["phi"], eps["sigma2"])
  list(B = solve(VW, CWX), lambda = lam)
}
comp <- function(sigma2, rho, phi) c(sigma2 = sigma2, rho = rho, phi = phi)

checks <- list()
for (i in seq_len(nrow(POSITIONS))) {
  pos <- POSITIONS[i, ]
  for (L in c(10, 42)) {
    ## B1: one component, no retrieval error
    c1 <- comp(1, 0.5, 0.9)
    d  <- direct_B(L, list(c1), pos)
    checks[[length(checks) + 1]] <- data.frame(result = "B1", pos = pos$pos, L = L,
      err = max(abs(d$B - d$lambda[1] * diag(L + 1))))
    ## B2: two components
    c1 <- comp(0.7, 4, 0.97); c2 <- comp(0.3, 0.3, 0.6)
    d  <- direct_B(L, list(c1, c2), pos)
    w1 <- spatial_weights(4, pos$x, pos$y); w2 <- spatial_weights(0.3, pos$x, pos$y)
    BA <- B_A(L, 0.6, 0.3 * w2["abar"], 0.97, 0.7 * w1["abar"])
    pred <- d$lambda[1] * diag(L + 1) + (d$lambda[2] - d$lambda[1]) * BA
    checks[[length(checks) + 1]] <- data.frame(result = "B2", pos = pos$pos, L = L,
      err = max(abs(d$B - pred)))
    ## B3: one component plus AR(1) retrieval error
    c1 <- comp(1, 2, 0.9); ep <- c(sigma2 = 0.3, phi = 0.5)
    d  <- direct_B(L, list(c1), pos, eps = ep)
    w1 <- spatial_weights(2, pos$x, pos$y)
    pred <- d$lambda[1] * B_A(L, 0.9, w1["abar"], 0.5, 0.3)
    checks[[length(checks) + 1]] <- data.frame(result = "B3", pos = pos$pos, L = L,
      err = max(abs(d$B - pred)))
  }
}
checks <- do.call(rbind, checks)
checks$pass <- checks$err < TOL
write.csv(checks, file.path(OUT_DIR, "result_checks.csv"), row.names = FALSE)

## ---- 4. Two-scale scenarios: how much distortion? ---------------------------
lag_shapes <- function(L) {
  l <- 0:L
  s <- list(decay = exp(-l / 5), delayed = exp(-(l - 10)^2 / (2 * 3^2)),
            wide = plogis(l - 3) * plogis(20 - l))
  lapply(s, function(b) { b[l > TRUE_SUPPORT] <- 0; b / max(abs(b)) })
}
centroid <- function(b) { l <- seq_along(b) - 1; sum(l * abs(b)) / sum(abs(b)) }
shp <- lag_shapes(L_MAIN)
scen <- expand.grid(pos = POSITIONS$pos, rho2 = RHO2, phi2 = PHI2, share2 = SHARE2,
                    stringsAsFactors = FALSE)
res <- list()
for (k in seq_len(nrow(scen))) {
  s   <- scen[k, ]
  pos <- POSITIONS[POSITIONS$pos == s$pos, ]
  d   <- direct_B(L_MAIN, list(comp(1 - s$share2, RHO1, PHI1),
                               comp(s$share2, s$rho2, s$phi2)), pos)
  for (nm in names(shp)) {
    b  <- shp[[nm]]; bs <- as.vector(d$B %*% b)
    res[[length(res) + 1]] <- data.frame(s, shape = nm,
      lambda1 = d$lambda[1], lambda2 = d$lambda[2],
      cum_ratio = sum(bs) / sum(b),
      peak_ratio = max(abs(bs)) / max(abs(b)),
      centroid_shift = centroid(bs) - centroid(b),
      shape_dist = sqrt(sum((bs / sum(bs) - b / sum(b))^2)) / sqrt(sum((b / sum(b))^2)))
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(OUT_DIR, "two_scale_scenarios.csv"), row.names = FALSE)

## ---- 5. Figures -----------------------------------------------------------
theme_set(theme_bw(base_size = 10))
pC1 <- ggplot(sw, aes(range_over_cell, lambda, colour = pos)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_line() + geom_point() + scale_x_log10() +
  labs(x = "Spatial range / cell side (log scale)", y = "lambda = bbar / abar",
       colour = "Point position",
       title = "Point-on-cell regression slope by component range and position")
ggsave(file.path(FIG_DIR, "figC1_lambda.png"), pC1, width = 7, height = 4, dpi = 200)

pC2 <- ggplot(subset(res, shape == "delayed"),
              aes(rho2, shape_dist, colour = pos, linetype = factor(phi2))) +
  geom_line() + geom_point() + scale_x_log10() +
  facet_wrap(~ share2, labeller = label_both) +
  labs(x = "Small-scale range / cell side (log scale)",
       y = "Relative shape distortion (normalised curves)",
       colour = "Position", linetype = "phi_2",
       title = "Two-scale field, delayed lag curve: shape distortion from support mismatch")
ggsave(file.path(FIG_DIR, "figC2_shape_distortion.png"), pC2, width = 9, height = 4, dpi = 200)

## ---- 6. Console summary ----------------------------------------------------
cat("\nResult checks (B1, B2, B3):", sum(checks$pass), "of", nrow(checks),
    "within", TOL, "; max error", signif(max(checks$err), 3), "\n")
print(aggregate(err ~ result, checks, max))
cat("\nlambda by range and position:\n")
print(reshape(sw[, c("pos", "range_over_cell", "lambda")], idvar = "range_over_cell",
              timevar = "pos", direction = "wide"), row.names = FALSE)
cat("\nTwo-scale scenarios, delayed curve:\n")
print(subset(res, shape == "delayed",
             select = c(pos, rho2, phi2, share2, lambda1, lambda2, cum_ratio,
                        peak_ratio, centroid_shift, shape_dist)), row.names = FALSE, digits = 3)
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
