## =====================================================================
## d06_semisynthetic.R
## Step 6: semi-synthetic simulation (design: Supplement S7).
## The real exposure series are held fixed. A response is generated from the
## LOGGER (assumption C0),
##     Y_{s,t} = sum_{j=0..L} beta_j X_{s,t-j} + eps_{s,t},  eps iid N(0, sigma^2),
## and distributed lag regressions are fitted with the PRODUCT (and, as oracles,
## with the logger), all with subsite fixed effects.
##   Q1  unconstrained regression against the operator B = Sigma_W^-1 Sigma_WX
##   Q2  dlnm splines (lin x ns, logknots, df 5 and 8) against their oracles
##   Q3  monthly case (secondary), benchmark d05 at L = 12
## Rows: a (subsite, period) row enters a fit only if X and W are observed at all
## lags. Lags are built on a complete calendar grid per subsite (days, or calendar
## months), with NA for gaps, so gaps are never bridged.
## Fixed design: each model is QR-factorised once; replicate r uses the same
## standard normal noise for every model and product, scaled to each sigma.
## Checks 1, 2 and 4 are deterministic identities (the script stops on failure);
## check 3 (Monte Carlo agreement) raises flags only.
## Inputs:  output/d04_error/paired_primary.csv (d04)
##          output/d04d_pooled/B_pooled_long.csv (d04d, E1 daily)
##          output/d05_monthly/monthly_curves.csv (d05, E1 monthly)
## Outputs: output/d06_simulation/
## Runs:    diagnostic R = 20 (default); full run: R_SET <- 500 before source().
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PAIRED_CSV   <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
D04D_B_CSV   <- file.path(PROJECT_DIR, "output", "d04d_pooled", "B_pooled_long.csv")
D05_CURV_CSV <- file.path(PROJECT_DIR, "output", "d05_monthly", "monthly_curves.csv")
OUT_DIR      <- file.path(PROJECT_DIR, "output", "d06_simulation")
FIG_DIR      <- file.path(OUT_DIR, "figures")

R_REP        <- if (exists("R_SET")) R_SET else 20     # noise replicates
CHUNK        <- 50           # replicates generated at once
L            <- 42           # daily lags
LM           <- 12           # monthly lags (d05 primary window)
R2_SET       <- c(0.3, 0.1)  # share of Var(Y) explained by the noise-free signal; first is primary
DF_SPL       <- c(5, 8)      # daily lag spline df; first is primary
DF_SPL_M     <- 4            # monthly lag spline df
Q1_TOL       <- 0.02         # Q1 practical agreement criterion
Q2_HALF      <- 0.5          # Q2: spline distortion at least this share of the unconstrained one
MONTH_MIN_ROWS <- 500        # Q3 feasibility: subsite-months with complete 13-month histories, every product
MIN_DAYS_M   <- 20           # paired days for a valid month (d05 primary)
Z_FLAG       <- 4            # check 3 flags
SD_FLAG      <- 0.10
TOL_EXACT    <- 1e-8         # checks 1, 2, 4 and the E1 reproduction checks
MIN_PAIRS    <- 180          # as d04d (defines the 77 subsites)
POOL_MIN_N   <- 10           # as d04d (daily pooled covariances)
MIN_N_MONTH  <- 5            # as d05 (monthly pooled covariances)
SEED         <- 20261103
PRODUCTS     <- c("oisst", "coraltemp", "mur")
PROD_LABEL   <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")
PLOT_LAGS    <- 25

if (R_REP < 2) stop("R_SET must be at least 2")
if (LM != 12) stop("Monthly reference curves are defined for LM = 12 (as d05)")
nrm <- function(b) b / sum(b)
jj <- 0:L; jm <- 0:LM
REF_D <- list(                                          # identical to d04b to d04e
  spike3  = nrm(as.numeric(jj == 3)),
  peak3   = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))),
  decay   = nrm(0.8^jj),
  delay10 = nrm(exp(-(jj - 10)^2 / (2 * 3^2))))
REF_MO <- list(                                         # identical to d05 at L = 12
  spike1  = nrm(as.numeric(jm == 1)),
  peak2   = nrm(exp(-(jm - 2)^2 / 2)),
  decay   = nrm(0.6^jm),
  delayed = nrm(exp(-(jm - 6)^2 / (2 * 1.5^2))))
## Key distortions for the Q2 rule (d04d daily; d05 monthly); cum_ratio is key for every curve
KEY_D  <- list(c("peak3", "d_lag0"), c("decay", "d_lag1"))
KEY_MO <- list(c("decay", "d_lag1"), c("spike1", "d_lag1"))

for (p in c("data.table", "ggplot2", "dlnm"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2); library(dlnm); library(splines)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d06_log.txt"), split = TRUE)
cat("d06 semi-synthetic simulation |", format(Sys.time()), "| replicates R =", R_REP, "\n")
cat(R.version.string, "| dlnm", as.character(packageVersion("dlnm")), "| data.table", as.character(packageVersion("data.table")), "\n\n")
T0 <- Sys.time()
tick <- function(msg) cat(sprintf("[%.1f min] %s\n", as.numeric(difftime(Sys.time(), T0, units = "mins")), msg))

## ---- 1. Functions ------------------------------------------------------------
mets <- function(b, beta) c(cum_ratio = sum(b) / sum(beta), d_lag0 = b[1] - beta[1], d_lag1 = b[2] - beta[2])
r3 <- function(dt) dt[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]

## Pooled covariances, exactly as d04d (daily) and d05 (monthly)
lagstat <- function(A, B, h, minn) {
  n <- length(A); if (abs(h) >= n) return(c(NA_real_, 0))
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v); k <- sum(ok)
  if (k < minn) return(c(NA_real_, k))
  u <- u[ok]; v <- v[ok]; c(mean((u - mean(u)) * (v - mean(v))), k)
}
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
pool <- function(S, ip) {                              # pair-weighted pooling, every subsite weight 1
  pl <- function(C, N) { bad <- is.na(C[, ip, ]); w <- N[, ip, ]; w[bad] <- 0
    colSums(w * ifelse(bad, 0, C[, ip, ])) / colSums(w) }
  list(gw = pl(S$CW, S$NW), gxw = pl(S$CX, S$NX), H = S$H)
}
cov_mats <- function(pd, Lm) {
  g0 <- pd$gw[1:(Lm + 1)]; gx <- pd$gxw[(pd$H + 1 - Lm):(pd$H + 1 + Lm)]
  hij <- outer(0:Lm, 0:Lm, function(i, j) j - i)
  list(Sw = toeplitz(g0), Swx = matrix(gx[hij + Lm + 1], Lm + 1))
}
## Lag basis matrix C, (Lm + 1) x df, as used by the dlnm cross-basis
lag_basis <- function(Lm, df) {
  b <- onebasis(0:Lm, fun = "ns", knots = logknots(Lm, df = df), intercept = TRUE)
  C <- matrix(as.numeric(b), nrow = Lm + 1)
  if (ncol(C) != df) stop("Lag basis has ", ncol(C), " columns, expected ", df)
  C
}
## Within-subsite demeaning; g is an integer code 1..k with every code present
demean <- function(M, g) { M <- as.matrix(M); M - (rowsum(M, g, reorder = TRUE) / tabulate(g))[g, , drop = FALSE] }

## Lag matrices on the calendar grid. The grid is complete and ordered by subsite and
## position, so row r - j is lag j of row r whenever pos >= j.
lag_rows <- function(grid, wcol, xcol, Lm) {
  cand <- which(grid$pos >= Lm)
  lapply(seq_len(nP), function(ip) {
    xv <- grid[[xcol[ip]]]; wv <- grid[[wcol[ip]]]
    XL <- vapply(0:Lm, function(j) xv[cand - j], numeric(length(cand)))
    WL <- vapply(0:Lm, function(j) wv[cand - j], numeric(length(cand)))
    ok <- rowSums(is.na(XL)) == 0 & rowSums(is.na(WL)) == 0
    list(rows = cand[ok], XL = XL[ok, , drop = FALSE], WL = WL[ok, , drop = FALSE])
  })
}

## Set up one scale: designs, QR factorisations, noise-free targets, checks 1, 2, 4
setup_scale <- function(grid, wcol, xcol, Lm, REFs, dfs, LR) {
  Bm <- do.call(cbind, REFs)
  Cs <- setNames(lapply(dfs, function(d) lag_basis(Lm, d)), paste0("S", dfs))
  out <- list(); chk <- list()
  for (ip in seq_len(nP)) {
    p <- PRODUCTS[ip]; rows <- LR[[ip]]$rows
    g <- as.integer(factor(grid$site[rows])); n <- length(rows); nsg <- max(g)
    Xd <- demean(LR[[ip]]$XL, g); Wd <- demean(LR[[ip]]$WL, g)
    Y0d <- Xd %*% Bm                                     # demeaned noise-free responses, n x curves
    ## Check 4: sample projection identity
    Bs <- solve(crossprod(Wd) / n, crossprod(Wd, Xd) / n)
    designs <- c(list(`U-W` = list(D = Wd, Mp = diag(Lm + 1))),
                 setNames(lapply(Cs, function(C) list(D = Wd %*% C, Mp = C)), paste0(names(Cs), "-W")),
                 list(`U-X` = list(D = Xd, Mp = diag(Lm + 1))),
                 setNames(lapply(Cs, function(C) list(D = Xd %*% C, Mp = C)), paste0(names(Cs), "-X")))
    rm(Xd, Wd)
    mods <- list()
    for (mn in names(designs)) {
      D <- designs[[mn]]$D; Mp <- designs[[mn]]$Mp; pd <- ncol(D)
      q <- qr(D)
      if (q$rank < pd || !identical(q$pivot, seq_len(pd))) stop("Design ", mn, " for ", p, " is rank deficient")
      XtXi <- chol2inv(qr.R(q)); th0 <- qr.coef(q, Y0d); r0 <- qr.resid(q, Y0d)
      mods[[mn]] <- list(q = q, Mp = Mp, p = pd, th0 = th0, cur0 = Mp %*% th0, r0 = r0, r0ss = colSums(r0^2),
                         V = Mp %*% XtXi %*% t(Mp), dfres = n - pd - nsg)
      designs[[mn]] <- NULL
    }
    c1 <- max(abs(mods$`U-X`$cur0 - Bm))
    c4 <- max(abs(Bs %*% Bm - mods$`U-W`$cur0))
    ## Check 2: dlnm cross-basis on the calendar grid (group = subsite) against W lags x C.
    ## Only subsites with at least one usable row are passed (dlnm requires each group to be longer than L).
    keep <- which(grid$site %in% unique(grid$site[rows])); rk <- match(rows, keep)
    c2 <- sapply(dfs, function(d) {
      cb <- crossbasis(grid[[wcol[ip]]][keep], lag = Lm, argvar = list(fun = "lin"),
                       arglag = list(fun = "ns", knots = logknots(Lm, df = d), intercept = TRUE), group = grid$site[keep])
      cbm <- matrix(as.numeric(cb), nrow = nrow(cb))[rk, , drop = FALSE]
      if (anyNA(cbm)) stop("dlnm cross-basis has NA in rows with complete histories")
      cur <- Cs[[paste0("S", d)]] %*% qr.coef(qr(demean(cbm, g)), Y0d)
      max(abs(cur - mods[[paste0("S", d, "-W")]]$cur0)) })
    sig <- sqrt(outer(colMeans(Y0d^2), (1 - R2_SET) / R2_SET))   # curves x R2 levels
    out[[p]] <- list(rows = rows, g = g, n = n, nsites = nsg, mods = mods, sig = sig)
    chk[[p]] <- data.table(product = p, rows = n, subsites = nsg, check1_UX_vs_beta = c1,
                           check2_dlnm = max(c2), check4_projection = c4)
  }
  chk <- rbindlist(chk)
  print(chk[, lapply(.SD, function(x) if (is.numeric(x) && max(abs(x)) < 1) signif(x, 3) else x)])
  if (any(chk$check1_UX_vs_beta > TOL_EXACT)) stop("Check 1 failed: the logger oracle does not recover beta")
  if (any(chk$check2_dlnm > TOL_EXACT))       stop("Check 2 failed: dlnm cross-basis differs from W lags x C")
  if (any(chk$check4_projection > TOL_EXACT)) stop("Check 4 failed: E2 differs from the same-row operator")
  cat("Checks 1, 2 and 4 passed (tolerance", TOL_EXACT, ")\n")
  list(prod = out, Bm = Bm, Cs = Cs, Lm = Lm, REFs = REFs, dfs = dfs, checks = chk)
}

## Noise replicates: store, per model, G = coefficients for unit noise (p x R),
## the residual sum of squares of unit noise, and r0' eps (curves x R).
run_reps <- function(S, R, seed) {
  set.seed(seed)
  U <- sort(unique(unlist(lapply(S$prod, `[[`, "rows"))))
  idx <- lapply(S$prod, function(o) match(o$rows, U))
  nC <- ncol(S$Bm)
  RP <- lapply(S$prod, function(o) lapply(o$mods, function(m)
    list(G = matrix(NA_real_, m$p, R), ss = rep(NA_real_, R), cr = matrix(NA_real_, nC, R))))
  done <- 0
  while (done < R) {
    k <- min(CHUNK, R - done); cols <- done + seq_len(k)
    E <- matrix(rnorm(length(U) * k), length(U), k)
    for (p in names(S$prod)) {
      o <- S$prod[[p]]; Ed <- demean(E[idx[[p]], , drop = FALSE], o$g)
      for (mn in names(o$mods)) { m <- o$mods[[mn]]
        RP[[p]][[mn]]$G[, cols]  <- qr.coef(m$q, Ed)
        RP[[p]][[mn]]$ss[cols]   <- colSums(qr.resid(m$q, Ed)^2)
        RP[[p]][[mn]]$cr[, cols] <- crossprod(m$r0, Ed) }
    }
    done <- done + k
  }
  RP
}

## Replicate summaries (metrics and per-lag curves)
summarise_scale <- function(S, RP, R, scale) {
  rs <- list(); cs <- list(); Lm <- S$Lm
  A <- cbind(cum = 1, lag0 = as.numeric(0:Lm == 0), lag1 = as.numeric(0:Lm == 1))   # metric order
  for (p in names(S$prod)) { o <- S$prod[[p]]
    for (mn in names(o$mods)) { m <- o$mods[[mn]]; rp <- RP[[p]][[mn]]
      va <- colSums(A * (m$V %*% A)); tq <- qt(0.975, m$dfres)
      for (ci in seq_len(ncol(S$Bm))) { beta <- S$Bm[, ci]; cv <- names(S$REFs)[ci]
        for (ir in seq_along(R2_SET)) { sg <- o$sig[ci, ir]
          cur <- m$Mp %*% (m$th0[, ci] + sg * rp$G)                    # (Lm + 1) x R
          s2h <- (m$r0ss[ci] + 2 * sg * rp$cr[ci, ] + sg^2 * rp$ss) / m$dfres
          est <- rbind(cum_ratio = colSums(cur) / sum(beta), d_lag0 = cur[1, ] - beta[1], d_lag1 = cur[2, ] - beta[2])
          tg <- mets(m$cur0[, ci], beta); e0 <- c(1, 0, 0)
          sd_ex <- sg * sqrt(va) / c(sum(beta), 1, 1)
          cover  <- abs(crossprod(A, cur) - as.numeric(crossprod(A, beta))) <= tq * sqrt(outer(va, s2h))
          coverT <- abs(crossprod(A, cur) - as.numeric(crossprod(A, m$cur0[, ci]))) <= tq * sqrt(outer(va, s2h))
          mu <- rowMeans(est)
          rs[[length(rs) + 1]] <- data.table(scale = scale, model = mn, product = p, curve = cv, r2 = R2_SET[ir],
            metric = names(tg), E0 = e0, target = tg, mean = mu, sd = apply(est, 1, sd), sd_exact = sd_ex,
            rmse_E0 = sqrt(rowMeans((est - e0)^2)), rmse_target = sqrt(rowMeans((est - tg)^2)),
            z = (mu - tg) / (sd_ex / sqrt(R)), coverage_truth = rowMeans(cover),
            coverage_target = rowMeans(coverT), R = R)
          sdl <- sg * sqrt(diag(m$V)); mul <- rowMeans(cur)
          cs[[length(cs) + 1]] <- data.table(scale = scale, model = mn, product = p, curve = cv, r2 = R2_SET[ir],
            lag = 0:Lm, true = beta, target = as.numeric(m$cur0[, ci]), mean = mul, sd = apply(cur, 1, sd),
            sd_exact = sdl, z = (mul - m$cur0[, ci]) / (sdl / sqrt(R)))
        }
      }
    }
  }
  list(rs = rbindlist(rs), cs = rbindlist(cs))
}

## Targets in wide form: product, curve, lag, true, E0, E1, E1C_df*, E2, E2C_df*, E2CX_df*, oracle_UX
target_wide <- function(S, E1, E1C) {
  rbindlist(lapply(PRODUCTS, function(p) { o <- S$prod[[p]]
    rbindlist(lapply(seq_len(ncol(S$Bm)), function(ci) {
      dt <- data.table(product = p, curve = names(S$REFs)[ci], lag = 0:S$Lm, true = S$Bm[, ci], E0 = S$Bm[, ci],
                       E1 = as.numeric(E1[[p]][, ci]), E2 = as.numeric(o$mods$`U-W`$cur0[, ci]))
      for (d in S$dfs) { k <- paste0("S", d)
        set(dt, j = paste0("E1C_df", d),  value = as.numeric(E1C[[p]][[k]][, ci]))
        set(dt, j = paste0("E2C_df", d),  value = as.numeric(o$mods[[paste0(k, "-W")]]$cur0[, ci]))
        set(dt, j = paste0("E2CX_df", d), value = as.numeric(o$mods[[paste0(k, "-X")]]$cur0[, ci])) }
      dt[, oracle_UX := as.numeric(o$mods$`U-X`$cur0[, ci])][] })) }))
}
target_metrics <- function(TW) {
  TL <- melt(TW, id.vars = c("product", "curve", "lag", "true"), variable.name = "target", value.name = "b")
  setorder(TL, product, curve, target, lag)
  MT <- TL[, { m <- mets(b, true); .(metric = names(m), value = m) }, by = .(product, curve, target)]
  dcast(MT, product + curve + metric ~ target, value.var = "value")
}
E1C_from <- function(Sw, Swx, Bm, Cs) lapply(Cs, function(C) C %*% solve(t(C) %*% Sw %*% C, t(C) %*% Swx %*% Bm))

q1_table <- function(MW) MW[, .(product, curve, metric, E0, E1, E2, diff_E2_E1 = E2 - E1, pass = abs(E2 - E1) <= Q1_TOL)]
q2_table <- function(MW, dfs, keys) rbindlist(lapply(dfs, function(d) {
  c2 <- paste0("E2C_df", d); cx <- paste0("E2CX_df", d); c1 <- paste0("E1C_df", d)
  MW[, .(df = d, product, curve, metric,
         key = metric == "cum_ratio" | Reduce(`|`, lapply(keys, function(k) curve == k[1] & metric == k[2])),
         unconstrained = E2 - E0, spline_misalign = get(c2) - get(cx), spline_own = get(cx) - E0,
         spline_total = get(c2) - E0, E1C_minus_E2C = get(c1) - get(c2))][,
    `:=`(same_sign = sign(spline_misalign) == sign(unconstrained),
         at_least_half = abs(spline_misalign) >= Q2_HALF * abs(unconstrained),
         unconstrained_below_tol = abs(unconstrained) < Q1_TOL)][, pass := same_sign & at_least_half][] }))

## Check 3 flags
flag_report <- function(cs, rs, R, scale) {
  f <- cs[, .(checks = .N, z_flags = sum(abs(z) > Z_FLAG), sd_flags = sum(abs(sd / sd_exact - 1) > SD_FLAG))]
  pz <- 2 * pnorm(-Z_FLAG)
  psd <- pchisq((1 - SD_FLAG)^2 * (R - 1), R - 1) + pchisq((1 + SD_FLAG)^2 * (R - 1), R - 1, lower.tail = FALSE)
  cat(sprintf("Check 3 (%s, flags only): %d per-lag checks; |z| > %g in %d (chance rate %.1e); SD off by > %.0f%% in %d (chance rate %.2f at R = %d, flags correlated across curves)\n",
              scale, f$checks, Z_FLAG, f$z_flags, pz, 100 * SD_FLAG, f$sd_flags, psd, R))
  if (f$z_flags > 0) { cat("z flags:\n"); print(r3(cs[abs(z) > Z_FLAG][order(-abs(z))][1:min(.N, 20)])) }
  cat("Metric-level |z| > ", Z_FLAG, ": ", rs[abs(z) > Z_FLAG, .N], " of ", nrow(rs), "\n", sep = "")
  data.table(scale = scale, f, z_chance_rate = pz, sd_chance_rate = psd, R = R)
}

## ---- 2. Data and calendar grids ---------------------------------------------
pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
grp   <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
sites <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
pp <- pp[subsite_id %in% sites & product %in% PRODUCTS]
nS <- length(sites); nP <- length(PRODUCTS)
xa_t <- unique(pp[, .(subsite_id, date, xa)])
if (nrow(xa_t[, .N, by = .(subsite_id, date)][N > 1])) stop("Logger anomaly not unique per subsite and date")
wide <- merge(dcast(pp, subsite_id + date ~ product, value.var = "wa"), xa_t, by = c("subsite_id", "date"))
rngD <- wide[, .(date = seq(min(date), max(date), by = "day")), by = subsite_id]
gridD <- merge(rngD, wide, by = c("subsite_id", "date"), all.x = TRUE)
setorder(gridD, subsite_id, date)
gridD[, `:=`(site = match(subsite_id, sites), pos = as.integer(date - min(date))), by = subsite_id]
cat("Subsites:", nS, "| daily grid rows:", nrow(gridD), "| observed logger days:", sum(!is.na(gridD$xa)), "\n")

## Monthly anomalies (as d05): calendar-month means with >= MIN_DAYS_M paired days, months valid for all products
pp[, mon := as.integer(format(date, "%Y")) * 12L + as.integer(format(date, "%m")) - 1L]
mm <- pp[, .(nd = .N, xa = mean(xa), wa = mean(wa)), by = .(subsite_id, product, mon)][nd >= MIN_DAYS_M]
mm <- mm[mm[, .(np = uniqueN(product)), by = .(subsite_id, mon)][np == nP, .(subsite_id, mon)], on = .(subsite_id, mon)]
mw <- dcast(mm, subsite_id + mon ~ product, value.var = c("xa", "wa"))
rngM <- mw[, .(mon = seq(min(mon), max(mon))), by = subsite_id]
gridM <- merge(rngM, mw, by = c("subsite_id", "mon"), all.x = TRUE)
setorder(gridM, subsite_id, mon)
gridM[, `:=`(site = match(subsite_id, sites), pos = mon - min(mon)), by = subsite_id]
cat("Valid months:", nrow(mw), "| monthly grid rows:", nrow(gridM), "\n")

## ---- 3. Daily: pooled operator targets (E1, E1C) -----------------------------
tick("Daily pooled covariances (d04d method)")
SDs <- site_stats(pp[, .(subsite_id, product, pos = as.integer(date), xa, wa)], L, POOL_MIN_N)
b4 <- fread(D04D_B_CSV)
E1D <- list(); E1CD <- list(); errB <- 0
for (ip in seq_len(nP)) { p <- PRODUCTS[ip]
  cm <- cov_mats(pool(SDs, ip), L); x <- b4[product == p]
  Bf <- matrix(NA_real_, L + 1, L + 1); Bf[cbind(x$i + 1, x$j + 1)] <- x$b
  errB <- max(errB, max(abs(solve(cm$Sw, cm$Swx) - Bf)))
  E1D[[p]] <- Bf %*% do.call(cbind, REF_D)
  E1CD[[p]] <- E1C_from(cm$Sw, cm$Swx, do.call(cbind, REF_D), setNames(lapply(DF_SPL, function(d) lag_basis(L, d)), paste0("S", DF_SPL)))
}
cat("Recomputed pooled operator against d04d B_pooled_long, max |difference|:", signif(errB, 3), "\n")
if (errB > TOL_EXACT) stop("Pooled covariances do not reproduce d04d; stopping")

## ---- 4. Daily: designs, noise-free targets, checks 1, 2, 4 -------------------
tick("Daily designs and checks")
cat("\n== Daily rows with complete 43-day histories, and checks 1, 2, 4 ==\n")
LRD <- lag_rows(gridD, PRODUCTS, rep("xa", nP), L)
SD6 <- setup_scale(gridD, PRODUCTS, rep("xa", nP), L, REF_D, DF_SPL, LRD); rm(LRD); invisible(gc())
cat("Noise SD sigma by product, curve and R2:\n")
print(rbindlist(lapply(PRODUCTS, function(p) data.table(product = p, curve = names(REF_D),
  setNames(as.data.table(signif(SD6$prod[[p]]$sig, 4)), paste0("R2_", R2_SET))))))

TWD <- target_wide(SD6, E1D, E1CD); MWD <- target_metrics(TWD)
Q1 <- q1_table(MWD); Q2 <- q2_table(MWD, DF_SPL, KEY_D)
cat("\n== Q1: E2 (complete-case fit) against E1 (pooled operator), criterion |E2 - E1| <=", Q1_TOL, "==\n")
print(r3(dcast(Q1, product + curve ~ metric, value.var = "diff_E2_E1")))
q1dec <- Q1[, .(all_pass = all(pass), max_abs_diff = max(abs(diff_E2_E1))), by = .(product, curve)]
print(r3(q1dec))
cat("Q1 decision:", if (all(Q1$pass)) "PASS for every product, curve and metric" else
    paste("criterion not met for", Q1[pass == FALSE, .N], "of", nrow(Q1), "product x curve x metric cells (estimand difference; see table)"), "\n")
cat("\n== Q2: misalignment-induced change in the spline-constrained curve (E2C - E2C-X) against E2 - E0; key rows ==\n")
print(r3(Q2[key == TRUE, .(df, product, curve, metric, unconstrained, spline_misalign, spline_own, spline_total, E1C_minus_E2C, pass, unconstrained_below_tol)])[order(df, metric, curve, product)])
cat("Q2 key rows passing (same sign and at least half):\n")
print(Q2[key == TRUE, .(pass = sum(pass), rows = .N, rows_unconstrained_below_tol = sum(unconstrained_below_tol)), by = .(df, metric)])

## ---- 5. Daily replicates -----------------------------------------------------
tick(paste("Daily replicates, R =", R_REP))
RPD <- run_reps(SD6, R_REP, SEED)
SUMD <- summarise_scale(SD6, RPD, R_REP, "daily")
tick("Daily replicates done")
FLD <- flag_report(SUMD$cs, SUMD$rs, R_REP, "daily")
cat("\n== Daily replicate summary, R2 =", R2_SET[1], ", product models (mean [SD], RMSE vs truth, coverage of truth) ==\n")
print(r3(SUMD$rs[r2 == R2_SET[1] & grepl("-W$", model), .(model, product, curve, metric, target, mean, sd, sd_exact, rmse_E0, coverage_truth)])[order(model, metric, curve, product)])
cat("\n== Coverage of the truth by nominal 95% intervals (all models, both R2) ==\n")
print(dcast(r3(SUMD$rs), model + product + r2 ~ metric, value.var = "coverage_truth", fun.aggregate = function(x) round(mean(x), 2)))
cat("\n== Implementation check: coverage of each model's own target (should be near 0.95 for every model) ==\n")
print(dcast(SUMD$rs, model + r2 ~ metric, value.var = "coverage_target", fun.aggregate = function(x) round(mean(x), 3)))
rm(RPD); invisible(gc())

## ---- 6. Monthly (Q3, secondary) ---------------------------------------------
tick("Monthly feasibility")
LRM <- lag_rows(gridM, paste0("wa_", PRODUCTS), paste0("xa_", PRODUCTS), LM)
nrowM <- sapply(LRM, function(z) length(z$rows)); names(nrowM) <- PRODUCTS
cat("\n== Q3 feasibility: subsite-months with complete", LM + 1, "month histories ==\n"); print(nrowM)
Q3_FEAS <- all(nrowM >= MONTH_MIN_ROWS)
cat("Q3:", if (Q3_FEAS) "feasible; run" else paste("NOT feasible (fewer than", MONTH_MIN_ROWS, "rows); not run"), "\n")
Q3 <- NULL; SUMM <- NULL; TWM <- NULL; FLM <- NULL
if (Q3_FEAS) {
  SMs <- site_stats(mm[, .(subsite_id, product, pos = mon, xa, wa)], LM, MIN_N_MONTH)
  d5 <- fread(D05_CURV_CSV)[variant == "days20" & L == LM]
  E1M <- list(); E1CM <- list(); errM <- 0
  for (ip in seq_len(nP)) { p <- PRODUCTS[ip]
    cm <- cov_mats(pool(SMs, ip), LM); Bm <- do.call(cbind, REF_MO)
    E1M[[p]] <- sapply(names(REF_MO), function(cv) d5[product == p & curve == cv][order(lag), est])
    errM <- max(errM, max(abs(solve(cm$Sw, cm$Swx) %*% Bm - E1M[[p]])))
    E1CM[[p]] <- E1C_from(cm$Sw, cm$Swx, Bm, list(S4 = lag_basis(LM, DF_SPL_M)))
    names(E1CM[[p]]) <- paste0("S", DF_SPL_M)
  }
  cat("Recomputed monthly operator against d05 curves (days20, L = 12), max |difference|:", signif(errM, 3), "\n")
  if (errM > TOL_EXACT) stop("Monthly pooled covariances do not reproduce d05; stopping")
  cat("\n== Monthly checks 1, 2, 4 ==\n")
  SM6 <- setup_scale(gridM, paste0("wa_", PRODUCTS), paste0("xa_", PRODUCTS), LM, REF_MO, DF_SPL_M, LRM)
  TWM <- target_wide(SM6, E1M, E1CM); MWM <- target_metrics(TWM)
  Q3 <- merge(q1_table(MWM), q2_table(MWM, DF_SPL_M, KEY_MO)[, !c("df")], by = c("product", "curve", "metric"),
              suffixes = c("_q1", "_q2"))
  setnames(Q3, c("pass_q1", "pass_q2"), c("q1_pass", "q2_pass"))
  cat("\n== Q3 monthly: E2 - E1 (d05 empirical, L = 12) and spline df", DF_SPL_M, "persistence ==\n")
  print(r3(Q3[, .(product, curve, metric, E1, E2, diff_E2_E1, q1_pass, key, unconstrained, spline_misalign, q2_pass)])[order(metric, curve, product)])
  tick(paste("Monthly replicates, R =", R_REP))
  RPM <- run_reps(SM6, R_REP, SEED + 1)
  SUMM <- summarise_scale(SM6, RPM, R_REP, "monthly")
  FLM <- flag_report(SUMM$cs, SUMM$rs, R_REP, "monthly")
  cat("\n== Monthly coverage of the truth ==\n")
  print(dcast(r3(SUMM$rs), model + product + r2 ~ metric, value.var = "coverage_truth", fun.aggregate = function(x) round(mean(x), 2)))
  cat("\n== Monthly coverage of each model's own target ==\n")
  print(dcast(SUMM$rs, model + r2 ~ metric, value.var = "coverage_target", fun.aggregate = function(x) round(mean(x), 3)))
}
rm(LRM); invisible(gc())

## ---- 7. Outputs --------------------------------------------------------------
tl <- function(TW, scale) { x <- melt(TW, id.vars = c("product", "curve", "lag"), variable.name = "target"); x[, scale := scale][] }
fwrite(rbind(tl(TWD, "daily"), if (!is.null(TWM)) tl(TWM, "monthly")), file.path(OUT_DIR, "targets.csv"))
fwrite(rbind(SUMD$rs, SUMM$rs), file.path(OUT_DIR, "replicate_summary.csv"))
fwrite(rbind(SUMD$cs, SUMM$cs), file.path(OUT_DIR, "replicate_curves.csv"))
fwrite(Q1, file.path(OUT_DIR, "q1_operator_validation.csv"))
fwrite(Q2, file.path(OUT_DIR, "q2_spline_persistence.csv"))
fwrite(if (!is.null(Q3)) Q3 else data.table(feasible = FALSE, rows_oisst = nrowM[1], rows_coraltemp = nrowM[2], rows_mur = nrowM[3]),
       file.path(OUT_DIR, "q3_monthly.csv"))
fwrite(rbind(SD6$checks[, scale := "daily"], if (Q3_FEAS) SM6$checks[, scale := "monthly"]), file.path(OUT_DIR, "checks.csv"))
fwrite(rbind(FLD, FLM), file.path(OUT_DIR, "check3_flags.csv"))

## ---- 8. Figures (primary R2) -------------------------------------------------
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]
cs1 <- SUMD$cs[r2 == R2_SET[1] & lag <= PLOT_LAGS]; plab(cs1); cs1[, curve := factor(curve, levels = names(REF_D))]
tw1 <- TWD[lag <= PLOT_LAGS]; plab(tw1); tw1[, curve := factor(curve, levels = names(REF_D))]

## S1: unconstrained
u <- cs1[model == "U-W"]
l1 <- melt(tw1, id.vars = c("plab", "curve", "lag"), measure.vars = c("true", "E1", "E2"), variable.name = "what")
l1 <- rbind(l1, u[, .(plab, curve, lag, what = "rep_mean", value = mean)])
l1[, what := factor(what, levels = c("true", "E1", "E2", "rep_mean"),
                    labels = c("True curve", "E1 pooled operator", "E2 complete-case target", "Replicate mean"))]
pS1 <- ggplot() +
  geom_ribbon(data = u, aes(lag, ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd), fill = "grey80") +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(data = l1, aes(lag, value, colour = what, linetype = what)) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dotted")) +
  scale_colour_manual(values = c("black", "#D55E00", "#0072B2", "#009E73")) +
  facet_grid(curve ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient", colour = NULL, linetype = NULL,
       title = sprintf("Unconstrained distributed lag fits with the product (R2 = %.1f, R = %d; band: replicate mean +/- 1.96 SD)", R2_SET[1], R_REP)) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figS1_curves.png"), pS1, width = 11, height = 9, dpi = 200)

## S2: splines
s <- cs1[model %in% paste0("S", DF_SPL, "-W")][, df := factor(sub("-W", "", model))]
l2 <- rbindlist(lapply(DF_SPL, function(d) rbind(
  tw1[, .(plab, curve, lag, df = paste0("S", d), what = "E2C (spline fit on W)", value = get(paste0("E2C_df", d)))],
  tw1[, .(plab, curve, lag, df = paste0("S", d), what = "E2C-X (spline fit on X)", value = get(paste0("E2CX_df", d)))])))
pS2 <- ggplot() +
  geom_ribbon(data = s, aes(lag, ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd, fill = df), alpha = 0.2) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(data = tw1, aes(lag, true), colour = "black", linewidth = 0.4) +
  geom_line(data = l2, aes(lag, value, colour = df, linetype = what)) +
  scale_colour_manual(values = c("#0072B2", "#D55E00")) + scale_fill_manual(values = c("#0072B2", "#D55E00")) +
  facet_grid(curve ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient", colour = "Lag spline", fill = "Lag spline", linetype = NULL,
       title = sprintf("dlnm spline fits (black: true curve; bands: replicate mean +/- 1.96 SD of the W fit; R2 = %.1f, R = %d)", R2_SET[1], R_REP)) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figS2_splines.png"), pS2, width = 11, height = 9, dpi = 200)

## S3: coverage of the truth
cv3 <- SUMD$rs[, .(coverage = mean(coverage_truth)), by = .(model, product, metric, r2)]; plab(cv3)
cv3[, model := factor(model, levels = c("U-W", paste0("S", DF_SPL, "-W"), "U-X", paste0("S", DF_SPL, "-X")))]
pS3 <- ggplot(cv3, aes(model, coverage, colour = plab, shape = factor(r2))) +
  geom_hline(yintercept = 0.95, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.6), size = 2) +
  facet_wrap(~ metric, ncol = 1) +
  labs(x = NULL, y = "Coverage of the truth (mean over curves)", colour = NULL, shape = "R2",
       title = sprintf("Nominal 95%% interval coverage of the true value (R = %d)", R_REP)) +
  theme_bw() + theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figS3_coverage.png"), pS3, width = 9, height = 9, dpi = 200)

tick("Done")
sink()
