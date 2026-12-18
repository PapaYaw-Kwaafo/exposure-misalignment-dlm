## =====================================================================
## d04d_pooled_operator.R
## Empirical stage, step 4d.
## Pooled empirical lag operator per product:
##     B_pool = (sum_s w_s Sigma_W,s)^{-1} (sum_s w_s Sigma_WX,s),   L = 42,
## with each lag covariance pooled across subsites, weighted by its number of
## pairs (site means removed within each site, as in d04 to d04c). B_pool is a
## well-defined aggregate covariance operator. It approximates, but does not in
## general equal, the probability limit of one distributed lag regression fitted
## to all subsites with a common lag curve: that regression uses a common set of
## complete rows for every matrix entry, whereas here each lag uses its own
## available pairs. It is also NOT the average of the site operators,
##     B_pool != sum_s w_s B_s,
## and both, plus the median of the site curves (d04c), are reported and compared.
## Uncertainty: site bootstrap (subsites resampled) and cluster bootstrap
## (spatial clusters of subsites resampled, allowing for shared regional
## variation). Same draws for all products, so contrasts are paired.
## Primary results: cumulative ratio, lag 0 and lag 1 errors, column sums and
## complete curves. Nonlinear metrics are exploratory (see d04c).
## Inputs:  output/d04_error/paired_primary.csv (d04)
##          processed/aims_wa_daily.csv (subsite coordinates, d02)
##          output/d04b_operator/curve_metrics.csv (d04b, self-check)
## Outputs: output/d04d_pooled/
## =====================================================================

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
PAIRED_CSV  <- file.path(PROJECT_DIR, "output", "d04_error", "paired_primary.csv")
LOGGER_CSV  <- file.path(PROJECT_DIR, "processed", "aims_wa_daily.csv")
D04B_CSV    <- file.path(PROJECT_DIR, "output", "d04b_operator", "curve_metrics.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d04d_pooled")
FIG_DIR     <- file.path(OUT_DIR, "figures")

MIN_PAIRS   <- 180           # as d04 to d04c
POOL_MIN_N  <- 10            # a site's lag covariance enters the pool if it has at least this many pairs
L           <- 42
COND_MAX    <- 1e6
BOOT_R      <- 1000          # replicates for each bootstrap type
CLUST_KM    <- 50            # subsites closer than this (single linkage) form one spatial cluster
SEED        <- 20261102
PRODUCTS    <- c("oisst", "coraltemp", "mur")
PROD_LABEL  <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")
CONTRASTS   <- list(c("coraltemp", "oisst"), c("mur", "oisst"), c("mur", "coraltemp"))
PLOT_LAGS   <- 25

jj  <- 0:L
nrm <- function(b) b / sum(b)
REF <- list(                                          # identical to d04b and d04c
  spike3  = nrm(as.numeric(jj == 3)),
  peak3   = nrm(exp(-(jj - 3)^2 / (2 * 1.5^2))),
  decay   = nrm(0.8^jj),
  delay10 = nrm(exp(-(jj - 10)^2 / (2 * 3^2))))
MET     <- c("cum_ratio", "d_lag0", "d_lag1", "peak_shift", "centroid_shift", "overlap", "shape_tv", "neg_share")
PRIMARY <- c("cum_ratio", "d_lag0", "d_lag1")       # linear in B; the rest are exploratory

for (p in c("data.table", "ggplot2"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d04d_log.txt"), split = TRUE)

## ---- 1. Functions ------------------------------------------------------------
## Cov(A_t, B_{t+h}) and its pair count; same estimator as d04 to d04c
lagstat <- function(A, B, h) {
  n <- length(A)
  if (h >= 0) { u <- A[seq_len(n - h)]; v <- B[(1 + h):n] } else { u <- A[(1 - h):n]; v <- B[seq_len(n + h)] }
  ok <- !is.na(u) & !is.na(v); k <- sum(ok)
  if (k < POOL_MIN_N) return(c(NA_real_, k))
  u <- u[ok]; v <- v[ok]; c(mean((u - mean(u)) * (v - mean(v))), k)
}
build_B <- function(gw, gxw) {                        # identical to d04b and d04c
  Lw <- length(gw) - 1; Sw <- toeplitz(gw)
  hij <- outer(0:Lw, 0:Lw, function(i, j) j - i)
  Swx <- matrix(gxw[hij + Lw + 1], Lw + 1)
  ev <- eigen(Sw, symmetric = TRUE, only.values = TRUE)$values; mn <- min(ev); mx <- max(ev)
  ridge <- if (mn > 0 && mx / mn <= COND_MAX) 0 else (mx - COND_MAX * mn) / (COND_MAX - 1)
  solve(Sw + ridge * diag(Lw + 1), Swx)
}
curve_vals <- function(B, beta) {                     # definitions as d04c
  b <- as.numeric(B %*% beta); i <- seq_along(beta) - 1; s <- sum(b)
  list(m = c(cum_ratio = s / sum(beta), d_lag0 = b[1] - beta[1], d_lag1 = b[2] - beta[2],
             peak_shift = i[which.max(b)] - i[which.max(beta)],
             centroid_shift = sum(i * abs(b)) / sum(abs(b)) - sum(i * beta) / sum(beta),
             overlap = sum(pmin(beta, pmax(b, 0))) / sum(beta),
             shape_tv = if (abs(s) > 1e-6) 0.5 * sum(abs(b / s - beta / sum(beta))) else NA_real_,
             neg_share = sum(pmax(-b, 0)) / sum(abs(b)))[MET],
       b = b)
}
all_vals <- function(B) {
  cv <- lapply(REF, function(beta) curve_vals(B, beta))
  list(m = do.call(rbind, lapply(cv, `[[`, "m")), b = do.call(rbind, lapply(cv, `[[`, "b")), cs = colSums(B))
}
qlo <- function(x) quantile(x, 0.025, na.rm = TRUE, names = FALSE)
qhi <- function(x) quantile(x, 0.975, na.rm = TRUE, names = FALSE)
hav_km <- function(la1, lo1, la2, lo2) {
  r <- base::pi / 180; a <- sin((la2 - la1) * r / 2)^2 + cos(la1 * r) * cos(la2 * r) * sin((lo2 - lo1) * r / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(a)))
}

## ---- 2. Data and per-site lag statistics -------------------------------------
pp <- fread(PAIRED_CSV); pp[, date := as.Date(date)]
grp   <- pp[, .N, by = .(subsite_id, product)][N >= MIN_PAIRS]
sites <- grp[, .(np = uniqueN(product)), by = subsite_id][np == length(PRODUCTS), subsite_id]
xa_t  <- unique(pp[subsite_id %in% sites, .(subsite_id, date, xa)])
if (nrow(xa_t[, .N, by = .(subsite_id, date)][N > 1])) stop("Logger anomaly not unique per subsite and date")
wide <- merge(dcast(pp[subsite_id %in% sites & product %in% PRODUCTS], subsite_id + date ~ product, value.var = "wa"),
              xa_t, by = c("subsite_id", "date"))
setorder(wide, subsite_id, date)
nS <- length(sites); nP <- length(PRODUCTS); nC <- length(REF); nM <- length(MET)

CW <- NW <- array(NA_real_, c(nS, nP, L + 1))         # gamma_W(0..L) per site and product, and pair counts
CX <- NX <- array(NA_real_, c(nS, nP, 2 * L + 1))     # gamma_XW(-L..L)
for (si in seq_len(nS)) {
  d <- wide[subsite_id == sites[si]]; off <- as.integer(d$date - min(d$date))
  for (ip in seq_len(nP)) {
    X <- W <- rep(NA_real_, max(off) + 1); X[off + 1] <- d$xa; W[off + 1] <- d[[PRODUCTS[ip]]]; X[is.na(W)] <- NA
    for (h in 0:L)  { r <- lagstat(W, W, h); CW[si, ip, h + 1] <- r[1]; NW[si, ip, h + 1] <- r[2] }
    for (h in -L:L) { r <- lagstat(X, W, h); CX[si, ip, h + L + 1] <- r[1]; NX[si, ip, h + L + 1] <- r[2] }
  }
}
## Operator from site multiplicities m (length nS): pair-weighted pooling of each lag covariance
pool_B <- function(ip, m) {
  pl <- function(C, N) { w <- m * N[, ip, ]; w[is.na(C[, ip, ])] <- 0
    colSums(w * ifelse(is.na(C[, ip, ]), 0, C[, ip, ])) / colSums(w) }
  gw <- pl(CW, NW); gxw <- pl(CX, NX)
  if (anyNA(gw) || anyNA(gxw)) return(NULL)
  build_B(gw, gxw)
}

## Spatial clusters of subsites
co <- unique(fread(LOGGER_CSV)[subsite_id %in% sites, .(subsite_id, lat, lon)], by = "subsite_id")
co <- co[match(sites, subsite_id)]
D  <- outer(seq_len(nS), seq_len(nS), function(i, j) hav_km(co$lat[i], co$lon[i], co$lat[j], co$lon[j]))
clus <- cutree(hclust(as.dist(D), method = "single"), h = CLUST_KM)
nCl <- max(clus)
cat("Subsites:", nS, "; spatial clusters (single linkage,", CLUST_KM, "km):", nCl,
    "; cluster sizes: median", median(tabulate(clus)), "max", max(tabulate(clus)), "\n")
cl_tab <- rbindlist(lapply(seq_len(nCl), function(k) { ix <- which(clus == k)
  data.table(cluster = k, n_sites = length(ix), span_km = round(if (length(ix) > 1) max(D[ix, ix]) else 0, 1),
             lat_min = round(min(co$lat[ix]), 2), lat_max = round(max(co$lat[ix]), 2)) }))
cat("Spatial extent of each cluster (span = largest distance between two members; single linkage can chain):\n")
print(cl_tab[order(-n_sites)])
fwrite(data.table(subsite_id = sites, lat = co$lat, lon = co$lon, cluster = clus), file.path(OUT_DIR, "site_clusters.csv"))
fwrite(cl_tab, file.path(OUT_DIR, "cluster_extent.csv"))

## ---- 3. Self-check: a single site reproduces d04b (paired Sigma_W) -----------
b4 <- fread(D04B_CSV)[sigw == "paired"]
SB <- vector("list", nP); names(SB) <- PRODUCTS                 # site operators, kept for comparison
chk <- rbindlist(lapply(seq_len(nP), function(ip) {
  SB[[ip]] <<- lapply(seq_len(nS), function(si) pool_B(ip, as.numeric(seq_len(nS) == si)))
  rbindlist(lapply(seq_len(nS), function(si) {
    if (is.null(SB[[ip]][[si]])) return(NULL)
    data.table(subsite_id = sites[si], product = PRODUCTS[ip], curve = names(REF),
               cr = vapply(REF, function(b) sum(SB[[ip]][[si]] %*% b), 0))
  }))
}))
cmp <- merge(chk, b4[, .(subsite_id, product, curve, cr_b = cum_ratio)], by = c("subsite_id", "product", "curve"))
err <- max(abs(cmp$cr - cmp$cr_b))
cat("Self-check, single-site pooling against d04b: rows", nrow(cmp), "of", nS * nP * nC, "; max |difference|", signif(err, 3), "\n")
if (nrow(cmp) != nS * nP * nC || err > 1e-8) stop("Single-site pooling does not reproduce d04b; stopping")
## Full-matrix check of the pooling algebra: single-site pooling must equal the operator
## built directly from that site's covariances, entry by entry
err_B <- max(unlist(lapply(seq_len(nP), function(ip) lapply(seq_len(nS), function(si)
  max(abs(SB[[ip]][[si]] - build_B(CW[si, ip, ], CX[si, ip, ])))))))
cat("Self-check, full matrix, single-site pooling against direct construction: max |difference|", signif(err_B, 3), "\n")
if (err_B > 1e-8) stop("Pooling algebra does not reproduce the site operator; stopping")   # rounding in (n * c) / n, amplified by cond(Sigma_W) up to ~1e4

## ---- 4. Pooled operator, mean of site operators, median of site curves -------
m1 <- rep(1, nS)
PB <- lapply(seq_len(nP), function(ip) pool_B(ip, m1)); names(PB) <- PRODUCTS
pooled  <- lapply(PB, all_vals)
w_s     <- function(ip) NW[, ip, 1] / sum(NW[, ip, 1])           # pair weights at lag 0
Bbar    <- lapply(seq_len(nP), function(ip) Reduce(`+`, Map(`*`, SB[[ip]], w_s(ip)))); names(Bbar) <- PRODUCTS
meanB   <- lapply(Bbar, all_vals)
site_cur <- lapply(PRODUCTS, function(p) lapply(names(REF), function(cv)
  sapply(SB[[p]], function(B) as.numeric(B %*% REF[[cv]]))))      # (L+1) x nS per product and curve
names(site_cur) <- PRODUCTS
for (p in PRODUCTS) names(site_cur[[p]]) <- names(REF)
med_cur <- lapply(PRODUCTS, function(p) lapply(names(REF), function(cv) apply(site_cur[[p]][[cv]], 1, median)))
names(med_cur) <- PRODUCTS
for (p in PRODUCTS) names(med_cur[[p]]) <- names(REF)
med_site_metric <- function(p, cv, met) median(sapply(SB[[p]], function(B) curve_vals(B, REF[[cv]])$m[[met]]), na.rm = TRUE)

## ---- 5. Site and cluster bootstrap -------------------------------------------
set.seed(SEED)
draws <- list(site    = lapply(seq_len(BOOT_R), function(r) tabulate(sample.int(nS, nS, replace = TRUE), nS)),
              cluster = lapply(seq_len(BOOT_R), function(r) { k <- tabulate(sample.int(nCl, nCl, replace = TRUE), nCl); k[clus] }))
BM <- array(NA_real_, c(nP, nC, nM, BOOT_R, 2), dimnames = list(PRODUCTS, names(REF), MET, NULL, names(draws)))
BE <- array(NA_real_, c(nP, nC, L + 1, BOOT_R, 2))
BC <- array(NA_real_, c(nP, L + 1, BOOT_R, 2))
for (ty in seq_along(draws)) for (r in seq_len(BOOT_R)) for (ip in seq_len(nP)) {
  B <- pool_B(ip, draws[[ty]][[r]]); if (is.null(B)) next
  v <- all_vals(B); BM[ip, , , r, ty] <- v$m; BE[ip, , , r, ty] <- v$b; BC[ip, , r, ty] <- v$cs
}
cat("Failed bootstrap operators: site", sum(is.na(BC[, 1, , 1])), "; cluster", sum(is.na(BC[, 1, , 2])), "of", nP * BOOT_R, "each\n")

## ---- 6. Summaries ------------------------------------------------------------
summ <- rbindlist(lapply(seq_len(nP), function(ip) rbindlist(lapply(seq_len(nC), function(ci) rbindlist(lapply(seq_len(nM), function(mi) {
  p <- PRODUCTS[ip]; cv <- names(REF)[ci]; met <- MET[mi]; est <- pooled[[p]]$m[ci, mi]
  data.table(product = p, curve = cv, metric = met, primary = met %in% PRIMARY,
             pooled = est, site_lo = qlo(BM[ip, ci, mi, , 1]), site_hi = qhi(BM[ip, ci, mi, , 1]),
             clus_lo = qlo(BM[ip, ci, mi, , 2]), clus_hi = qhi(BM[ip, ci, mi, , 2]),
             mean_of_B = meanB[[p]]$m[ci, mi], median_of_sites = med_site_metric(p, cv, met))
}))))))
summ[, pooled_in_site_ci := pooled >= site_lo & pooled <= site_hi]     # stability check for nonlinear metrics
fwrite(summ, file.path(OUT_DIR, "pooled_metrics.csv"))
fmt <- function(e, lo, hi) sprintf("%.3f [%.3f, %.3f]", e, lo, hi)
cat("\n== Primary (linear) metrics: pooled [site bootstrap] [cluster bootstrap]; mean of site B; median of sites ==\n")
print(summ[primary == TRUE, .(product, curve, metric, pooled = fmt(pooled, site_lo, site_hi),
                              cluster_ci = sprintf("[%.3f, %.3f]", clus_lo, clus_hi),
                              mean_of_B = round(mean_of_B, 3), median_of_sites = round(median_of_sites, 3))][order(curve, metric, product)])
cat("\n== Exploratory (nonlinear) metrics: pooled [site bootstrap]; is the pooled value inside its own interval? ==\n")
print(summ[primary == FALSE, .(product, curve, metric, pooled = fmt(pooled, site_lo, site_hi),
                               in_ci = pooled_in_site_ci, median_of_sites = round(median_of_sites, 3))][order(curve, metric, product)])

## Column sums and curves
cs_dt <- rbindlist(lapply(seq_len(nP), function(ip) data.table(product = PRODUCTS[ip], j = jj,
  pooled = pooled[[ip]]$cs, site_lo = apply(BC[ip, , , 1], 1, qlo), site_hi = apply(BC[ip, , , 1], 1, qhi),
  clus_lo = apply(BC[ip, , , 2], 1, qlo), clus_hi = apply(BC[ip, , , 2], 1, qhi), mean_of_B = meanB[[ip]]$cs)))
fwrite(cs_dt, file.path(OUT_DIR, "pooled_column_sums.csv"))
cur_dt <- rbindlist(lapply(seq_len(nP), function(ip) rbindlist(lapply(seq_len(nC), function(ci) {
  p <- PRODUCTS[ip]; cv <- names(REF)[ci]
  data.table(product = p, curve = cv, lag = jj, true = REF[[ci]], pooled = pooled[[p]]$b[ci, ],
             site_lo = apply(BE[ip, ci, , , 1], 1, qlo), site_hi = apply(BE[ip, ci, , , 1], 1, qhi),
             clus_lo = apply(BE[ip, ci, , , 2], 1, qlo), clus_hi = apply(BE[ip, ci, , , 2], 1, qhi),
             mean_of_B = meanB[[p]]$b[ci, ], median_of_sites = med_cur[[p]][[cv]])
}))))
fwrite(cur_dt, file.path(OUT_DIR, "pooled_curves.csv"))
Bp_long <- rbindlist(lapply(PRODUCTS, function(p) data.table(product = p, i = rep(jj, L + 1), j = rep(jj, each = L + 1),
                                                             b = as.numeric(PB[[p]]))))
fwrite(Bp_long, file.path(OUT_DIR, "B_pooled_long.csv"))

## Pooled versus aggregated site operators: how different are they?
cat("\n== Pooled operator against the mean of site operators: max |difference| in B, and in each primary metric ==\n")
print(rbindlist(lapply(PRODUCTS, function(p) data.table(product = p, max_abs_B = signif(max(abs(PB[[p]] - Bbar[[p]])), 3),
  max_abs_primary = signif(max(abs(pooled[[p]]$m[, PRIMARY] - meanB[[p]]$m[, PRIMARY])), 3)))))

## ---- 7. Paired product contrasts ---------------------------------------------
citem <- list(cum_mean     = list(est = function(p) mean(pooled[[p]]$cs), bt = function(ip, ty) colMeans(BC[ip, , , ty])),
              d_lag0_peak3 = list(est = function(p) pooled[[p]]$m["peak3", "d_lag0"], bt = function(ip, ty) BM[ip, "peak3", "d_lag0", , ty]),
              d_lag1_decay = list(est = function(p) pooled[[p]]$m["decay", "d_lag1"], bt = function(ip, ty) BM[ip, "decay", "d_lag1", , ty]))
con <- rbindlist(lapply(names(citem), function(it) rbindlist(lapply(CONTRASTS, function(cc) {
  a <- match(cc[1], PRODUCTS); b <- match(cc[2], PRODUCTS)
  ds <- citem[[it]]$bt(a, 1) - citem[[it]]$bt(b, 1); dc <- citem[[it]]$bt(a, 2) - citem[[it]]$bt(b, 2)
  data.table(item = it, contrast = paste(cc, collapse = " - "),
             diff = fmt(citem[[it]]$est(cc[1]) - citem[[it]]$est(cc[2]), qlo(ds), qhi(ds)),
             cluster_ci = sprintf("[%.3f, %.3f]", qlo(dc), qhi(dc)))
}))))
fwrite(con, file.path(OUT_DIR, "pooled_contrasts.csv"))
cat("\n== Paired product contrasts, pooled: difference [site bootstrap] [cluster bootstrap] ==\n"); print(con)

## ---- 8. Figures --------------------------------------------------------------
theme_set(theme_bw(base_size = 10))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL)]

## D1: pooled curves with cluster and site intervals, against mean of B, median of sites and truth
d1 <- cur_dt[lag <= PLOT_LAGS]; plab(d1); d1[, curve := factor(curve, levels = names(REF))]
d1l <- melt(d1, id.vars = c("plab", "curve", "lag"), measure.vars = c("pooled", "mean_of_B", "median_of_sites", "true"),
            variable.name = "estimate")
d1l[, estimate := factor(estimate, levels = c("pooled", "mean_of_B", "median_of_sites", "true"),
                         labels = c("Pooled operator", "Mean of site operators", "Median of site curves", "True curve"))]
pD1 <- ggplot(d1, aes(lag)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_ribbon(aes(ymin = clus_lo, ymax = clus_hi), fill = "steelblue", alpha = 0.2) +
  geom_ribbon(aes(ymin = site_lo, ymax = site_hi), fill = "steelblue", alpha = 0.4) +
  geom_line(data = d1l, aes(y = value, linetype = estimate, colour = estimate)) +
  scale_colour_manual(values = c("steelblue4", "darkorange3", "grey40", "black"), name = NULL) +
  scale_linetype_manual(values = c("solid", "dotdash", "dotted", "dashed"), name = NULL) +
  facet_grid(curve ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient", title = "Pooled operator: expected estimate with 95% site (dark) and cluster (light) bootstrap intervals") +
  theme(legend.position = "bottom")
ggsave(file.path(FIG_DIR, "figD1_pooled_curves.png"), pD1, width = 11, height = 9, dpi = 200)

## D2: pooled operators
d2 <- copy(Bp_long); plab(d2)
pD2 <- ggplot(d2, aes(j, i, fill = b)) + geom_raster() +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "B") +
  scale_y_reverse() + coord_equal() + facet_wrap(~ plab, nrow = 1) +
  labs(x = "True lag j", y = "Estimated lag i", title = "Pooled lag operator (column j = fate of an effect at lag j)")
ggsave(file.path(FIG_DIR, "figD2_pooled_operator.png"), pD2, width = 12, height = 4.5, dpi = 200)

## D3: pooled column sums with intervals
d3 <- copy(cs_dt); plab(d3)
pD3 <- ggplot(d3, aes(j, pooled, colour = plab, fill = plab)) +
  geom_hline(yintercept = 1, colour = "grey60") +
  geom_ribbon(aes(ymin = clus_lo, ymax = clus_hi), alpha = 0.15, colour = NA) + geom_line() +
  labs(x = "True lag j", y = "Column sum of pooled B", colour = NULL, fill = NULL,
       title = "Cumulative ratio for a unit effect at lag j (pooled, 95% cluster bootstrap)")
ggsave(file.path(FIG_DIR, "figD3_pooled_column_sums.png"), pD3, width = 8, height = 4.5, dpi = 200)

## D4: primary metrics by product, three estimators
d4 <- summ[primary == TRUE]; plab(d4); d4[, curve := factor(curve, levels = names(REF))]
pD4 <- ggplot(d4, aes(pooled, plab)) +
  geom_vline(data = data.table(metric = PRIMARY, ref = c(1, 0, 0)), aes(xintercept = ref), colour = "grey60") +
  geom_linerange(aes(xmin = clus_lo, xmax = clus_hi), colour = "steelblue", alpha = 0.5, linewidth = 2) +
  geom_linerange(aes(xmin = site_lo, xmax = site_hi), colour = "steelblue4") +
  geom_point(colour = "steelblue4") +
  geom_point(aes(x = mean_of_B), shape = 4, colour = "darkorange3") +
  geom_point(aes(x = median_of_sites), shape = 1, colour = "grey30") +
  facet_grid(curve ~ metric, scales = "free_x") +
  labs(x = NULL, y = NULL, title = "Primary metrics: pooled (dot, site and cluster intervals), mean of site B (x), median of sites (circle)")
ggsave(file.path(FIG_DIR, "figD4_primary_metrics.png"), pD4, width = 11, height = 7, dpi = 200)

sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
cat("Done. Outputs in", OUT_DIR, "\n")
