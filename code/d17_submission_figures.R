## =====================================================================
## d17_submission_figures.R
## Figures for the manuscript and its supplementary material (revision 6).
## Redraws main Figures 1 to 5 and Supplementary Figures S1 to S3 from FROZEN
## output tables only. No analysis is rerun; every plotted value is read from a file.
##
##   Figure 1   (a) map of the 77 subsites with the WA coastline, coloured by lambda hat;
##              (b) median normalised cross covariance          <- d04 site_metrics, xcf_primary
##   Figure 2   pooled lag curves, 95% cluster intervals         <- d04d pooled_curves
##   Figure 3   interior, start fold and total, 300 replicates   <- d04e primary_intervals
##   Figure 4   semisynthetic fits, (a) unconstrained, (b) splines <- d06 targets, replicate_curves
##   Figure 5   coverage of nominal 95% intervals                <- d06 replicate_summary
##   Figure S1  median autocorrelation of X, W, Z, U, X - W      <- d04 acf_primary
##   Figure S2  scalar metrics under three estimands             <- d04d pooled_metrics
##   Figure S3  decomposition parts by covariance setting        <- d04e decomposition_by_setting
##
## Presentation: colour blind safe palette (Okabe Ito; RdBu for the map) with
## shapes or line types as a second cue so figures read in greyscale; every key inside
## the artwork; WA coastline on the map; final print dimensions (no rescaling by LaTeX);
## line art at 800 dpi; no old figure numbers and no retired terms in any label.
##
## Outputs:
##   output/figures_submission/main_figures/fig1.pdf ... fig5.pdf            (vector)
##   output/figures_submission/Supplementary_figures/figS1.pdf ... figS3.pdf (vector; PNG copies at 800 dpi)
##   output/figures_submission/journal_upload/Figure_1.pdf ... Figure_5.pdf and Figure1.tiff ... Figure5.tiff
##       (separate figure files for submission; TIFF at 800 dpi, LZW)
##   output/figures_submission/sessionInfo.txt (package versions)
##   output/figures_submission/d17_log.txt (values to check against Table 2, Section 5.2, Tables S7.5 and S8.2, and the supplement)
## =====================================================================

## All non ASCII characters in labels are written as \u escapes so the script runs in any locale.

## ---- 0. Configuration ----------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
D04_DIR  <- file.path(PROJECT_DIR, "output", "d04_error")
D04D_DIR <- file.path(PROJECT_DIR, "output", "d04d_pooled")
D04E_DIR <- file.path(PROJECT_DIR, "output", "d04e_decomposition")
D06_DIR  <- file.path(PROJECT_DIR, "output", "d06_simulation")
OUT_DIR  <- file.path(PROJECT_DIR, "output", "figures_submission")
MAIN_DIR <- file.path(OUT_DIR, "main_figures")
SUPP_DIR <- file.path(OUT_DIR, "Supplementary_figures")
UPL_DIR  <- file.path(OUT_DIR, "journal_upload")

DPI       <- 800
BASE_SIZE <- 8.5                 # points, at final print size
## Final print limits implied by the LaTeX (A4, 1 inch margins):
##   main:  width = \textwidth (6.27 in), height <= 0.72\textheight (6.97 in)
##   supp:  width <= 0.95\textwidth (5.95 in), height <= 0.60\textheight (5.81 in)
MAIN_MAX <- c(w = 6.27, h = 6.97)
SUPP_MAX <- c(w = 5.95, h = 5.81)

PROD_ORDER <- c("oisst", "coraltemp", "mur")
PROD_LABEL <- c(oisst = "OISST (25 km)", coraltemp = "CoralTemp (5 km)", mur = "MUR (1 km)")
PROD_COL   <- c(oisst = "#D55E00", coraltemp = "#009E73", mur = "#0072B2")   # Okabe Ito
PROD_SHAPE <- c(oisst = 16, coraltemp = 17, mur = 15)                         # second cue for greyscale
CURVE_ORDER <- c("spike3", "peak3", "decay", "delay10")
CURVE_LABEL <- c(spike3 = "Spike at lag 3", peak3 = "Peak at lag 3", decay = "Decay", delay10 = "Peak at lag 10")
N_SUBSITES <- 77
PLOT_LAGS  <- 20                 # Figures 2 and 4, and S1
XCF_LAGS   <- 10                 # Figure 1b
FIG4_CURVES <- c("peak3", "decay")
R2_MAIN    <- 0.3                # Figure 4
R2_FIG5    <- c(0.1, 0.3)        # Figure 5
FIG3_BOOT_R <- 300               # stated in the Figure 3 caption; checked against the log of d04e by the user
FIG4B_MARK_EVERY <- 2           # Figure 4(b): spline markers at every second lag
FIG4B_BANDS <- FALSE             # the published 4(b) has no bands; TRUE adds replicate bands
S1_ZU_VALID_ONLY <- TRUE         # TRUE (as published): implied Z and U curves use only subsites with a valid decomposition
                                 # (decomp_valid in site_metrics.csv); FALSE keeps the frozen d04 behaviour (all 77)
MAP_MARGIN <- c(lon = 2.0, lat = 1.5)   # degrees around the subsites' bounding box (the map shows the study area;
                                        # the margin keeps enough WA coastline for orientation). Window computed in section 1.
SETTING_ORDER <- c("flat150", "flat250", "flat350", "flat500", "flat700", "parzen350")
SETTING_LABEL <- c(flat150 = "150", flat250 = "250", flat350 = "350", flat500 = "500", flat700 = "700",
                   parzen350 = "P350")   # P350 = Parzen window to 350 days (defined in the S3 caption)

MAPDATA_VERSION <- "2.3.1"       # version used for the production figures (worldHires coastline)
for (p in c("data.table", "ggplot2", "patchwork", "maps", "mapdata"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(data.table); library(ggplot2); library(patchwork)
for (d in c(MAIN_DIR, SUPP_DIR, UPL_DIR)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
while (sink.number() > 0) sink()
sink(file.path(OUT_DIR, "d17_log.txt"), split = TRUE)
cat("d17 submission figures |", format(Sys.time()), "|", R.version.string, "\n")
cat("Package versions:", paste(sapply(c("data.table", "ggplot2", "patchwork", "maps", "mapdata"),
    function(p) paste(p, packageVersion(p))), collapse = "; "), "\n\n")

theme_set(theme_bw(base_size = BASE_SIZE) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey95", colour = "grey60"),
                strip.text = element_text(size = BASE_SIZE - 0.5),
                legend.position = "bottom", legend.key.width = unit(1.4, "lines"),
                legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
                plot.tag = element_text(size = BASE_SIZE + 1, face = "bold")))
plab <- function(dt) dt[, plab := factor(PROD_LABEL[as.character(product)], levels = PROD_LABEL[PROD_ORDER])]
pv <- function(x) setNames(x[PROD_ORDER], PROD_LABEL[PROD_ORDER])
scale_prod_col   <- scale_colour_manual(values = pv(PROD_COL), name = NULL)
scale_prod_fill  <- scale_fill_manual(values = pv(PROD_COL), name = NULL)
scale_prod_shape <- scale_shape_manual(values = pv(PROD_SHAPE), name = NULL)
agg <- function(k) function(x) if (length(x)) round(mean(x), k) else NA_real_   # safe dcast aggregator
need <- function(f) { if (!file.exists(f)) stop("Missing input: ", f); fread(f) }
pdf_dev <- if (capabilities("cairo")) cairo_pdf else "pdf"

save_main <- function(p, n, w, h) {
  if (w > MAIN_MAX["w"] + 1e-9 || h > MAIN_MAX["h"] + 1e-9) stop("Figure ", n, " exceeds the main page limits")
  ggsave(file.path(MAIN_DIR, sprintf("fig%d.pdf", n)), p, width = w, height = h, device = pdf_dev)
  file.copy(file.path(MAIN_DIR, sprintf("fig%d.pdf", n)), file.path(UPL_DIR, sprintf("Figure_%d.pdf", n)), overwrite = TRUE)  # vector upload file
  ggsave(file.path(UPL_DIR, sprintf("Figure%d.tiff", n)), p, width = w, height = h, dpi = DPI,
         device = "tiff", compression = "lzw", bg = "white")
  cat(sprintf("Saved Figure %d: %.2f x %.2f in (vector pdf, Figure_n.pdf upload copy, and tiff at %d dpi)\n", n, w, h, DPI))
}
save_supp <- function(p, n, w, h) {
  if (w > SUPP_MAX["w"] + 1e-9 || h > SUPP_MAX["h"] + 1e-9) stop("Figure S", n, " exceeds the supplement page limits")
  ggsave(file.path(SUPP_DIR, sprintf("figS%d.pdf", n)), p, width = w, height = h, device = pdf_dev)    # vector (C2)
  ggsave(file.path(SUPP_DIR, sprintf("figS%d.png", n)), p, width = w, height = h, dpi = DPI, bg = "white")  # kept for comparison
  cat(sprintf("Saved Figure S%d: %.2f x %.2f in (vector pdf, and png at %d dpi)\n", n, w, h, DPI))
}

## The 77 analysis subsites (as d04d and d09)
s77 <- unique(need(file.path(D04D_DIR, "site_clusters.csv"))$subsite_id)
cat("Analysis subsites:", length(s77), "\n")
if (length(s77) != N_SUBSITES) stop("Expected ", N_SUBSITES, " analysis subsites")

## ---- 1. Figure 1: map and cross covariance ---------------------------------
sm <- need(file.path(D04_DIR, "site_metrics.csv"))
sm <- sm[variant == "primary" & subsite_id %in% s77 & product %in% PROD_ORDER]
cat("\nFigure 1a: subsites by product\n"); print(sm[, .N, by = product])
plab(sm)
MAP_XLIM <- range(sm$lon) + c(-1, 1) * MAP_MARGIN[["lon"]]
MAP_YLIM <- range(sm$lat) + c(-1, 1) * MAP_MARGIN[["lat"]]
cat(sprintf("Map window: lon %.2f to %.2f, lat %.2f to %.2f (subsites span lon %.2f to %.2f, lat %.2f to %.2f)\n",
            MAP_XLIM[1], MAP_XLIM[2], MAP_YLIM[1], MAP_YLIM[2], min(sm$lon), max(sm$lon), min(sm$lat), max(sm$lat)))
library(maps); library(mapdata)              # high resolution coastline, as in the published Figure 1
coast <- as.data.table(ggplot2::map_data("worldHires", region = "Australia"))
if (!nrow(coast)) stop("Figure 1: mapdata::worldHires returned no Australian coastline")
cat("Coastline: mapdata::worldHires,", nrow(coast), "vertices\n")
if (packageVersion("mapdata") != MAPDATA_VERSION)
  warning("mapdata ", packageVersion("mapdata"), " differs from the recorded version ", MAPDATA_VERSION)
p1a <- ggplot() +
  geom_polygon(data = coast, aes(long, lat, group = group), fill = "grey88", colour = "grey40", linewidth = 0.2) +
  geom_point(data = sm, aes(lon, lat, fill = lambda), shape = 21, colour = "grey15", stroke = 0.2, size = 1.5) +
  scale_fill_gradient2(midpoint = 1, low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                       name = expression(hat(lambda))) +
  coord_quickmap(xlim = MAP_XLIM, ylim = MAP_YLIM, expand = FALSE) +
  scale_x_continuous(breaks = c(115, 120, 125), labels = function(x) paste0(x, "\u00b0E")) +
  scale_y_continuous(breaks = c(-15, -20, -25, -30, -35), labels = function(y) paste0(-y, "\u00b0S")) +
  facet_wrap(~ plab, nrow = 1) +
  labs(x = NULL, y = NULL, tag = "(a)") +
  guides(fill = guide_colourbar(title.position = "left", title.vjust = 0.9)) +
  theme(legend.position = "bottom", legend.key.width = unit(3.5, "lines"), legend.key.height = unit(0.5, "lines"),
        legend.title = element_text(margin = margin(r = 6)),   # horizontal key below the maps; avoids the clipped title
        axis.text = element_text(size = BASE_SIZE - 1.5))

xcf <- need(file.path(D04_DIR, "xcf_primary.csv"))
xcf <- xcf[subsite_id %in% s77 & product %in% PROD_ORDER]
xcf[, rho := g_xw / g_xw[lag == 0], by = .(subsite_id, product)]
xcfm <- xcf[abs(lag) <= XCF_LAGS, .(rho = median(rho, na.rm = TRUE), n = sum(!is.na(rho))), by = .(product, lag)]
plab(xcfm)
cat("Figure 1b: median normalised cross covariance at h = -3, 0, +3\n")
print(dcast(xcfm[lag %in% c(-3, 0, 3)], product ~ lag, value.var = "rho", fun.aggregate = agg(3)))
p1b <- ggplot(xcfm, aes(lag, rho, colour = plab, shape = plab)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(linewidth = 0.5) + geom_point(size = 1.3) +
  scale_prod_col + scale_prod_shape +
  scale_x_continuous(breaks = seq(-XCF_LAGS, XCF_LAGS, 2)) +
  labs(x = expression("Offset " * h * " in " * Cov(X[t], W[t + h]) * " (days)"),
       y = "Median cross covariance,\nnormalised to h = 0", tag = "(b)") +
  theme(legend.position = c(0.5, 0.03), legend.justification = c(0.5, 0), legend.direction = "horizontal",   # bottom centre, clear of the curves; numeric position works in ggplot2 3.4 and 3.5
        legend.background = element_rect(fill = "white", colour = "grey70", linewidth = 0.2))
save_main(p1a / p1b + plot_layout(heights = c(1.3, 1)), 1, 6.27, 5.9)

## ---- 2. Figure 2: pooled lag curves ----------------------------------------
pc <- need(file.path(D04D_DIR, "pooled_curves.csv"))[product %in% PROD_ORDER & lag <= PLOT_LAGS]
plab(pc); pc[, cl := factor(CURVE_LABEL[curve], levels = CURVE_LABEL[CURVE_ORDER])]
cat("\nFigure 2 (check against Table 2): lag 0 and lag 1 of the pooled curve\n")
print(dcast(pc[lag %in% 0:1], curve + lag ~ product, value.var = "pooled", fun.aggregate = agg(3)))
LT2 <- c("Distorted curve (product colour)" = "solid", "Reference curve" = "22")
p2 <- ggplot(pc, aes(lag)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(aes(ymin = clus_lo, ymax = clus_hi, fill = plab), alpha = 0.25) +
  geom_line(aes(y = pooled, colour = plab, linetype = names(LT2)[1]), linewidth = 0.7) +
  geom_line(aes(y = true, linetype = names(LT2)[2]), colour = "black", linewidth = 0.5) +
  scale_prod_col + scale_prod_fill +
  scale_linetype_manual(values = LT2, name = NULL) +
  guides(colour = "none", fill = "none",
         linetype = guide_legend(override.aes = list(colour = c("grey35", "black"), linewidth = 0.6))) +
  facet_grid(cl ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient")
save_main(p2, 2, 6.27, 6.6)

## ---- 3. Figure 3: interior and start fold ----------------------------------
pi_tab <- need(file.path(D04E_DIR, "primary_intervals.csv"))
f3 <- pi_tab[product %in% PROD_ORDER &
             ((curve == "peak3" & quantity %in% c("lag0_interior", "lag0_fold_start", "lag0_total")) |
              (curve == "decay" & quantity %in% c("lag1_interior", "lag1_fold_start", "lag1_total")))]
if (nrow(f3) != 18) stop("Figure 3: expected 18 rows, found ", nrow(f3))
if (anyNA(f3$lo)) stop("Figure 3: an interval was withheld in primary_intervals.csv")
f3[, panel := factor(ifelse(curve == "peak3", "Lag 0 error, peak at lag 3", "Lag 1 error, decay"),
                     levels = c("Lag 0 error, peak at lag 3", "Lag 1 error, decay"))]
f3[, part := factor(sub("^lag[01]_", "", quantity), levels = c("interior", "fold_start", "total"),
                    labels = c("Interior", "Start fold", "Total"))]
plab(f3)
cat("\nFigure 3 (check against Section 5.2 and Table S8.2):\n")
print(dcast(f3[, .(panel, part, plab, txt = sprintf("%+.3f [%.3f, %.3f]", estimate, lo, hi))], panel + part ~ plab, value.var = "txt"))
p3 <- ggplot(f3, aes(part, estimate, colour = plab, shape = plab)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.6), size = 0.35, linewidth = 0.5) +
  scale_prod_col + scale_prod_shape +
  facet_wrap(~ panel, scales = "free_y") +
  labs(x = NULL, y = "Estimated minus true coefficient")
save_main(p3, 3, 6.27, 3.1)

## ---- 4. Figure 4: semisynthetic fits --------------------------------------
tg <- need(file.path(D06_DIR, "targets.csv"))[scale == "daily" & product %in% PROD_ORDER &
                                              curve %in% FIG4_CURVES & lag <= PLOT_LAGS]
rc <- need(file.path(D06_DIR, "replicate_curves.csv"))[scale == "daily" & r2 == R2_MAIN & product %in% PROD_ORDER &
                                                      curve %in% FIG4_CURVES & lag <= PLOT_LAGS]
tw <- dcast(tg, product + curve + lag ~ target, value.var = "value")
need_cols <- c("true", "E1", "E2", "E2C_df5", "E2CX_df5", "E2C_df8", "E2CX_df8")
if (length(setdiff(need_cols, names(tw)))) stop("Figure 4: targets.csv lacks ", paste(setdiff(need_cols, names(tw)), collapse = ", "))
plab(tw); plab(rc)
cl4 <- function(dt) dt[, cl := factor(CURVE_LABEL[curve], levels = CURVE_LABEL[FIG4_CURVES])]
cl4(tw); cl4(rc)
## (a) unconstrained product model
u <- rc[model == "U-W"]
la <- melt(tw, id.vars = c("plab", "cl", "lag"), measure.vars = c("true", "E1", "E2"), variable.name = "what")
lab4a <- c(true = "True curve", E1 = "E1", E2 = "E2")
la[, what := factor(lab4a[as.character(what)], levels = lab4a)]
p4a <- ggplot() +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3) +
  geom_ribbon(data = u, aes(lag, ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd), fill = "grey80") +
  geom_line(data = la, aes(lag, value, linetype = what, colour = what), linewidth = 0.6) +
  scale_colour_manual(values = setNames(c("black", "#0072B2", "#CC79A7"), lab4a), name = NULL,
                      labels = c("True curve", expression(E[1] * ": pooled operator"), expression(E[2] * ": complete case fit"))) +
  scale_linetype_manual(values = setNames(c("solid", "42", "12"), lab4a), name = NULL,
                        labels = c("True curve", expression(E[1] * ": pooled operator"), expression(E[2] * ": complete case fit"))) +
  facet_grid(cl ~ plab, scales = "free_y") +
  labs(x = NULL, y = "Coefficient", tag = "(a)")
## (b) splines on the product (E2C, solid) and on the logger (E2C-X, dotted), 5 and 8 df
lb <- rbindlist(lapply(c(5, 8), function(d) rbind(
  tw[, .(plab, cl, lag, df = paste0(d, " df"), fit = "W", value = get(paste0("E2C_df", d)))],
  tw[, .(plab, cl, lag, df = paste0(d, " df"), fit = "X", value = get(paste0("E2CX_df", d)))])))
lb[, fit := factor(fit, levels = c("W", "X"))]
DF_COL <- c("5 df" = "#E69F00", "8 df" = "#56B4E9")
DF_SHAPE <- c("5 df" = 1, "8 df" = 17)               # open circle, filled triangle
p4b <- ggplot() + geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.3)
if (FIG4B_BANDS) {
  sb <- rc[model %in% c("S5-W", "S8-W")][, df := ifelse(model == "S5-W", "5 df", "8 df")]
  p4b <- p4b + geom_ribbon(data = sb, aes(lag, ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd, fill = df), alpha = 0.2) +
    scale_fill_manual(values = DF_COL, guide = "none")
}
p4b <- p4b +
  geom_line(data = tw, aes(lag, true), colour = "black", linewidth = 0.45) +
  geom_line(data = lb, aes(lag, value, colour = df, linetype = fit), linewidth = 0.65) +
  geom_point(data = lb[lag %% FIG4B_MARK_EVERY == 0], aes(lag, value, colour = df, shape = df),
             size = 1.1, stroke = 0.6) +             # markers: second cue for 5 and 8 df in greyscale
  scale_colour_manual(values = DF_COL, name = "Lag spline") +
  scale_shape_manual(values = DF_SHAPE, name = "Lag spline") +
  scale_linetype_manual(values = c(W = "solid", X = "11"), name = NULL,
                        labels = c(expression("On product (" * E["2C"] * ")"), expression("On logger (" * E["2C-X"] * ")"))) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1),   # fixes the legend order (Lag spline first), which otherwise varies between runs
         linetype = guide_legend(order = 2, override.aes = list(colour = "grey25"))) +
  facet_grid(cl ~ plab, scales = "free_y") +
  labs(x = "Lag (days)", y = "Coefficient", tag = "(b)")
cat("\nFigure 4 (R2 =", R2_MAIN, "): replicates per model in replicate_curves are as d06; band = mean +/- 1.96 SD of U-W\n")
save_main(p4a / p4b, 4, 6.27, 6.9)

## ---- 5. Figure 5: coverage -------------------------------------------------
rs <- need(file.path(D06_DIR, "replicate_summary.csv"))[scale == "daily" & product %in% PROD_ORDER & r2 %in% R2_FIG5]
cv <- rs[, .(coverage = mean(coverage_truth), n_curves = .N), by = .(model, product, metric, r2)]
cat("\nFigure 5: rows averaged per point (expected 4, one per reference curve):", paste(unique(cv$n_curves), collapse = ", "), "\n")
if (any(cv$n_curves != length(CURVE_ORDER))) warning("Figure 5: not every point averages exactly four reference curves; check replicate_summary.csv")
cv[, model := factor(model, levels = c("U-W", "S5-W", "S8-W", "U-X", "S5-X", "S8-X"))]
cv[, metric := factor(metric, levels = c("cum_ratio", "d_lag0", "d_lag1"),
                      labels = c("Cumulative effect", "Lag 0 coefficient", "Lag 1 coefficient"))]
cv[, r2lab := factor(paste0("R\u00b2 = ", r2), levels = paste0("R\u00b2 = ", R2_FIG5))]
plab(cv)
cat("Figure 5 coverage (check against Table S7.5, daily rows):\n")
print(dcast(cv, model + plab ~ metric + r2, value.var = "coverage", fun.aggregate = agg(2)))
## Product: colour and shape (greyscale cue). R2: open (0.1) or filled with the product colour (0.3).
cv[, fk := paste(product, r2)]
FILL5 <- c(setNames(rep("white", 3), paste(PROD_ORDER, R2_FIG5[1])), setNames(PROD_COL[PROD_ORDER], paste(PROD_ORDER, R2_FIG5[2])))
p5 <- ggplot(cv, aes(model, coverage, colour = plab, shape = plab, fill = fk, group = interaction(plab, r2lab))) +
  geom_hline(yintercept = 0.95, linetype = "dashed", colour = "grey40") +
  geom_vline(xintercept = 3.5, colour = "grey80") +
  geom_point(position = position_dodge(width = 0.75), size = 1.7, stroke = 0.6) +
  scale_x_discrete() +                     # declared first so the vertical rule at 3.5 sits between models
  scale_prod_col + scale_shape_manual(values = pv(c(oisst = 21, coraltemp = 24, mur = 22)), name = NULL) +
  scale_fill_manual(values = FILL5, breaks = paste("oisst", R2_FIG5), name = NULL,
                    labels = c(paste0("R\u00b2 = ", R2_FIG5[1], " (open)"), paste0("R\u00b2 = ", R2_FIG5[2], " (filled)"))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  facet_wrap(~ metric, ncol = 1) +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(fill = unname(PROD_COL[PROD_ORDER]))),
         shape = guide_legend(order = 1, nrow = 1),
         fill = guide_legend(order = 2, nrow = 1, override.aes = list(shape = 21, colour = "grey20", fill = c("white", "grey45")))) +
  theme(legend.box = "vertical") +
  labs(x = "Model (W: product; X: logger oracle)", y = "Coverage of the true value")
save_main(p5, 5, 5.2, 6.4)

## ---- 6. Figure S1: autocorrelation of the series and implied components ----
acf <- need(file.path(D04_DIR, "acf_primary.csv"))[subsite_id %in% s77 & product %in% PROD_ORDER & lag <= PLOT_LAGS]
cat("\nFigure S1: subsites per product in acf_primary.csv after restriction to the 77:\n")
print(acf[, .(subsites = uniqueN(subsite_id)), by = product])
acfl <- melt(acf, id.vars = c("subsite_id", "product", "lag"),
             measure.vars = c("g_x", "g_w", "g_z", "g_u", "g_diff"), variable.name = "series", value.name = "g")
acfl[, rho := g / g[lag == 0], by = .(subsite_id, product, series)]
## Diagnostic: implied components at subsites where the decomposition is not valid (e.g. negative implied variance)
dv <- unique(need(file.path(D04_DIR, "site_metrics.csv"))[variant == "primary" & subsite_id %in% s77,
                                                         .(subsite_id, product, decomp_valid = as.logical(decomp_valid))])
acfl <- merge(acfl, dv, by = c("subsite_id", "product"), all.x = TRUE)
cat("Figure S1: subsites with a valid decomposition, by product:\n")
print(dv[, .(valid = sum(decomp_valid, na.rm = TRUE), of = .N), by = product])
cat("Figure S1: median implied autocorrelation at lag 10, all subsites against valid only:\n")
print(dcast(acfl[lag == 10 & series %in% c("g_z", "g_u"),
                 .(all = round(median(rho, na.rm = TRUE), 3), valid_only = round(median(rho[decomp_valid %in% TRUE], na.rm = TRUE), 3)),
                 by = .(product, series)], product ~ series, value.var = c("all", "valid_only")))
if (S1_ZU_VALID_ONLY) acfl <- acfl[!(series %in% c("g_z", "g_u")) | decomp_valid %in% TRUE]
acfm <- acfl[, .(rho = median(rho, na.rm = TRUE)), by = .(product, series, lag)]
SER_LAB <- c(g_x = "X, logger", g_w = "W, product", g_z = "Z, shared (implied)",
             g_u = "U, product error (implied)", g_diff = "X \u2212 W")
acfm[, series := factor(SER_LAB[as.character(series)], levels = SER_LAB)]
plab(acfm)
cat("Figure S1: median autocorrelation of X - W at lags 5, 10, 20 (text, S5.2: 0.23 to 0.30 at lag 10, 0.15 to 0.21 at lag 20)\n")
print(dcast(acfm[series == SER_LAB[["g_diff"]] & lag %in% c(5, 10, 20)], product ~ lag, value.var = "rho",
            fun.aggregate = agg(3)))
SER_COL <- setNames(c("black", "#0072B2", "#009E73", "#D55E00", "#CC79A7"), SER_LAB)
SER_LT  <- setNames(c("solid", "62", "22", "12", "6212"), SER_LAB)   # every series distinct in greyscale
pS1 <- ggplot(acfm, aes(lag, rho, colour = series, linetype = series)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) + geom_line(linewidth = 0.6) +
  scale_colour_manual(values = SER_COL, name = NULL) + scale_linetype_manual(values = SER_LT, name = NULL) +
  facet_wrap(~ plab, nrow = 1) +
  guides(colour = guide_legend(nrow = 2), linetype = guide_legend(nrow = 2)) +
  labs(x = "Lag (days)", y = "Median autocorrelation")
save_supp(pS1, 1, 5.95, 2.9)

## ---- 7. Figure S2: scalar metrics under three estimands --------------------
pm <- need(file.path(D04D_DIR, "pooled_metrics.csv"))[primary == TRUE & product %in% PROD_ORDER]
plab(pm); pm[, cl := factor(CURVE_LABEL[curve], levels = CURVE_LABEL[CURVE_ORDER])]
MET_LAB <- c(cum_ratio = "Cumulative ratio", d_lag0 = "Lag 0 error", d_lag1 = "Lag 1 error")
pm[, met := factor(MET_LAB[metric], levels = MET_LAB)]
iv <- rbind(pm[, .(plab, cl, met, lo = clus_lo, hi = clus_hi, interval = "Cluster bootstrap 95%")],
            pm[, .(plab, cl, met, lo = site_lo, hi = site_hi, interval = "Subsite bootstrap 95%")])
iv[, interval := factor(interval, levels = c("Cluster bootstrap 95%", "Subsite bootstrap 95%"))]
EST_LAB <- c(pooled = "Pooled operator", mean_of_B = "Mean of subsite operators", median_of_sites = "Median of subsite curves")
es <- melt(pm, id.vars = c("plab", "cl", "met"), measure.vars = names(EST_LAB), variable.name = "est", value.name = "x")
es[, est := factor(EST_LAB[as.character(est)], levels = EST_LAB)]
ref <- data.table(met = factor(MET_LAB, levels = MET_LAB), x0 = c(1, 0, 0))
cat("\nFigure S2: largest gap between the three estimands on the scalar metrics (text: at most 0.05):",
    round(max(es[, max(x) - min(x), by = .(plab, cl, met)]$V1), 3), "\n")
pS2 <- ggplot() +
  geom_vline(data = ref, aes(xintercept = x0), colour = "grey60", linewidth = 0.3) +
  geom_linerange(data = iv, aes(y = plab, xmin = lo, xmax = hi, colour = interval, linewidth = interval)) +
  geom_point(data = es, aes(x, plab, shape = est), size = 1.4, stroke = 0.6, colour = "grey10") +
  scale_colour_manual(values = c("Cluster bootstrap 95%" = "#9ECAE1", "Subsite bootstrap 95%" = "#08519C"), name = NULL) +
  scale_linewidth_manual(values = c("Cluster bootstrap 95%" = 2.2, "Subsite bootstrap 95%" = 0.6), name = NULL) +
  scale_shape_manual(values = setNames(c(16, 4, 1), EST_LAB), name = NULL) +
  scale_y_discrete(limits = rev) +
  facet_grid(cl ~ met, scales = "free_x") +
  guides(colour = guide_legend(order = 1, nrow = 1), linewidth = guide_legend(order = 1, nrow = 1),
         shape = guide_legend(order = 2, nrow = 1)) +
  theme(legend.box = "vertical", axis.text.x = element_text(size = BASE_SIZE - 1.5)) +
  labs(x = NULL, y = NULL)
save_supp(pS2, 2, 5.95, 5.6)

## ---- 8. Figure S3: decomposition parts by covariance setting --------------
ds <- need(file.path(D04E_DIR, "decomposition_by_setting.csv"))
ds <- ds[product %in% PROD_ORDER & curve %in% c("peak3", "decay") &
         grepl("^lag[01]_(interior|fold_start|fold_end|total)$", quantity)]
miss <- setdiff(SETTING_ORDER, unique(ds$setting)); if (length(miss)) stop("Figure S3: settings missing: ", paste(miss, collapse = ", "))
ds <- ds[setting %in% SETTING_ORDER]
ds[, flat := grepl("^flat", setting)]   # set from the raw setting code, before relabelling
ds[, setting := factor(setting, levels = SETTING_ORDER, labels = SETTING_LABEL[SETTING_ORDER])]
ds[, lagk := sub("_.*", "", quantity)]
ds[, row := factor(paste0(CURVE_LABEL[curve], ", ", sub("lag", "lag ", lagk)),
                   levels = c("Peak at lag 3, lag 0", "Peak at lag 3, lag 1", "Decay, lag 0", "Decay, lag 1"))]
ds[, part := factor(sub("^lag[01]_", "", quantity), levels = c("interior", "fold_start", "fold_end", "total"),
                    labels = c("Interior", "Start fold", "End fold", "Total"))]
plab(ds)
cat("\nFigure S3: range over the five flat settings of each lag 0 and lag 1 part (text: at most 0.005):\n")
print(dcast(ds[flat == TRUE & part != "Total", .(range = round(max(value) - min(value), 4)), by = .(product, row, part)],
            row + part ~ product, value.var = "range"))
pS3 <- ggplot(ds, aes(setting, value, colour = plab, shape = plab)) +
  geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.3) +
  geom_line(data = ds[flat == TRUE], aes(group = plab), linewidth = 0.4) +
  geom_point(size = 1.2) +
  scale_prod_col + scale_prod_shape +
  facet_grid(row ~ part, scales = "free_y") +
  labs(x = "Covariance setting: flat taper horizon (days), or P350", y = "Estimated minus true coefficient") +
  theme(axis.text.x = element_text(size = BASE_SIZE - 2.5), strip.text.y = element_text(size = BASE_SIZE - 1.5))
save_supp(pS3, 3, 5.95, 5.6)

cat("\nDone. Figures written to", OUT_DIR, "\n")
sink()
writeLines(capture.output(sessionInfo()), file.path(OUT_DIR, "sessionInfo.txt"))
