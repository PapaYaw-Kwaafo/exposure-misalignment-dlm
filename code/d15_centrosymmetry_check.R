# d15_centrosymmetry_check.R
# Purpose: check whether the frozen pooled daily operators B_hat (L = 42) are
#          centrosymmetric, B = J B J. By Proposition 5(b) this holds if and only
#          if the pooled cross covariance gamma_XW(h) is even for |h| <= L.
#          Supports the symmetry statement in Supplement S5 of the manuscript.
# Input:   output/d04d_pooled/B_pooled_long.csv (frozen, in the repository)
# Output:  printed table; output/d15_centrosymmetry/centrosymmetry_check.csv
# No analysis is rerun; the frozen operator is only read.

# ---- Configuration -------------------------------------------------------
PROJECT_DIR <- Sys.getenv("EXPOSURE_PROJECT_DIR", ".")
IN_FILE     <- file.path(PROJECT_DIR, "output", "d04d_pooled", "B_pooled_long.csv")
OUT_DIR     <- file.path(PROJECT_DIR, "output", "d15_centrosymmetry")
L_EXPECTED  <- 42

# Column names in B_pooled_long.csv. The script prints the actual names first;
# if these do not match, edit them here and rerun.
COL_PRODUCT <- "product"
COL_ROW     <- "i"      # estimated lag (row of B)
COL_COL     <- "j"      # true lag (column of B)
COL_VALUE   <- "b"
# Optional filter, for example list(variant = "primary"); NULL for none
FILTER      <- NULL

# ---- Read ----------------------------------------------------------------
suppressPackageStartupMessages(library(data.table))
stopifnot(file.exists(IN_FILE))
d <- fread(IN_FILE)
cat("Columns in", basename(IN_FILE), ":\n"); print(names(d))
cat("First rows:\n"); print(head(d, 5))

if (!is.null(FILTER)) for (nm in names(FILTER)) d <- d[get(nm) == FILTER[[nm]]]
need <- c(COL_PRODUCT, COL_ROW, COL_COL, COL_VALUE)
miss <- setdiff(need, names(d))
if (length(miss)) stop("Edit the column names in the configuration. Missing: ",
                       paste(miss, collapse = ", "))

# ---- Check ---------------------------------------------------------------
res <- rbindlist(lapply(split(d, by = COL_PRODUCT), function(x) {
  p <- x[[COL_PRODUCT]][1]
  i <- as.integer(x[[COL_ROW]]); j <- as.integer(x[[COL_COL]])
  n <- L_EXPECTED + 1
  # Safeguard 1: lag indices must be exactly 0..L for both rows and columns
  if (!setequal(unique(i), 0:L_EXPECTED) || !setequal(unique(j), 0:L_EXPECTED))
    stop("Product ", p, ": row or column lags are not exactly 0..", L_EXPECTED,
         " (rows ", min(i), "..", max(i), ", columns ", min(j), "..", max(j), ")")
  # Safeguard 2: exactly (L+1)^2 rows and no duplicate (i, j) pairs
  if (nrow(x) != n^2) stop("Product ", p, ": ", nrow(x), " rows, expected ", n^2)
  if (anyDuplicated(data.table(i, j))) stop("Product ", p, ": duplicate (i, j) lag pairs")
  B <- matrix(NA_real_, n, n)
  B[cbind(i + 1, j + 1)] <- x[[COL_VALUE]]
  if (anyNA(B)) stop("Operator incomplete for product ", p)
  J  <- diag(n)[n:1, ]
  D  <- B - J %*% B %*% J
  data.table(product        = p,
             n_pairs        = nrow(x),
             max_abs_B      = max(abs(B)),
             max_abs_B_JBJ  = max(abs(D)),
             relative       = max(abs(D)) / max(abs(B)),
             B00            = B[1, 1],  BLL     = B[n, n],
             B10            = B[2, 1],  BLm1L   = B[n - 1, n])
}))

cat("\nCentrosymmetry check, B - J B J (row 0 / col 0 against row L / col L):\n")
print(res, digits = 4)
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
fwrite(res, file.path(OUT_DIR, "centrosymmetry_check.csv"))
cat("\nWritten:", file.path(OUT_DIR, "centrosymmetry_check.csv"), "\n")
cat("Interpretation: values of max_abs_B_JBJ well above numerical error (about 1e-12)\n",
    "mean that B_hat is not centrosymmetric, so the pooled cross covariance is not even\n",
    "over |h| <= 42 (Proposition 5(b)).\n")
