# Post hoc descriptive re-tabulation for Supplementary Information 4.1 (beta[1],
# balanced varsel = FALSE sweep, n = 80, 160, 320): beta[1] estimation performance by
# beta[1]'s own diagnostics (R-hat <= 1.01, bulk-ESS >= 400 and tail-ESS >= 400 for
# beta[1] alone), in addition to the six-parameter primary status.
# Reads per-task summaries only; no refitting.
#
# Usage: Rscript beta_accuracy_by_beta_only_status.R path/to/beta_estimand_by_task.csv
#   (the file is in revision_20260911/ of the analysis archive; 149 completed fits)
#
# Output: (1) estimation performance by beta-only status (rows for Supplemental
# Table 4.1), (2) simulation standard errors of the bias and Wilson intervals for
# coverage, (3) the beta-only non-pass fits at n = 320, one row per fit.
# group_stats() computes (1) and (2). Check 1 recomputes the beta-only flag, Check 2
# applies group_stats() to the groups by primary status and compares the results with
# the archived output of 03_summarize_beta.R, and Check 3 compares the numbers of fits;
# the script stops if any of them differs. Check 2 needs
# beta_estimand_by_n_and_primary_status.csv in the folder of the input file; without it
# the script prints NOT checked and goes on.

options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
f <- if (length(args) >= 1) args[1] else "beta_estimand_by_task.csv"
d <- read.csv(f)
cat(R.version.string, "| input rows:", nrow(d), "\n")

wilson <- function(k, m) {
  z <- qnorm(0.975)
  center <- (k / m + z^2 / (2 * m)) / (1 + z^2 / m)
  half <- z * sqrt((k / m) * (1 - k / m) / m + z^2 / (4 * m^2)) / (1 + z^2 / m)
  c(center - half, center + half)
}

# All statistics of one group of fits, unrounded.
group_stats <- function(s) {
  e <- s$estimation_error
  k <- sum(s$covered)
  m <- nrow(s)
  w <- wilson(k, m)
  c(fits = m, covered = k, coverage_percent = 100 * k / m,
    bias = mean(e), bias_se = if (m >= 2) sd(e) / sqrt(m) else NA_real_,
    rmse = sqrt(mean(e^2)), wilson_lower = w[1], wilson_upper = w[2],
    width = mean(s$interval_width))
}

primary_group <- function(n, status)
  d[d$n == n & (status == "all completed" | d$primary_status == status), ]

# Largest absolute difference; stops if any value differs or is missing on one side only.
compare <- function(x, y, what) {
  x <- unname(as.numeric(x))
  y <- unname(as.numeric(y))
  if (length(x) != length(y) || !identical(is.na(x), is.na(y)))
    stop("missing values or lengths differ: ", what)
  diff <- max(abs(x - y), na.rm = TRUE)
  if (!is.finite(diff) || diff > 1e-8) stop("values differ by ", format(diff), ": ", what)
  diff
}

# Check 1: the beta[1]-only flag recomputed from the stored diagnostics.
d$beta1_pass <- d$rhat <= 1.01 & d$bulk_ess >= 400 & d$tail_ess >= 400
if (!identical(d$beta1_pass, as.logical(d$beta_only_pass)))
  stop("the recomputed flag differs from the stored beta_only_pass")
cat("Recomputed flag equals stored beta_only_pass in all rows: TRUE\n")

# Check 2: group_stats() must reproduce the archived rows by primary status.
ref_file <- file.path(dirname(f), "beta_estimand_by_n_and_primary_status.csv")
if (file.exists(ref_file)) {
  ref <- read.csv(ref_file)
  dev <- sapply(seq_len(nrow(ref)), function(i) {
    r <- ref[i, ]
    g <- group_stats(primary_group(r$n, r$primary_status))
    compare(g[c("bias", "bias_se", "rmse", "covered", "fits", "coverage_percent",
                "wilson_lower", "wilson_upper", "width")],
            unlist(r[c("bias", "simulation_bias_mcse", "RMSE", "coverage_k", "coverage_m",
                       "coverage_percent", "simulation_coverage_wilson_lower",
                       "simulation_coverage_wilson_upper", "mean_interval_width")]),
            paste("Table 4.1 row", i))
  })
  cat("Largest difference from the archived rows of Table 4.1:", format(max(dev)),
      "in", nrow(ref), "rows\n")
} else cat("Archived rows of Table 4.1 not found; these statistics were NOT checked\n")

# Statistics by n and beta-only status.
key <- expand.grid(status = c("Pass", "Non-pass"), n = sort(unique(d$n)), stringsAsFactors = FALSE)
g <- as.data.frame(t(mapply(function(status, n)
  group_stats(d[d$n == n & d$beta1_pass == (status == "Pass"), ]), key$status, key$n)))

# Check 3: the rows are labelled with the right status.
stored <- mapply(function(status, n)
  sum(d$n == n & d$beta_only_pass == (status == "Pass")), key$status, key$n)
invisible(compare(g$fits, stored, "numbers of fits by beta-only status"))

id <- data.frame(n = key$n, beta_only_status = key$status)
fmt <- function(x, k) sprintf(paste0("%.", k, "f"), x)

cat("\n(1) beta[1] estimation performance by n and beta-only status:\n")
print(data.frame(id, fits = g$fits, bias = fmt(g$bias, 4), rmse = fmt(g$rmse, 4),
                 coverage = sprintf("%d/%d (%.1f%%)", g$covered, g$fits, g$coverage_percent),
                 mean_interval_width = fmt(g$width, 4)), row.names = FALSE)

cat("\n(2) Simulation standard error of the bias and Wilson 95% interval for coverage:\n")
print(data.frame(id, simulation_bias_mcse = fmt(g$bias_se, 4),
                 simulation_coverage_wilson_lower = fmt(g$wilson_lower, 4),
                 simulation_coverage_wilson_upper = fmt(g$wilson_upper, 4)), row.names = FALSE)

cat("\n(3) The beta-only non-pass fits at n = 320, one row per fit:\n")
small <- d[d$n == 320 & !d$beta1_pass, ]
small <- small[order(small$estimation_error), ]
print(data.frame(estimation_error = fmt(small$estimation_error, 4),
                 covered = small$covered), row.names = FALSE)
