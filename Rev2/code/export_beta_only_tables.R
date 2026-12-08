# Run from any directory:
# Rscript export_beta_only_tables.R [path/to/beta_estimand_by_task.csv]
# Existing per-task summaries only; no model fitting or raw draws required.
# The companion script checks beta-only classification and the original nine rows.
args0 <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
data_dir <- normalizePath(file.path(script_dir, ".."))
input_file <- if (length(args0)) normalizePath(args0[1]) else
  file.path(data_dir, "coauthor_additions", "beta_estimand_by_task.csv")
if (!file.exists(file.path(dirname(input_file), "beta_estimand_by_n_and_primary_status.csv")))
  stop("Original primary-status summary is required for validation")
# Supply the resolved input path without changing the original script or cwd.
analysis_env <- new.env(parent = globalenv())
analysis_env$commandArgs <- function(trailingOnly = FALSE) {
  if (trailingOnly) input_file else base::commandArgs()
}
sys.source(file.path(script_dir, "beta_accuracy_by_beta_only_status.R"), envir = analysis_env)
d <- analysis_env$d
g <- analysis_env$g
id <- analysis_env$id
stopifnot(nrow(d) == 149L, !anyNA(d$beta1_pass))
original <- read.csv(file.path(data_dir, "tables", "beta_performance_original_primary.csv"))
numeric_names <- setdiff(names(original), "primary_status")
primary <- data.frame(
  diagnostic_scope = ifelse(original$primary_status == "all completed", "all_completed", "primary_six_parameters"),
  diagnostic_status = original$primary_status,
  original[numeric_names], check.names = FALSE)
beta <- data.frame(
  diagnostic_scope = "beta_only",
  diagnostic_status = ifelse(id$beta_only_status == "Pass", "pass", "non-pass"),
  n = id$n, prespecified_at_n = 50,
  completed_at_n = ifelse(id$n == 320, 49, 50),
  evaluable_in_stratum = g$fits,
  numerical_noncompletion_at_n = ifelse(id$n == 320, 1, 0),
  bias = g$bias, simulation_bias_mcse = g$bias_se, RMSE = g$rmse,
  coverage_k = g$covered, coverage_m = g$fits,
  coverage_percent = g$coverage_percent,
  simulation_coverage_wilson_lower = g$wilson_lower,
  simulation_coverage_wilson_upper = g$wilson_upper,
  mean_interval_width = g$width, check.names = FALSE)
beta <- beta[names(primary)]
combined <- rbind(primary, beta)
stopifnot(isTRUE(all.equal(combined[seq_len(nrow(original)), numeric_names],
                          original[numeric_names], tolerance = 1e-12)))
write.csv(combined, file.path(data_dir, "tables", "beta_performance.csv"), row.names = FALSE)
write.csv(beta, file.path(data_dir, "tables", "beta_performance_by_beta_only_status.csv"), row.names = FALSE)
write.csv(d[d$n == 320 & !d$beta1_pass, ],
          file.path(data_dir, "tables", "beta_only_nonpass_n320.csv"), row.names = FALSE)
cat("\nWrote 15 combined rows (9 unchanged original rows and 6 beta-only rows).\n")
