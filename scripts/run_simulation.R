# ---------------------------------------------------------------------------
# run_simulation.R
# Main script: runs parts (a), (b), (c) for n = 200 and n = 1000.
# Run from the project root:   Rscript scripts/run_simulation.R
# Quick test run:              Rscript scripts/run_simulation.R 50
#   (the optional number overrides M, the Monte Carlo sample size)
# ---------------------------------------------------------------------------

source(file = "R/simulate_data.R")
source(file = "R/fit_models.R")
source(file = "R/mc_summary.R")

# ---- Settings from the assignment -----------------------------------------
args <- commandArgs(trailingOnly = TRUE)
M <- if (length(args) >= 1) as.integer(args[1]) else 1000

settings <- list(
  beta0      = 1,
  beta1      = 1,
  alpha      = 3,      # NB overdispersion; R's size = 1 / alpha
  sigma2_x   = 1,
  beta1_null = 1       # H0: beta1 = 1
)
sample_sizes <- c(200, 1000)

models <- list(
  "a_poisson"        = fit_poisson,
  "b_negbin"         = fit_negbin,
  "c_semiparametric" = fit_semiparametric
)

set.seed(seed = 243)

# ---- Run every model x sample-size combination ----------------------------
results_list <- list()
for (model_name in names(models)) {
  for (n in sample_sizes) {
    message("Running ", model_name, " with n = ", n, " (M = ", M, ")")
    res <- run_mc(
      fit_fun    = models[[model_name]],
      M          = M,
      n          = n,
      beta0      = settings$beta0,
      beta1      = settings$beta1,
      alpha      = settings$alpha,
      sigma2_x   = settings$sigma2_x,
      beta1_null = settings$beta1_null
    )
    res$model <- model_name
    results_list[[length(results_list) + 1]] <- res
  }
}

results <- do.call(what = rbind, args = results_list)
results <- results[, c("model", setdiff(names(results), "model"))]

print(x = results, digits = 3)

write.csv(x = results, file = "results/mc_results.csv", row.names = FALSE)
message("Saved results/mc_results.csv")
