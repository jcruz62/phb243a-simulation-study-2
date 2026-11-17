# ---------------------------------------------------------------------------
# mc_summary.R
# Monte Carlo loop (steps ii-iv) and summaries (steps v-viii) from the handout.
# ---------------------------------------------------------------------------

# Run M replicates for one model at one sample size n.
run_mc <- function(fit_fun, M, n, beta0, beta1, alpha, sigma2_x, beta1_null) {
  beta_hat_mat <- matrix(data = NA, nrow = M, ncol = 2,
                         dimnames = list(NULL, c("beta0", "beta1")))
  vcov_list <- vector(mode = "list", length = M)
  converged <- logical(length = M)

  for (m in seq_len(M)) {
    data <- simulate_nb_data(n = n, beta0 = beta0, beta1 = beta1,
                             alpha = alpha, sigma2_x = sigma2_x)
    fit <- fit_fun(data)
    beta_hat_mat[m, ] <- fit$beta_hat
    vcov_list[[m]]    <- fit$vcov_hat
    converged[m]      <- isTRUE(fit$converged)
  }

  summarize_mc(beta_hat_mat = beta_hat_mat, vcov_list = vcov_list,
               converged = converged, n = n, beta_true = c(beta0, beta1),
               beta1_null = beta1_null)
}

# Steps (v)-(viii): Wald test, type I error, MC mean, asymptotic vs empirical variance.
summarize_mc <- function(beta_hat_mat, vcov_list, converged, n, beta_true, beta1_null) {
  keep <- converged & stats::complete.cases(beta_hat_mat)
  beta_hat_mat <- beta_hat_mat[keep, , drop = FALSE]
  vcov_list    <- vcov_list[keep]
  M_used       <- nrow(beta_hat_mat)

  # (v) Wald statistic T_W = (beta1_hat - 1)^2 / var_hat(beta1_hat)
  var_beta1 <- vapply(X = vcov_list, FUN = function(V) V[2, 2], FUN.VALUE = numeric(1))
  T_wald    <- (beta_hat_mat[, "beta1"] - beta1_null)^2 / var_beta1

  # (vi) Empirical type I error: share of T_W above the chi-square(1) 95th percentile
  crit       <- qchisq(p = 0.95, df = 1)
  type1_rate <- mean(T_wald >= crit)

  # (vii) MC mean of beta_hat
  beta_bar <- colMeans(x = beta_hat_mat)

  # (vii) Average of the estimated (1/n) Sigma, then multiply by n to remove 1/n
  vcov_asymp_n <- Reduce(f = `+`, x = vcov_list) / M_used
  Sigma_asymp  <- n * vcov_asymp_n

  # (vii) Empirical covariance of beta_hat across replicates (cov() uses M - 1), times n
  Sigma_emp <- n * stats::cov(x = beta_hat_mat)

  data.frame(
    n              = n,
    M_used         = M_used,
    beta0_bar      = beta_bar[["beta0"]],
    beta1_bar      = beta_bar[["beta1"]],
    bias_beta0     = beta_bar[["beta0"]] - beta_true[1],
    bias_beta1     = beta_bar[["beta1"]] - beta_true[2],
    Sigma_asymp_11 = Sigma_asymp[1, 1],
    Sigma_emp_11   = Sigma_emp[1, 1],
    Sigma_asymp_22 = Sigma_asymp[2, 2],
    Sigma_emp_22   = Sigma_emp[2, 2],
    Sigma_asymp_12 = Sigma_asymp[1, 2],
    Sigma_emp_12   = Sigma_emp[1, 2],
    type1_error    = type1_rate
  )
}
