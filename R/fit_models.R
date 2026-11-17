# ---------------------------------------------------------------------------
# fit_models.R
# Three ways to fit the log-linear model log(mu_i) = beta0 + beta1 * x_i.
# Each function returns a list with:
#   beta_hat : estimated (beta0, beta1)
#   vcov_hat : estimated variance matrix of beta_hat, i.e. (1/n) * Sigma_hat
#   converged: TRUE/FALSE, so failed fits can be counted and dropped
# ---------------------------------------------------------------------------

# (a) Poisson regression: assumes Var(y | x) = mu (ignores overdispersion).
#     Model-based variance from vcov().
fit_poisson <- function(data) {
  fit <- glm(formula = y ~ x, family = poisson(link = "log"), data = data)
  list(
    beta_hat  = coef(object = fit),
    vcov_hat  = vcov(object = fit),
    converged = fit$converged
  )
}

# (b) Negative binomial regression: models Var(y | x) = mu * (1 + alpha * mu).
#     MASS::glm.nb() estimates theta = 1 / alpha along with beta.
fit_negbin <- function(data) {
  # tryCatch() keeps the Monte Carlo loop running if one fit throws an error.
  fit <- tryCatch(
    expr  = MASS::glm.nb(formula = y ~ x, data = data, link = log),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(beta_hat = c(NA, NA), vcov_hat = matrix(NA, nrow = 2, ncol = 2),
                converged = FALSE))
  }
  list(
    beta_hat  = coef(object = fit),
    vcov_hat  = vcov(object = fit),
    converged = fit$converged
  )
}

# (c) Semiparametric model (estimating equations / quasi-likelihood):
#     same point estimates as Poisson (working variance = mu),
#     but the variance is the robust "sandwich" estimator, which stays
#     valid even though the true variance is not mu.
fit_semiparametric <- function(data) {
  fit <- glm(formula = y ~ x, family = poisson(link = "log"), data = data)
  list(
    beta_hat  = coef(object = fit),
    # sandwich() returns (1/n) * A^-1 B A^-1 (the HC0 "bread-meat-bread"),
    # already on the same scale as vcov().
    vcov_hat  = sandwich::sandwich(x = fit),
    converged = fit$converged
  )
}
