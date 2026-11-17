# ---------------------------------------------------------------------------
# simulate_data.R
# Generate one data set (y_i, x_i), i = 1, ..., n, from the model
#
#   x_i ~ N(1, sigma2_x)
#   log(mu_i) = beta0 + beta1 * x_i
#   y_i | x_i ~ NB(mu_i, alpha),  Var(y | x) = mu * (1 + alpha * mu)
#
# PARAMETERIZATION CHECK (the assignment asks us to verify this):
#   R's rnbinom() can be called with (size, mu). Its variance is
#   mu + mu^2 / size. Matching this to mu * (1 + alpha * mu) = mu + alpha * mu^2
#   gives size = 1 / alpha. So with alpha = 3 we use size = 1/3.
# ---------------------------------------------------------------------------

simulate_nb_data <- function(n, beta0, beta1, alpha, sigma2_x) {
  # rnorm() takes the standard deviation (sd), not the variance,
  # so we pass sqrt(sigma2_x).
  x <- rnorm(n = n, mean = 1, sd = sqrt(sigma2_x))

  # Linear predictor on the log scale, then back-transform to the mean.
  mu <- exp(beta0 + beta1 * x)

  # size = 1 / alpha gives Var(y | x) = mu * (1 + alpha * mu).
  y <- rnbinom(n = n, size = 1 / alpha, mu = mu)

  # Return a data frame so the model functions can use a formula (y ~ x).
  data.frame(y = y, x = x)
}
