# Simulation Study 2: Poisson vs. Negative Binomial vs. Sandwich

PHB 243A, UC San Diego, Fall 2026
Jade Cruz, Flossie Zhang, Yiyi Zhu, Yinan Zhu

## 1. Background

Count outcomes are common in health research: hospital visits per patient, infections per ward, sequencing reads per gene. The standard starting model is Poisson regression, which assumes the variance of the count equals its mean. Real counts rarely behave that way. Imagine counting hospital visits per patient: most people have 0 or 1, but a few have 30. That extra spread, where the variance is much larger than the mean, is called overdispersion.

Overdispersion does not change what the mean model says, so a Poisson fit can still get the right answer on average. The question this study asks is what it does to inference: are the standard errors, confidence intervals and tests still trustworthy? Three approaches are compared:

- (a) Poisson regression, which assumes Var(y | x) = μ.
- (b) Negative binomial (NB) regression, which assumes Var(y | x) = μ(1 + φμ).
- (c) A semiparametric model: the Poisson estimating equation with a sandwich (robust) variance, which assumes no particular variance form.

## 2. Data generation

Each dataset has n observations, generated as follows:

1. Covariate: x_i ~ N(1, 1).
2. True mean: log(μ_i) = β₀ + β₁x_i, with β₀ = β₁ = 1.
3. Outcome: y_i | x_i ~ NB(μ_i, φ) with φ = 3, so Var(y_i | x_i) = μ_i(1 + 3μ_i).

Parameterization. The handout writes the NB distribution two ways, NB(μ, φ) and NB(p, r), with r = 1/φ. R's `rnbinom()` uses `size` = r, so φ = 3 means `size = 1/3`:

```r
x  <- rnorm(n, mean = 1, sd = 1)
mu <- exp(1 + 1 * x)
y  <- rnbinom(n, size = 1/3, mu = mu)
```

With this choice, R's variance `mu + mu^2/size` equals μ(1 + φμ), matching the model. Passing `size = 3` instead would simulate one ninth of the intended overdispersion. As a built-in check, `glm.nb()` reports theta = 1/φ, so a correctly simulated study should give theta ≈ 0.33.

To see the overdispersion directly, one dataset with n = 200 (seed 1) had a mean count of 17.7 and a variance of 2970, about 168 times the mean. A Poisson model, which assumes these are equal, is clearly misspecified.

## 3. Hypothesis and Monte Carlo procedure

The hypothesis tested is H₀: β₁ = 1 vs. Hₐ: β₁ ≠ 1. Because the data are generated with β₁ = 1, H₀ is true, so every rejection is a false positive and the rejection rate estimates the type I error. A valid 0.05-level test should reject about 5% of the time.

For each model and each sample size (n = 200 and 1000):

1. Set M = 1000 Monte Carlo replicates.
2. Simulate a dataset as in Section 2.
3. Fit the model and record β̂ and its estimated variance.
4. Compute the Wald statistic T_W = (β̂₁ − 1)² / Var̂(β̂₁) and reject H₀ if T_W exceeds the 95th percentile of χ²₁ (3.84).
5. Repeat steps 2–4 M times.
6. Summarize: the mean of β̂₁ and its bias, the average model-based ("asymptotic") variance, the empirical variance of β̂₁ across replicates, their ratio, and the empirical type I error.

Each call uses seed 243, so all three models are fit to the same 1000 datasets at each sample size. This makes the comparison between models fair: differences come from the models, not from different random data.

Monte Carlo error. With M = 1000, the type I error estimate has standard error √(0.05 × 0.95 / 1000) ≈ 0.007, so a true 5% rate would land between about 0.036 and 0.064 by chance alone.

## 4. Results

| Model | n | Mean β̂₀ | Mean β̂₁ | Bias (β₁) | Model-based var | Empirical var | Ratio | Type I error | Theta |
|---|---|---|---|---|---|---|---|---|---|
| Poisson | 200 | 1.016 | 0.972 | −0.028 | 0.00048 | 0.0468 | 0.010 | 0.840 | |
| Poisson | 1000 | 1.005 | 0.991 | −0.009 | 0.00009 | 0.0127 | 0.007 | 0.880 | |
| Negative binomial | 200 | 0.984 | 1.001 | 0.001 | 0.0170 | 0.0161 | 1.058 | 0.046 | 0.340 |
| Negative binomial | 1000 | 0.991 | 1.002 | 0.002 | 0.0034 | 0.0035 | 0.966 | 0.054 | 0.335 |
| Sandwich | 200 | 1.016 | 0.972 | −0.028 | 0.0316 | 0.0468 | 0.675 | 0.182 | |
| Sandwich | 1000 | 1.005 | 0.991 | −0.009 | 0.0103 | 0.0127 | 0.809 | 0.118 | |

The ratio is the model-based variance divided by the empirical variance. A ratio near 1 means the model reports its uncertainty honestly; a ratio below 1 means it is overconfident.

## 5. Findings

(a) Poisson. The estimate of β₁ is approximately unbiased, because the mean model is correct and Poisson's estimating equation depends only on the mean. Its variance is badly underestimated: the ratio is about 0.01, so the standard error is about 10 times too small, because the model assumes Var = μ. The Wald test therefore rejects the true null 84% to 88% of the time. A larger n does not help, because the variance formula itself is wrong.

(b) Negative binomial. The estimate is unbiased and the model-based variance matches the empirical variance (ratio about 1). The type I error (0.046 and 0.054) is within Monte Carlo error of 0.05. Its empirical variance is about 3 times smaller than Poisson's, so it is also the most efficient, because it down-weights the noisy high counts correctly. The estimated theta is about 0.33 = 1/φ, confirming the data were simulated as intended.

(c) Semiparametric (sandwich). The estimate is identical to Poisson's, because both solve the same estimating equation. The sandwich variance uses the observed residuals instead of assuming a variance form, which fixes most of Poisson's problem. With heavy overdispersion, however, the variance depends on rare, extreme counts that small samples often miss, so the sandwich still underestimates the variance (ratio 0.67 and 0.81). The type I error improves from 0.18 to 0.12 as n grows, but remains above 0.05.

## 6. Discussion

All three models estimate β₁ without meaningful bias; they differ in how honestly they report uncertainty. The main lesson is to check the variance assumption, not just the mean model: getting the estimate right isn't enough if the standard errors are wrong.

Poisson inference is invalid under overdispersion at any sample size. More data shrinks both the true and the claimed variance, but the claimed one stays about 100 times too small, so the false-positive rate does not improve.

When the variance model is correct, the negative binomial is both valid and the most efficient, with about 3 times smaller empirical variance than Poisson.

Robust (sandwich) standard errors are a safer default when the variance form is unknown, since they protect against a misspecified variance without having to model it. With heavy-tailed counts like these (φ = 3), though, they converge slowly and need large samples to reach the nominal type I error.

## 7. Code

The full analysis is in [simulation/sim_study2.qmd](simulation/sim_study2.qmd). It simulates one dataset to show the overdispersion, defines `run_sim(n, model, M, seed)` to carry out the Monte Carlo procedure for one model and sample size, and runs all six combinations into the results table above.
