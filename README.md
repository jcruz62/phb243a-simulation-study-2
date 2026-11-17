# PHB243A — Simulation Study 2: Overdispersed Count Regression

Monte Carlo comparison of three log-linear models for an overdispersed count outcome.
FMPH 243A, UC San Diego · Group: Jade Cruz, Flossie Zhang, Yiyi Zhu, Yinan Zhu

## The setup

| Piece | Value |
|---|---|
| Covariate | x_i ~ N(1, σ²ₓ), σ²ₓ = 1 |
| Mean model | log(μ_i) = β₀ + β₁x_i, β₀ = β₁ = 1 |
| Outcome | y_i \| x_i ~ NB(μ_i, α), α = 3, Var(y \| x) = μ(1 + αμ) |
| Sample sizes | n = 200, 1000 |
| MC replicates | M = 1000 |
| Hypothesis | H₀: β₁ = 1 vs Hₐ: β₁ ≠ 1 (Wald test, χ²₁ at 0.05) |

**Parameterization check:** R's `rnbinom(size, mu)` has variance μ + μ²/size, so `size = 1/α`.

## Models compared

| Part | Model | Variance assumed | Variance estimate |
|---|---|---|---|
| (a) | Poisson GLM | μ | model-based (`vcov`) |
| (b) | Negative binomial (`MASS::glm.nb`) | μ(1 + αμ) | model-based (`vcov`) |
| (c) | Semiparametric, working variance μ | μ (working only) | robust sandwich (`sandwich::sandwich`) |

For each model and n, we report: MC mean and bias of β̂, asymptotic vs empirical Σ (both scaled by n), and the empirical type I error vs 0.05.

## Project structure

```
├── R/
│   ├── simulate_data.R   # draws one (y, x) data set
│   ├── fit_models.R      # Poisson, NB, and sandwich fits
│   └── mc_summary.R      # MC loop + Wald test, type I error, variances
├── scripts/
│   └── run_simulation.R  # runs (a)–(c) for n = 200, 1000
├── results/              # mc_results.csv is written here
├── figures/              # plots for slides
├── docs/                 # notes, slide drafts
├── setup.R               # one-time environment setup (renv)
└── phb243a-simulation-study-2.Rproj
```

## Getting started

```bash
git clone https://github.com/jcruz62/phb243a-simulation-study-2.git
cd phb243a-simulation-study-2
Rscript setup.R                         # installs MASS, sandwich, ggplot2 via renv
Rscript scripts/run_simulation.R 50     # quick test (M = 50)
Rscript scripts/run_simulation.R        # full run (M = 1000, ~30 seconds)
```

Or open `phb243a-simulation-study-2.Rproj` in RStudio and source `scripts/run_simulation.R`.
The seed is fixed (`set.seed(243)`), so results reproduce exactly.
