# When Poisson Lies: Robust Inference for Overdispersed Counts

A Monte Carlo simulation study for PHB 243A (UC San Diego, Fall 2026) comparing how three count-regression approaches handle overdispersion: data where the variance is much larger than the mean.

Imagine counting something like hospital visits per patient. Most people have 0 or 1, but a few have 30. A Poisson model assumes the counts are fairly tidy (variance = mean). Real counts usually aren't. This study asks what happens to inference when a Poisson model is fit to counts like that, and whether a negative binomial model or robust (sandwich) standard errors do better.

The full write-up is in [writeup.md](writeup.md).

## How the data were generated

Each simulated dataset has n observations, generated in three steps:

1. Draw a covariate: x ~ N(1, 1).
2. Compute each person's true mean count: μ = exp(β₀ + β₁x), with β₀ = β₁ = 1.
3. Draw the count from a negative binomial: y ~ NB(μ, φ) with φ = 3, so Var(y | x) = μ(1 + 3μ), far larger than the mean.

In R, step 3 is `rnbinom(n, size = 1/3, mu = mu)`, because R's `size` argument is 1/φ. This was repeated M = 1000 times for each sample size (n = 200 and 1000), using seed 243 so all three models were fit to the same 1000 datasets.

Because the data were generated with β₁ = 1, the truth is known. That makes it possible to check whether each model recovers β₁ and whether its Wald test of H₀: β₁ = 1 rejects only about 5% of the time, as it should.

## Setup

| Piece | Value |
|---|---|
| Covariate | x ~ N(1, 1) |
| Mean model | log(μ) = β₀ + β₁x, with β₀ = β₁ = 1 |
| Outcome | y \| x ~ NB(μ, φ), φ = 3, so Var(y \| x) = μ(1 + φμ) |
| Sample sizes | n = 200, 1000 |
| Monte Carlo replicates | M = 1000 (seed 243) |
| Hypothesis | H₀: β₁ = 1 vs Hₐ: β₁ ≠ 1, Wald test at α = 0.05 |

## Models compared

| Part | Model | Variance assumed | R |
|---|---|---|---|
| (a) | Poisson | μ (wrong here) | `glm(family = poisson)` + `vcov()` |
| (b) | Negative binomial | μ(1 + φμ) (correct) | `MASS::glm.nb()` + `vcov()` |
| (c) | Semiparametric | none (working variance μ) | `glm(family = poisson)` + `sandwich::vcovHC(type = "HC0")` |

## Results (β₁)

| Model | n | Mean β̂₁ | Variance ratio (claimed / actual) | Type I error |
|---|---|---|---|---|
| Poisson | 200 | 0.972 | 0.010 | 0.840 |
| Poisson | 1000 | 0.991 | 0.007 | 0.880 |
| Negative binomial | 200 | 1.001 | 1.058 | 0.046 |
| Negative binomial | 1000 | 1.002 | 0.966 | 0.054 |
| Sandwich | 200 | 0.972 | 0.675 | 0.182 |
| Sandwich | 1000 | 0.991 | 0.809 | 0.118 |

A good model has a variance ratio near 1 and a type I error near 0.05. With M = 1000, a true 5% rate falls between about 0.036 and 0.064 from Monte Carlo error alone.

All three models estimate β₁ without meaningful bias; they differ in how honestly they report uncertainty. Poisson inference is invalid under overdispersion at any sample size, because more data doesn't fix a wrong variance formula. When the variance model is correct, the negative binomial is both valid and the most efficient, with about 3 times smaller empirical variance than Poisson. Robust (sandwich) standard errors are a safer default when the variance form is unknown, but with heavy-tailed counts they need large samples.

## Repository structure

```
├── README.md
├── writeup.md                       # full write-up of the study
├── setup.R                          # one-time package setup
├── simulation/
│   └── sim_study2.qmd               # code, results table, findings
└── phb243a-simulation-study-2.Rproj
```

## How to run

```bash
git clone https://github.com/jcruz62/phb243a-simulation-study-2.git
cd phb243a-simulation-study-2
Rscript setup.R                          # installs MASS, sandwich, knitr, rmarkdown
quarto render simulation/sim_study2.qmd  # makes the PDF (a few minutes)
```

Or open the `.Rproj` in RStudio, open `simulation/sim_study2.qmd`, and click Render.

## Authors

Jade Cruz, Flossie Zhang, Yiyi Zhu, Yinan Zhu. Group project for PHB 243A (UC San Diego).
