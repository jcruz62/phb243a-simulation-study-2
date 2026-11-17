# When Poisson Lies: Robust Inference for Overdispersed Counts

A Monte Carlo simulation study (UCSD FMPH 243A, Fall 2026) comparing how three count-regression approaches handle **overdispersion**: data where the variance is much larger than the mean.

## In plain English

Imagine counting something like hospital visits per patient. Most people have 0 or 1, but a few have 30. A **Poisson** model assumes the counts are fairly tidy (variance = mean). Real counts usually aren't.

We made fake data where we *know* the true answer, then asked three models to find it 1,000 times:

- All three models **found the right answer on average**.
- But the Poisson model was **far too confident**. Its standard errors were about 10× too small, so it raised a false alarm **84–88% of the time** instead of the expected 5%.
- The **negative binomial** model (which allows extra spread) raised a false alarm about 5% of the time, as a valid test should.
- The **sandwich** (robust) standard errors fixed much of Poisson's problem without knowing the true variance, but needed larger samples.

**Takeaway:** getting the estimate right isn't enough. You also need the right standard errors.

## Setup

| Piece | Value |
|---|---|
| Covariate | x ~ N(1, 1) |
| Mean model | log(μ) = β₀ + β₁x, with β₀ = β₁ = 1 |
| Outcome | y \| x ~ NB(μ, φ), φ = 3, so Var(y \| x) = μ(1 + φμ) |
| Sample sizes | n = 200, 1000 |
| Monte Carlo replicates | M = 1000 (seed 243) |
| Hypothesis | H₀: β₁ = 1 vs Hₐ: β₁ ≠ 1, Wald test at α = 0.05 |

**Parameterization check:** R's `rnbinom()` uses `size = 1/φ`, so φ = 3 means `size = 1/3`. `glm.nb()` then reports `theta = 1/φ ≈ 0.33`.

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

A good model has a ratio near 1 and type I error near 0.05. With M = 1000, a true 5% rate falls between about 0.036 and 0.064 from Monte Carlo error alone.

## Lessons

1. **Check the variance assumption, not just the mean model.** All three models estimate β₁ without meaningful bias; they differ in how honestly they report uncertainty.
2. **Poisson inference is invalid under overdispersion at any sample size.** More data doesn't fix a wrong variance formula.
3. **When the variance model is correct, NB is both valid and the most efficient** (about 3× smaller empirical variance than Poisson).
4. **Robust (sandwich) SEs are a safer default** when the variance form is unknown, but with heavy-tailed counts they need large samples.

## Repository structure

```
├── README.md
├── setup.R                          # one-time package setup
├── simulation/
│   └── sim_study2.qmd               # full study: code, results table, findings
└── phb243a-simulation-study-2.Rproj
```

## How to run

```bash
git clone https://github.com/jcruz62/phb243a-simulation-study-2.git
cd phb243a-simulation-study-2
Rscript setup.R                          # installs MASS, sandwich, knitr, rmarkdown
quarto render simulation/sim_study2.qmd  # makes the PDF (a few minutes)
```

Or open the `.Rproj` in RStudio, open `simulation/sim_study2.qmd`, and click **Render**.

## Authors

Jade Cruz, Flossie Zhang, Yiyi Zhu, Yinan Zhu. Group project for FMPH 243A (UC San Diego).
