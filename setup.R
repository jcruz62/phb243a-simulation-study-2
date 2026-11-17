# ---------------------------------------------------------------------------
# setup.R — run once to install the packages this project needs.
#   Rscript setup.R
# ---------------------------------------------------------------------------

packages <- c(
  "MASS",      # glm.nb(): negative binomial regression
  "sandwich",  # vcovHC(): sandwich (robust) variance
  "knitr",     # kable() tables + rendering the .qmd
  "rmarkdown"  # needed by Quarto to run R code chunks
)

# Only install the ones that aren't installed yet.
missing <- packages[!vapply(X = packages, FUN = requireNamespace,
                            FUN.VALUE = logical(1), quietly = TRUE)]

if (length(missing) > 0) {
  install.packages(pkgs = missing, repos = "https://cloud.r-project.org")
}

message("Ready. Next: quarto render simulation/sim_study2.qmd")
