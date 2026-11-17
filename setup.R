# ---------------------------------------------------------------------------
# setup.R — run once to set up the R environment for this project.
#   Rscript setup.R
# Uses renv so everyone in the group gets the same package versions.
# ---------------------------------------------------------------------------

packages <- c("MASS", "sandwich", "ggplot2")

if (!requireNamespace(package = "renv", quietly = TRUE)) {
  install.packages(pkgs = "renv", repos = "https://cloud.r-project.org")
}

if (file.exists("renv.lock")) {
  # Someone already locked versions: install exactly those.
  renv::restore(prompt = FALSE)
} else {
  # First-time setup: create the project library, install, and lock versions.
  renv::init(bare = TRUE, restart = FALSE)
  renv::install(packages = packages, prompt = FALSE)
  renv::snapshot(packages = packages, prompt = FALSE)
}

message("Environment ready. Next: Rscript scripts/run_simulation.R")
