
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 00_setup.R
# Purpose: Set up the project environment
# ============================================================

# 1. Install and load packages -------------------------------

packages <- c(
  "tidyverse",
  "quantmod",
  "lubridate",
  "zoo",
  "vars",
  "MCMCpack",
  "posterior",
  "bayesplot",
  "patchwork",
  "scales",
  "knitr",
  "tseries"
)

missing_packages <- setdiff(
  packages,
  rownames(installed.packages())
)

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

invisible(
  lapply(packages, library, character.only = TRUE)
)


# 2. Reproducibility -----------------------------------------

set.seed(123)

options(scipen = 999)


# 3. Data settings -------------------------------------------

start_date <- as.Date("1990-01-01")
end_date <- as.Date("2025-12-31")

fred_series <- c(
  "GDPC1",
  "CPIAUCSL",
  "UNRATE",
  "FEDFUNDS"
)


# 4. Model settings ------------------------------------------

n_lags <- 2

n_chains <- 4
n_iter <- 6000
n_burn <- 2000
n_thin <- 1

irf_horizon <- 20
credible_levels <- c(0.68, 0.95)

shock_size <- 0.25


# 5. Plot settings -------------------------------------------

plot_colors <- c(
  output = "#2C5282",
  inflation = "#C05621",
  unemployment = "#805AD5",
  interest_rate = "#2F855A"
)

theme_set(
  theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )
)


# 6. Save package versions -----------------------------------

package_versions <- tibble(
  package = packages,
  version = vapply(
    packages,
    function(x) as.character(packageVersion(x)),
    character(1)
  )
)

write_csv(
  package_versions,
  "results/tables/package_versions.csv"
)

capture.output(
  sessionInfo(),
  file = "results/session_info.txt"
)


# 7. Check setup ---------------------------------------------

cat("Setup completed successfully!\n")

print(package_versions)
