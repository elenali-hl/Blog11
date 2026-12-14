
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 05_mcmc_diagnostics.R
# Purpose: Evaluate MCMC convergence and sampling efficiency
# ============================================================

source("code/00_setup.R")


# 1. Load posterior draws -------------------------------------

bvar_results <- readRDS(
  "results/models/bvar_posterior.rds"
)

B_draws <- bvar_results$B_draws
Sigma_draws <- bvar_results$Sigma_draws
root_draws <- bvar_results$root_draws

model_variables <- bvar_results$model_variables
regressor_names <- bvar_results$regressor_names

n_keep <- bvar_results$n_keep
n_chains <- bvar_results$n_chains
k <- bvar_results$n_regressors
m <- bvar_results$n_variables


# 2. Convert posterior draws to diagnostic format ------------

parameter_names <- character()
parameter_draws <- list()

# VAR coefficients

for (j in seq_len(m)) {
  
  for (i in seq_len(k)) {
    
    parameter_name <- paste0(
      model_variables[j],
      "__",
      regressor_names[i]
    )
    
    parameter_names <- c(
      parameter_names,
      parameter_name
    )
    
    parameter_draws[[parameter_name]] <-
      B_draws[, , i, j]
  }
}

# Unique covariance parameters

for (i in seq_len(m)) {
  
  for (j in seq_len(i)) {
    
    parameter_name <- paste0(
      "Sigma__",
      model_variables[i],
      "__",
      model_variables[j]
    )
    
    parameter_names <- c(
      parameter_names,
      parameter_name
    )
    
    parameter_draws[[parameter_name]] <-
      Sigma_draws[, , i, j]
  }
}

# Maximum eigenvalue modulus

parameter_names <- c(
  parameter_names,
  "max_root"
)

parameter_draws[["max_root"]] <- root_draws

# Construct iterations x chains x parameters array

diagnostic_array <- array(
  NA_real_,
  dim = c(
    n_keep,
    n_chains,
    length(parameter_names)
  ),
  dimnames = list(
    iteration = as.character(seq_len(n_keep)),
    chain = as.character(seq_len(n_chains)),
    variable = parameter_names
  )
)

for (i in seq_along(parameter_names)) {
  
  diagnostic_array[, , i] <-
    parameter_draws[[parameter_names[i]]]
}

draws <- posterior::as_draws_array(
  diagnostic_array
)

print(dim(draws))


# 3. Calculate convergence diagnostics -----------------------

diagnostics <- posterior::summarise_draws(
  draws,
  "mean",
  "sd",
  "rhat",
  "ess_bulk",
  "ess_tail",
  "mcse_mean"
)

diagnostics <- diagnostics |>
  dplyr::mutate(
    rhat_pass = rhat <= 1.01,
    bulk_ess_pass = ess_bulk >= 400,
    tail_ess_pass = ess_tail >= 400,
    convergence_pass =
      rhat_pass &
      bulk_ess_pass &
      tail_ess_pass
  )

readr::write_csv(
  diagnostics,
  "results/tables/mcmc_diagnostics.csv"
)

print(diagnostics, n = Inf, width = Inf)


# 4. Overall diagnostic summary ------------------------------

diagnostic_summary <- tibble(
  total_parameters = nrow(diagnostics),
  max_rhat = max(diagnostics$rhat),
  mean_rhat = mean(diagnostics$rhat),
  min_bulk_ess = min(diagnostics$ess_bulk),
  median_bulk_ess = median(diagnostics$ess_bulk),
  min_tail_ess = min(diagnostics$ess_tail),
  median_tail_ess = median(diagnostics$ess_tail),
  parameters_passing = sum(
    diagnostics$convergence_pass
  ),
  parameters_failing = sum(
    !diagnostics$convergence_pass
  ),
  pass_percentage = 100 * mean(
    diagnostics$convergence_pass
  )
)

readr::write_csv(
  diagnostic_summary,
  "results/tables/mcmc_diagnostic_summary.csv"
)

print(diagnostic_summary, width = Inf)


# 5. Select representative parameters ------------------------

selected_parameters <- c(
  "output_growth__output_growth_lag1",
  "inflation__inflation_lag1",
  "unemployment__unemployment_lag1",
  "interest_rate__interest_rate_lag1",
  "Sigma__interest_rate__interest_rate",
  "max_root"
)

stopifnot(
  all(selected_parameters %in% parameter_names)
)


# 6. Trace plots ---------------------------------------------

bayesplot::color_scheme_set("mix-blue-red")

p_trace <- bayesplot::mcmc_trace(
  draws,
  pars = selected_parameters,
  facet_args = list(
    ncol = 2,
    scales = "free_y"
  )
) +
  labs(
    title = "MCMC Trace Plots",
    subtitle = paste(
      "Four independent Gibbs sampling chains;",
      "4,000 retained draws per chain"
    ),
    x = "Post-burn-in iteration"
  )

print(p_trace)

ggsave(
  "results/figures/fig4_mcmc_trace.png",
  p_trace,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)


# 7. Posterior density plots ----------------------------------

p_density <- bayesplot::mcmc_dens_overlay(
  draws,
  pars = selected_parameters
) +
  labs(
    title = "Posterior Distributions Across Chains",
    subtitle = "Overlapping densities indicate agreement across chains"
  )

print(p_density)

ggsave(
  "results/figures/fig5_mcmc_density.png",
  p_density,
  width = 12,
  height = 8,
  dpi = 300,
  bg = "white"
)


# 8. R-hat diagnostic plot -----------------------------------

p_rhat <- ggplot(
  diagnostics,
  aes(x = rhat)
) +
  geom_histogram(
    bins = 20,
    fill = "#2C5282",
    color = "white"
  ) +
  geom_vline(
    xintercept = 1.01,
    color = "#C05621",
    linetype = "dashed",
    linewidth = 1
  ) +
  labs(
    title = "Distribution of R-hat Statistics",
    subtitle = "Dashed line indicates the 1.01 convergence threshold",
    x = "Rank-normalized R-hat",
    y = "Number of parameters"
  )

print(p_rhat)

ggsave(
  "results/figures/fig6_mcmc_rhat.png",
  p_rhat,
  width = 9,
  height = 5,
  dpi = 300,
  bg = "white"
)


# 9. Effective sample size plot -------------------------------

ess_long <- diagnostics |>
  dplyr::select(
    variable,
    ess_bulk,
    ess_tail
  ) |>
  tidyr::pivot_longer(
    cols = c(ess_bulk, ess_tail),
    names_to = "diagnostic",
    values_to = "ess"
  ) |>
  dplyr::mutate(
    diagnostic = dplyr::recode(
      diagnostic,
      ess_bulk = "Bulk ESS",
      ess_tail = "Tail ESS"
    )
  )

p_ess <- ggplot(
  ess_long,
  aes(x = ess, fill = diagnostic)
) +
  geom_histogram(
    bins = 20,
    color = "white"
  ) +
  geom_vline(
    xintercept = 400,
    color = "#C05621",
    linetype = "dashed",
    linewidth = 1
  ) +
  facet_wrap(
    ~ diagnostic,
    ncol = 1,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "Bulk ESS" = "#2C5282",
      "Tail ESS" = "#2F855A"
    )
  ) +
  labs(
    title = "Effective Sample Size",
    subtitle = "Dashed line indicates the reference threshold of 400",
    x = "Effective sample size",
    y = "Number of parameters"
  ) +
  theme(
    legend.position = "none"
  )

print(p_ess)

ggsave(
  "results/figures/fig7_mcmc_ess.png",
  p_ess,
  width = 9,
  height = 7,
  dpi = 300,
  bg = "white"
)


# 10. Autocorrelation plots -----------------------------------

p_acf <- bayesplot::mcmc_acf(
  draws,
  pars = selected_parameters,
  lags = 30
) +
  labs(
    title = "MCMC Autocorrelation",
    subtitle = "Serial dependence among retained posterior draws"
  )

print(p_acf)

ggsave(
  "results/figures/fig8_mcmc_autocorrelation.png",
  p_acf,
  width = 13,
  height = 9,
  dpi = 300,
  bg = "white"
)


# 11. Save diagnostic objects ---------------------------------

saveRDS(
  list(
    draws = draws,
    diagnostics = diagnostics,
    diagnostic_summary = diagnostic_summary,
    selected_parameters = selected_parameters
  ),
  "results/models/mcmc_diagnostics.rds"
)


# 12. Check results -------------------------------------------

cat("\n========================================\n")
cat("MCMC diagnostics completed!\n")
cat("========================================\n")

cat("Parameters checked:",
    nrow(diagnostics), "\n")

cat("Maximum R-hat:",
    max(diagnostics$rhat), "\n")

cat("Minimum Bulk ESS:",
    min(diagnostics$ess_bulk), "\n")

cat("Minimum Tail ESS:",
    min(diagnostics$ess_tail), "\n")

cat("Parameters passing:",
    sum(diagnostics$convergence_pass),
    "/", nrow(diagnostics), "\n")

cat("\nOverall diagnostic summary:\n")

print(diagnostic_summary, width = Inf)

cat("\nParameters failing diagnostics:\n")

print(
  diagnostics |>
    dplyr::filter(!convergence_pass),
  width = Inf
)

cat("\nDiagnostic figures and tables saved!\n")
cat("========================================\n")
