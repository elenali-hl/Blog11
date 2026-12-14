
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 06_structural_irf.R
# Purpose: Identify monetary policy shocks and estimate IRFs
# ============================================================

source("code/00_setup.R")


# 1. Load posterior draws -------------------------------------

bvar_results <- readRDS(
  "results/models/bvar_posterior.rds"
)

B_draws <- bvar_results$B_draws
Sigma_draws <- bvar_results$Sigma_draws
stable_draws <- bvar_results$stable_draws

model_variables <- bvar_results$model_variables

p <- bvar_results$n_lags
m <- bvar_results$n_variables

H <- irf_horizon

shock_variable <- "interest_rate"

shock_index <- match(
  shock_variable,
  model_variables
)

stopifnot(
  p == 2,
  m == 4,
  shock_index == 4,
  shock_size > 0
)


# 2. Select stable posterior draws ---------------------------

stable_indices <- which(
  stable_draws,
  arr.ind = TRUE
)

n_stable <- nrow(stable_indices)

stopifnot(n_stable > 0)

cat("Total posterior draws:",
    length(stable_draws), "\n")

cat("Stable posterior draws:",
    n_stable, "\n")

cat("Stable percentage:",
    round(100 * mean(stable_draws), 2),
    "%\n")


# 3. Define structural IRF function --------------------------

compute_structural_irf <- function(
    B,
    Sigma,
    p,
    m,
    H,
    shock_index,
    shock_size
) {
  
  # Extract VAR coefficient matrices
  
  A_matrices <- lapply(
    seq_len(p),
    function(lag) {
      
      rows <- (
        2 + (lag - 1) * m
      ):(
        1 + lag * m
      )
      
      t(B[rows, , drop = FALSE])
    }
  )
  
  # Recursive identification
  
  P <- t(chol(Sigma))
  
  # Select monetary policy shock
  
  impact <- P[, shock_index]
  
  # Normalize to a 25-basis-point rate increase
  
  impact <- impact *
    (shock_size / impact[shock_index])
  
  # Initialize impulse responses
  
  irf <- matrix(
    0,
    nrow = H + 1,
    ncol = m
  )
  
  irf[1, ] <- impact
  
  # Dynamic propagation
  
  for (h in seq_len(H)) {
    
    response <- rep(0, m)
    
    for (lag in seq_len(min(p, h))) {
      
      response <- response +
        as.numeric(
          A_matrices[[lag]] %*%
            irf[h - lag + 1, ]
        )
    }
    
    irf[h + 1, ] <- response
  }
  
  colnames(irf) <- model_variables
  
  return(irf)
}


# 4. Compute IRFs for all stable draws -----------------------

irf_draws <- array(
  NA_real_,
  dim = c(n_stable, H + 1, m),
  dimnames = list(
    NULL,
    as.character(0:H),
    model_variables
  )
)

for (s in seq_len(n_stable)) {
  
  iteration_id <- stable_indices[s, 1]
  
  chain_id <- stable_indices[s, 2]
  
  B <- B_draws[
    iteration_id,
    chain_id,
    ,
  ]
  
  Sigma <- Sigma_draws[
    iteration_id,
    chain_id,
    ,
  ]
  
  irf_draws[s, , ] <- compute_structural_irf(
    B = B,
    Sigma = Sigma,
    p = p,
    m = m,
    H = H,
    shock_index = shock_index,
    shock_size = shock_size
  )
  
  if (s %% 4000 == 0) {
    
    cat(
      "Processed",
      s,
      "of",
      n_stable,
      "posterior draws\n"
    )
  }
}


# 5. Validate structural identification ----------------------

stopifnot(
  all(is.finite(irf_draws)),
  
  all(
    abs(
      irf_draws[, 1, shock_index] -
        shock_size
    ) < 1e-10
  ),
  
  all(
    abs(
      irf_draws[, 1, -shock_index]
    ) < 1e-10
  )
)

cat("\nStructural identification checks passed!\n")


# 6. Define posterior summary function -----------------------

summarize_irf <- function(draw_array, variables) {
  
  results <- list()
  
  counter <- 0
  
  for (j in seq_along(variables)) {
    
    for (h in 0:H) {
      
      x <- draw_array[, h + 1, j]
      
      q <- quantile(
        x,
        probs = c(
          0.025,
          0.16,
          0.50,
          0.84,
          0.975
        ),
        names = FALSE
      )
      
      counter <- counter + 1
      
      results[[counter]] <- tibble(
        variable = variables[j],
        horizon = h,
        posterior_mean = mean(x),
        posterior_median = q[3],
        lower_68 = q[2],
        upper_68 = q[4],
        lower_95 = q[1],
        upper_95 = q[5],
        probability_positive = mean(x > 0),
        probability_negative = mean(x < 0)
      )
    }
  }
  
  dplyr::bind_rows(results)
}


# 7. Summarize posterior IRFs --------------------------------

irf_summary <- summarize_irf(
  irf_draws,
  model_variables
)

readr::write_csv(
  irf_summary,
  "results/tables/structural_irf_summary.csv"
)


# 8. Calculate cumulative output and price responses ---------

# GDP growth and inflation are log differences.
# Cumulating their responses gives log-level responses.

cumulative_draws <- array(
  NA_real_,
  dim = c(n_stable, H + 1, 2)
)

for (s in seq_len(n_stable)) {
  
  cumulative_draws[s, , 1] <- cumsum(
    irf_draws[s, , 1]
  )
  
  cumulative_draws[s, , 2] <- cumsum(
    irf_draws[s, , 2]
  )
}

cumulative_summary <- summarize_irf(
  cumulative_draws,
  c("output_level", "price_level")
)

readr::write_csv(
  cumulative_summary,
  "results/tables/cumulative_irf_summary.csv"
)


# 9. Compute OLS benchmark IRFs ------------------------------

ols_irf <- compute_structural_irf(
  B = bvar_results$B_ols,
  Sigma = bvar_results$Sigma_ols,
  p = p,
  m = m,
  H = H,
  shock_index = shock_index,
  shock_size = shock_size
)

ols_irf_table <- as_tibble(ols_irf) |>
  dplyr::mutate(
    horizon = 0:H,
    .before = 1
  ) |>
  tidyr::pivot_longer(
    cols = -horizon,
    names_to = "variable",
    values_to = "ols_response"
  )

readr::write_csv(
  ols_irf_table,
  "results/tables/ols_irf_benchmark.csv"
)


# 10. Extract responses at selected horizons -----------------

selected_horizons <- c(
  0, 1, 2, 4, 8, 12, 20
)

selected_responses <- irf_summary |>
  dplyr::filter(
    horizon %in% selected_horizons
  )

readr::write_csv(
  selected_responses,
  "results/tables/irf_selected_horizons.csv"
)


# 11. Identify peak responses --------------------------------

peak_responses <- irf_summary |>
  dplyr::group_by(variable) |>
  dplyr::slice_max(
    order_by = abs(posterior_median),
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::ungroup() |>
  dplyr::select(
    variable,
    peak_horizon = horizon,
    peak_response = posterior_median,
    lower_68,
    upper_68,
    lower_95,
    upper_95,
    probability_positive,
    probability_negative
  )

readr::write_csv(
  peak_responses,
  "results/tables/irf_peak_responses.csv"
)


# 12. Check credible intervals -------------------------------

interval_summary <- irf_summary |>
  dplyr::filter(horizon > 0) |>
  dplyr::mutate(
    excludes_zero_68 =
      lower_68 > 0 | upper_68 < 0,
    
    excludes_zero_95 =
      lower_95 > 0 | upper_95 < 0
  ) |>
  dplyr::group_by(variable) |>
  dplyr::summarise(
    horizons_excluding_zero_68 =
      sum(excludes_zero_68),
    
    horizons_excluding_zero_95 =
      sum(excludes_zero_95),
    
    .groups = "drop"
  )

readr::write_csv(
  interval_summary,
  "results/tables/irf_interval_summary.csv"
)


# 13. Save structural IRF results ----------------------------

saveRDS(
  list(
    irf_draws = irf_draws,
    irf_summary = irf_summary,
    cumulative_draws = cumulative_draws,
    cumulative_summary = cumulative_summary,
    ols_irf_table = ols_irf_table,
    peak_responses = peak_responses,
    interval_summary = interval_summary,
    stable_indices = stable_indices,
    shock_size = shock_size,
    shock_variable = shock_variable,
    horizon = H,
    n_stable = n_stable,
    model_variables = model_variables
  ),
  "results/models/structural_irf_results.rds"
)


# 14. Check results ------------------------------------------

cat("\n========================================\n")
cat("Structural IRF estimation completed!\n")
cat("========================================\n")

cat("Shock variable:", shock_variable, "\n")

cat("Shock size:", shock_size,
    "percentage points\n")

cat("IRF horizon:", H, "quarters\n")

cat("Stable posterior draws:", n_stable, "\n")

cat("\nImpact responses:\n")

print(
  irf_summary |>
    dplyr::filter(horizon == 0),
  width = Inf
)

cat("\nPeak responses:\n")

print(
  peak_responses,
  width = Inf
)

cat("\nSelected horizon responses:\n")

print(
  selected_responses |>
    dplyr::select(
      variable,
      horizon,
      posterior_median,
      lower_95,
      upper_95
    ),
  n = Inf,
  width = Inf
)

cat("\nCumulative responses:\n")

print(
  cumulative_summary |>
    dplyr::filter(
      horizon %in% c(4, 8, 12, 20)
    ),
  n = Inf,
  width = Inf
)

cat("\nCredible interval summary:\n")

print(interval_summary, width = Inf)

cat("\nIRF results saved successfully!\n")
cat("========================================\n")
