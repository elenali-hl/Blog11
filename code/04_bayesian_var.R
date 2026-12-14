
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 04_bayesian_var.R
# Purpose: Estimate Bayesian VAR using Gibbs sampling
# ============================================================

source("code/00_setup.R")


# 1. Load cleaned data ---------------------------------------

model_data <- readr::read_csv(
  "data/svar_model_data.csv",
  show_col_types = FALSE
)

model_variables <- c(
  "output_growth",
  "inflation",
  "unemployment",
  "interest_rate"
)

Y_full <- model_data |>
  dplyr::select(dplyr::all_of(model_variables)) |>
  as.matrix()

p <- n_lags
m <- ncol(Y_full)
T_full <- nrow(Y_full)

stopifnot(
  !anyNA(Y_full),
  p == 2,
  m == 4
)


# 2. Construct VAR regression matrices -----------------------

Y <- Y_full[(p + 1):T_full, , drop = FALSE]

X <- matrix(
  1,
  nrow = nrow(Y),
  ncol = 1
)

for (lag in seq_len(p)) {
  
  lagged_data <- Y_full[
    (p + 1 - lag):(T_full - lag),
    ,
    drop = FALSE
  ]
  
  X <- cbind(X, lagged_data)
}

regressor_names <- c(
  "intercept",
  unlist(
    lapply(
      seq_len(p),
      function(lag) {
        paste0(model_variables, "_lag", lag)
      }
    )
  )
)

colnames(X) <- regressor_names
colnames(Y) <- model_variables

n <- nrow(Y)
k <- ncol(X)

cat("Effective observations:", n, "\n")
cat("Regressors per equation:", k, "\n")
cat("Number of equations:", m, "\n")


# 3. OLS benchmark -------------------------------------------

B_ols <- qr.solve(X, Y)

residuals_ols <- Y - X %*% B_ols

Sigma_ols <- crossprod(residuals_ols) / (n - k)

cat("\nOLS coefficient matrix:\n")
print(round(B_ols, 3))

cat("\nOLS covariance matrix:\n")
print(round(Sigma_ols, 3))


# 4. Specify prior distributions ----------------------------

# Matrix-normal prior mean

B0 <- matrix(
  0,
  nrow = k,
  ncol = m,
  dimnames = list(
    regressor_names,
    model_variables
  )
)

# Persistent prior means for variables in levels

B0["unemployment_lag1", "unemployment"] <- 0.8

B0["interest_rate_lag1", "interest_rate"] <- 0.8

# Prior row covariance
# Intercept is weakly regularized.
# Higher-order lags receive stronger shrinkage.

prior_variances <- c(
  10,
  unlist(
    lapply(
      seq_len(p),
      function(lag) {
        rep(0.25 / lag^2, m)
      }
    )
  )
)

V0 <- diag(prior_variances)

V0_inv <- solve(V0)

# Inverse-Wishart prior

nu0 <- m + 2

prior_sigma_mean <- diag(
  c(1, 0.25, 1, 1)
)

S0 <- prior_sigma_mean * (nu0 - m - 1)

cat("\nPrior coefficient means:\n")
print(B0)


# 5. Conditional posterior parameters ------------------------

XtX <- crossprod(X)
XtY <- crossprod(X, Y)

Vn <- solve(V0_inv + XtX)

Vn <- (Vn + t(Vn)) / 2

Bn <- Vn %*% (
  V0_inv %*% B0 + XtY
)

# Cholesky factor of posterior row covariance

L_V <- t(chol(Vn))


# 6. Function to check VAR stability -------------------------

get_max_root <- function(B, p, m) {
  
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
  
  companion_top <- do.call(
    cbind,
    A_matrices
  )
  
  if (p == 1) {
    
    companion <- companion_top
    
  } else {
    
    companion_bottom <- cbind(
      diag(m * (p - 1)),
      matrix(
        0,
        nrow = m * (p - 1),
        ncol = m
      )
    )
    
    companion <- rbind(
      companion_top,
      companion_bottom
    )
  }
  
  max(
    Mod(
      eigen(
        companion,
        only.values = TRUE
      )$values
    )
  )
}

ols_max_root <- get_max_root(
  B_ols,
  p,
  m
)

cat("\nOLS maximum eigenvalue modulus:",
    ols_max_root, "\n")


# 7. Define Gibbs sampler ------------------------------------

n_keep <- length(
  seq.int(
    n_burn + 1,
    n_iter,
    by = n_thin
  )
)

run_gibbs_chain <- function(chain_id) {
  
  set.seed(123 + chain_id * 1000)
  
  # Use different starting covariance matrices
  
  Sigma_current <- Sigma_ols *
    c(0.5, 1, 2, 4)[chain_id]
  
  B_draws <- array(
    NA_real_,
    dim = c(n_keep, k, m)
  )
  
  Sigma_draws <- array(
    NA_real_,
    dim = c(n_keep, m, m)
  )
  
  max_roots <- numeric(n_keep)
  
  saved <- 0
  
  for (iter in seq_len(n_iter)) {
    
    # Step A: Sample B conditional on Sigma
    
    Z <- matrix(
      rnorm(k * m),
      nrow = k,
      ncol = m
    )
    
    B_current <- Bn +
      L_V %*% Z %*% chol(Sigma_current)
    
    # Step B: Sample Sigma conditional on B
    
    E <- Y - X %*% B_current
    
    D <- B_current - B0
    
    S_post <- S0 +
      crossprod(E) +
      crossprod(D, V0_inv %*% D)
    
    S_post <- (S_post + t(S_post)) / 2
    
    Sigma_current <- MCMCpack::riwish(
      nu0 + n + k,
      S_post
    )
    
    Sigma_current <- (
      Sigma_current + t(Sigma_current)
    ) / 2
    
    # Retain draws after burn-in
    
    if (
      iter > n_burn &&
      (iter - n_burn - 1) %% n_thin == 0
    ) {
      
      saved <- saved + 1
      
      B_draws[saved, , ] <- B_current
      
      Sigma_draws[saved, , ] <- Sigma_current
      
      max_roots[saved] <- get_max_root(
        B_current,
        p,
        m
      )
    }
    
    if (iter %% 1000 == 0) {
      
      cat(
        "Chain", chain_id,
        "| Iteration", iter,
        "of", n_iter, "\n"
      )
    }
  }
  
  stopifnot(saved == n_keep)
  
  list(
    B = B_draws,
    Sigma = Sigma_draws,
    max_root = max_roots,
    stable = max_roots < 1
  )
}


# 8. Run independent MCMC chains ------------------------------

chains <- vector(
  "list",
  n_chains
)

start_time <- Sys.time()

for (chain_id in seq_len(n_chains)) {
  
  cat(
    "\nStarting chain",
    chain_id, "\n"
  )
  
  chains[[chain_id]] <- run_gibbs_chain(
    chain_id
  )
}

end_time <- Sys.time()

runtime <- as.numeric(
  difftime(
    end_time,
    start_time,
    units = "secs"
  )
)


# 9. Combine posterior draws ---------------------------------

B_draws <- array(
  NA_real_,
  dim = c(n_keep, n_chains, k, m),
  dimnames = list(
    NULL,
    NULL,
    regressor_names,
    model_variables
  )
)

Sigma_draws <- array(
  NA_real_,
  dim = c(n_keep, n_chains, m, m),
  dimnames = list(
    NULL,
    NULL,
    model_variables,
    model_variables
  )
)

root_draws <- matrix(
  NA_real_,
  nrow = n_keep,
  ncol = n_chains
)

for (chain_id in seq_len(n_chains)) {
  
  B_draws[, chain_id, , ] <-
    chains[[chain_id]]$B
  
  Sigma_draws[, chain_id, , ] <-
    chains[[chain_id]]$Sigma
  
  root_draws[, chain_id] <-
    chains[[chain_id]]$max_root
}

stable_draws <- root_draws < 1

stopifnot(
  all(is.finite(B_draws)),
  all(is.finite(Sigma_draws)),
  all(is.finite(root_draws))
)


# 10. Summarize posterior coefficients ------------------------

coefficient_summary <- list()

counter <- 0

for (j in seq_len(m)) {
  
  for (i in seq_len(k)) {
    
    draws <- as.numeric(
      B_draws[, , i, j]
    )
    
    counter <- counter + 1
    
    coefficient_summary[[counter]] <- tibble(
      equation = model_variables[j],
      regressor = regressor_names[i],
      ols_estimate = B_ols[i, j],
      posterior_mean = mean(draws),
      posterior_median = median(draws),
      posterior_sd = stats::sd(draws),
      lower_95 = as.numeric(
        quantile(draws, 0.025)
      ),
      upper_95 = as.numeric(
        quantile(draws, 0.975)
      )
    )
  }
}

coefficient_summary <- dplyr::bind_rows(
  coefficient_summary
)

readr::write_csv(
  coefficient_summary,
  "results/tables/posterior_coefficients.csv"
)


# 11. Summarize posterior covariance -------------------------

posterior_sigma <- apply(
  Sigma_draws,
  c(3, 4),
  mean
)

sigma_table <- as.data.frame(
  posterior_sigma
) |>
  tibble::rownames_to_column("variable")

readr::write_csv(
  sigma_table,
  "results/tables/posterior_covariance.csv"
)


# 12. Summarize model stability ------------------------------

stable_counts <- colSums(stable_draws)

unstable_counts <- colSums(!stable_draws)

stable_fractions <- colMeans(stable_draws)

mean_roots <- colMeans(root_draws)

stability_summary <- tibble(
  chain = seq_len(n_chains),
  retained_draws = n_keep,
  stable_draws = stable_counts,
  unstable_draws = unstable_counts,
  stable_fraction = stable_fractions,
  mean_max_root = mean_roots
)

readr::write_csv(
  stability_summary,
  "results/tables/posterior_stability.csv"
)

print(stability_summary, width = Inf)


# 13. Save model settings ------------------------------------

model_settings <- tibble(
  setting = c(
    "observations",
    "variables",
    "lags",
    "coefficients_per_equation",
    "chains",
    "iterations_per_chain",
    "burn_in",
    "retained_draws",
    "stable_draws",
    "stable_fraction",
    "ols_max_root",
    "runtime_seconds"
  ),
  value = c(
    n,
    m,
    p,
    k,
    n_chains,
    n_iter,
    n_burn,
    n_keep * n_chains,
    sum(stable_draws),
    mean(stable_draws),
    ols_max_root,
    runtime
  )
)

readr::write_csv(
  model_settings,
  "results/tables/bvar_model_settings.csv"
)


# 14. Save posterior draws -----------------------------------

bvar_results <- list(
  B_draws = B_draws,
  Sigma_draws = Sigma_draws,
  root_draws = root_draws,
  stable_draws = stable_draws,
  B_ols = B_ols,
  Sigma_ols = Sigma_ols,
  B0 = B0,
  V0 = V0,
  S0 = S0,
  nu0 = nu0,
  model_variables = model_variables,
  regressor_names = regressor_names,
  n_lags = p,
  n_variables = m,
  n_regressors = k,
  n_observations = n,
  n_chains = n_chains,
  n_keep = n_keep
)

saveRDS(
  bvar_results,
  "results/models/bvar_posterior.rds"
)


# 15. Check results ------------------------------------------

cat("\n========================================\n")
cat("Bayesian VAR estimation completed!\n")
cat("========================================\n")

cat("VAR lags:", p, "\n")
cat("Effective observations:", n, "\n")
cat("Total posterior draws:",
    n_keep * n_chains, "\n")

cat("Stable posterior draws:",
    sum(stable_draws), "\n")

cat("Stable posterior percentage:",
    round(100 * mean(stable_draws), 2),
    "%\n")

cat("Runtime:",
    round(runtime, 2),
    "seconds\n")

cat("\nStability by chain:\n")
print(stability_summary, width = Inf)

cat("\nPosterior coefficient summary:\n")
print(coefficient_summary, n = 36, width = Inf)

cat("\nPosterior covariance matrix:\n")
print(round(posterior_sigma, 3))

cat("\nModel settings:\n")
print(model_settings, n = Inf)

cat("\nPosterior draws saved successfully!\n")
cat("========================================\n")
