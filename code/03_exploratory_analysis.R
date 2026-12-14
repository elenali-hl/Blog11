
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 03_exploratory_analysis.R
# Purpose: Explore macroeconomic data and select VAR lags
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

model_labels <- c(
  output_growth = "Real GDP Growth",
  inflation = "Inflation",
  unemployment = "Unemployment Rate",
  interest_rate = "Federal Funds Rate"
)

variable_colors <- c(
  output_growth = plot_colors[["output"]],
  inflation = plot_colors[["inflation"]],
  unemployment = plot_colors[["unemployment"]],
  interest_rate = plot_colors[["interest_rate"]]
)

Y <- model_data |>
  dplyr::select(dplyr::all_of(model_variables)) |>
  as.matrix()

stopifnot(
  !anyNA(Y),
  ncol(Y) == 4
)


# 2. Time series visualization -------------------------------

# Selected NBER recession periods

recessions <- tibble(
  start = as.Date(c(
    "1990-07-01",
    "2001-03-01",
    "2007-12-01",
    "2020-02-01"
  )),
  end = as.Date(c(
    "1991-03-01",
    "2001-11-01",
    "2009-06-01",
    "2020-04-01"
  ))
)

long_data <- model_data |>
  tidyr::pivot_longer(
    cols = -date,
    names_to = "variable",
    values_to = "value"
  ) |>
  dplyr::mutate(
    variable = factor(
      variable,
      levels = model_variables
    )
  )

p_time_series <- ggplot(
  long_data,
  aes(x = date, y = value, color = variable)
) +
  geom_rect(
    data = recessions,
    aes(
      xmin = start,
      xmax = end,
      ymin = -Inf,
      ymax = Inf
    ),
    inherit.aes = FALSE,
    fill = "grey75",
    alpha = 0.35
  ) +
  geom_hline(
    yintercept = 0,
    color = "grey60",
    linewidth = 0.3,
    linetype = "dashed"
  ) +
  geom_line(linewidth = 0.7) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(model_labels)
  ) +
  scale_color_manual(values = variable_colors) +
  scale_x_date(
    date_breaks = "10 years",
    date_labels = "%Y"
  ) +
  labs(
    title = "U.S. Macroeconomic Indicators, 1990–2025",
    subtitle = paste(
      "Quarterly observations;",
      "shaded areas indicate NBER recessions"
    ),
    x = NULL,
    y = "Percent",
    caption = paste(
      "Source: FRED and NBER.",
      "GDP growth and inflation are quarterly log changes."
    )
  ) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold")
  )

print(p_time_series)

ggsave(
  "results/figures/fig1_macro_time_series.png",
  p_time_series,
  width = 11,
  height = 7,
  dpi = 300,
  bg = "white"
)


# 3. Correlation matrix --------------------------------------

cor_matrix <- stats::cor(Y)

print(round(cor_matrix, 3))

cor_table <- as.data.frame(cor_matrix) |>
  tibble::rownames_to_column("variable")

readr::write_csv(
  cor_table,
  "results/tables/correlation_matrix.csv"
)

cor_long <- as.data.frame(
  as.table(cor_matrix)
)

names(cor_long) <- c(
  "variable1",
  "variable2",
  "correlation"
)

p_correlation <- ggplot(
  cor_long,
  aes(
    x = variable1,
    y = variable2,
    fill = correlation
  )
) +
  geom_tile(
    color = "white",
    linewidth = 1
  ) +
  geom_text(
    aes(label = sprintf("%.2f", correlation)),
    size = 4.5
  ) +
  scale_fill_gradient2(
    low = "#C05621",
    mid = "white",
    high = "#2C5282",
    midpoint = 0,
    limits = c(-1, 1)
  ) +
  scale_x_discrete(labels = model_labels) +
  scale_y_discrete(
    limits = rev(model_variables),
    labels = model_labels
  ) +
  coord_fixed() +
  labs(
    title = "Correlation Between Macroeconomic Variables",
    subtitle = "Contemporaneous Pearson correlations",
    x = NULL,
    y = NULL,
    fill = "Correlation"
  ) +
  theme(
    axis.text.x = element_text(
      angle = 35,
      hjust = 1
    ),
    panel.grid = element_blank()
  )

print(p_correlation)

ggsave(
  "results/figures/fig2_correlation_matrix.png",
  p_correlation,
  width = 8,
  height = 7,
  dpi = 300,
  bg = "white"
)


# 4. ADF stationarity tests ----------------------------------

if (!requireNamespace("tseries", quietly = TRUE)) {
  install.packages(
    "tseries",
    repos = "https://cloud.r-project.org"
  )
}

adf_results <- purrr::map_dfr(
  model_variables,
  function(v) {
    
    test <- tseries::adf.test(
      model_data[[v]],
      alternative = "stationary",
      k = 4
    )
    
    tibble(
      variable = v,
      adf_statistic = as.numeric(test$statistic),
      lag_order = as.numeric(test$parameter),
      p_value = test$p.value,
      conclusion = ifelse(
        test$p.value < 0.05,
        "Reject unit root",
        "Fail to reject unit root"
      )
    )
  }
)

print(adf_results, width = Inf)

readr::write_csv(
  adf_results,
  "results/tables/adf_stationarity_tests.csv"
)


# 5. VAR lag selection ---------------------------------------

lag_selection <- vars::VARselect(
  Y,
  lag.max = 8,
  type = "const"
)

print(lag_selection$selection)

print(lag_selection$criteria)

lag_recommendations <- tibble(
  criterion = names(lag_selection$selection),
  recommended_lag = as.integer(
    lag_selection$selection
  )
)

readr::write_csv(
  lag_recommendations,
  "results/tables/var_lag_recommendations.csv"
)

lag_criteria <- as.data.frame(
  t(lag_selection$criteria)
) |>
  tibble::rownames_to_column("lag") |>
  dplyr::mutate(
    lag = as.integer(lag)
  )

readr::write_csv(
  lag_criteria,
  "results/tables/var_lag_criteria.csv"
)


# 6. Plot information criteria -------------------------------

lag_long <- lag_criteria |>
  tidyr::pivot_longer(
    cols = -lag,
    names_to = "criterion",
    values_to = "value"
  )

lag_minimum <- lag_long |>
  dplyr::group_by(criterion) |>
  dplyr::slice_min(
    value,
    n = 1,
    with_ties = FALSE
  ) |>
  dplyr::ungroup()

p_lags <- ggplot(
  lag_long,
  aes(x = lag, y = value)
) +
  geom_line(
    color = "#2C5282",
    linewidth = 0.8
  ) +
  geom_point(
    color = "#2C5282",
    size = 2
  ) +
  geom_point(
    data = lag_minimum,
    color = "#C05621",
    size = 3.5
  ) +
  facet_wrap(
    ~ criterion,
    scales = "free_y",
    ncol = 2
  ) +
  scale_x_continuous(breaks = 1:8) +
  labs(
    title = "VAR Lag Order Selection",
    subtitle = "Highlighted points indicate minimum values",
    x = "Number of Lags",
    y = "Information Criterion"
  )

print(p_lags)

ggsave(
  "results/figures/fig3_var_lag_selection.png",
  p_lags,
  width = 10,
  height = 6,
  dpi = 300,
  bg = "white"
)


# 7. Update package documentation ----------------------------

packages <- unique(c(packages, "tseries"))

package_versions <- tibble(
  package = packages,
  version = vapply(
    packages,
    function(x) as.character(packageVersion(x)),
    character(1)
  )
)

readr::write_csv(
  package_versions,
  "results/tables/package_versions.csv"
)

capture.output(
  sessionInfo(),
  file = "results/session_info.txt"
)


# 8. Check results -------------------------------------------

cat("\n========================================\n")
cat("Exploratory analysis completed!\n")
cat("========================================\n")

cat("Observations:", nrow(Y), "\n")
cat("Variables:", ncol(Y), "\n")

cat("\nADF stationarity tests:\n")
print(adf_results, width = Inf)

cat("\nRecommended VAR lags:\n")
print(lag_recommendations)

cat("\nFigures saved in results/figures/\n")
cat("Tables saved in results/tables/\n")
cat("========================================\n")
