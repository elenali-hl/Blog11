
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 02_data_cleaning.R
# Purpose: Clean and transform macroeconomic data
# ============================================================

source("code/00_setup.R")


# 1. Load raw data --------------------------------------------

variables <- c(
  "real_gdp",
  "cpi",
  "unemployment",
  "interest_rate"
)

raw_list <- purrr::map(
  variables,
  function(variable) {
    readr::read_csv(
      file.path("data-raw", paste0(variable, ".csv")),
      show_col_types = FALSE
    ) |>
      dplyr::arrange(date)
  }
)

names(raw_list) <- variables



# 2. Handle missing values -----------------------------------

clean_list <- raw_list

imputation_report <- tibble(
  variable = character(),
  date = as.Date(character()),
  imputed_value = numeric(),
  method = character()
)

for (v in names(raw_list)) {
  
  df <- raw_list[[v]]
  
  stopifnot(!anyDuplicated(df$date))
  
  missing_idx <- which(is.na(df[[v]]))
  
  # Interpolate only when missing values exist
  
  if (length(missing_idx) > 0) {
    
    df[[v]] <- zoo::na.approx(
      df[[v]],
      na.rm = FALSE
    )
    
    imputation_report <- dplyr::bind_rows(
      imputation_report,
      tibble(
        variable = v,
        date = df$date[missing_idx],
        imputed_value = df[[v]][missing_idx],
        method = "Linear interpolation"
      )
    )
  }
  
  stopifnot(!anyNA(df[[v]]))
  
  clean_list[[v]] <- df
}

# Save imputation report

readr::write_csv(
  imputation_report,
  "results/tables/imputation_report.csv"
)

print(imputation_report)



# 3. Convert monthly data to quarterly ------------------------

to_quarterly <- function(df, variable) {
  
  result <- df |>
    dplyr::mutate(
      date = lubridate::floor_date(date, "quarter")
    ) |>
    dplyr::group_by(date) |>
    dplyr::summarise(
      value = mean(.data[[variable]]),
      n_months = dplyr::n(),
      .groups = "drop"
    )
  
  stopifnot(all(result$n_months == 3))
  
  result <- result |>
    dplyr::select(-n_months)
  
  names(result)[2] <- variable
  
  return(result)
}

gdp_q <- clean_list$real_gdp

cpi_q <- to_quarterly(
  clean_list$cpi,
  "cpi"
)

unemployment_q <- to_quarterly(
  clean_list$unemployment,
  "unemployment"
)

interest_rate_q <- to_quarterly(
  clean_list$interest_rate,
  "interest_rate"
)


# 4. Merge quarterly data -------------------------------------

quarterly_data <- list(
  gdp_q,
  cpi_q,
  unemployment_q,
  interest_rate_q
) |>
  purrr::reduce(dplyr::full_join, by = "date") |>
  dplyr::arrange(date)

expected_dates <- seq.Date(
  start_date,
  end_date,
  by = "quarter"
)

stopifnot(
  identical(quarterly_data$date, expected_dates),
  !anyNA(quarterly_data),
  all(quarterly_data$real_gdp > 0),
  all(quarterly_data$cpi > 0)
)

readr::write_csv(
  quarterly_data,
  "data/quarterly_macro_levels.csv"
)


# 5. Transform model variables -------------------------------

model_data <- quarterly_data |>
  dplyr::mutate(
    output_growth = 100 * (
      log(real_gdp) -
        dplyr::lag(log(real_gdp))
    ),
    inflation = 100 * (
      log(cpi) -
        dplyr::lag(log(cpi))
    )
  ) |>
  dplyr::select(
    date,
    output_growth,
    inflation,
    unemployment,
    interest_rate
  ) |>
  tidyr::drop_na()

stopifnot(
  !anyNA(model_data),
  !anyDuplicated(model_data$date),
  nrow(model_data) == nrow(quarterly_data) - 1,
  all(is.finite(as.matrix(model_data[, -1])))
)

readr::write_csv(
  model_data,
  "data/svar_model_data.csv"
)


# 6. Descriptive statistics ----------------------------------

summary_stats <- model_data |>
  tidyr::pivot_longer(
    cols = -date,
    names_to = "variable",
    values_to = "value"
  ) |>
  dplyr::group_by(variable) |>
  dplyr::summarise(
    observations = dplyr::n(),
    mean = mean(value),
    sd = stats::sd(value),
    minimum = min(value),
    median = median(value),
    maximum = max(value),
    .groups = "drop"
  )

readr::write_csv(
  summary_stats,
  "results/tables/descriptive_statistics.csv"
)


# 7. Variable documentation ----------------------------------

variable_dictionary <- tibble(
  variable = c(
    "output_growth",
    "inflation",
    "unemployment",
    "interest_rate"
  ),
  description = c(
    "Real GDP growth",
    "Consumer price inflation",
    "Unemployment rate",
    "Federal funds rate"
  ),
  transformation = c(
    "Quarterly log difference multiplied by 100",
    "Quarterly log difference multiplied by 100",
    "Quarterly average",
    "Quarterly average"
  ),
  unit = c(
    "Quarterly log percent",
    "Quarterly log percent",
    "Percent",
    "Percent"
  )
)

readr::write_csv(
  variable_dictionary,
  "data/variable_dictionary.csv"
)


# 8. Check results --------------------------------------------

print(imputation_report)

print(summary_stats, width = Inf)

print(head(model_data))

print(tail(model_data))

cat("\nOriginal quarterly observations:",
    nrow(quarterly_data), "\n")

cat("Final model observations:",
    nrow(model_data), "\n")

cat("Remaining missing values:",
    sum(is.na(model_data)), "\n")

cat("\nData cleaning completed successfully!\n")
