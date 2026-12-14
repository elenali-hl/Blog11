
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 01_data_collection.R
# Purpose: Download macroeconomic data from FRED
# ============================================================

source("code/00_setup.R")


# 1. Define data sources -------------------------------------

series_info <- tibble(
  series_id = fred_series,
  variable = c(
    "real_gdp",
    "cpi",
    "unemployment",
    "interest_rate"
  ),
  frequency = c(
    "Quarterly",
    "Monthly",
    "Monthly",
    "Monthly"
  ),
  source = "FRED",
  url = paste0(
    "https://fred.stlouisfed.org/series/",
    series_id
  ),
  download_date = Sys.Date()
)


# 2. Download data from FRED ---------------------------------

download_fred <- function(series_id, variable) {
  
  raw <- quantmod::getSymbols(
    series_id,
    src = "FRED",
    from = start_date,
    to = end_date,
    auto.assign = FALSE
  )
  
  df <- tibble(
    date = as.Date(zoo::index(raw)),
    value = as.numeric(raw[, 1])
  ) |>
    dplyr::filter(
      date >= start_date,
      date <= end_date
    ) |>
    dplyr::arrange(date)
  
  names(df)[2] <- variable
  
  return(df)
}

raw_data_list <- purrr::map2(
  series_info$series_id,
  series_info$variable,
  download_fred
)

names(raw_data_list) <- series_info$variable


# 3. Save raw data -------------------------------------------

purrr::iwalk(
  raw_data_list,
  function(df, variable) {
    readr::write_csv(
      df,
      file.path(
        "data-raw",
        paste0(variable, ".csv")
      )
    )
  }
)

readr::write_csv(
  series_info,
  "data-raw/data_sources.csv"
)


# 4. Check data quality --------------------------------------

data_summary <- purrr::imap_dfr(
  raw_data_list,
  function(df, variable) {
    
    tibble(
      variable = variable,
      observations = nrow(df),
      start_date = min(df$date),
      end_date = max(df$date),
      missing_values = sum(is.na(df[[variable]])),
      duplicate_dates = sum(duplicated(df$date)),
      minimum = min(df[[variable]], na.rm = TRUE),
      maximum = max(df[[variable]], na.rm = TRUE),
      mean = mean(df[[variable]], na.rm = TRUE)
    )
  }
)

readr::write_csv(
  data_summary,
  "results/tables/raw_data_summary.csv"
)


# 5. Identify missing observations --------------------------

missing_report <- purrr::imap_dfr(
  raw_data_list,
  function(df, variable) {
    
    tibble(
      variable = variable,
      date = df$date[is.na(df[[variable]])]
    )
  }
)

readr::write_csv(
  missing_report,
  "results/tables/missing_values_report.csv"
)


# 6. Check results -------------------------------------------

print(data_summary, width = Inf)

print(missing_report)

cat("\nData collection completed successfully!\n")
