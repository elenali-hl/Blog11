
# ============================================================
# Blog 11: Bayesian SVAR with MCMC
# 07_visualization.R
# Purpose: Visualize structural impulse response functions
# ============================================================

source("code/00_setup.R")


# 1. Load structural IRF results -----------------------------

irf_results <- readRDS(
  "results/models/structural_irf_results.rds"
)

irf_summary <- irf_results$irf_summary
cumulative_summary <- irf_results$cumulative_summary
ols_irf_table <- irf_results$ols_irf_table

H <- irf_results$horizon
n_stable <- irf_results$n_stable

variable_order <- c(
  "output_growth",
  "inflation",
  "unemployment",
  "interest_rate"
)

variable_labels <- c(
  output_growth = "Real GDP Growth",
  inflation = "Inflation",
  unemployment = "Unemployment Rate",
  interest_rate = "Federal Funds Rate"
)

irf_summary <- irf_summary |>
  dplyr::mutate(
    variable = factor(
      variable,
      levels = variable_order
    )
  )

# Consistent figure theme

irf_theme <- theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16
    ),
    plot.subtitle = element_text(
      color = "grey35",
      size = 11
    ),
    strip.text = element_text(
      face = "bold",
      size = 12
    ),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.caption = element_text(
      color = "grey40",
      hjust = 0
    )
  )


# 2. Figure 9: Structural impulse responses ------------------

p_irf <- ggplot(
  irf_summary,
  aes(x = horizon)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_ribbon(
    aes(
      ymin = lower_95,
      ymax = upper_95,
      fill = "95% credible interval"
    )
  ) +
  geom_ribbon(
    aes(
      ymin = lower_68,
      ymax = upper_68,
      fill = "68% credible interval"
    )
  ) +
  geom_line(
    aes(y = posterior_median),
    color = "#17365D",
    linewidth = 1
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(variable_labels)
  ) +
  scale_fill_manual(
    name = NULL,
    values = c(
      "95% credible interval" = "#DCE7F2",
      "68% credible interval" = "#9BBAD7"
    ),
    breaks = c(
      "68% credible interval",
      "95% credible interval"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, H, by = 4)
  ) +
  labs(
    title = "Macroeconomic Responses to a Monetary Policy Shock",
    subtitle = paste(
      "Bayesian SVAR(2): unexpected",
      "25-basis-point increase in the federal funds rate"
    ),
    x = "Quarters after shock",
    y = "Response (percentage points)",
    caption = paste0(
      "Solid lines: posterior medians. ",
      "Shaded areas: pointwise credible intervals.\n",
      "Based on ",
      format(n_stable, big.mark = ","),
      " stable posterior draws."
    )
  ) +
  irf_theme

print(p_irf)

ggsave(
  "results/figures/fig9_structural_irf.png",
  p_irf,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)


# 3. Figure 10: Cumulative level responses -------------------

cumulative_labels <- c(
  output_level = "Real GDP Level",
  price_level = "Consumer Price Level"
)

cumulative_summary <- cumulative_summary |>
  dplyr::mutate(
    variable = factor(
      variable,
      levels = c(
        "output_level",
        "price_level"
      )
    )
  )

p_cumulative <- ggplot(
  cumulative_summary,
  aes(x = horizon)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_ribbon(
    aes(
      ymin = lower_95,
      ymax = upper_95,
      fill = "95% credible interval"
    )
  ) +
  geom_ribbon(
    aes(
      ymin = lower_68,
      ymax = upper_68,
      fill = "68% credible interval"
    )
  ) +
  geom_line(
    aes(y = posterior_median),
    color = "#17365D",
    linewidth = 1
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(cumulative_labels)
  ) +
  scale_fill_manual(
    name = NULL,
    values = c(
      "95% credible interval" = "#DCE7F2",
      "68% credible interval" = "#9BBAD7"
    ),
    breaks = c(
      "68% credible interval",
      "95% credible interval"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, H, by = 4)
  ) +
  labs(
    title = "Cumulative Output and Price Responses",
    subtitle = paste(
      "Level effects of a 25-basis-point",
      "monetary policy shock"
    ),
    x = "Quarters after shock",
    y = "Cumulative response (approx. %)",
    caption = paste(
      "Growth and inflation responses are accumulated",
      "within each posterior draw."
    )
  ) +
  irf_theme

print(p_cumulative)

ggsave(
  "results/figures/fig10_cumulative_irf.png",
  p_cumulative,
  width = 11,
  height = 5.5,
  dpi = 300,
  bg = "white"
)


# 4. Figure 11: Bayesian vs. OLS benchmark -------------------

ols_irf_table <- ols_irf_table |>
  dplyr::mutate(
    variable = factor(
      variable,
      levels = variable_order
    )
  )

p_comparison <- ggplot(
  irf_summary,
  aes(x = horizon)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "grey45"
  ) +
  geom_ribbon(
    aes(
      ymin = lower_95,
      ymax = upper_95
    ),
    fill = "#DCE7F2"
  ) +
  geom_line(
    aes(
      y = posterior_median,
      color = "Bayesian posterior median"
    ),
    linewidth = 1
  ) +
  geom_line(
    data = ols_irf_table,
    aes(
      y = ols_response,
      color = "OLS benchmark"
    ),
    linewidth = 0.9,
    linetype = "dashed"
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    ncol = 2,
    labeller = as_labeller(variable_labels)
  ) +
  scale_color_manual(
    name = NULL,
    values = c(
      "Bayesian posterior median" = "#17365D",
      "OLS benchmark" = "#C05621"
    )
  ) +
  scale_x_continuous(
    breaks = seq(0, H, by = 4)
  ) +
  labs(
    title = "Bayesian and OLS Impulse Responses",
    subtitle = "Comparison under the same recursive identification",
    x = "Quarters after shock",
    y = "Response (percentage points)",
    caption = paste(
      "Shaded areas represent Bayesian",
      "95% credible intervals."
    )
  ) +
  irf_theme

print(p_comparison)

ggsave(
  "results/figures/fig11_bayesian_vs_ols.png",
  p_comparison,
  width = 11,
  height = 8,
  dpi = 300,
  bg = "white"
)


# 5. Figure 12: Posterior directional probabilities ----------

# Conventional monetary transmission predicts:
# GDP growth decreases
# Inflation decreases
# Unemployment increases

probability_data <- irf_summary |>
  dplyr::filter(
    variable != "interest_rate",
    horizon > 0
  ) |>
  dplyr::mutate(
    expected_probability = dplyr::case_when(
      variable == "output_growth" ~ probability_negative,
      variable == "inflation" ~ probability_negative,
      variable == "unemployment" ~ probability_positive
    ),
    variable = droplevels(variable)
  )

probability_labels <- c(
  output_growth = "GDP Growth Decreases",
  inflation = "Inflation Decreases",
  unemployment = "Unemployment Increases"
)

p_probability <- ggplot(
  probability_data,
  aes(
    x = horizon,
    y = expected_probability,
    color = variable
  )
) +
  geom_hline(
    yintercept = 0.5,
    color = "grey45",
    linetype = "dashed"
  ) +
  geom_line(
    linewidth = 1.1
  ) +
  scale_color_manual(
    name = NULL,
    values = c(
      output_growth = "#2C5282",
      inflation = "#C05621",
      unemployment = "#805AD5"
    ),
    labels = probability_labels
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.25),
    labels = scales::label_percent()
  ) +
  scale_x_continuous(
    breaks = c(1, 4, 8, 12, 16, 20)
  ) +
  labs(
    title = "Posterior Support for Conventional Monetary Transmission",
    subtitle = "Probability that each response has its theoretically expected sign",
    x = "Quarters after shock",
    y = "Posterior probability",
    caption = paste(
      "The dashed line represents a 50% probability.",
      "Impact responses are excluded."
    )
  ) +
  irf_theme

print(p_probability)

ggsave(
  "results/figures/fig12_directional_probability.png",
  p_probability,
  width = 11,
  height = 6,
  dpi = 300,
  bg = "white"
)

readr::write_csv(
  probability_data,
  "results/tables/directional_probabilities.csv"
)


# 6. Verify final outputs ------------------------------------

final_figures <- c(
  "results/figures/fig9_structural_irf.png",
  "results/figures/fig10_cumulative_irf.png",
  "results/figures/fig11_bayesian_vs_ols.png",
  "results/figures/fig12_directional_probability.png"
)

figure_check <- tibble(
  file = final_figures,
  exists = file.exists(final_figures),
  size_kb = round(
    file.info(final_figures)$size / 1024,
    1
  )
)

print(figure_check, width = Inf)

stopifnot(
  all(figure_check$exists),
  all(figure_check$size_kb > 0)
)

cat("\nAll final IRF figures saved successfully!\n")

cat("\nAvailable figures:\n")

print(
  list.files(
    "results/figures",
    full.names = TRUE
  )
)

cat("\nAvailable tables:\n")

print(
  list.files(
    "results/tables",
    full.names = TRUE
  )
)

cat("\nVisualization completed successfully!\n")
