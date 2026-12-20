# ==============================================================================
# run_peer_review_revisions.R
# P0 & P1 Peer-Review Statistical & 95% UI Verification Script
# Reads raw GBD 2023 / GLOBOCAN 2024 data and derived country tables (read-only),
# writes NEW supplementary verification tables, and prints exact values.
# ==============================================================================

base_dir <- getwd()
setwd(base_dir)

source(file.path(base_dir, "shared_R", "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(base_dir, "shared_R", "02_multi_model_forecast_2050.R"), encoding = "UTF-8")
load_required_packages(c("dplyr", "tidyr", "readr", "purrr", "tibble", "stringr", "data.table", "mgcv", "forecast"))

who_raw_names <- c(
  "African Region", "Eastern Mediterranean Region", "European Region",
  "Region of the Americas", "South-East Asia Region", "Western Pacific Region"
)

standardize_who_region <- function(x) {
  dplyr::case_when(
    x %in% c("WHO Africa region (AFRO)", "African Region") ~ "WHO Africa",
    x %in% c("WHO Americas region (PAHO)", "Region of the Americas") ~ "WHO Americas",
    x %in% c("WHO East Mediterranean region (EMRO)", "Eastern Mediterranean Region") ~ "WHO Eastern Mediterranean",
    x %in% c("WHO Europe region (EURO)", "European Region") ~ "WHO Europe",
    x %in% c("WHO South-East Asia region (SEARO)", "South-East Asia Region") ~ "WHO South-East Asia",
    x %in% c("WHO Western Pacific region (WPRO)", "Western Pacific Region") ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

segi_w <- get_segi_doll_weights_65plus()

calc_asr_with_ui <- function(df, group_cols, weights_df = segi_w) {
  df |>
    dplyr::mutate(
      rate_val   = (cases_val / population) * 1e5,
      rate_lower = (cases_lower / population) * 1e5,
      rate_upper = (cases_upper / population) * 1e5
    ) |>
    dplyr::inner_join(weights_df, by = "age_group") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_cols))) |>
    dplyr::summarise(
      total_cases       = sum(cases_val, na.rm = TRUE),
      total_cases_lower = sum(cases_lower, na.rm = TRUE),
      total_cases_upper = sum(cases_upper, na.rm = TRUE),
      total_pop         = sum(population, na.rm = TRUE),
      asr_val           = sum(rate_val * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_lower         = sum(rate_lower * std_weight, na.rm = TRUE) / sum(std_weight),
      asr_upper         = sum(rate_upper * std_weight, na.rm = TRUE) / sum(std_weight),
      .groups = "drop"
    )
}

diag_arima_and_constrained <- function(df_series, series_col = "series_name") {
  future_years <- 2024:2050
  groups <- unique(df_series[[series_col]])
  purrr::map_dfr(groups, function(g) {
    sub <- df_series |> dplyr::filter(.data[[series_col]] == g) |> dplyr::arrange(year)
    y_full <- stats::ts(sub$y, start = min(sub$year), frequency = 1)
    sub_nc <- sub |> dplyr::filter(!(year %in% 2019:2021))
    y_nc   <- stats::ts(sub_nc$y, start = min(sub_nc$year), frequency = 1)

    # Unconstrained auto.arima
    fit_u_full <- forecast::auto.arima(y_full, stepwise = FALSE, approximation = FALSE)
    fc_u_full  <- forecast::forecast(fit_u_full, h = 27)
    p2050_u_f  <- pmax(0, as.numeric(fc_u_full$mean)[27])
    lo2050_u_f <- pmax(0, as.numeric(fc_u_full$lower[27, 2]))
    hi2050_u_f <- pmax(0, as.numeric(fc_u_full$upper[27, 2]))
    ord_u_f    <- paste(forecast::arimaorder(fit_u_full), collapse = ",")

    fit_u_nc <- forecast::auto.arima(y_nc, stepwise = FALSE, approximation = FALSE)
    fc_u_nc  <- forecast::forecast(fit_u_nc, h = 27)
    p2050_u_nc <- pmax(0, as.numeric(fc_u_nc$mean)[27])
    ord_u_nc   <- paste(forecast::arimaorder(fit_u_nc), collapse = ",")

    # Constrained d = 1 auto.arima
    fit_d1_full <- forecast::auto.arima(y_full, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_full  <- forecast::forecast(fit_d1_full, h = 27)
    p2050_d1_f  <- pmax(0, as.numeric(fc_d1_full$mean)[27])
    lo2050_d1_f <- pmax(0, as.numeric(fc_d1_full$lower[27, 2]))
    hi2050_d1_f <- pmax(0, as.numeric(fc_d1_full$upper[27, 2]))
    ord_d1_f    <- paste(forecast::arimaorder(fit_d1_full), collapse = ",")

    fit_d1_nc <- forecast::auto.arima(y_nc, d = 1, stepwise = FALSE, approximation = FALSE)
    fc_d1_nc  <- forecast::forecast(fit_d1_nc, h = 27)
    p2050_d1_nc <- pmax(0, as.numeric(fc_d1_nc$mean)[27])
    ord_d1_nc   <- paste(forecast::arimaorder(fit_d1_nc), collapse = ",")

    # GAM comparison
    k_u <- min(8L, max(4L, floor(nrow(sub) / 3)))
    gam_f <- mgcv::gam(y ~ s(year, k = k_u, bs = "cr"), data = sub, method = "REML")
    p2050_gam_f <- pmax(0, as.numeric(stats::predict(gam_f, newdata = tibble::tibble(year = 2050))))
    k_nc <- min(8L, max(4L, floor(nrow(sub_nc) / 3)))
    gam_nc <- mgcv::gam(y ~ s(year, k = k_nc, bs = "cr"), data = sub_nc, method = "REML")
    p2050_gam_nc <- pmax(0, as.numeric(stats::predict(gam_nc, newdata = tibble::tibble(year = 2050))))

    tibble::tibble(
      series = g,
      unconstrained_order_full = ord_u_f,
      unconstrained_order_nocovid = ord_u_nc,
      unconstrained_2050_full = p2050_u_f,
      unconstrained_2050_nocovid = p2050_u_nc,
      unconstrained_diff_pct = (p2050_u_nc - p2050_u_f) / p2050_u_f * 100,
      constrained_d1_order_full = ord_d1_f,
      constrained_d1_order_nocovid = ord_d1_nc,
      constrained_d1_2050_full = p2050_d1_f,
      constrained_d1_2050_lower = lo2050_d1_f,
      constrained_d1_2050_upper = hi2050_d1_f,
      constrained_d1_2050_nocovid = p2050_d1_nc,
      constrained_d1_diff_pct = (p2050_d1_nc - p2050_d1_f) / p2050_d1_f * 100,
      gam_2050_full = p2050_gam_f,
      gam_2050_nocovid = p2050_gam_nc,
      gam_diff_pct = (p2050_gam_nc - p2050_gam_f) / p2050_gam_f * 100
    )
  })
}

# ==============================================================================
# PART 2: PROPOSAL 2 (GLOBOCAN 2024 vs GBD 2023 Baseline & Risks 95% UI)
# ==============================================================================
message("\n================ PROPOSAL 2 CHECKS ================")
p2_dir <- base_dir
p2_tbl <- file.path(p2_dir, "outputs", "tables")

gbd1a_raw <- data.table::fread(file.path(p2_dir, "data", "GBD2023_补充_20261217", "gbd2023_kidney_cancer.csv")) |> tibble::as_tibble()
gbd1b_raw <- data.table::fread(file.path(p2_dir, "data", "GBD2023_补充_20261217", "gbd2023_kidney_cancer_risk.csv")) |> tibble::as_tibble()
globo_t1  <- readr::read_csv(file.path(p2_tbl, "Table1_GLOBOCAN2024_Elderly_KidneyCancer.csv"), show_col_types = FALSE)

p2_pop_age7 <- gbd1a_raw |>
  dplyr::mutate(measure_std = dplyr::recode(measure_name, "DALYs (Disability-Adjusted Life Years)" = "DALYs", "Deaths" = "Deaths", "Incidence" = "Incidence"),
                location_std = standardize_who_region(stage_location)) |>
  dplyr::select(location_raw = stage_location, location_std, year, sex = sex_name, age_raw = stage_age, measure_std, metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val) |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_raw, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

p2_gbd_2023_5age <- gbd1a_raw |>
  dplyr::filter(year == 2023, metric_name == "Number", measure_name %in% c("Incidence", "Deaths")) |>
  dplyr::mutate(measure_std = measure_name, location_std = standardize_who_region(stage_location), age_raw = stage_age) |>
  dplyr::left_join(p2_pop_age7, by = c("stage_location" = "location_raw", "location_std", "year", "sex_name" = "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(location_std, sex = sex_name, age_group, measure_std) |>
  dplyr::summarise(
    cases_val = sum(val, na.rm = TRUE),
    cases_lower = sum(lower, na.rm = TRUE),
    cases_upper = sum(upper, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups = "drop"
  )

p2_gbd_2023_sum <- calc_asr_with_ui(p2_gbd_2023_5age, c("location_std", "sex", "measure_std"))
p2_gbd_both <- p2_gbd_2023_sum |>
  dplyr::filter(sex == "Both") |>
  tidyr::pivot_wider(
    id_cols = location_std,
    names_from = measure_std,
    values_from = c(total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper)
  ) |>
  dplyr::mutate(gbd_MIR = asr_val_Deaths / asr_val_Incidence)

p2_baseline_comp <- globo_t1 |>
  dplyr::filter(location %in% c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                                "WHO Europe", "WHO South-East Asia", "WHO Western Pacific",
                                "China", "India", "United States of America")) |>
  dplyr::select(region_type, location,
                globo2024_cases_inc = cases_inc_Both, globo2024_asir = asir_Both,
                globo2024_cases_mor = cases_mor_Both, globo2024_asmr = asmr_Both,
                globo2024_MIR = MIR_Both) |>
  dplyr::inner_join(p2_gbd_both, by = c("location" = "location_std")) |>
  dplyr::mutate(
    inc_diff_pct = (globo2024_cases_inc - total_cases_Incidence) / total_cases_Incidence * 100,
    mor_diff_pct = (globo2024_cases_mor - total_cases_Deaths) / total_cases_Deaths * 100
  )

readr::write_csv(p2_baseline_comp, file.path(p2_tbl, "TableS9_GLOBOCAN2024_vs_GBD2023_Baseline_Comparison.csv"))
cat("\n--- Proposal 2 GLOBOCAN 2024 vs GBD 2023 Baseline Comparison (Both sexes, 65+) ---\n")
print(as.data.frame(p2_baseline_comp |> dplyr::select(location, globo2024_cases_inc, total_cases_Incidence, total_cases_lower_Incidence, total_cases_upper_Incidence, inc_diff_pct,
                                        globo2024_cases_mor, total_cases_Deaths, total_cases_lower_Deaths, total_cases_upper_Deaths, mor_diff_pct,
                                        globo2024_asir, asr_val_Incidence, globo2024_asmr, asr_val_Deaths, globo2024_MIR, gbd_MIR)))

# Proposal 2 Risks 2023 with 95% UI
p2_risk_5age <- gbd1b_raw |>
  dplyr::filter(stage_location == "Global", year == 2023, metric_name == "Number") |>
  dplyr::mutate(measure_std = dplyr::recode(measure_name, "DALYs (Disability-Adjusted Life Years)" = "DALYs", "Deaths" = "Deaths"),
                location_std = standardize_who_region(stage_location), age_raw = stage_age) |>
  dplyr::left_join(p2_pop_age7 |> dplyr::filter(location_std == "Global", year == 2023),
                   by = c("stage_location" = "location_raw", "location_std", "year", "sex_name" = "sex", "age_raw")) |>
  dplyr::mutate(age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)) |>
  dplyr::group_by(sex = sex_name, age_group, measure_std, risk = rei_name) |>
  dplyr::summarise(
    cases_val = sum(val, na.rm = TRUE),
    cases_lower = sum(lower, na.rm = TRUE),
    cases_upper = sum(upper, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups = "drop"
  )

p2_risk_ui <- calc_asr_with_ui(p2_risk_5age, c("sex", "measure_std", "risk"))
readr::write_csv(p2_risk_ui, file.path(p2_tbl, "Table_Risk_Factors_GBD2023_with_95UI.csv"))
cat("\n--- Proposal 2 Risk Factors 2023 Global Both-sex Deaths (with 95% UI) ---\n")
print(as.data.frame(p2_risk_ui |> dplyr::filter(sex == "Both", measure_std == "Deaths") |>
        dplyr::select(risk, total_cases, total_cases_lower, total_cases_upper, asr_val, asr_lower, asr_upper)))

# ==============================================================================
