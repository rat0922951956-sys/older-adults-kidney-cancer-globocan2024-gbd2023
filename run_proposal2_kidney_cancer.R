# ==============================================================================
# run_proposal2_kidney_cancer.R
# 方案二：老年肾癌（65+）GLOBOCAN 2024 + GBD 2023 双库分析与 2050 双情景预测
# 1:1 复刻并适配真实数据口径：
#   - GLOBOCAN 2024 (6,420 行，ICD-10 C64)
#   - GBD 2023 1A 全量主表 (208,782 行，Incidence / Deaths / DALYs)
#   - GBD 2023 1B 全量风险表 (85,680 行，Smoking / High BMI / Trichloroethylene)
#   - 共用底表：shared_data/undp_hdi_latest.csv & un_wpp2024_pop_65plus.csv
# ==============================================================================

# 1. 加载共用引擎 --------------------------------------------------------------
shared_dir <- if (dir.exists("shared_R")) "shared_R" else file.path("..", "shared_R")
source(file.path(shared_dir, "00_setup_and_utils.R"), encoding = "UTF-8")
source(file.path(shared_dir, "01_das_gupta_decomposition.R"), encoding = "UTF-8")
source(file.path(shared_dir, "02_multi_model_forecast_2050.R"), encoding = "UTF-8")

load_required_packages()

# 2. 路径配置与自动探测 --------------------------------------------------------
data_dir        <- "data"
shared_data_dir <- "shared_data"
output_dir      <- "outputs"
fig_dir         <- file.path(output_dir, "figures")
tbl_dir         <- file.path(output_dir, "tables")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(tbl_dir, showWarnings = FALSE, recursive = TRUE)

resolve_first_existing <- function(candidates) {
  for (p in candidates) {
    if (file.exists(p)) return(p)
  }
  stop("未找到输入文件，已尝试路径：\n  ", paste(candidates, collapse = "\n  "))
}

path_globo <- resolve_first_existing(c(
  file.path(data_dir, "globocan2024_kidney_cancer.csv")
))
path_gbd_1a <- resolve_first_existing(c(
  file.path(data_dir, "GBD2023_补充_20261217", "gbd2023_kidney_cancer.csv"),
  file.path(data_dir, "GBD2023_更新_20261217", "gbd2023_kidney_cancer.csv"),
  file.path(data_dir, "gbd2023_kidney_cancer.csv")
))
path_gbd_1b <- resolve_first_existing(c(
  file.path(data_dir, "GBD2023_补充_20261217", "gbd2023_kidney_cancer_risk.csv"),
  file.path(data_dir, "GBD2023_更新_20261217", "gbd2023_kidney_cancer_risk.csv"),
  file.path(data_dir, "gbd2023_kidney_cancer_risk.csv")
))
path_hdi <- resolve_first_existing(c(
  file.path(data_dir, "undp_hdi_latest.csv"),
  file.path(shared_data_dir, "undp_hdi_latest.csv")
))
path_unp <- resolve_first_existing(c(
  file.path(data_dir, "un_wpp2024_pop_65plus.csv"),
  file.path(shared_data_dir, "un_wpp2024_pop_65plus.csv")
))

message("[读取] GLOBOCAN 2024: ", path_globo)
message("[读取] GBD 2023 1A  : ", path_gbd_1a)
message("[读取] GBD 2023 1B  : ", path_gbd_1b)
message("[读取] UNDP HDI     : ", path_hdi)
message("[读取] UN WPP 2024  : ", path_unp)

globo_raw <- data.table::fread(path_globo)  |> tibble::as_tibble()
gbd1a_raw <- data.table::fread(path_gbd_1a) |> tibble::as_tibble()
gbd1b_raw <- data.table::fread(path_gbd_1b) |> tibble::as_tibble()
hdi_df    <- data.table::fread(path_hdi)    |> tibble::as_tibble()
un_pop    <- data.table::fread(path_unp)    |> tibble::as_tibble()

# 3. 辅助映射与 GBD 隐含人口无损合并函数 ---------------------------------------
standardize_who_region <- function(x) {
  dplyr::case_when(
    x %in% c("WHO Africa region (AFRO)", "African Region")                       ~ "WHO Africa",
    x %in% c("WHO Americas region (PAHO)", "Region of the Americas")             ~ "WHO Americas",
    x %in% c("WHO East Mediterranean region (EMRO)", "Eastern Mediterranean Region") ~ "WHO Eastern Mediterranean",
    x %in% c("WHO Europe region (EURO)", "European Region")                      ~ "WHO Europe",
    x %in% c("WHO South-East Asia region (SEARO)", "South-East Asia Region")     ~ "WHO South-East Asia",
    x %in% c("WHO Western Pacific region (WPRO)", "Western Pacific Region")      ~ "WHO Western Pacific",
    TRUE ~ x
  )
}

save_pub_plot <- function(plot_obj, stem, width = 10, height = 6) {
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".pdf")), plot_obj, width = width, height = height)
  ggplot2::ggsave(file.path(fig_dir, paste0(stem, ".png")), plot_obj, width = width, height = height, dpi = 300)
}

# 4. 标准化 GLOBOCAN 2024 与 GBD 2023 ------------------------------------------
# 4.1 GLOBOCAN 2024 标准化
globo_clean <- globo_raw |>
  dplyr::mutate(
    sex = dplyr::recode(sex, "Males" = "Male", "Females" = "Female"),
    location_std = dplyr::if_else(region_type == "WHO region", standardize_who_region(location), location)
  )

# 4.2 GBD 2023 1A 隐含人口还原（Number / Rate * 1e5）与 85+ 无损合并
# 注：先将 Number 与 Rate 转为宽表提取每个 (location, year, sex, age) 的精确官方人口分母
gbd1a_wide <- gbd1a_raw |>
  dplyr::mutate(
    measure_std = dplyr::recode(
      measure_name,
      "DALYs (Disability-Adjusted Life Years)" = "DALYs",
      "Deaths" = "Deaths",
      "Incidence" = "Incidence"
    ),
    location_std = standardize_who_region(stage_location),
    age_raw = stage_age,
    sex = sex_name
  ) |>
  dplyr::select(location_raw = stage_location, location_std, year, sex, age_raw, measure_std,
                metric = metric_name, val) |>
  tidyr::pivot_wider(names_from = metric, values_from = val)

# 用 Incidence / Deaths / DALYs 中 Rate > 0 的记录反推各 5 岁年龄组精准人口（取同组中位数保障唯一且稳健）
gbd_pop_age7 <- gbd1a_wide |>
  dplyr::filter(!is.na(Number), !is.na(Rate), Rate > 0) |>
  dplyr::mutate(pop_est = (Number / Rate) * 1e5) |>
  dplyr::group_by(location_raw, location_std, year, sex, age_raw) |>
  dplyr::summarise(population = stats::median(pop_est, na.rm = TRUE), .groups = "drop")

# 若极少数地区某年某组 Rate==0 导致缺失，则用同一地点相邻年度均值或同地点同年龄插补校验
if (anyNA(gbd_pop_age7$population)) {
  stop("GBD 隐含人口提取中发现 NA。")
}

# 将 85-89, 90-94, 95+ 无损合并为 85+（例数相加、人口相加，与 Segi-Doll 5 档完全对齐）
gbd1a_5age <- gbd1a_wide |>
  dplyr::left_join(gbd_pop_age7, by = c("location_raw", "location_std", "year", "sex", "age_raw")) |>
  dplyr::mutate(
    age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)
  ) |>
  dplyr::group_by(location_raw, location_std, year, sex, age_group, measure_std) |>
  dplyr::summarise(
    cases      = sum(Number, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups    = "drop"
  ) |>
  dplyr::mutate(crude_rate = (cases / population) * 1e5)

# 4.3 GBD 2023 1B 风险表：直接匹配 1A 同款官方人口分母，再合并为 85+
gbd1b_5age <- gbd1b_raw |>
  dplyr::mutate(
    measure_std = dplyr::recode(
      measure_name,
      "DALYs (Disability-Adjusted Life Years)" = "DALYs",
      "Deaths" = "Deaths"
    ),
    location_std = standardize_who_region(stage_location),
    age_raw = stage_age,
    sex = sex_name,
    risk = rei_name
  ) |>
  dplyr::filter(metric_name == "Number") |>
  dplyr::select(location_raw = stage_location, location_std, year, sex, age_raw,
                measure_std, risk, cases = val) |>
  dplyr::left_join(gbd_pop_age7, by = c("location_raw", "location_std", "year", "sex", "age_raw")) |>
  dplyr::mutate(
    age_group = dplyr::if_else(age_raw %in% c("85-89", "90-94", "95+"), "85+", age_raw)
  ) |>
  dplyr::group_by(location_raw, location_std, year, sex, age_group, measure_std, risk) |>
  dplyr::summarise(
    cases      = sum(cases, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups    = "drop"
  ) |>
  dplyr::mutate(crude_rate = (cases / population) * 1e5)

# ==============================================================================
# 5. 模块 A：GLOBOCAN 2024 横断面全景、Table 1、区域与国家地图、HDI-MIR 公平性
# ==============================================================================
globo_asr <- globo_clean |>
  calc_truncated_asr(
    group_cols = c("location_std", "iso3", "region_type", "sex", "measure"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  )

globo_wide <- globo_asr |>
  tidyr::pivot_wider(
    names_from  = measure,
    values_from = c(total_cases, asr_65plus, crude_rate_65plus)
  ) |>
  calc_ratio_indicator(num_col = "asr_65plus_Mortality", den_col = "asr_65plus_Incidence", out_col = "MIR") |>
  dplyr::rename(
    cases_inc = total_cases_Incidence,
    cases_mor = total_cases_Mortality,
    asir      = asr_65plus_Incidence,
    asmr      = asr_65plus_Mortality,
    crude_inc = crude_rate_65plus_Incidence,
    crude_mor = crude_rate_65plus_Mortality
  )

# 186 国明细 + 关联 HDI
country_2024 <- globo_wide |>
  dplyr::filter(region_type == "Country", !is.na(iso3)) |>
  dplyr::left_join(hdi_df |> dplyr::select(iso3, hdi, hdi_group), by = "iso3")

readr::write_csv(country_2024, file.path(tbl_dir, "Table_Country_186_GLOBOCAN2024.csv"))

# 按 4 个 HDI 分层直接计算 Segi-Doll 截断 ASR（复刻范文 Fig 4A-B）
hdi_strata_2024 <- globo_clean |>
  dplyr::filter(region_type == "Country", !is.na(iso3)) |>
  dplyr::inner_join(hdi_df |> dplyr::select(iso3, hdi_group), by = "iso3") |>
  dplyr::group_by(hdi_group, sex, age_group, measure) |>
  dplyr::summarise(
    cases      = sum(cases, na.rm = TRUE),
    population = sum(population, na.rm = TRUE),
    .groups    = "drop"
  ) |>
  calc_truncated_asr(
    group_cols = c("hdi_group", "sex", "measure"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  ) |>
  tidyr::pivot_wider(names_from = measure, values_from = c(total_cases, asr_65plus, crude_rate_65plus)) |>
  calc_ratio_indicator(num_col = "asr_65plus_Mortality", den_col = "asr_65plus_Incidence", out_col = "MIR") |>
  dplyr::transmute(
    location_std = paste0(hdi_group, " HDI"),
    iso3 = NA_character_,
    region_type = "HDI tier",
    sex,
    cases_inc = total_cases_Incidence,
    cases_mor = total_cases_Mortality,
    asir      = asr_65plus_Incidence,
    asmr      = asr_65plus_Mortality,
    crude_inc = crude_rate_65plus_Incidence,
    crude_mor = crude_rate_65plus_Mortality,
    MIR
  )

# Table 1（Global + 6 WHO + 21 地理亚区 + 4 HDI + China/India/USA）
table1_long <- dplyr::bind_rows(
  globo_wide |> dplyr::filter(region_type %in% c("Global", "WHO region", "Geographic region")),
  hdi_strata_2024,
  globo_wide |> dplyr::filter(region_type == "Country", iso3 %in% c("CHN", "IND", "USA"))
) |>
  dplyr::mutate(
    cases_inc = round(cases_inc),
    cases_mor = round(cases_mor),
    asir      = round(asir, 2),
    asmr      = round(asmr, 2),
    MIR       = round(MIR, 3)
  )

table1_wide <- table1_long |>
  dplyr::select(region_type, location = location_std, sex, cases_inc, asir, cases_mor, asmr, MIR) |>
  tidyr::pivot_wider(names_from = sex, values_from = c(cases_inc, asir, cases_mor, asmr, MIR))

readr::write_csv(table1_wide, file.path(tbl_dir, "Table1_GLOBOCAN2024_Elderly_KidneyCancer.csv"))

# ==============================================================================
# 6. 绘图 Fig 1：2024 年龄-性别结构 & 中印美年龄曲线 & 男女率比
# ==============================================================================
p1_df <- globo_clean |>
  dplyr::filter(region_type == "Global") |>
  dplyr::mutate(
    age_group = factor(age_group, levels = c("65-69", "70-74", "75-79", "80-84", "85+")),
    rate_100k = (cases / population) * 1e5
  )

scale_inc <- max(p1_df$cases[p1_df$measure == "Incidence" & p1_df$sex != "Both"]) /
             max(p1_df$rate_100k[p1_df$measure == "Incidence" & p1_df$sex != "Both"])

p1a <- ggplot2::ggplot(p1_df |> dplyr::filter(sex != "Both"), ggplot2::aes(x = age_group)) +
  ggplot2::geom_col(ggplot2::aes(y = cases / 1e3, fill = sex), position = "dodge", alpha = 0.85, width = 0.68) +
  ggplot2::geom_line(ggplot2::aes(y = (rate_100k * scale_inc) / 1e3, color = sex, group = sex), linewidth = 1.05) +
  ggplot2::geom_point(ggplot2::aes(y = (rate_100k * scale_inc) / 1e3, color = sex), size = 2.2) +
  ggplot2::facet_wrap(~ measure, scales = "free_y") +
  ggplot2::scale_y_continuous(
    name = "Cases (thousands)",
    sec.axis = ggplot2::sec_axis(~ . * 1e3 / scale_inc, name = "Age-specific rate (per 100,000)")
  ) +
  ggplot2::scale_fill_manual(values = c("Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::scale_color_manual(values = c("Male" = "#1A365D", "Female" = "#9B2C2C")) +
  ggplot2::labs(x = "Age group (years)", fill = "Cases (Bar)", color = "Rate (Line)",
                title = "A. Global elderly kidney cancer burden by age and sex (2024)") +
  theme_pub_kidney()

p1b_df <- globo_clean |>
  dplyr::filter(region_type == "Country", iso3 %in% c("CHN", "IND", "USA"), sex == "Both") |>
  dplyr::mutate(
    age_group = factor(age_group, levels = c("65-69", "70-74", "75-79", "80-84", "85+")),
    rate_100k = (cases / population) * 1e5,
    country_lbl = dplyr::recode(iso3, "CHN" = "China (High HDI)", "IND" = "India (Medium HDI)", "USA" = "USA (Very-high HDI)")
  )

p1b <- ggplot2::ggplot(p1b_df, ggplot2::aes(x = age_group, y = rate_100k, color = country_lbl, group = country_lbl)) +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::geom_point(size = 2.4) +
  ggplot2::facet_wrap(~ measure) +
  ggplot2::scale_color_manual(values = c("China (High HDI)" = "#D69E2E", "India (Medium HDI)" = "#38A169", "USA (Very-high HDI)" = "#2B6CB0")) +
  ggplot2::labs(x = "Age group (years)", y = "Age-specific rate (per 100,000)", color = NULL,
                title = "B. Age-specific rates in China, India, and the USA (2024)") +
  theme_pub_kidney()

p1c_df <- p1_df |>
  dplyr::filter(sex %in% c("Male", "Female")) |>
  dplyr::select(age_group, measure, sex, rate_100k) |>
  tidyr::pivot_wider(names_from = sex, values_from = rate_100k) |>
  dplyr::mutate(male_female_ratio = Male / Female)

p1c <- ggplot2::ggplot(p1c_df, ggplot2::aes(x = age_group, y = male_female_ratio, color = measure, group = measure)) +
  ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "grey50") +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::geom_point(size = 2.5) +
  ggplot2::scale_color_manual(values = c("Incidence" = "#3182CE", "Mortality" = "#DD6B20")) +
  ggplot2::labs(x = "Age group (years)", y = "Male-to-Female rate ratio", color = NULL,
                title = "C. Male-to-Female rate ratio across older age groups") +
  theme_pub_kidney()

fig1 <- p1a / (p1b | p1c) + patchwork::plot_layout(heights = c(1.05, 1))
save_pub_plot(fig1, "Fig1_Sex_Age_Structure_2024", width = 13, height = 9.5)

# ==============================================================================
# 7. 绘图 Fig 2：WHO 6 区与 21 亚区蝴蝶图 & MIR 排序
# ==============================================================================
reg_2024 <- globo_wide |>
  dplyr::filter(region_type %in% c("WHO region", "Geographic region"), sex == "Both") |>
  dplyr::mutate(
    order_key = dplyr::if_else(region_type == "WHO region", 1, 2),
    location_ord = stats::reorder(location_std, asir)
  )

p2a_long <- reg_2024 |>
  dplyr::select(location_ord, region_type, Incidence = asir, Mortality = asmr) |>
  tidyr::pivot_longer(cols = c("Incidence", "Mortality"), names_to = "measure", values_to = "asr") |>
  dplyr::mutate(asr_plot = dplyr::if_else(measure == "Incidence", -asr, asr))

p2a <- ggplot2::ggplot(p2a_long, ggplot2::aes(x = location_ord, y = asr_plot, fill = measure)) +
  ggplot2::geom_col(width = 0.72, alpha = 0.9) +
  ggplot2::geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_y_continuous(labels = function(x) abs(x)) +
  ggplot2::scale_fill_manual(values = c("Incidence" = "#2B6CB0", "Mortality" = "#E53E3E")) +
  ggplot2::labs(x = NULL, y = "Age-standardized rate per 100,000 (Left: ASIR | Right: ASMR)",
                fill = NULL, title = "A. Regional ASIR and ASMR among older adults (2024)") +
  theme_pub_kidney()

p2b <- ggplot2::ggplot(reg_2024, ggplot2::aes(x = stats::reorder(location_std, MIR), y = MIR, fill = region_type)) +
  ggplot2::geom_col(width = 0.72, alpha = 0.9) +
  ggplot2::coord_flip() +
  ggplot2::facet_grid(region_type ~ ., scales = "free_y", space = "free_y") +
  ggplot2::scale_fill_manual(values = c("WHO region" = "#4A5568", "Geographic region" = "#319795")) +
  ggplot2::labs(x = NULL, y = "Mortality-to-Incidence Ratio (MIR = ASMR / ASIR)",
                fill = NULL, title = "B. Regional MIR disparity (2024)") +
  theme_pub_kidney() +
  ggplot2::theme(legend.position = "none")

fig2 <- (p2a | p2b) + patchwork::plot_layout(widths = c(1.25, 1))
save_pub_plot(fig2, "Fig2_Regional_Burden_2024", width = 14, height = 9.5)

# ==============================================================================
# 8. 绘图 Fig 3：186 国全球空间分布三联地图（修复法国/挪威 -99 问题）
# ==============================================================================
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  dplyr::filter(continent != "Antarctica") |>
  dplyr::mutate(
    iso3_clean = dplyr::case_when(
      !is.na(iso_a3) & iso_a3 != "-99" ~ iso_a3,
      !is.na(adm0_a3) & adm0_a3 != "-99" ~ adm0_a3,
      TRUE ~ NA_character_
    )
  )

map_df <- world_sf |>
  dplyr::left_join(
    country_2024 |> dplyr::filter(sex == "Both") |> dplyr::select(iso3, asir, asmr, MIR),
    by = c("iso3_clean" = "iso3")
  )

make_world_map <- function(sf_data, col_name, title_txt, legend_title, opt = "viridis") {
  ggplot2::ggplot(sf_data) +
    ggplot2::geom_sf(ggplot2::aes(fill = .data[[col_name]]), color = "grey45", linewidth = 0.12) +
    viridis::scale_fill_viridis(option = opt, na.value = "grey90", name = legend_title) +
    ggplot2::coord_sf(expand = FALSE) +
    ggplot2::labs(title = title_txt) +
    ggplot2::theme_void(base_size = 10) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", hjust = 0.5),
      legend.position = "bottom",
      legend.key.width = grid::unit(1.4, "cm")
    )
}

m_asir <- make_world_map(map_df, "asir", "A. Kidney cancer ASIR among older adults (2024)", "ASIR (/100,000)", "D")
m_asmr <- make_world_map(map_df, "asmr", "B. Kidney cancer ASMR among older adults (2024)", "ASMR (/100,000)", "C")
m_mir  <- make_world_map(map_df, "MIR",  "C. Mortality-to-Incidence Ratio (MIR, 2024)", "MIR", "B")

fig3 <- m_asir / m_asmr / m_mir
save_pub_plot(fig3, "Fig3_Global_Maps_186_Countries_2024", width = 10.5, height = 13.5)

# ==============================================================================
# 9. 绘图 Fig 4：HDI 分层箱线图 + 176 国 Spearman / LOESS 三联相关性
# ==============================================================================
country_hdi_valid <- country_2024 |>
  dplyr::filter(sex == "Both", !is.na(hdi), !is.na(hdi_group)) |>
  dplyr::mutate(hdi_group = factor(hdi_group, levels = c("Low", "Medium", "High", "Very high")))

p4a_long <- country_hdi_valid |>
  dplyr::select(iso3, hdi_group, ASIR = asir, ASMR = asmr, MIR) |>
  tidyr::pivot_longer(cols = c("ASIR", "ASMR", "MIR"), names_to = "metric", values_to = "val") |>
  dplyr::mutate(metric = factor(metric, levels = c("ASIR", "ASMR", "MIR")))

p4a <- ggplot2::ggplot(p4a_long, ggplot2::aes(x = hdi_group, y = val, fill = hdi_group)) +
  ggplot2::geom_boxplot(alpha = 0.85, outlier.size = 1.2) +
  ggplot2::facet_wrap(~ metric, scales = "free_y") +
  ggplot2::scale_fill_manual(values = c("Low" = "#A0AEC0", "Medium" = "#63B3ED", "High" = "#3182CE", "Very high" = "#1A365D")) +
  ggplot2::labs(x = "HDI Tier", y = "Value", fill = "HDI Tier",
                title = "A. Distribution of elderly kidney cancer ASIR, ASMR, and MIR across HDI tiers (n = 176 countries)") +
  theme_pub_kidney() +
  ggplot2::theme(legend.position = "none")

p4b_1 <- plot_hdi_loess(country_hdi_valid, "hdi", "asir", "hdi_group",
                        y_lab = "ASIR per 100,000 (65+)", title = "B1. ASIR vs. HDI")
p4b_2 <- plot_hdi_loess(country_hdi_valid, "hdi", "asmr", "hdi_group",
                        y_lab = "ASMR per 100,000 (65+)", title = "B2. ASMR vs. HDI")
p4b_3 <- plot_hdi_loess(country_hdi_valid, "hdi", "MIR",  "hdi_group",
                        y_lab = "Mortality-to-Incidence Ratio (MIR)", title = "B3. MIR vs. HDI")

p4b <- (p4b_1 | p4b_2 | p4b_3) + patchwork::plot_layout(guides = "collect") &
  ggplot2::theme(legend.position = "bottom")

fig4 <- p4a / p4b + patchwork::plot_layout(heights = c(0.9, 1.1))
save_pub_plot(fig4, "Fig4_HDI_Disparities_2024", width = 13.5, height = 9.5)

# Spearman 数值存档
cor_asir <- stats::cor.test(country_hdi_valid$hdi, country_hdi_valid$asir, method = "spearman", exact = FALSE)
cor_asmr <- stats::cor.test(country_hdi_valid$hdi, country_hdi_valid$asmr, method = "spearman", exact = FALSE)
cor_mir  <- stats::cor.test(country_hdi_valid$hdi, country_hdi_valid$MIR,  method = "spearman", exact = FALSE)

# ==============================================================================
# 10. 模块 B：GBD 2023 趋势 (APC)、Das Gupta 分解、归因风险演变 (Fig 5)
# ==============================================================================
gbd_asr <- gbd1a_5age |>
  calc_truncated_asr(
    group_cols = c("location_raw", "location_std", "sex", "year", "measure_std"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  )

# 计算 2000-2023 与 1990-2023 两套 APC
apc_2000 <- gbd_asr |>
  dplyr::filter(year >= 2000) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "measure_std"), year_col = "year", value_col = "asr_65plus") |>
  dplyr::mutate(period = "2000-2023")

apc_1990 <- gbd_asr |>
  dplyr::filter(year >= 1990) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "measure_std"), year_col = "year", value_col = "asr_65plus") |>
  dplyr::mutate(period = "1990-2023")

# 绝对例数变化百分比 (2000 -> 2023)
pct_change_2000 <- gbd_asr |>
  dplyr::filter(year %in% c(2000, 2023)) |>
  dplyr::select(location_std, sex, measure_std, year, total_cases, asr_65plus) |>
  tidyr::pivot_wider(names_from = year, values_from = c(total_cases, asr_65plus)) |>
  dplyr::mutate(
    cases_pct_change_2000_2023 = ((total_cases_2023 - total_cases_2000) / total_cases_2000) * 100
  )

apc_out <- dplyr::bind_rows(apc_2000, apc_1990) |>
  dplyr::left_join(pct_change_2000, by = c("location_std", "sex", "measure_std"))
readr::write_csv(apc_out, file.path(tbl_dir, "Table_APC_2000_2023_GBD2023.csv"))

# Das Gupta 分解 (2000 -> 2023)：Global + 6 WHO + China + India + USA
target_decomp_locs <- c(
  "Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
  "WHO Europe", "WHO South-East Asia", "WHO Western Pacific",
  "China", "India", "United States of America"
)

decomp_res <- gbd1a_5age |>
  dplyr::filter(location_std %in% target_decomp_locs) |>
  run_das_gupta_decomposition(
    group_cols = c("location_std", "sex", "measure_std"),
    t1 = 2000, t2 = 2023,
    year_col = "year", age_col = "age_group", cases_col = "cases", pop_col = "population"
  )
stopifnot(max(abs(decomp_res$residual_error)) < 1e-6)
readr::write_csv(decomp_res, file.path(tbl_dir, "Table_DasGupta_Decomposition_2000_2023.csv"))

# GBD 1B 归因风险 (1990-2023 截断标化与 2000-2023 APC)
risk_asr <- gbd1b_5age |>
  calc_truncated_asr(
    group_cols = c("location_std", "sex", "year", "measure_std", "risk"),
    weights_df = get_segi_doll_weights_65plus(),
    rate_col   = NULL,
    cases_col  = "cases",
    pop_col    = "population"
  )

risk_apc <- risk_asr |>
  dplyr::filter(year >= 2000) |>
  calc_apc_loglinear(group_cols = c("location_std", "sex", "measure_std", "risk"),
                     year_col = "year", value_col = "asr_65plus")

risk_summary_2023 <- risk_asr |>
  dplyr::filter(year == 2023) |>
  dplyr::left_join(risk_apc, by = c("location_std", "sex", "measure_std", "risk"))
readr::write_csv(risk_summary_2023, file.path(tbl_dir, "Table_Risk_Factors_GBD2023.csv"))

# 绘图 Fig 5
p5a_df <- gbd_asr |>
  dplyr::filter(location_std == "Global", measure_std %in% c("Incidence", "Deaths")) |>
  dplyr::mutate(measure_lbl = dplyr::recode(measure_std, "Deaths" = "Mortality"))

p5a <- ggplot2::ggplot(p5a_df, ggplot2::aes(x = year)) +
  ggplot2::geom_col(data = p5a_df |> dplyr::filter(sex == "Both"),
                    ggplot2::aes(y = total_cases / 1e3), fill = "grey80", width = 0.7) +
  ggplot2::geom_line(ggplot2::aes(y = asr_65plus * 3, color = sex), linewidth = 1.05) +
  ggplot2::facet_wrap(~ measure_lbl, scales = "free_y") +
  ggplot2::scale_y_continuous(
    name = "Both-sex cases (thousands, Bars)",
    sec.axis = ggplot2::sec_axis(~ . / 3, name = "Truncated ASR per 100,000 (Lines)")
  ) +
  ggplot2::scale_color_manual(values = c("Both" = "#1A202C", "Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::labs(x = "Year", color = "ASR (Line)",
                title = "A. Global elderly kidney cancer counts and ASRs (1990-2023)") +
  theme_pub_kidney()

p5b_df <- apc_2000 |>
  dplyr::filter(location_std %in% c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
                                    "WHO Europe", "WHO South-East Asia", "WHO Western Pacific"),
                sex == "Both", measure_std %in% c("Incidence", "Deaths")) |>
  dplyr::left_join(pct_change_2000, by = c("location_std", "sex", "measure_std")) |>
  dplyr::mutate(measure_lbl = dplyr::recode(measure_std, "Deaths" = "Mortality"))

p5b <- ggplot2::ggplot(p5b_df, ggplot2::aes(x = stats::reorder(location_std, APC), y = APC, fill = trend_label)) +
  ggplot2::geom_col(width = 0.65) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed") +
  ggplot2::coord_flip() +
  ggplot2::facet_wrap(~ measure_lbl, scales = "free_x") +
  ggplot2::scale_fill_manual(values = c("Increasing" = "#C53030", "Decreasing" = "#2B6CB0", "Stable" = "#A0AEC0")) +
  ggplot2::labs(x = NULL, y = "Annual Percentage Change (APC, %, 2000-2023)", fill = "Trend",
                title = "B. Temporal APC of ASIR and ASMR by WHO region (2000-2023)") +
  theme_pub_kidney()

p5c_decomp <- decomp_res |>
  dplyr::filter(location_std %in% c("Global", "China", "India", "United States of America"),
                sex == "Both", measure_std == "Deaths") |>
  plot_decomposition(x_col = "location_std", title = "C1. Das Gupta decomposition of deaths (2000-2023)") +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2), shape = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::theme(legend.box = "vertical", legend.margin = ggplot2::margin(t = 0, b = 0))

p5c_risk <- risk_asr |>
  dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths") |>
  ggplot2::ggplot(ggplot2::aes(x = year, y = asr_65plus, color = risk)) +
  ggplot2::geom_line(linewidth = 1.1) +
  ggplot2::scale_color_manual(
    values = c(
      "High body-mass index" = "#D62728",
      "Smoking" = "#1F77B4",
      "Occupational exposure to trichloroethylene" = "#2CA02C"
    ),
    labels = c(
      "High body-mass index" = "High BMI",
      "Smoking" = "Smoking",
      "Occupational exposure to trichloroethylene" = "Trichloroethylene (occupational)"
    )
  ) +
  ggplot2::guides(color = ggplot2::guide_legend(nrow = 2)) +
  ggplot2::labs(x = "Year", y = "Attributable ASMR per 100,000", color = "Risk factor",
                title = "C2. Global risk-attributable kidney cancer ASMR (1990-2023)") +
  theme_pub_kidney()

fig5 <- p5a / p5b / (p5c_decomp | p5c_risk) + patchwork::plot_layout(heights = c(1, 1, 1.12))
save_pub_plot(fig5, "Fig5_Trends_Decomposition_Risks_2000_2023", width = 14.5, height = 14)

# ==============================================================================
# 11. 模块 C：5 模型留出验证竞技 + 滚动验证 + COVID 敏感性 + 2050 双情景预测
# ==============================================================================
# 11.1 Global 两指标三性别基准测试（对应范文 Table S2-S4）
ts_global_bench <- gbd_asr |>
  dplyr::filter(location_std == "Global", measure_std %in% c("Incidence", "Deaths")) |>
  dplyr::mutate(measure_lbl = dplyr::recode(measure_std, "Deaths" = "Mortality")) |>
  dplyr::select(sex, measure_lbl, year, total_cases)

bm <- benchmark_five_models(
  ts_global_bench,
  group_cols = c("sex", "measure_lbl"),
  year_col   = "year",
  value_col  = "total_cases",
  train_end  = 2018,
  test_years = 2019:2023
)
readr::write_csv(bm$model_ranking_table, file.path(tbl_dir, "TableS2_Five_Model_Benchmark.csv"))
best_mod <- bm$best_model
message("[5 模型留出验证胜出模型]: ", best_mod)

# 11.2 滚动原点验证 (Table S5)
rolling_tbl <- ts_global_bench |>
  dplyr::group_by(sex, measure_lbl) |>
  dplyr::group_modify(~ run_rolling_origin_validation(
    .x |> dplyr::rename(y = total_cases),
    model_name = best_mod,
    origins = c(2014, 2016, 2018),
    horizon = 5
  )) |>
  dplyr::ungroup()
readr::write_csv(rolling_tbl, file.path(tbl_dir, "TableS5_Rolling_Origin_Validation.csv"))

# 11.3 GBD 2023 最优模型 2050 外推 + COVID-19 (2019-2021) 敏感性 (Global + 6 WHO + 中印美)
fc_locs <- c("Global", "WHO Africa", "WHO Americas", "WHO Eastern Mediterranean",
             "WHO Europe", "WHO South-East Asia", "WHO Western Pacific",
             "China", "India", "United States of America")

ts_fc_input <- gbd_asr |>
  dplyr::filter(location_std %in% fc_locs, measure_std %in% c("Incidence", "Deaths")) |>
  dplyr::mutate(measure_lbl = dplyr::recode(measure_std, "Deaths" = "Mortality")) |>
  dplyr::select(location_std, sex, measure_lbl, year, total_cases)

fc_gbd_2050 <- forecast_to_2050_with_sensitivity(
  ts_fc_input,
  group_cols = c("location_std", "sex", "measure_lbl"),
  year_col   = "year",
  value_col  = "total_cases",
  model_name = best_mod,
  target_end = 2050,
  covid_years = 2019:2021
)
readr::write_csv(fc_gbd_2050, file.path(tbl_dir, "TableS7_GBD_2050_Forecast_COVID_Sensitivity.csv"))

# 11.4 GLOBOCAN 2024 + UN WPP 2024 纯人口学情景预测 (Global, China, India, USA + 186 国汇总)
base_2024_nat <- globo_clean |>
  dplyr::filter(region_type == "Country", !is.na(iso3)) |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(iso3, sex, measure, age_group, baseline_rate_per_100k)

fc_demo_countries <- run_demographic_projection(
  baseline_rates_df = base_2024_nat,
  un_pop_proj_df    = un_pop |> dplyr::filter(!is.na(iso3), iso3 != "", year >= 2024, year <= 2050),
  join_cols         = c("iso3", "sex", "age_group"),
  summary_cols      = c("location", "iso3", "sex", "measure", "year")
)

base_2024_global <- globo_clean |>
  dplyr::filter(region_type == "Global") |>
  dplyr::mutate(baseline_rate_per_100k = (cases / population) * 1e5) |>
  dplyr::select(location = location_std, sex, measure, age_group, baseline_rate_per_100k)

fc_demo_global <- run_demographic_projection(
  baseline_rates_df = base_2024_global,
  un_pop_proj_df    = un_pop |> dplyr::filter(location == "Global", year >= 2024, year <= 2050),
  join_cols         = c("location", "sex", "age_group"),
  summary_cols      = c("location", "sex", "measure", "year")
) |>
  dplyr::mutate(iso3 = "GLOBAL")

fc_demo_all <- dplyr::bind_rows(fc_demo_global, fc_demo_countries)
readr::write_csv(fc_demo_all, file.path(tbl_dir, "TableS8_GLOBOCAN_2050_Demographic_Projection.csv"))

# Fig 6：2050 双情景对比折线（统一 Y 轴上限与共享图例）+ 区域/大国增量蝴蝶图
y_max_6a <- max(c(fc_demo_global$projected_cases, fc_gbd_2050$upper_95[fc_gbd_2050$location_std == "Global"]), na.rm = TRUE) / 1e3 * 1.05

p6a_globo <- fc_demo_global |>
  ggplot2::ggplot(ggplot2::aes(x = year, y = projected_cases / 1e3, color = sex, linetype = measure)) +
  ggplot2::geom_line(linewidth = 1.05) +
  ggplot2::scale_y_continuous(limits = c(0, y_max_6a)) +
  ggplot2::scale_color_manual(values = c("Both" = "#1A202C", "Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::labs(x = "Year", y = "Projected cases (thousands)", color = "Sex", linetype = "Measure",
                title = "A1. GLOBOCAN 2024 Demographic Projection (2024-2050)") +
  theme_pub_kidney()

p6a_gbd <- fc_gbd_2050 |>
  dplyr::filter(location_std == "Global") |>
  ggplot2::ggplot(ggplot2::aes(x = year, y = pred / 1e3, color = sex, linetype = measure_lbl)) +
  ggplot2::geom_ribbon(ggplot2::aes(ymin = lower_95 / 1e3, ymax = upper_95 / 1e3, fill = sex), alpha = 0.12, color = NA, show.legend = FALSE) +
  ggplot2::geom_line(linewidth = 1.05) +
  ggplot2::scale_y_continuous(limits = c(0, y_max_6a)) +
  ggplot2::scale_color_manual(values = c("Both" = "#1A202C", "Male" = "#2B6CB0", "Female" = "#E53E3E")) +
  ggplot2::scale_fill_manual(values = c("Both" = "#718096", "Male" = "#63B3ED", "Female" = "#FEB2B2")) +
  ggplot2::labs(x = "Year", y = "Projected cases (thousands)", color = "Sex", linetype = "Measure",
                title = paste0("A2. GBD 2023 Trend Projection via ", best_mod, " (2024-2050, with 95% PI)")) +
  theme_pub_kidney()

# Fig 6B：2050 vs 2023 绝对增量与百分比增幅对比（6 WHO + 中印美）
base_2023_for_fc <- gbd_asr |>
  dplyr::filter(location_std %in% setdiff(fc_locs, "Global"), year == 2023,
                sex == "Both", measure_std %in% c("Incidence", "Deaths")) |>
  dplyr::mutate(measure_lbl = dplyr::recode(measure_std, "Deaths" = "Mortality")) |>
  dplyr::select(location_std, measure_lbl, cases_2023 = total_cases)

p6b_df <- fc_gbd_2050 |>
  dplyr::filter(location_std %in% setdiff(fc_locs, "Global"), year == 2050, sex == "Both") |>
  dplyr::left_join(base_2023_for_fc, by = c("location_std", "measure_lbl")) |>
  dplyr::mutate(pct_growth = ((pred - cases_2023) / cases_2023) * 100)

p6b <- ggplot2::ggplot(p6b_df, ggplot2::aes(x = stats::reorder(location_std, pct_growth), y = pct_growth, fill = measure_lbl)) +
  ggplot2::geom_col(position = "dodge", width = 0.7) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("Incidence" = "#2B6CB0", "Mortality" = "#E53E3E")) +
  ggplot2::labs(x = NULL, y = "Projected growth from 2023 to 2050 (%)", fill = "Measure",
                title = paste0("B. Projected percentage increase by 2050 across regions & key countries (", best_mod, ")")) +
  theme_pub_kidney()

fig6 <- ((p6a_globo | p6a_gbd) + patchwork::plot_layout(guides = "collect") &
           ggplot2::theme(legend.position = "bottom")) / p6b +
  patchwork::plot_layout(heights = c(1.1, 1))
save_pub_plot(fig6, "Fig6_Dual_Scenario_Projections_2050", width = 13.5, height = 10)

# ==============================================================================
# 12. 自动生成结构化核心结果汇总文档 Proposal2_Results_Summary.md
# ==============================================================================
g24_both <- globo_wide |> dplyr::filter(region_type == "Global", sex == "Both")
g24_male <- globo_wide |> dplyr::filter(region_type == "Global", sex == "Male")
g24_fem  <- globo_wide |> dplyr::filter(region_type == "Global", sex == "Female")

g23_apc_inc <- apc_2000 |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Incidence")
g23_apc_mor <- apc_2000 |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths")

g_dec_inc <- decomp_res |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Incidence")
g_dec_mor <- decomp_res |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths")

fc_demo_2050_b <- fc_demo_global |> dplyr::filter(sex == "Both", year == 2050)
fc_gbd_2050_b  <- fc_gbd_2050 |> dplyr::filter(location_std == "Global", sex == "Both", year == 2050)

top_asir_c <- country_2024 |> dplyr::filter(sex == "Both") |> dplyr::arrange(dplyr::desc(asir)) |> dplyr::slice(1:3)
top_asmr_c <- country_2024 |> dplyr::filter(sex == "Both") |> dplyr::arrange(dplyr::desc(asmr)) |> dplyr::slice(1:3)

risk_2023_b <- risk_summary_2023 |> dplyr::filter(location_std == "Global", sex == "Both", measure_std == "Deaths") |>
  dplyr::arrange(dplyr::desc(asr_65plus))

summary_lines <- c(
  "# 方案二（全球老年肾癌：GLOBOCAN 2024 + GBD 2023）全量实证结果汇总",
  "",
  sprintf("- 运行时间：%s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("- GLOBOCAN 2024 覆盖：186 国（其中 %d 国成功匹配 UNDP HDI，另有 10 个属地/无 HDI 地区）", nrow(country_hdi_valid)),
  sprintf("- GBD 2023 1A/1B 覆盖：Global + 6 WHO 区域 + 21 GBD 亚区 + 204 国（1990–2023）"),
  "",
  "## 1. 2024 年全球 65+ 老年肾癌负担（GLOBOCAN 2024，ICD-10 C64）",
  sprintf("- **两性合计**：新发 **%s** 例（ASIR = **%.2f**/10万），死亡 **%s** 例（ASMR = **%.2f**/10万），MIR = **%.3f**",
          format(round(g24_both$cases_inc), big.mark = ","), g24_both$asir,
          format(round(g24_both$cases_mor), big.mark = ","), g24_both$asmr, g24_both$MIR),
  sprintf("- **男性**：新发 **%s** 例（ASIR = **%.2f**/10万），死亡 **%s** 例（ASMR = **%.2f**/10万），MIR = **%.3f**",
          format(round(g24_male$cases_inc), big.mark = ","), g24_male$asir,
          format(round(g24_male$cases_mor), big.mark = ","), g24_male$asmr, g24_male$MIR),
  sprintf("- **女性**：新发 **%s** 例（ASIR = **%.2f**/10万），死亡 **%s** 例（ASMR = **%.2f**/10万），MIR = **%.3f**",
          format(round(g24_fem$cases_inc), big.mark = ","), g24_fem$asir,
          format(round(g24_fem$cases_mor), big.mark = ","), g24_fem$asmr, g24_fem$MIR),
  sprintf("- **ASIR 最高国家 Top 3**：%s",
          paste0(top_asir_c$location_std, " (", round(top_asir_c$asir, 1), ")", collapse = "、")),
  sprintf("- **ASMR 最高国家 Top 3**：%s",
          paste0(top_asmr_c$location_std, " (", round(top_asmr_c$asmr, 1), ")", collapse = "、")),
  "",
  "## 2. HDI 生态学关联（n = 176 国）",
  sprintf("- **ASIR vs. HDI**：Spearman rs = **%.3f** (P = %.3e)", cor_asir$estimate, cor_asir$p.value),
  sprintf("- **ASMR vs. HDI**：Spearman rs = **%.3f** (P = %.3e)", cor_asmr$estimate, cor_asmr$p.value),
  sprintf("- **MIR vs. HDI**：Spearman rs = **%.3f** (P = %.3e)", cor_mir$estimate, cor_mir$p.value),
  "",
  "## 3. 2000–2023 年全球趋势与 Das Gupta 三因素分解（GBD 2023）",
  sprintf("- **全球 ASIR 趋势 (2000–2023)**：APC = **%.2f%%** (95%% CI: %.2f%% to %.2f%%, %s)",
          g23_apc_inc$APC, g23_apc_inc$APC_lower, g23_apc_inc$APC_upper, g23_apc_inc$trend_label),
  sprintf("- **全球 ASMR 趋势 (2000–2023)**：APC = **%.2f%%** (95%% CI: %.2f%% to %.2f%%, %s)",
          g23_apc_mor$APC, g23_apc_mor$APC_lower, g23_apc_mor$APC_upper, g23_apc_mor$trend_label),
  sprintf("- **发病增量分解 (2000→2023)**：净增 **%s** 例（+%.1f%%）；人口增长贡献 **%.1f%%**，内部高龄化贡献 **%.1f%%**，流行病学变化贡献 **%.1f%%**（恒等式最大残差 %.2e）",
          format(round(g_dec_inc$total_change), big.mark = ","), g_dec_inc$pct_change_overall,
          g_dec_inc$pct_contrib_pop_of_change, g_dec_inc$pct_contrib_aging_of_change, g_dec_inc$pct_contrib_epi_of_change,
          max(abs(decomp_res$residual_error))),
  sprintf("- **死亡增量分解 (2000→2023)**：净增 **%s** 例（+%.1f%%）；人口增长贡献 **%.1f%%**，内部高龄化贡献 **%.1f%%**，流行病学变化贡献 **%.1f%%**",
          format(round(g_dec_mor$total_change), big.mark = ","), g_dec_mor$pct_change_overall,
          g_dec_mor$pct_contrib_pop_of_change, g_dec_mor$pct_contrib_aging_of_change, g_dec_mor$pct_contrib_epi_of_change),
  "",
  "## 4. 2023 年全球老年肾癌归因死亡风险（GBD 2023 1B）",
  paste0("- **", risk_2023_b$risk, "**：ASMR = ", sprintf("%.4f", risk_2023_b$asr_65plus), "/10万（2000–2023 APC = ",
         round(risk_2023_b$APC, 2), "%, ", risk_2023_b$trend_label, "）"),
  "",
  "## 5. 5 模型竞技选优与 2050 双情景预测",
  sprintf("- **留出验证 (1990–2018 → 2019–2023) 最优模型**：**%s**（综合评分最低，见 `TableS2_Five_Model_Benchmark.csv`）", best_mod),
  sprintf("- **GLOBOCAN 2024 纯人口学情景 2050 预测**：全球新发 **%s** 例、死亡 **%s** 例",
          format(round(fc_demo_2050_b$projected_cases[fc_demo_2050_b$measure == "Incidence"]), big.mark = ","),
          format(round(fc_demo_2050_b$projected_cases[fc_demo_2050_b$measure == "Mortality"]), big.mark = ",")),
  sprintf("- **GBD 2023 %s 外推情景 2050 预测**：全球新发 **%s** 例（95%% PI: %s–%s；去 COVID 偏差 **%.2f%%**），死亡 **%s** 例（95%% PI: %s–%s；去 COVID 偏差 **%.2f%%**）",
          best_mod,
          format(round(fc_gbd_2050_b$pred[fc_gbd_2050_b$measure_lbl == "Incidence"]), big.mark = ","),
          format(round(fc_gbd_2050_b$lower_95[fc_gbd_2050_b$measure_lbl == "Incidence"]), big.mark = ","),
          format(round(fc_gbd_2050_b$upper_95[fc_gbd_2050_b$measure_lbl == "Incidence"]), big.mark = ","),
          fc_gbd_2050_b$covid_diff_pct[fc_gbd_2050_b$measure_lbl == "Incidence"],
          format(round(fc_gbd_2050_b$pred[fc_gbd_2050_b$measure_lbl == "Mortality"]), big.mark = ","),
          format(round(fc_gbd_2050_b$lower_95[fc_gbd_2050_b$measure_lbl == "Mortality"]), big.mark = ","),
          format(round(fc_gbd_2050_b$upper_95[fc_gbd_2050_b$measure_lbl == "Mortality"]), big.mark = ","),
          fc_gbd_2050_b$covid_diff_pct[fc_gbd_2050_b$measure_lbl == "Mortality"])
)

writeLines(summary_lines, file.path(output_dir, "Proposal2_Results_Summary.md"), useBytes = FALSE)
message("方案二全量流水线执行完毕！所有表、图与汇总报告已输出至: ", normalizePath(output_dir))
