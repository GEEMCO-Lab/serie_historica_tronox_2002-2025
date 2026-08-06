# ==============================================================================
# Granulometry analyses, TRONOX monitoring series (2002-2025)
# Author: Eduardo HC Galvao - eduardohcgalvao@gmail.com
# ==============================================================================

source("scripts/00_setup.R")
load_analysis_packages(c(
  "tidyverse", "janitor", "writexl", "readxl", "scales", "patchwork",
  "vegan"
))
options(
  tronox.output_prefix = "tronox_granulometry",
  tronox.capitalise_table_names = FALSE
)

file_granulometry <- detect_file("data/granulometria_tronox_2002_a_2025")

SEDIMENT_ORDER <- c("Cascalho", "Areia", "Lama")
col_sediment <- c(
  "Cascalho" = "#a2a09b", "Areia" = "#dcbb7e", "Lama" = "#3c3c3b"
)
PLOT_WIDTH <- 20
# ==============================================================================
# SECTION 4: DATA IMPORT AND PREPARATION
# ==============================================================================

create_output_dirs(output_folder)

# Import and standardise column names
granulometry_raw <- janitor::clean_names(read_table(file_granulometry))

# Fixed columns (after clean_names)
FIXED_COLS_GRAN <- c("ano", "tipo_de_sedimento", "periodo")

# Detect station columns automatically (everything beyond the fixed columns)
stations_gran       <- setdiff(names(granulometry_raw), FIXED_COLS_GRAN)
stations_gran_upper <- toupper(stations_gran)

message("  Stations found in granulometry data: ",
        paste(stations_gran_upper, collapse = ", "))

# Normalise the period column
granulometry_raw$periodo <- normalise_period(granulometry_raw$periodo)

# Standardise sediment type to Title Case and apply ordered factor
granulometry_raw$tipo_de_sedimento <- trimws(granulometry_raw$tipo_de_sedimento)
granulometry_raw$tipo_de_sedimento <- paste0(
  toupper(substr(granulometry_raw$tipo_de_sedimento, 1, 1)),
  tolower(substr(granulometry_raw$tipo_de_sedimento, 2,
                 nchar(granulometry_raw$tipo_de_sedimento)))
)
granulometry_raw$tipo_de_sedimento <- factor(
  granulometry_raw$tipo_de_sedimento,
  levels = SEDIMENT_ORDER
)


# ==============================================================================
# SECTION 5: RESHAPE TO LONG FORMAT AND SPLIT BY STATION SET
# ==============================================================================

granulometry_long <- granulometry_raw %>%
  pivot_longer(
    cols      = all_of(stations_gran),
    names_to  = "station",
    values_to = "pct"
  ) %>%
  mutate(
    station = toupper(station),
    ano     = as.integer(ano),
    pct     = suppressWarnings(as.numeric(pct))
  ) %>%
  filter(!is.na(pct))

# --- 5.1  CURRENT stations ---------------------------------------------------
gran_current <- granulometry_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  mutate(
    station       = factor(station,
                           levels = intersect(STATION_ORDER, CURRENT_STATIONS)),
    periodo_label = factor(period_label(periodo),
                           levels = c("Ver\u00e3o", "Inverno"))
  )

# --- 5.2  OLD stations (only present if the data contains A6, G5 or L5) -----
gran_old <- granulometry_long %>%
  filter(station %in% OLD_STATIONS) %>%
  mutate(
    station       = factor(station,
                           levels = intersect(STATION_ORDER, OLD_STATIONS)),
    periodo_label = factor(period_label(periodo),
                           levels = c("Ver\u00e3o", "Inverno"))
  )

message("  Current stations with data: ",
        paste(levels(gran_current$station), collapse = ", "))

if (nrow(gran_old) == 0) {
  message("  Note: Old stations (A6, G5, L5) are absent from the granulometry",
          " data — their panels will be skipped.")
} else {
  message("  Old stations with data: ",
          paste(levels(droplevels(gran_old$station)), collapse = ", "))
}


# ==============================================================================
# SECTION 6: PLOT FACTORY — shared parameters
# ==============================================================================

# X-axis break / label helper for the stacked bar plots.
# Only labels years that are multiples of 5; shows tick marks for all years.
.bar_x_scale <- function(long_df) {
  yrs        <- sort(unique(long_df$ano))
  brk_pos    <- yrs                          # one break per year (summer pos)
  brk_labels <- ifelse(yrs %% 5 == 0, as.character(yrs), "")
  scale_x_continuous(breaks = brk_pos, labels = brk_labels, minor_breaks = NULL)
}


# ==============================================================================
# SECTION 7: CURRENT STATIONS — 3 rows × 4 columns
# ==============================================================================

# ---------------------------------------------------------------------------
# 7.2  Boxplot panel
#      Sediment fraction (%) by fraction type, coloured / grouped by season.
#      Each facet = one sampling station (3 × 4 grid).
# ---------------------------------------------------------------------------

p_box_current <- ggplot(
  gran_current,
  aes(x = tipo_de_sedimento, y = pct, fill = periodo_label)
) +
  geom_boxplot(
    position      = position_dodge(width = 0.75),
    outlier.shape = NA,
    linewidth     = 0.4,
    alpha         = 0.75,
    width         = 0.55
  ) +
  geom_jitter(
    aes(fill = periodo_label),
    position    = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.18),
    shape       = 21,
    size        = 1.6,
    colour      = "black",
    stroke      = 0.25,
    alpha       = 0.55,
    show.legend = FALSE
  ) +
  scale_fill_manual(
    values = c("Ver\u00e3o" = col_summer, "Inverno" = col_winter),
    name   = "Per\u00edodo"
  ) +
  scale_y_continuous(
    limits = c(0, 100),
    breaks = seq(0, 100, 25),
    labels = function(y) paste0(y, "%"),
    expand = expansion(mult = c(0, 0.04))
  ) +
  facet_wrap(~ station, nrow = 3, ncol = 4) +
  labs(
    title = "Frações granulométricas por estação de coleta e período (2002–2025)",
    x     = "Fra\u00e7\u00e3o sedimentar",
    y     = "Porcentagem (%)"
  ) +
  theme_report() +
  guides(fill = guide_legend(title.position = "top", nrow = 1))

save_plot(
  p_box_current,
  build_filename("boxplot_per_station_current_stations")
)

# ---------------------------------------------------------------------------
# 7.3  Stacked bar time-series panel
#      Temporal composition per station, seasons interleaved on the x-axis:
#        Verão  → x = ano          (e.g. 2005.0)
#        Inverno → x = ano + 0.5   (e.g. 2005.5)
#      Y = % sediment fraction, stacked to ~100 %.
#      Fill = sediment type.
#      Each facet = one sampling station (3 × 4 grid).
#      X-axis labels every 5 years to avoid crowding.
# ---------------------------------------------------------------------------

gran_current_bar <- gran_current %>%
  mutate(x_pos = ifelse(periodo == "summer", ano, ano + 0.5))

p_bar_current <- ggplot(
  gran_current_bar,
  aes(x = x_pos, y = pct, fill = tipo_de_sedimento)
) +
  geom_col(
    position  = position_stack(),
    width     = 0.42,
    colour    = NA,          # no bar border; cleaner at small facet size
    linewidth = 0
  ) +
  geom_hline(
    yintercept = 100,
    linetype   = "dashed",
    colour     = "grey55",
    linewidth  = 0.35
  ) +
  scale_fill_manual(
    values = col_sediment,
    name   = "Fra\u00e7\u00e3o sedimentar"
  ) +
  # X axis: breaks at every integer year (summer position), labels every 5 yrs
  scale_x_continuous(
    breaks = sort(unique(gran_current_bar$ano[gran_current_bar$periodo == "summer"])),
    labels = function(x) ifelse(x %% 5 == 0, as.character(x), ""),
    minor_breaks = NULL,
    expand = expansion(add = 0.5)
  ) +
  scale_y_continuous(
    limits = c(0, 107),
    breaks = seq(0, 100, 25),
    labels = function(y) paste0(y, "%"),
    expand = expansion(mult = c(0, 0))
  ) +
  facet_wrap(~ station, nrow = 3, ncol = 4) +
  labs(
    title = "Composição granulométrica por estação de coleta ao longo do tempo (2002\u20132025)",
    x = "Ano",
    y = "Porcentagem (%)"
  ) +
  theme_report() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10)
  ) +
  guides(fill = guide_legend(title.position = "top", nrow = 1))

save_plot(
  p_bar_current,
  build_filename("stackedbar_per_station_current_stations")
)


# ==============================================================================
# SECTION 8: OLD STATIONS PANELS (generated only when data are present)
# ==============================================================================

if (nrow(gran_old) > 0) {

  n_old_sta  <- n_distinct(gran_old$station)
  nrow_old   <- ceiling(n_old_sta / 3)   # ≤ 3 old stations -> 1 row

  # --- 8.2  Boxplot ----------------------------------------------------------
  p_box_old <- ggplot(
    gran_old,
    aes(x = tipo_de_sedimento, y = pct, fill = periodo_label)
  ) +
    geom_boxplot(
      position      = position_dodge(width = 0.75),
      outlier.shape = NA,
      linewidth     = 0.4,
      alpha         = 0.75,
      width         = 0.55
    ) +
    geom_jitter(
      aes(fill = periodo_label),
      position    = position_jitterdodge(dodge.width = 0.75, jitter.width = 0.18),
      shape       = 21,
      size        = 1.6,
      colour      = "black",
      stroke      = 0.25,
      alpha       = 0.55,
      show.legend = FALSE
    ) +
    scale_fill_manual(
      values = c("Ver\u00e3o" = col_summer, "Inverno" = col_winter),
      name   = "Per\u00edodo"
    ) +
    scale_y_continuous(
      limits = c(0, 100),
      breaks = seq(0, 100, 25),
      labels = function(y) paste0(y, "%"),
      expand = expansion(mult = c(0, 0.04))
    ) +
    facet_wrap(~ station, nrow = nrow_old) +
    labs(
      title = "Boxplot das frações granulométricas — estações antigas (2002–2025)",
      x     = "Fra\u00e7\u00e3o sedimentar",
      y     = "Porcentagem (%)"
    ) +
    theme_report() +
    guides(fill = guide_legend(title.position = "top", nrow = 1))

  save_plot(p_box_old, build_filename("boxplot_per_station_old_stations"),
            height = max(6, nrow_old * 5))

  # --- 8.3  Stacked bar ------------------------------------------------------
  gran_old_bar <- gran_old %>%
    mutate(x_pos = ifelse(periodo == "summer", ano, ano + 0.5))

  p_bar_old <- ggplot(
    gran_old_bar,
    aes(x = x_pos, y = pct, fill = tipo_de_sedimento)
  ) +
    geom_col(
      position  = position_stack(),
      width     = 0.42,
      colour    = NA,
      linewidth = 0
    ) +
    geom_hline(yintercept = 100, linetype = "dashed",
               colour = "grey55", linewidth = 0.35) +
    scale_fill_manual(values = col_sediment, name = "Fra\u00e7\u00e3o sedimentar") +
    scale_x_continuous(
      breaks = sort(unique(gran_old_bar$ano[gran_old_bar$periodo == "summer"])),
      labels = function(x) ifelse(x %% 5 == 0, as.character(x), ""),
      minor_breaks = NULL,
      expand = expansion(add = 0.5)
    ) +
    scale_y_continuous(
      limits = c(0, 107),
      breaks = seq(0, 100, 25),
      labels = function(y) paste0(y, "%"),
      expand = expansion(mult = c(0, 0))
    ) +
    facet_wrap(~ station, nrow = nrow_old) +
    labs(
      title = "Composição granulométrica — estações antigas (2002–2025)",
      x     = "Ano",
      y     = "Porcentagem (%)"
    ) +
    theme_report() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10)) +
    guides(fill = guide_legend(title.position = "top", nrow = 1))

  save_plot(p_bar_old, build_filename("stackedbar_per_station_old_stations"),
            height = max(6, nrow_old * 5))

} else {
  message("  Old station plots skipped (A6, G5, L5 not present in data).")
}


# ==============================================================================
# SECTION 9: SUMMARY STATISTICS TABLE
# ==============================================================================

gran_summary <- gran_current %>%
  group_by(station, tipo_de_sedimento, periodo_label) %>%
  summarise(
    n      = n(),
    mean   = round(mean(pct, na.rm = TRUE), 1),
    sd     = round(sd(pct,   na.rm = TRUE), 1),
    median = round(median(pct, na.rm = TRUE), 1),
    q25    = round(quantile(pct, 0.25, na.rm = TRUE), 1),
    q75    = round(quantile(pct, 0.75, na.rm = TRUE), 1),
    min    = round(min(pct, na.rm = TRUE), 1),
    max    = round(max(pct, na.rm = TRUE), 1),
    .groups = "drop"
  ) %>%
  rename(
    Estacao         = station,
    Fracao          = tipo_de_sedimento,
    Periodo         = periodo_label,
    N               = n,
    Media           = mean,
    DP              = sd,
    Mediana         = median,
    Q1              = q25,
    Q3              = q75,
    Minimo          = min,
    Maximo          = max
  )

save_table(
  gran_summary,
  build_filename("summary_statistics", ext = "xlsx")
)

# ==============================================================================
# SECTION 10: STATISTICAL TESTS — SUMMER vs. WINTER PER STATION
# ==============================================================================
#
# Test choice rationale:
#   • With exactly 2 groups (summer / winter), the Wilcoxon rank-sum test 
#     (Mann–Whitney U) is the correct non-parametric 2-sample equivalent — applied per station ×
#     sediment fraction.  Multiple-testing correction: Benjamini–Hochberg FDR
#     across all station × fraction combinations.
#   • Because fractions are compositional (Cascalho + Areia + Lama ≈ 100 %),
#     testing each fraction independently ignores their co-dependence.
#     PERMANOVA (vegan::adonis2, Euclidean distance, 9 999 permutations) is
#     therefore used as the primary multivariate test, operating on the full
#     composition per station.
#     Note: Aitchison distance (CLR transform) would be more rigorous for
#     strictly compositional data but requires all fractions > 0.
#
# Outputs (results/tables/):
#   tronox_granulometry_wilcoxon_summer_vs_winter_current_stations.xlsx
#   tronox_granulometry_permanova_summer_vs_winter_current_stations.xlsx
# ==============================================================================

# --- 10.1  Wilcoxon rank-sum test per station × sediment fraction ------------

run_wilcoxon_by_fraction <- function(long_df) {
  long_df %>%
    filter(!is.na(pct), !is.na(periodo)) %>%
    group_by(station, tipo_de_sedimento) %>%
    group_modify(~ {
      x  <- .x$pct[.x$periodo == "summer"]
      y  <- .x$pct[.x$periodo == "winter"]
      ok <- length(x) >= 2 && length(y) >= 2
      wt <- if (ok) wilcox.test(x, y, exact = FALSE) else NULL
      tibble::tibble(
        N_Verao         = length(x),
        N_Inverno       = length(y),
        Mediana_Verao   = round(median(x, na.rm = TRUE), 1),
        Mediana_Inverno = round(median(y, na.rm = TRUE), 1),
        W               = if (ok) as.numeric(wt$statistic) else NA_real_,
        P_valor         = if (ok) wt$p.value               else NA_real_
      )
    }) %>%
    ungroup() %>%
    mutate(
      P_adj_BH      = p.adjust(P_valor, method = "BH"),
      Significancia = dplyr::case_when(
        P_adj_BH < 0.001 ~ "***",
        P_adj_BH < 0.01  ~ "**",
        P_adj_BH < 0.05  ~ "*",
        P_adj_BH < 0.10  ~ ".",
        TRUE             ~ "ns"
      )
    ) %>%
    rename(
      Estacao = station,
      Fracao  = tipo_de_sedimento
    )
}

wilcox_current <- run_wilcoxon_by_fraction(gran_current)

save_table(
  wilcox_current,
  build_filename("wilcoxon_summer_vs_winter_current_stations", ext = "xlsx")
)

message("\n  Wilcoxon results — current stations:")
print(as.data.frame(
  wilcox_current[, c("Estacao", "Fracao", "N_Verao", "N_Inverno",
                     "Mediana_Verao", "Mediana_Inverno",
                     "P_valor", "P_adj_BH", "Significancia")]
), row.names = FALSE)

# ==============================================================================
# SECTION 11: GLOBAL STATISTICAL TESTS — ALL CURRENT STATIONS POOLED
# ==============================================================================
#
# 11.1  Global Wilcoxon rank-sum test per sediment fraction
#       Pools all current stations. Tests whether summer and winter differ
#       in each fraction regardless of sampling station.
#       BH FDR correction across the three fraction comparisons.
#
# 11.2  Global PERMANOVA (vegan::adonis2)
#       Each row = one station × year × season observation.
#       Formula: comp_mat ~ station + periodo + ano  (by = "margin")
#       "by = margin" tests each factor's marginal effect after accounting
#       for all others, so:
#         • periodo  → global seasonal effect on composition,
#                      independent of station and year
#         • ano      → global temporal trend, independent of station
#                      and season
#         • station  → inter-station baseline differences (nuisance factor)
#       Euclidean distance, 9 999 permutations.
#
# Outputs (results/tables/):
#   tronox_granulometry_wilcoxon_global_summer_vs_winter.xlsx
#   tronox_granulometry_permanova_global_periodo_ano.xlsx
# ==============================================================================

# --- 11.1  Global Wilcoxon per sediment fraction (all stations pooled) -------

wilcox_global <- gran_current %>%
  filter(!is.na(pct), !is.na(periodo)) %>%
  group_by(tipo_de_sedimento) %>%
  group_modify(~ {
    x  <- .x$pct[.x$periodo == "summer"]
    y  <- .x$pct[.x$periodo == "winter"]
    ok <- length(x) >= 2 && length(y) >= 2
    wt <- if (ok) wilcox.test(x, y, exact = FALSE) else NULL
    tibble::tibble(
      N_Verao         = length(x),
      N_Inverno       = length(y),
      Mediana_Verao   = round(median(x, na.rm = TRUE), 1),
      Mediana_Inverno = round(median(y, na.rm = TRUE), 1),
      W               = if (ok) as.numeric(wt$statistic) else NA_real_,
      P_valor         = if (ok) wt$p.value               else NA_real_
    )
  }) %>%
  ungroup() %>%
  mutate(
    P_adj_BH      = p.adjust(P_valor, method = "BH"),
    Significancia = dplyr::case_when(
      P_adj_BH < 0.001 ~ "***",
      P_adj_BH < 0.01  ~ "**",
      P_adj_BH < 0.05  ~ "*",
      P_adj_BH < 0.10  ~ ".",
      TRUE             ~ "ns"
    )
  ) %>%
  rename(Fracao = tipo_de_sedimento)

save_table(
  wilcox_global,
  build_filename("wilcoxon_global_summer_vs_winter", ext = "xlsx")
)

message("\n  Global Wilcoxon results (all current stations pooled):")
print(as.data.frame(wilcox_global), row.names = FALSE)

# --- 11.2  Global PERMANOVA: station + periodo + ano (by = "margin") ---------

gran_wide_global <- gran_current %>%
  filter(!is.na(pct), !is.na(periodo)) %>%
  pivot_wider(
    id_cols     = c(station, ano, periodo),
    names_from  = tipo_de_sedimento,
    values_from = pct,
    values_fn   = mean    # average if > 1 replicate per station × year × season
  ) %>%
  drop_na()

frac_cols_global <- intersect(SEDIMENT_ORDER, names(gran_wide_global))
comp_mat_global  <- as.matrix(gran_wide_global[, frac_cols_global, drop = FALSE])

fit_global <- vegan::adonis2(
  comp_mat_global ~ station + periodo + ano,
  data         = gran_wide_global,
  permutations = 9999,
  method       = "euclidean",
  by           = "margin"
)

# Tidy the output table
permanova_global_df <- as.data.frame(fit_global) %>%
  tibble::rownames_to_column("Fator") %>%
  rename(
    GL      = Df,
    SQ      = SumOfSqs,
    R2      = R2,
    F_stat  = `F`,
    P_valor = `Pr(>F)`
  ) %>%
  mutate(
    R2            = round(R2, 4),
    F_stat        = round(F_stat, 3),
    Significancia = dplyr::case_when(
      is.na(P_valor)   ~ "-",
      P_valor < 0.001  ~ "***",
      P_valor < 0.01   ~ "**",
      P_valor < 0.05   ~ "*",
      P_valor < 0.10   ~ ".",
      TRUE             ~ "ns"
    ),
    Fator = dplyr::recode(Fator,
      "station" = "Estacao (fator de controle)",
      "periodo" = "Periodo (Verao vs. Inverno)",
      "ano"     = "Ano (tendencia temporal)"
    )
  )

save_table(
  permanova_global_df,
  build_filename("permanova_global_periodo_ano", ext = "xlsx")
)

message("\n  Global PERMANOVA results (station + periodo + ano, by = margin):")
print(permanova_global_df, row.names = FALSE)

message("\n  All statistical tests complete.")
