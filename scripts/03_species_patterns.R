# ==============================================================================
# Species-level patterns, TRONOX monitoring series (2002-2025)
# Author: Eduardo HC Galvao - eduardohcgalvao@gmail.com
# ==============================================================================

source("scripts/00_setup.R")
load_analysis_packages(c(
  "tidyverse", "janitor", "writexl", "readxl", "scales", "patchwork",
  "forcats"
))
options(
  tronox.output_prefix = "tronox_especies",
  tronox.capitalise_table_names = TRUE
)

file_zoo_qual <- detect_file("data/zoobentos_qualitativo_tronox_2002_a_2025")
file_zoo_quant <- detect_file("data/zoobentos_quantitativo_tronox_2002_a_2025")

RECENT_YEARS_WINDOW <- 10L
TOP_N <- 15L
# ==============================================================================
# SECTION 4: DATA IMPORT AND PREPARATION
# ==============================================================================

create_output_dirs(output_folder)

FIXED_COLS <- c("ano", "periodo", "grupo_taxonomico", "especie")

zoo_qual_raw  <- janitor::clean_names(read_table(file_zoo_qual))
zoo_quant_raw <- janitor::clean_names(read_table(file_zoo_quant))

stations_zoo_quant <- setdiff(names(zoo_quant_raw), FIXED_COLS)
stations_zoo_qual  <- setdiff(names(zoo_qual_raw),  FIXED_COLS)

# Normalise period
normalise_period_col <- function(df) {
  if ("periodo" %in% names(df)) df$periodo <- normalise_period(df$periodo)
  df
}
zoo_qual_raw  <- normalise_period_col(zoo_qual_raw)
zoo_quant_raw <- normalise_period_col(zoo_quant_raw)

# Standardise text fields
zoo_quant_raw$grupo_taxonomico <- title_case_simple(zoo_quant_raw$grupo_taxonomico)
zoo_quant_raw$especie          <- title_case_simple(zoo_quant_raw$especie)
zoo_qual_raw$grupo_taxonomico  <- title_case_simple(zoo_qual_raw$grupo_taxonomico)
zoo_qual_raw$especie           <- title_case_simple(zoo_qual_raw$especie)

# Convert station columns to correct types
zoo_quant_raw <- zoo_quant_raw %>%
  mutate(across(all_of(stations_zoo_quant),
                ~ replace_na(suppressWarnings(as.numeric(.x)), 0)))

zoo_qual_raw <- zoo_qual_raw %>%
  mutate(across(all_of(stations_zoo_qual), ~ {
    v <- suppressWarnings(as.numeric(.x))
    replace_na(as.integer(v > 0), 0L)
  }))

# Pivot to long format
zoo_quant_long <- zoo_quant_raw %>%
  pivot_longer(
    cols      = all_of(stations_zoo_quant),
    names_to  = "station",
    values_to = "abundance"
  ) %>%
  mutate(station = toupper(station)) %>%
  group_by(ano, periodo, grupo_taxonomico, especie, station) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(ano = as.integer(ano))

zoo_qual_long <- zoo_qual_raw %>%
  pivot_longer(
    cols      = all_of(stations_zoo_qual),
    names_to  = "station",
    values_to = "presence"
  ) %>%
  mutate(station = toupper(station)) %>%
  group_by(ano, periodo, grupo_taxonomico, especie, station) %>%
  summarise(presence = max(presence, na.rm = TRUE), .groups = "drop") %>%
  mutate(ano = as.integer(ano))

# Restrict to CURRENT_STATIONS for all analyses
zoo_quant_curr <- zoo_quant_long %>% filter(station %in% CURRENT_STATIONS)
zoo_qual_curr  <- zoo_qual_long  %>% filter(station %in% CURRENT_STATIONS)

# Derive key metadata
max_year     <- max(zoo_qual_curr$ano, na.rm = TRUE)
min_year     <- min(zoo_qual_curr$ano, na.rm = TRUE)
CUTOFF_YEAR  <- max_year - RECENT_YEARS_WINDOW + 1L
RECENT_YRS   <- seq(CUTOFF_YEAR, max_year)
HISTORIC_YRS <- seq(min_year, CUTOFF_YEAR - 1L)

# Total unique sampling events per period scope (used for frequency %)
n_events_both   <- zoo_qual_curr %>% distinct(ano, periodo, station) %>% nrow()
n_events_summer <- zoo_qual_curr %>% filter(periodo == "summer") %>%
  distinct(ano, periodo, station) %>% nrow()
n_events_winter <- zoo_qual_curr %>% filter(periodo == "winter") %>%
  distinct(ano, periodo, station) %>% nrow()

message("  Dataset year range : ", min_year, " to ", max_year)
message("  Historical window  : ", min_year, " to ", CUTOFF_YEAR - 1L)
message("  Recent window      : ", CUTOFF_YEAR, " to ", max_year)
message("  Total events (both): ", n_events_both,
        " | Summer: ", n_events_summer,
        " | Winter: ", n_events_winter)

# ==============================================================================
# SECTION 5: MOST ABUNDANT SPECIES
#
# Metric   : total summed abundance (zoo_quant) across CURRENT_STATIONS.
# Scopes   : "both" seasons pooled; "summer" (Verão); "winter" (Inverno).
# Outputs  :
#   Table  — all species ranked globally and within taxonomic group.
#   Plots  — horizontal bar chart, top TOP_N overall + faceted by group.
# ==============================================================================

# ---------------------------------------------------------------------------
# 5.1  Helper: build abundance ranking
# ---------------------------------------------------------------------------

.abundance_ranking <- function(df, period_filter = NULL) {
  if (!is.null(period_filter))
    df <- df %>% filter(periodo == period_filter)

  df %>%
    group_by(grupo_taxonomico, especie) %>%
    summarise(
      total_abundance  = sum(abundance, na.rm = TRUE),
      n_events_present = n_distinct(paste(ano, periodo, station)[abundance > 0]),
      .groups = "drop"
    ) %>%
    arrange(desc(total_abundance)) %>%
    mutate(rank_overall = row_number()) %>%
    group_by(grupo_taxonomico) %>%
    mutate(rank_within_group = row_number()) %>%
    ungroup()
}

abund_both   <- .abundance_ranking(zoo_quant_curr)           %>% mutate(season_scope = "both")
abund_summer <- .abundance_ranking(zoo_quant_curr, "summer") %>% mutate(season_scope = "summer")
abund_winter <- .abundance_ranking(zoo_quant_curr, "winter") %>% mutate(season_scope = "winter")

abundance_all <- bind_rows(abund_both, abund_summer, abund_winter) %>%
  select(season_scope, rank_overall, rank_within_group,
         grupo_taxonomico, especie, total_abundance, n_events_present)

save_table(
  abundance_all,
  build_filename("quanti_abundance_ranking_all_species", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 5.2  Plot helpers
# ---------------------------------------------------------------------------

.plot_top_abundance_overall <- function(df, title_text, top_n = TOP_N,
                                         fill_colour = "#0072B2") {
  df_plot <- df %>%
    slice_max(order_by = total_abundance, n = top_n, with_ties = FALSE) %>%
    mutate(especie = fct_reorder(especie, total_abundance))

  ggplot(df_plot, aes(x = total_abundance, y = especie)) +
    geom_col(fill = fill_colour, width = 0.7) +
    geom_text(aes(label = scales::comma(total_abundance)),
              hjust = -0.1, size = 4.5, fontface = "bold") +
    scale_x_continuous(labels = scales::comma,
                       expand = expansion(mult = c(0, 0.20))) +
    labs(x     = "Abund\u00e2ncia total (ind.)",
         y     = "Esp\u00e9cie",
         title = title_text) +
    theme_report(axis_text_size = 14, axis_title_size = 15,
                 legend_tit_size = 14, legend_txt_size = 13,
                 strip_size = 14, title_size = 16) +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.text.y  = element_text(face = "italic")
    )
}

.plot_top_abundance_by_group <- function(df, title_text, top_n = TOP_N) {
  df_plot <- df %>%
    group_by(grupo_taxonomico) %>%
    slice_max(order_by = total_abundance, n = top_n, with_ties = FALSE) %>%
    ungroup()

  # Within-group ordering: build unique key and sort
  order_df <- df_plot %>%
    arrange(grupo_taxonomico, total_abundance) %>%
    mutate(sp_key = paste0(grupo_taxonomico, "___", especie),
           order_key = row_number())

  df_plot <- df_plot %>%
    mutate(sp_key = paste0(grupo_taxonomico, "___", especie)) %>%
    left_join(order_df %>% select(sp_key, order_key), by = "sp_key") %>%
    mutate(sp_ord = fct_reorder(sp_key, order_key))

  ggplot(df_plot,
         aes(x = total_abundance, y = sp_ord, fill = grupo_taxonomico)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = scales::comma(total_abundance)),
              hjust = -0.1, size = 3.5, fontface = "bold", colour = "black") +
    scale_x_continuous(labels = scales::comma,
                       expand = expansion(mult = c(0, 0.22))) +
    scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
    scale_fill_viridis_d(name = "Grupo taxon\u00f4mico",
                         option = "turbo", end = 0.90) +
    facet_wrap(~ grupo_taxonomico, scales = "free_y", ncol = 2) +
    labs(x     = "Abund\u00e2ncia total (ind.)",
         y     = "Esp\u00e9cie",
         title = title_text) +
    theme_report(axis_text_size = 11, axis_title_size = 12,
                 legend_tit_size = 12, legend_txt_size = 11,
                 strip_size = 12, title_size = 14) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.text.y     = element_text(face = "italic"),
      legend.position = "none"
    )
}

# ---------------------------------------------------------------------------
# 5.3  Generate abundance plots
# ---------------------------------------------------------------------------

.abund_scopes <- list(
  list(df = abund_both,   label = "Ver\u00e3o e Inverno",  tag = "both",   fill = "#0072B2"),
  list(df = abund_summer, label = "Ver\u00e3o",            tag = "summer", fill = col_summer),
  list(df = abund_winter, label = "Inverno",               tag = "winter", fill = col_winter)
)

for (sc in .abund_scopes) {
  # Overall top-N
  save_plot(
    .plot_top_abundance_overall(
      sc$df,
      paste0("Top ", TOP_N, " esp\u00e9cies mais abundantes \u2014 ", sc$label),
      fill_colour = sc$fill
    ),
    build_filename(paste0("top", TOP_N, "_abundance_overall_", sc$tag)),
    height = max(8, TOP_N * 0.55 + 3), width = 14
  )

  # By taxonomic group (faceted)
  n_grp   <- n_distinct(sc$df$grupo_taxonomico)
  spp_grp <- sc$df %>%
    group_by(grupo_taxonomico) %>%
    summarise(n = min(n(), TOP_N), .groups = "drop") %>%
    pull(n) %>% sum()
  fig_h <- max(10, spp_grp * 0.40 + n_grp * 1.5)

  save_plot(
    .plot_top_abundance_by_group(
      sc$df,
      paste0("Top ", TOP_N, " esp\u00e9cies mais abundantes por grupo \u2014 ", sc$label)
    ),
    build_filename(paste0("top", TOP_N, "_abundance_by_group_", sc$tag)),
    height = fig_h, width = 22
  )
}

# ==============================================================================
# SECTION 6: TOP 15 MOST FREQUENT SPECIES
#
# Metric   : number of unique sampling events (ano × periodo × station) in
#            which a species was detected (presence == 1), expressed as a
#            count and as a percentage of total events in each scope.
# Data     : zoo_qual_long (presence / absence).
# Scopes   : "both", "summer", "winter".
# Outputs  :
#   Table  — all species ranked globally and within taxonomic group.
#   Plots  — horizontal bar chart, top TOP_N overall + faceted by group.
# ==============================================================================

# ---------------------------------------------------------------------------
# 6.1  Helper: build frequency ranking
# ---------------------------------------------------------------------------

.frequency_ranking <- function(df, period_filter = NULL, n_total_events) {
  if (!is.null(period_filter))
    df <- df %>% filter(periodo == period_filter)

  df %>%
    filter(presence == 1L) %>%
    group_by(grupo_taxonomico, especie) %>%
    summarise(
      n_events = n_distinct(paste(ano, periodo, station)),
      .groups  = "drop"
    ) %>%
    mutate(frequency_pct = round(n_events / n_total_events * 100, 2)) %>%
    arrange(desc(n_events)) %>%
    mutate(rank_overall = row_number()) %>%
    group_by(grupo_taxonomico) %>%
    mutate(rank_within_group = row_number()) %>%
    ungroup()
}

freq_both   <- .frequency_ranking(zoo_qual_curr, NULL,     n_events_both)   %>% mutate(season_scope = "both")
freq_summer <- .frequency_ranking(zoo_qual_curr, "summer", n_events_summer) %>% mutate(season_scope = "summer")
freq_winter <- .frequency_ranking(zoo_qual_curr, "winter", n_events_winter) %>% mutate(season_scope = "winter")

frequency_all <- bind_rows(freq_both, freq_summer, freq_winter) %>%
  select(season_scope, rank_overall, rank_within_group,
         grupo_taxonomico, especie, n_events, frequency_pct)

save_table(
  frequency_all,
  build_filename("quali_frequency_ranking_all_species", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 6.2  Plot helpers
# ---------------------------------------------------------------------------

.plot_top_freq_overall <- function(df, title_text, top_n = TOP_N,
                                    fill_colour = "#009E73") {
  df_plot <- df %>%
    slice_max(order_by = n_events, n = top_n, with_ties = FALSE) %>%
    mutate(especie = fct_reorder(especie, n_events))

  ggplot(df_plot, aes(x = n_events, y = especie)) +
    geom_col(fill = fill_colour, width = 0.7) +
    geom_text(aes(label = paste0(n_events, " (", frequency_pct, "%)")),
              hjust = -0.1, size = 4.5, fontface = "bold") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.28))) +
    labs(x     = "N\u00famero de eventos de amostragem com presen\u00e7a",
         y     = "Esp\u00e9cie",
         title = title_text) +
    theme_report(axis_text_size = 14, axis_title_size = 15,
                 legend_tit_size = 14, legend_txt_size = 13,
                 strip_size = 14, title_size = 16) +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.text.y  = element_text(face = "italic")
    )
}

.plot_top_freq_by_group <- function(df, title_text, top_n = TOP_N) {
  df_plot <- df %>%
    group_by(grupo_taxonomico) %>%
    slice_max(order_by = n_events, n = top_n, with_ties = FALSE) %>%
    ungroup()

  order_df <- df_plot %>%
    arrange(grupo_taxonomico, n_events) %>%
    mutate(sp_key = paste0(grupo_taxonomico, "___", especie),
           order_key = row_number())

  df_plot <- df_plot %>%
    mutate(sp_key = paste0(grupo_taxonomico, "___", especie)) %>%
    left_join(order_df %>% select(sp_key, order_key), by = "sp_key") %>%
    mutate(sp_ord = fct_reorder(sp_key, order_key))

  ggplot(df_plot,
         aes(x = n_events, y = sp_ord, fill = grupo_taxonomico)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = paste0(n_events, " (", frequency_pct, "%)")),
              hjust = -0.1, size = 3.5, fontface = "bold", colour = "black") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.30))) +
    scale_y_discrete(labels = function(x) sub("^.*___", "", x)) +
    scale_fill_viridis_d(name = "Grupo taxon\u00f4mico",
                         option = "turbo", end = 0.90) +
    facet_wrap(~ grupo_taxonomico, scales = "free_y", ncol = 2) +
    labs(x     = "N\u00famero de eventos com presen\u00e7a",
         y     = "Esp\u00e9cie",
         title = title_text) +
    theme_report(axis_text_size = 11, axis_title_size = 12,
                 legend_tit_size = 12, legend_txt_size = 11,
                 strip_size = 12, title_size = 14) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      axis.text.y     = element_text(face = "italic"),
      legend.position = "none"
    )
}

# ---------------------------------------------------------------------------
# 6.3  Generate frequency plots
# ---------------------------------------------------------------------------

.freq_scopes <- list(
  list(df = freq_both,   label = "Ver\u00e3o e Inverno",  tag = "both",   fill = "#009E73"),
  list(df = freq_summer, label = "Ver\u00e3o",            tag = "summer", fill = col_summer),
  list(df = freq_winter, label = "Inverno",               tag = "winter", fill = col_winter)
)

for (sc in .freq_scopes) {
  save_plot(
    .plot_top_freq_overall(
      sc$df,
      paste0("Top ", TOP_N, " esp\u00e9cies mais frequentes \u2014 ", sc$label),
      fill_colour = sc$fill
    ),
    build_filename(paste0("top", TOP_N, "_frequency_overall_", sc$tag)),
    height = max(8, TOP_N * 0.55 + 3), width = 14
  )

  n_grp   <- n_distinct(sc$df$grupo_taxonomico)
  spp_grp <- sc$df %>%
    group_by(grupo_taxonomico) %>%
    summarise(n = min(n(), TOP_N), .groups = "drop") %>%
    pull(n) %>% sum()
  fig_h <- max(10, spp_grp * 0.40 + n_grp * 1.5)

  save_plot(
    .plot_top_freq_by_group(
      sc$df,
      paste0("Top ", TOP_N, " esp\u00e9cies mais frequentes por grupo \u2014 ", sc$label)
    ),
    build_filename(paste0("top", TOP_N, "_frequency_by_group_", sc$tag)),
    height = fig_h, width = 22
  )
}

# ==============================================================================
# SECTION 7: RARE SPECIES — SINGLETONS AND DOUBLETONS
#
# Rarity is defined by the total count of unique sampling events
# (ano × periodo × station) in which a species was detected across all years,
# seasons, and CURRENT_STATIONS combined.
#
# Singleton : detected in exactly 1 sampling event
# Doubleton : detected in exactly 2 sampling events
#
# For each rare species the exact record(s) are reported:
#   grupo_taxonomico, especie, ano, periodo, station
#
# Outputs (tables):
#   quali_rare_singletons_detail.xlsx      — one row per singleton event
#   quali_rare_singletons_by_group.xlsx    — count per taxonomic group
#   quali_rare_doubletons_detail.xlsx      — two rows per doubleton species
#   quali_rare_doubletons_by_group.xlsx    — count per taxonomic group
#   quali_rarity_summary_up_to_5.xlsx     — all species with ≤ 5 detections
# Outputs (plots):
#   tronox_especies_quali_rare_singletons_by_group.png
#   tronox_especies_quali_rare_doubletons_by_group.png
# ==============================================================================

# ---------------------------------------------------------------------------
# 7.1  Count total detection events per species (across all years / seasons)
# ---------------------------------------------------------------------------

species_event_counts <- zoo_qual_curr %>%
  filter(presence == 1L) %>%
  group_by(grupo_taxonomico, especie) %>%
  summarise(
    n_detections = n_distinct(paste(ano, periodo, station)),
    .groups = "drop"
  )

# ---------------------------------------------------------------------------
# 7.2  Singletons
# ---------------------------------------------------------------------------

singleton_species <- species_event_counts %>%
  filter(n_detections == 1L) %>%
  pull(especie)

singletons_detail <- zoo_qual_curr %>%
  filter(especie %in% singleton_species, presence == 1L) %>%
  distinct(grupo_taxonomico, especie, ano, periodo, station) %>%
  mutate(periodo_label = period_label(periodo)) %>%
  arrange(grupo_taxonomico, especie, ano, periodo)

singletons_by_group <- singletons_detail %>%
  group_by(grupo_taxonomico) %>%
  summarise(n_singleton_species = n_distinct(especie), .groups = "drop") %>%
  arrange(desc(n_singleton_species))

message("  Singletons: ", n_distinct(singletons_detail$especie),
        " species in ", n_distinct(singletons_detail$grupo_taxonomico), " groups")

save_table(
  singletons_detail %>%
    select(grupo_taxonomico, especie, ano, periodo_label, station),
  build_filename("quali_rare_singletons_detail", ext = "xlsx")
)

save_table(
  singletons_by_group,
  build_filename("quali_rare_singletons_by_group", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 7.3  Doubletons
# ---------------------------------------------------------------------------

doubleton_species <- species_event_counts %>%
  filter(n_detections == 2L) %>%
  pull(especie)

doubletons_detail <- zoo_qual_curr %>%
  filter(especie %in% doubleton_species, presence == 1L) %>%
  distinct(grupo_taxonomico, especie, ano, periodo, station) %>%
  mutate(periodo_label = period_label(periodo)) %>%
  arrange(grupo_taxonomico, especie, ano, periodo)

doubletons_by_group <- doubletons_detail %>%
  group_by(grupo_taxonomico) %>%
  summarise(n_doubleton_species = n_distinct(especie), .groups = "drop") %>%
  arrange(desc(n_doubleton_species))

message("  Doubletons: ", n_distinct(doubletons_detail$especie),
        " species in ", n_distinct(doubletons_detail$grupo_taxonomico), " groups")

save_table(
  doubletons_detail %>%
    select(grupo_taxonomico, especie, ano, periodo_label, station),
  build_filename("quali_rare_doubletons_detail", ext = "xlsx")
)

save_table(
  doubletons_by_group,
  build_filename("quali_rare_doubletons_by_group", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 7.4  Combined rarity summary (≤ 5 detections)
#      Includes full event detail for singletons and doubletons.
# ---------------------------------------------------------------------------

# Build event-detail string for species with 1 or 2 detections
rare_detail_str <- zoo_qual_curr %>%
  filter(especie %in% c(singleton_species, doubleton_species),
         presence == 1L) %>%
  distinct(grupo_taxonomico, especie, ano, periodo, station) %>%
  mutate(event_str = paste0(ano, " ", period_label(periodo), " @ ", station)) %>%
  group_by(grupo_taxonomico, especie) %>%
  summarise(detections_detail = paste(sort(event_str), collapse = " | "),
            .groups = "drop")

rarity_summary <- species_event_counts %>%
  filter(n_detections <= 5L) %>%
  mutate(
    rarity_category = case_when(
      n_detections == 1L ~ "Singleton (1 evento)",
      n_detections == 2L ~ "Doubleton (2 eventos)",
      n_detections == 3L ~ "Tripleton (3 eventos)",
      TRUE               ~ paste0(n_detections, " eventos")
    )
  ) %>%
  left_join(rare_detail_str, by = c("grupo_taxonomico", "especie")) %>%
  arrange(n_detections, grupo_taxonomico, especie)

save_table(
  rarity_summary,
  build_filename("quali_rarity_summary_up_to_5_events", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 7.5  Rarity bar chart helper
# ---------------------------------------------------------------------------

.plot_rarity_bar <- function(df, y_col, y_label, title_text, fill_col) {
  if (nrow(df) == 0L) return(NULL)
  df_plot <- df %>%
    mutate(grupo_taxonomico = fct_reorder(grupo_taxonomico,
                                          .data[[y_col]], .desc = FALSE))
  ggplot(df_plot, aes(x = .data[[y_col]], y = grupo_taxonomico)) +
    geom_col(fill = fill_col, width = 0.65) +
    geom_text(aes(label = .data[[y_col]]),
              hjust = -0.2, size = 5, fontface = "bold") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(x     = y_label,
         y     = "Grupo taxon\u00f4mico",
         title = title_text) +
    theme_report(axis_text_size = 14, axis_title_size = 15,
                 legend_tit_size = 14, legend_txt_size = 13,
                 strip_size = 14, title_size = 16) +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)
    )
}

save_plot(
  .plot_rarity_bar(
    singletons_by_group,
    y_col      = "n_singleton_species",
    y_label    = "N\u00famero de esp\u00e9cies",
    title_text = paste0("Singletons por grupo taxon\u00f4mico\n",
                        "(detectados em exatamente 1 evento de amostragem)"),
    fill_col   = "#CC79A7"
  ),
  build_filename("quali_rare_singletons_by_group"),
  height = max(6, nrow(singletons_by_group) * 0.65 + 2.5), width = 13
)

save_plot(
  .plot_rarity_bar(
    doubletons_by_group,
    y_col      = "n_doubleton_species",
    y_label    = "N\u00famero de esp\u00e9cies",
    title_text = paste0("Doubletons por grupo taxon\u00f4mico\n",
                        "(detectados em exatamente 2 eventos de amostragem)"),
    fill_col   = "#E69F00"
  ),
  build_filename("quali_rare_doubletons_by_group"),
  height = max(6, nrow(doubletons_by_group) * 0.65 + 2.5), width = 13
)

# ==============================================================================
# SECTION 8: TEMPORAL TURNOVER — HISTORICAL-ONLY vs. RECENT-ONLY SPECIES
#
# "Historical" window : min_year to (CUTOFF_YEAR - 1)
# "Recent" window     : CUTOFF_YEAR to max_year  (last RECENT_YEARS_WINDOW years)
#
# Species are classified into four mutually exclusive categories:
#   historical_only : detected only before the recent window
#   recent_only     : detected only within the recent window
#   both_periods    : detected in both windows
#
# Outputs (tables):
#   quali_temporal_turnover_all_species.xlsx  — full classification + year list
#   quali_temporal_turnover_by_group.xlsx     — counts by group × category
# Outputs (plots):
#   tronox_especies_quali_temporal_turnover_by_group.png  — stacked bar
#   tronox_especies_quali_temporal_heatmap_historical_only.png
#   tronox_especies_quali_temporal_heatmap_recent_only.png
# ==============================================================================

# ---------------------------------------------------------------------------
# 8.1  Classify species into temporal categories
# ---------------------------------------------------------------------------

species_year_det <- zoo_qual_curr %>%
  filter(presence == 1L) %>%
  distinct(grupo_taxonomico, especie, ano)

species_temporal <- species_year_det %>%
  group_by(grupo_taxonomico, especie) %>%
  summarise(
    first_year_detected = min(ano),
    last_year_detected  = max(ano),
    n_years_detected    = n_distinct(ano),
    years_list          = paste(sort(unique(ano)), collapse = ", "),
    in_historical       = any(ano %in% HISTORIC_YRS),
    in_recent           = any(ano %in% RECENT_YRS),
    .groups             = "drop"
  ) %>%
  mutate(
    temporal_category = case_when(
      in_historical & !in_recent ~ "historical_only",
      !in_historical &  in_recent ~ "recent_only",
      in_historical &  in_recent  ~ "both_periods",
      TRUE                         ~ "unclassified"
    )
  ) %>%
  arrange(temporal_category, grupo_taxonomico, especie)

save_table(
  species_temporal %>%
    select(temporal_category, grupo_taxonomico, especie,
           first_year_detected, last_year_detected,
           n_years_detected, years_list),
  build_filename("quali_temporal_turnover_all_species", ext = "xlsx")
)

message("  Temporal turnover classification:")
message("    historical_only : ", sum(species_temporal$temporal_category == "historical_only"))
message("    recent_only     : ", sum(species_temporal$temporal_category == "recent_only"))
message("    both_periods    : ", sum(species_temporal$temporal_category == "both_periods"))

# ---------------------------------------------------------------------------
# 8.2  Summary by taxonomic group × temporal category
# ---------------------------------------------------------------------------

temporal_by_group <- species_temporal %>%
  count(grupo_taxonomico, temporal_category) %>%
  pivot_wider(id_cols     = grupo_taxonomico,
              names_from  = temporal_category,
              values_from = n,
              values_fill = 0L) %>%
  mutate(total_species = rowSums(select(., -grupo_taxonomico), na.rm = TRUE)) %>%
  arrange(desc(total_species))

save_table(
  temporal_by_group,
  build_filename("quali_temporal_turnover_by_group", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 8.3  Stacked bar: species count per group × temporal category
# ---------------------------------------------------------------------------

cat_colours <- c(
  historical_only = "#D55E00",
  both_periods    = "#999999",
  recent_only     = "#009E73"
)
cat_labels <- c(
  historical_only = paste0("Apenas hist\u00f3ricas (", min_year, "\u2013", CUTOFF_YEAR - 1L, ")"),
  both_periods    = "Ambos os per\u00edodos",
  recent_only     = paste0("Apenas recentes (", CUTOFF_YEAR, "\u2013", max_year, ")")
)

temporal_long_plot <- species_temporal %>%
  count(grupo_taxonomico, temporal_category) %>%
  mutate(
    grupo_taxonomico  = fct_reorder(grupo_taxonomico, n, sum, .desc = FALSE),
    temporal_category = factor(temporal_category,
                               levels = c("historical_only",
                                          "both_periods",
                                          "recent_only"))
  ) %>%
  filter(!is.na(temporal_category))

p_turnover_bar <- ggplot(
  temporal_long_plot,
  aes(x = n, y = grupo_taxonomico, fill = temporal_category)
) +
  geom_col(width = 0.7, position = position_stack()) +
  geom_text(
    aes(label = ifelse(n >= 1L, n, "")),
    position = position_stack(vjust = 0.5),
    size     = 4.5,
    fontface = "bold",
    colour   = "white"
  ) +
  scale_fill_manual(values = cat_colours, labels = cat_labels,
                    name = "Categoria temporal") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    x        = "N\u00famero de esp\u00e9cies",
    y        = "Grupo taxon\u00f4mico",
    title    = "Turnover temporal das esp\u00e9cies de zoobentos",
    subtitle = paste0("Hist\u00f3rico: ", min_year, "\u2013", CUTOFF_YEAR - 1L,
                      "  |  Recente: ", CUTOFF_YEAR, "\u2013", max_year)
  ) +
  theme_report(axis_text_size = 14, axis_title_size = 15,
               legend_tit_size = 13, legend_txt_size = 12,
               strip_size = 14, title_size = 16) +
  theme(
    panel.border     = element_rect(colour = "black", fill = NA, linewidth = 0.5),
    legend.position  = "bottom",
    legend.direction = "vertical"
  )

save_plot(
  p_turnover_bar,
  build_filename("quali_temporal_turnover_by_group"),
  height = max(8, n_distinct(temporal_long_plot$grupo_taxonomico) * 0.75 + 3.5),
  width  = 16
)

# ---------------------------------------------------------------------------
# 8.4  Presence/absence heatmap (species × year) for turnover categories
#
# One cell = detected in ≥ 1 station that year (either season).
# Red dashed vertical line marks the historical/recent boundary.
# Faceted by taxonomic group.
# ---------------------------------------------------------------------------

.plot_heatmap_turnover <- function(species_vec, title_text) {
  if (length(species_vec) == 0L) {
    message("  [skip] no species for heatmap: ", title_text)
    return(NULL)
  }

  # Annual detection (any station, any season)
  hm_src <- zoo_qual_curr %>%
    filter(especie %in% species_vec, presence == 1L) %>%
    distinct(grupo_taxonomico, especie, ano) %>%
    mutate(detected = 1L)

  # Ordered species: most frequently detected at top
  sp_order <- hm_src %>%
    count(especie, name = "n_yrs") %>%
    arrange(desc(n_yrs)) %>%
    pull(especie)

  year_range <- seq(min_year, max_year)

  full_grid <- expand_grid(
    especie = sp_order,
    ano     = year_range
  ) %>%
    left_join(hm_src %>% distinct(especie, grupo_taxonomico),
              by = "especie") %>%
    left_join(hm_src %>% select(especie, ano, detected),
              by = c("especie", "ano")) %>%
    mutate(
      detected = replace_na(detected, 0L),
      especie  = factor(especie, levels = sp_order)
    )

  ggplot(full_grid, aes(x = ano, y = especie, fill = factor(detected))) +
    geom_tile(colour = "white", linewidth = 0.25) +
    scale_fill_manual(
      values = c("0" = "grey92", "1" = "#0072B2"),
      labels = c("0" = "Ausente", "1" = "Presente"),
      name   = NULL
    ) +
    scale_x_continuous(
      breaks = seq(min_year, max_year, by = 2),
      expand = expansion(mult = 0.01)
    ) +
    geom_vline(
      xintercept = CUTOFF_YEAR - 0.5,
      colour     = "red",
      linetype   = "dashed",
      linewidth  = 0.9
    ) +
    annotate(
      "text",
      x        = CUTOFF_YEAR - 0.7,
      y        = Inf,
      label    = paste0("< ", CUTOFF_YEAR),
      hjust    = 1.05,
      vjust    = -0.3,
      colour   = "red",
      fontface = "bold",
      size     = 3.5
    ) +
    facet_wrap(~ grupo_taxonomico, scales = "free_y", ncol = 1) +
    labs(
      x     = "Ano",
      y     = "Esp\u00e9cie",
      title = title_text
    ) +
    coord_cartesian(clip = "off") +
    theme_report(axis_text_size = 9, axis_title_size = 12,
                 legend_tit_size = 11, legend_txt_size = 10,
                 strip_size = 11, title_size = 13) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      axis.text.y     = element_text(face = "italic", size = 8),
      axis.text.x     = element_text(angle = 45, hjust = 1, size = 9),
      legend.position = "bottom",
      panel.spacing   = unit(0.5, "lines")
    )
}

# Historical-only heatmap
hist_only_spp <- species_temporal %>%
  filter(temporal_category == "historical_only") %>%
  pull(especie)

n_hist_grp <- zoo_qual_curr %>%
  filter(especie %in% hist_only_spp) %>%
  distinct(grupo_taxonomico) %>%
  nrow()

save_plot(
  .plot_heatmap_turnover(
    hist_only_spp,
    paste0("Esp\u00e9cies detectadas apenas no per\u00edodo hist\u00f3rico (",
           min_year, "\u2013", CUTOFF_YEAR - 1L, ")")
  ),
  build_filename("quali_temporal_heatmap_historical_only"),
  height = max(8, length(hist_only_spp) * 0.28 + n_hist_grp * 1.5),
  width  = 18
)

# Recent-only heatmap
recent_only_spp <- species_temporal %>%
  filter(temporal_category == "recent_only") %>%
  pull(especie)

n_rec_grp <- zoo_qual_curr %>%
  filter(especie %in% recent_only_spp) %>%
  distinct(grupo_taxonomico) %>%
  nrow()

save_plot(
  .plot_heatmap_turnover(
    recent_only_spp,
    paste0("Esp\u00e9cies detectadas apenas no per\u00edodo recente (",
           CUTOFF_YEAR, "\u2013", max_year, ")")
  ),
  build_filename("quali_temporal_heatmap_recent_only"),
  height = max(8, length(recent_only_spp) * 0.28 + n_rec_grp * 1.5),
  width  = 18
)

# ==============================================================================
# SECTION 9: SUMMARY BY TAXONOMIC GROUP
#
# Mirrors the station-level summary table but aggregates by 'grupo_taxonomico'
# instead of sampling station. All CURRENT_STATIONS, years, and seasons pooled.
#
# Metrics per group:
#   Zoo_quant_species_total          - unique species (quantitative data)
#   Zoo_qual_species_total           - unique species (qualitative data)
#   Zoo_quant_total_individuals      - summed abundance
#   Zoo_qual_total_presence_records  - summed presence records
#   Zoo_quant_shannon_*              - event-level Shannon H' (quant)
#                                      mean / sd / se / n across events
#   Zoo_qual_shannon_*               - event-level Shannon H' (qual, = log(S))
#                                      mean / sd / se / n across events
#
# One overall row (all groups pooled) is prepended for reference.
#
# Output:
#   tables/tronox_especies_summary_by_taxonomic_group.xlsx
# ==============================================================================

# ---------------------------------------------------------------------------
# 9.1  Species richness and totals per group
# ---------------------------------------------------------------------------

grp_quant_rich <- zoo_quant_curr %>%
  group_by(grupo_taxonomico) %>%
  summarise(
    Zoo_quant_species_total     = n_distinct(especie[abundance > 0]),
    Zoo_quant_total_individuals = sum(abundance, na.rm = TRUE),
    .groups = "drop"
  )

grp_qual_rich <- zoo_qual_curr %>%
  group_by(grupo_taxonomico) %>%
  summarise(
    Zoo_qual_species_total          = n_distinct(especie[presence == 1L]),
    Zoo_qual_total_presence_records = sum(presence, na.rm = TRUE),
    .groups = "drop"
  )

# ---------------------------------------------------------------------------
# 9.2  Event-level Shannon per group — quantitative
#      One H' per (ano x periodo x station x grupo_taxonomico) combination.
# ---------------------------------------------------------------------------

.shannon_H <- function(ab) {
  ab <- ab[ab > 0]
  if (length(ab) == 0L) return(NA_real_)
  p <- ab / sum(ab)
  -sum(p * log(p))
}

shannon_quant_grp <- zoo_quant_curr %>%
  group_by(grupo_taxonomico, ano, periodo, station) %>%
  summarise(H = .shannon_H(abundance), .groups = "drop")

grp_quant_shan <- shannon_quant_grp %>%
  group_by(grupo_taxonomico) %>%
  summarise(
    Zoo_quant_shannon_mean = round(mean(H, na.rm = TRUE), 4),
    Zoo_quant_shannon_sd   = round(sd(H,   na.rm = TRUE), 4),
    Zoo_quant_shannon_n    = sum(!is.na(H)),
    .groups = "drop"
  ) %>%
  mutate(Zoo_quant_shannon_se =
           round(Zoo_quant_shannon_sd / sqrt(Zoo_quant_shannon_n), 4))

# ---------------------------------------------------------------------------
# 9.3  Event-level Shannon per group — qualitative (presence / absence)
#      Assumes equal abundance for all present species: H' = log(S_present).
# ---------------------------------------------------------------------------

shannon_qual_grp <- zoo_qual_curr %>%
  group_by(grupo_taxonomico, ano, periodo, station) %>%
  summarise(
    H = {
      s <- sum(presence, na.rm = TRUE)
      if (s == 0L) NA_real_ else if (s == 1L) 0 else log(s)
    },
    .groups = "drop"
  )

grp_qual_shan <- shannon_qual_grp %>%
  group_by(grupo_taxonomico) %>%
  summarise(
    Zoo_qual_shannon_mean = round(mean(H, na.rm = TRUE), 4),
    Zoo_qual_shannon_sd   = round(sd(H,   na.rm = TRUE), 4),
    Zoo_qual_shannon_n    = sum(!is.na(H)),
    .groups = "drop"
  ) %>%
  mutate(Zoo_qual_shannon_se =
           round(Zoo_qual_shannon_sd / sqrt(Zoo_qual_shannon_n), 4))

# ---------------------------------------------------------------------------
# 9.4  Overall row — all groups pooled (same logic, no group_by on group)
# ---------------------------------------------------------------------------

overall_quant_rich_grp <- zoo_quant_curr %>%
  summarise(
    grupo_taxonomico            = "all_taxonomic_groups",
    Zoo_quant_species_total     = n_distinct(especie[abundance > 0]),
    Zoo_quant_total_individuals = sum(abundance, na.rm = TRUE)
  )

overall_qual_rich_grp <- zoo_qual_curr %>%
  summarise(
    Zoo_qual_species_total          = n_distinct(especie[presence == 1L]),
    Zoo_qual_total_presence_records = sum(presence, na.rm = TRUE)
  )

# Overall Shannon pools all species per event across all groups
shannon_quant_overall_grp <- zoo_quant_curr %>%
  group_by(ano, periodo, station) %>%
  summarise(H = .shannon_H(abundance), .groups = "drop")

overall_quant_shan_grp <- shannon_quant_overall_grp %>%
  summarise(
    grupo_taxonomico       = "all_taxonomic_groups",
    Zoo_quant_shannon_mean = round(mean(H, na.rm = TRUE), 4),
    Zoo_quant_shannon_sd   = round(sd(H,   na.rm = TRUE), 4),
    Zoo_quant_shannon_n    = sum(!is.na(H))
  ) %>%
  mutate(Zoo_quant_shannon_se =
           round(Zoo_quant_shannon_sd / sqrt(Zoo_quant_shannon_n), 4))

shannon_qual_overall_grp <- zoo_qual_curr %>%
  group_by(ano, periodo, station) %>%
  summarise(
    H = {
      s <- sum(presence, na.rm = TRUE)
      if (s == 0L) NA_real_ else if (s == 1L) 0 else log(s)
    },
    .groups = "drop"
  )

overall_qual_shan_grp <- shannon_qual_overall_grp %>%
  summarise(
    grupo_taxonomico      = "all_taxonomic_groups",
    Zoo_qual_shannon_mean = round(mean(H, na.rm = TRUE), 4),
    Zoo_qual_shannon_sd   = round(sd(H,   na.rm = TRUE), 4),
    Zoo_qual_shannon_n    = sum(!is.na(H))
  ) %>%
  mutate(Zoo_qual_shannon_se =
           round(Zoo_qual_shannon_sd / sqrt(Zoo_qual_shannon_n), 4))

overall_row_grp <- bind_cols(
  overall_quant_rich_grp,
  overall_qual_rich_grp,
  overall_quant_shan_grp %>% select(-grupo_taxonomico),
  overall_qual_shan_grp  %>% select(-grupo_taxonomico)
) %>%
  mutate(summary_scope = "overall_all_groups")

# ---------------------------------------------------------------------------
# 9.5  Per-group rows and final table assembly
# ---------------------------------------------------------------------------

group_rows <- grp_quant_rich %>%
  left_join(grp_qual_rich,  by = "grupo_taxonomico") %>%
  left_join(grp_quant_shan, by = "grupo_taxonomico") %>%
  left_join(grp_qual_shan,  by = "grupo_taxonomico") %>%
  mutate(summary_scope = "by_taxonomic_group") %>%
  arrange(grupo_taxonomico)

summary_by_group <- bind_rows(overall_row_grp, group_rows) %>%
  select(
    summary_scope,
    grupo_taxonomico,
    Zoo_quant_species_total,
    Zoo_qual_species_total,
    Zoo_quant_total_individuals,
    Zoo_qual_total_presence_records,
    Zoo_quant_shannon_mean, Zoo_quant_shannon_sd,
    Zoo_quant_shannon_se,   Zoo_quant_shannon_n,
    Zoo_qual_shannon_mean,  Zoo_qual_shannon_sd,
    Zoo_qual_shannon_se,    Zoo_qual_shannon_n
  )

save_table(
  summary_by_group,
  build_filename("summary_by_taxonomic_group", ext = "xlsx")
)

message("  Summary by taxonomic group: ",
        nrow(group_rows), " groups + 1 overall row -> ",
        file.path(output_folder, "tables",
                  build_filename("summary_by_taxonomic_group", ext = "xlsx")))

# ==============================================================================
# FINAL SUMMARY
# ==============================================================================

message("\n", strrep("=", 60))
message("  Script complete. Summary:")
message(strrep("-", 60))
message("  Section 5  — Abundance ranking tables + plots (both / summer / winter)")
message("  Section 6  — Frequency ranking tables + plots (both / summer / winter)")
message("  Section 7  — Singletons: ", n_distinct(singletons_detail$especie),
        " spp | Doubletons: ", n_distinct(doubletons_detail$especie), " spp")
message("  Section 8  — Historical-only: ", length(hist_only_spp),
        " spp | Recent-only: ", length(recent_only_spp), " spp")
message("  Section 9  — Summary by taxonomic group: ",
        nrow(group_rows), " groups")
message("  All outputs in: ", normalizePath(output_folder, mustWork = FALSE))
message(strrep("=", 60))
