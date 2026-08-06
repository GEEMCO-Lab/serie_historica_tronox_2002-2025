# ==============================================================================
# Descriptive and biodiversity analyses, TRONOX monitoring series (2002-2025)
# Author: Eduardo HC Galvao - eduardohcgalvao@gmail.com
# ==============================================================================

source("scripts/00_setup.R")
load_analysis_packages(c(
  "tidyverse", "janitor", "vegan", "ggdendro", "cowplot", "patchwork",
  "scales", "writexl", "readxl", "openxlsx", "ggnewscale", "mgcv"
))
options(
  tronox.output_prefix = "tronox_temporal",
  tronox.capitalise_table_names = FALSE
)

file_granulometry <- detect_file("data/granulometria_tronox_2002_a_2025")
file_physico_chem <- detect_file("data/parametros_fisico_quimicos_tronox_2002_a_2025")
file_algae_biomass <- detect_file("data/biomassa_algas_tronox_2002_a_2025")
file_algae_occ <- detect_file("data/ocorrencia_algas_tronox_2002_a_2025")
file_zoo_qual <- detect_file("data/zoobentos_qualitativo_tronox_2002_a_2025")
file_zoo_quant <- detect_file("data/zoobentos_quantitativo_tronox_2002_a_2025")

SEDIMENT_ORDER <- c("Cascalho", "Areia", "Lama")
col_sediment <- c(
  "Cascalho" = "#a2a09b", "Areia" = "#dcbb7e", "Lama" = "#3c3c3b"
)
col_zoo_groups <- c(
  "Annelida" = "#003f97", "Arthropoda" = "#2980B9",
  "Bryozoa" = "#8E44AD", "Cephalochordata" = "#905813",
  "Cnidaria" = "#12ecf3", "Echinodermata" = "#7fd417",
  "Mollusca" = "#22e63f", "Nematoda" = "#1f4700",
  "Nemertea" = "#49017c", "Porifera" = "#e81a03",
  "Sipuncula" = "#cf8c35", "Tunicata" = "#9B59B6"
)
col_algae_groups <- c(
  "Tracheophyta" = "#569cff", "Chlorophyta" = "#32CD32",
  "Heterokontophyta" = "#8B4513", "Rhodophyta" = "#DC143C"
)
PETERSEN_AREA_M2 <- 0.64
# ==============================================================================
# SECTION 4: DATA IMPORT, VALIDATION AND STANDARDISATION
# ==============================================================================

# Import raw data tables (auto-detecting format)
granulometry_raw  <- read_table(file_granulometry)
physico_chem_raw  <- read_table(file_physico_chem)
algae_biomass_raw <- read_table(file_algae_biomass)
algae_occ_raw     <- read_table(file_algae_occ)
zoo_qual_raw      <- read_table(file_zoo_qual)
zoo_quant_raw     <- read_table(file_zoo_quant)

# Apply janitor::clean_names to all raw tables (snake_case, no accents)
granulometry_raw  <- janitor::clean_names(granulometry_raw)
physico_chem_raw  <- janitor::clean_names(physico_chem_raw)
algae_biomass_raw <- janitor::clean_names(algae_biomass_raw)
algae_occ_raw     <- janitor::clean_names(algae_occ_raw)
zoo_qual_raw      <- janitor::clean_names(zoo_qual_raw)
zoo_quant_raw     <- janitor::clean_names(zoo_quant_raw)

# Expected fixed columns after clean_names in community tables
FIXED_COLS <- c("ano", "periodo", "grupo_taxonomico", "especie")

validate_columns <- function(df, required, table_name) {
  missing <- setdiff(required, names(df))
  if (length(missing) > 0) {
    stop("Table '", table_name, "' missing required columns: ",
         paste(missing, collapse = ", "),
         "\n  Found: ", paste(names(df), collapse = ", "))
  }
  message("  Validation OK: ", table_name)
}

validate_columns(zoo_qual_raw,  FIXED_COLS, "zoo_qual")
validate_columns(zoo_quant_raw, FIXED_COLS, "zoo_quant")

# Normalise period column in all tables
normalise_period_col <- function(df) {
  if ("periodo" %in% names(df)) df$periodo <- normalise_period(df$periodo)
  df
}
granulometry_raw  <- normalise_period_col(granulometry_raw)
physico_chem_raw  <- normalise_period_col(physico_chem_raw)
algae_biomass_raw <- normalise_period_col(algae_biomass_raw)
algae_occ_raw     <- normalise_period_col(algae_occ_raw)
zoo_qual_raw      <- normalise_period_col(zoo_qual_raw)
zoo_quant_raw     <- normalise_period_col(zoo_quant_raw)

# Detect station columns automatically (everything beyond the fixed columns)
stations_zoo_quant <- setdiff(names(zoo_quant_raw), FIXED_COLS)
stations_zoo_qual  <- setdiff(names(zoo_qual_raw),  FIXED_COLS)

# Standardise text fields in community tables
zoo_quant_raw$grupo_taxonomico <- title_case_simple(zoo_quant_raw$grupo_taxonomico)
zoo_quant_raw$especie          <- title_case_simple(zoo_quant_raw$especie)
zoo_qual_raw$grupo_taxonomico  <- title_case_simple(zoo_qual_raw$grupo_taxonomico)
zoo_qual_raw$especie           <- title_case_simple(zoo_qual_raw$especie)

# Also standardise algae tables
if ("grupo_taxonomico" %in% names(algae_biomass_raw))
  algae_biomass_raw$grupo_taxonomico <- title_case_simple(algae_biomass_raw$grupo_taxonomico)
if (all(c("grupo_taxonomico", "especie") %in% names(algae_occ_raw))) {
  algae_occ_raw$grupo_taxonomico <- title_case_simple(algae_occ_raw$grupo_taxonomico)
  algae_occ_raw$especie          <- title_case_simple(algae_occ_raw$especie)
}

# Convert station columns to correct types
# Quantitative: numeric, NA -> 0
zoo_quant_raw <- zoo_quant_raw %>%
  mutate(across(all_of(stations_zoo_quant),
                ~ replace_na(suppressWarnings(as.numeric(.x)), 0)))

# Qualitative: binarise (any value > 0 -> 1), NA -> 0
zoo_qual_raw <- zoo_qual_raw %>%
  mutate(across(all_of(stations_zoo_qual), ~ {
    v <- suppressWarnings(as.numeric(.x))
    replace_na(as.integer(v > 0), 0L)
  }))

# ==============================================================================
# SECTION 5: DATA RESHAPING (WIDE -> LONG)
# ==============================================================================

# Station columns detected from the granulometry table
stations_all <- setdiff(names(granulometry_raw),
                        c("ano", "periodo", "tipo_de_sedimento"))

# ---- 5.1  Physical-chemical parameters (water column and sediment) ----------

physico_chem_long <- physico_chem_raw %>%
  mutate(across(-c(ano, periodo, matriz, parametro), as.character)) %>%
  pivot_longer(
    cols      = -c(ano, periodo, matriz, parametro),
    names_to  = "station",
    values_to = "value_raw"
  ) %>%
  mutate(
    below_dl = !is.na(value_raw) & grepl("^<", trimws(value_raw)),
    value    = parse_bdl(value_raw),
    station  = toupper(station),
    period   = period_label(periodo)
  ) %>%
  select(-value_raw) %>%
  filter(!is.na(value))

physico_chem_water    <- physico_chem_long %>%
  filter(grepl("agua|water", matriz, ignore.case = TRUE))
physico_chem_sediment <- physico_chem_long %>%
  filter(grepl("sedimento|sediment", matriz, ignore.case = TRUE))

physico_chem_water_wide <- physico_chem_water %>%
  select(ano, period, station, parametro, value) %>%
  pivot_wider(names_from = parametro, values_from = value)

physico_chem_sediment_wide <- physico_chem_sediment %>%
  select(ano, period, station, parametro, value) %>%
  pivot_wider(names_from = parametro, values_from = value)

# ---- 5.2  Granulometry -------------------------------------------------------

granulometry_long <- granulometry_raw %>%
  pivot_longer(
    cols      = all_of(stations_all),
    names_to  = "station",
    values_to = "percentage"
  ) %>%
  filter(!is.na(percentage)) %>%
  mutate(
    station       = toupper(station),
    period        = period_label(periodo),
    sediment_type = tipo_de_sedimento
  )

granulometry_wide <- granulometry_long %>%
  pivot_wider(names_from = sediment_type, values_from = percentage)

# ---- 5.3  Algae biomass ------------------------------------------------------

stations_algae_biomass <- setdiff(names(algae_biomass_raw),
                                  c("ano", "periodo", "grupo_taxonomico"))

algae_biomass_long <- algae_biomass_raw %>%
  pivot_longer(
    cols      = all_of(stations_algae_biomass),
    names_to  = "station",
    values_to = "biomass"
  ) %>%
  filter(!is.na(biomass)) %>%
  mutate(
    station = toupper(station),
    period  = period_label(periodo)
  )

# Total biomass per station x sampling event
algae_biomass_total <- algae_biomass_long %>%
  group_by(ano, periodo, period, station) %>%
  summarise(total_biomass = sum(biomass, na.rm = TRUE), .groups = "drop")

# Biomass by station x year x period x taxonomic group
algae_biomass_by_group <- algae_biomass_long %>%
  group_by(ano, periodo, period, station, grupo_taxonomico) %>%
  summarise(biomass = sum(biomass, na.rm = TRUE), .groups = "drop")

# ---- 5.4  Algae occurrence (presence / absence) -----------------------------

stations_algae_occ <- setdiff(names(algae_occ_raw),
                               c("ano", "periodo", "grupo_taxonomico", "especie"))

algae_occ_long <- algae_occ_raw %>%
  pivot_longer(
    cols      = all_of(stations_algae_occ),
    names_to  = "station",
    values_to = "occurrence"
  ) %>%
  filter(!is.na(occurrence)) %>%
  mutate(
    occurrence = as.integer(occurrence),
    station    = toupper(station),
    period     = period_label(periodo)
  )

# Species richness per station x sampling event
algae_richness <- algae_occ_long %>%
  group_by(ano, periodo, period, station) %>%
  summarise(richness = sum(occurrence, na.rm = TRUE), .groups = "drop")

# Distinct species per year x group (full-year stacked bars -- avoids double-counting stations)
algae_occ_species_year <- algae_occ_long %>%
  filter(occurrence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

# Distinct species per year x period x group (season-split stacked bars)
algae_occ_species_period <- algae_occ_long %>%
  filter(occurrence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

# Presence/absence community matrix
algae_occ_matrix <- algae_occ_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = occurrence,
    values_fill = 0,
    values_fn   = max
  )

# Station-filtered species richness summaries (current vs old stations)
algae_occ_species_year_current <- algae_occ_long %>%
  filter(station %in% CURRENT_STATIONS, occurrence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

algae_occ_species_period_current <- algae_occ_long %>%
  filter(station %in% CURRENT_STATIONS, occurrence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

algae_occ_species_year_old <- algae_occ_long %>%
  filter(station %in% OLD_STATIONS, occurrence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

algae_occ_species_period_old <- algae_occ_long %>%
  filter(station %in% OLD_STATIONS, occurrence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

# ---- 5.5  Zoobenthos qualitative (presence / absence) -----------------------

zoo_qual_long <- zoo_qual_raw %>%
  pivot_longer(
    cols      = all_of(stations_zoo_qual),
    names_to  = "station",
    values_to = "presence"
  ) %>%
  mutate(station = toupper(station)) %>%
  group_by(ano, periodo, grupo_taxonomico, especie, station) %>%
  summarise(presence = max(presence, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    period = period_label(periodo),
    period = factor(period, levels = c("Verão", "Inverno"))
  )

zoo_qual_richness <- zoo_qual_long %>%
  group_by(ano, periodo, period, station) %>%
  summarise(richness = sum(presence, na.rm = TRUE), .groups = "drop")

# Distinct species per year x group (full-year stacked bars -- avoids double-counting stations)
zoo_qual_species_year <- zoo_qual_long %>%
  filter(presence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

# Distinct species per year x period x group (season-split stacked bars)
zoo_qual_species_period <- zoo_qual_long %>%
  filter(presence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

zoo_qual_matrix <- zoo_qual_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = presence,
    values_fill = 0,
    values_fn   = max
  )

# Station-filtered species richness summaries (current vs old stations)
zoo_qual_species_year_current <- zoo_qual_long %>%
  filter(station %in% CURRENT_STATIONS, presence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

zoo_qual_species_period_current <- zoo_qual_long %>%
  filter(station %in% CURRENT_STATIONS, presence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

zoo_qual_species_year_old <- zoo_qual_long %>%
  filter(station %in% OLD_STATIONS, presence > 0) %>%
  group_by(ano, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

zoo_qual_species_period_old <- zoo_qual_long %>%
  filter(station %in% OLD_STATIONS, presence > 0) %>%
  group_by(ano, periodo, grupo_taxonomico) %>%
  summarise(n_species = n_distinct(especie), .groups = "drop")

# ---- 5.6  Zoobenthos quantitative (abundance) --------------------------------

zoo_quant_long <- zoo_quant_raw %>%
  pivot_longer(
    cols      = all_of(stations_zoo_quant),
    names_to  = "station",
    values_to = "abundance"
  ) %>%
  mutate(station = toupper(station)) %>%
  group_by(ano, periodo, grupo_taxonomico, especie, station) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    period = period_label(periodo),
    period = factor(period, levels = c("Verão", "Inverno"))
  )

zoo_quant_abundance <- zoo_quant_long %>%
  group_by(ano, periodo, period, station) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(density = total_abundance / PETERSEN_AREA_M2)

zoo_quant_matrix <- zoo_quant_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = abundance,
    values_fill = 0,
    values_fn   = sum
  )

# Abundance by station x year x period x taxonomic group
abundance_by_group <- zoo_quant_long %>%
  group_by(ano, periodo, period, station, grupo_taxonomico) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(density = abundance / PETERSEN_AREA_M2)


# ==============================================================================
# SECTION 6: DIVERSITY METRICS
# ==============================================================================

# ---------------------------------------------------------------------------
# 6.1  Quantitative diversity indices (abundance-based)
# ---------------------------------------------------------------------------
#
# METHODOLOGICAL NOTE:
#   n_species (S)  : count of species with abundance > 0.
#   N_total        : sum of all individual abundances.
#   Shannon (H')   : H' = -sum(p_i * ln(p_i)); p_i = n_i / N.
#   Margalef (D_Mg): D_Mg = (S-1) / ln(N); NA when S <= 1 or N <= 1.
#   Pielou (J')    : J' = H' / ln(S); 0 = full dominance, 1 = full evenness.

calc_diversity_quant <- function(quant_long) {
  quant_long %>%
    group_by(ano, period, station) %>%
    summarise(
      n_species = sum(abundance > 0, na.rm = TRUE),
      N_total   = sum(abundance, na.rm = TRUE),
      shannon   = {
        ab <- abundance[abundance > 0]
        s  <- length(ab)
        if (s <= 1) NA_real_
        else { p <- ab / sum(ab); -sum(p * log(p)) }
      },
      margalef  = {
        s <- sum(abundance > 0, na.rm = TRUE)
        n <- sum(abundance,     na.rm = TRUE)
        if (s <= 1 || n <= 1) NA_real_ else (s - 1) / log(n)
      },
      pielou    = {
        ab <- abundance[abundance > 0]
        s  <- length(ab)
        if (s <= 1) NA_real_
        else {
          p <- ab / sum(ab); h <- -sum(p * log(p))
          if (is.na(h)) NA_real_ else h / log(s)
        }
      },
      .groups = "drop"
    )
}

diversity_quant <- calc_diversity_quant(zoo_quant_long)

# ---------------------------------------------------------------------------
# 6.2  Qualitative diversity (presence/absence -- richness only)
# ---------------------------------------------------------------------------
#
# METHODOLOGICAL NOTE:
#   With P/A data: Shannon gives H'=ln(S), Pielou J'=1, and Margalef
#   depends only on S -- none add information beyond species richness.
#   Only n_species (S) is computed from qualitative data.

calc_diversity_qual <- function(occ_long) {
  occ_long %>%
    group_by(ano, period, station) %>%
    summarise(n_species = sum(presence, na.rm = TRUE), .groups = "drop")
}

diversity_qual <- calc_diversity_qual(zoo_qual_long)

# ---------------------------------------------------------------------------
# 6.3  Aggregated diversity summaries
# ---------------------------------------------------------------------------

.summarise_quant <- function(df, ...) {
  df %>%
    group_by(...) %>%
    summarise(
      n_species_mean = round(mean(n_species, na.rm = TRUE), 2),
      n_species_sd   = round(sd(n_species,   na.rm = TRUE), 2),
      N_total_mean   = round(mean(N_total,   na.rm = TRUE), 2),
      N_total_sd     = round(sd(N_total,     na.rm = TRUE), 2),
      shannon_mean   = round(mean(shannon,   na.rm = TRUE), 4),
      shannon_sd     = round(sd(shannon,     na.rm = TRUE), 4),
      margalef_mean  = round(mean(margalef,  na.rm = TRUE), 4),
      margalef_sd    = round(sd(margalef,    na.rm = TRUE), 4),
      pielou_mean    = round(mean(pielou,    na.rm = TRUE), 4),
      pielou_sd      = round(sd(pielou,      na.rm = TRUE), 4),
      n_samples      = n(),
      .groups        = "drop"
    )
}

div_quant_by_station <- .summarise_quant(diversity_quant, station)
div_quant_by_period  <- .summarise_quant(diversity_quant, period)
div_quant_by_year    <- .summarise_quant(diversity_quant, ano)

.summarise_qual <- function(df, ...) {
  df %>%
    group_by(...) %>%
    summarise(
      n_species_mean = round(mean(n_species, na.rm = TRUE), 2),
      n_species_sd   = round(sd(n_species,   na.rm = TRUE), 2),
      n_samples      = n(),
      .groups        = "drop"
    )
}

div_qual_by_station <- .summarise_qual(diversity_qual, station)
div_qual_by_period  <- .summarise_qual(diversity_qual, period)
div_qual_by_year    <- .summarise_qual(diversity_qual, ano)


# ==============================================================================
# SECTION 7: PLOTTING FUNCTIONS
# ==============================================================================

# ---------------------------------------------------------------------------
# 7.1  plot_stacked_bar_timeseries()
#      Stacked bar: X = years, Y = relative (%) or absolute value.
#      Values are aggregated across ALL sampling stations (full year =
#      both seasons pooled).
#
# Parameters:
#   data         [data.frame] long-format with: ano, <fill_var>, <y_var>
#   y_var        [chr]  column for the numeric value
#   fill_var     [chr]  column for fill grouping (e.g. "grupo_taxonomico")
#   col_map      [named chr] colour vector for fill groups
#   y_label      [chr]  y-axis label
#   legend_title [chr]  legend title
#   y_relative   [lgl]  if TRUE: show relative (%) per year
#   agg_fn       [fun]  aggregation function across stations (sum or mean)
#   title_text   [chr]  overall plot title
# ---------------------------------------------------------------------------
plot_stacked_bar_timeseries <- function(
    data,
    y_var        = "abundance",
    fill_var     = "grupo_taxonomico",
    col_map      = col_zoo_groups,
    y_label      = "Abundância total (ind.)",
    legend_title = "Grupo taxonômico",
    y_relative   = FALSE,
    agg_fn       = sum,
    title_text   = "Comparação série histórica 2002 a 2025"
) {
  df <- data %>%
    group_by(ano, .data[[fill_var]]) %>%
    summarise(value = agg_fn(.data[[y_var]], na.rm = TRUE), .groups = "drop")

  if (y_relative) {
    y_axis_label <- paste0(y_label, " (%)")
    bar_pos      <- position_fill(reverse = FALSE)
    y_scale      <- scale_y_continuous(
      labels = function(x) round(x * 100),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0, 0.02))
    )
    y_coord      <- coord_cartesian(ylim = c(0, 1))
  } else {
    y_axis_label <- y_label
    bar_pos      <- position_stack()
    y_scale      <- scale_y_continuous(expand = expansion(mult = c(0, 0.03)))
    y_coord      <- NULL
  }

  groups_present <- unique(df[[fill_var]])
  cols_plot      <- col_map[groups_present]
  missing_cols   <- is.na(cols_plot)
  if (any(missing_cols))
    cols_plot[missing_cols] <- scales::hue_pal()(sum(missing_cols))

  p <- ggplot(df, aes(x = factor(ano), y = value, fill = .data[[fill_var]])) +
    geom_bar(stat = "identity", position = bar_pos,
             colour = "black", linewidth = 0.25) +
    scale_fill_manual(values = cols_plot, name = legend_title,
                      limits = names(cols_plot)) +
    y_scale +
    labs(x = "Ano", y = y_axis_label, title = title_text) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_report() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_blank(),
      legend.position    = "bottom"
    )
  if (!is.null(y_coord)) p <- p + y_coord
  p
}

# ---------------------------------------------------------------------------
# 7.2  plot_stacked_bar_seasons_interleaved()
#      Stacked bar with seasons interleaved on the X axis:
#      Verão = integer year (e.g. 2004), Inverno = year + 0.5 (e.g. 2004.5).
#      Values aggregated across all sampling stations per year x period x group.
#
# Parameters: same as plot_stacked_bar_timeseries; data must have 'periodo' col.
# ---------------------------------------------------------------------------
plot_stacked_bar_seasons_interleaved <- function(
    data,
    y_var        = "abundance",
    fill_var     = "grupo_taxonomico",
    col_map      = col_zoo_groups,
    y_label      = "Abundância total (ind.)",
    legend_title = "Grupo taxonômico",
    y_relative   = FALSE,
    agg_fn       = sum,
    title_text   = "Comparação série histórica 2002 a 2025"
) {
  df <- data %>%
    group_by(ano, periodo, .data[[fill_var]]) %>%
    summarise(value = agg_fn(.data[[y_var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      periodo_norm = normalise_period(periodo),
      x_pos        = ifelse(periodo_norm == "summer",
                            as.numeric(ano),
                            as.numeric(ano) + 0.5)
    )

  if (y_relative) {
    y_axis_label <- paste0(y_label, " (%)")
    bar_pos      <- position_fill(reverse = FALSE)
    y_scale      <- scale_y_continuous(
      labels = function(x) round(x * 100),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0, 0.02))
    )
    y_coord      <- coord_cartesian(ylim = c(0, 1))
  } else {
    y_axis_label <- y_label
    bar_pos      <- position_stack()
    y_scale      <- scale_y_continuous(expand = expansion(mult = c(0, 0.03)))
    y_coord      <- NULL
  }

  groups_present <- unique(df[[fill_var]])
  cols_plot      <- col_map[groups_present]
  missing_cols   <- is.na(cols_plot)
  if (any(missing_cols))
    cols_plot[missing_cols] <- scales::hue_pal()(sum(missing_cols))

  x_int <- sort(unique(as.integer(df$ano)))

  p <- ggplot(df, aes(x = x_pos, y = value, fill = .data[[fill_var]])) +
    geom_bar(stat = "identity", position = bar_pos,
             colour = "black", linewidth = 0.25, width = 0.45) +
    scale_fill_manual(values = cols_plot, name = legend_title,
                      limits = names(cols_plot)) +
    scale_x_continuous(
      breaks = c(x_int, x_int + 0.5),
      labels = c(paste0(x_int, "-V"), paste0(x_int, "-I"))
    ) +
    y_scale +
    labs(x = "Ano  (V: Verão; I: Inverno)",
         y = y_axis_label, title = title_text) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme_report() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_blank(),
      legend.position    = "bottom"
    )
  if (!is.null(y_coord)) p <- p + y_coord
  p
}

# ---------------------------------------------------------------------------
# 7.3  plot_stacked_bar_seasons_panels()
#      Two-panel stacked bar: panel A (Verão, top), panel B (Inverno, bottom).
#      X = years, Y = relative (%) or absolute, aggregated across all stations.
# ---------------------------------------------------------------------------
plot_stacked_bar_seasons_panels <- function(
    data,
    y_var        = "abundance",
    fill_var     = "grupo_taxonomico",
    col_map      = col_zoo_groups,
    y_label      = "Abundância total (ind.)",
    legend_title = "Grupo taxonômico",
    y_relative   = FALSE,
    agg_fn       = sum,
    title_text   = "Comparação série histórica 2002 a 2025"
) {
  df <- data %>%
    group_by(ano, periodo, .data[[fill_var]]) %>%
    summarise(value = agg_fn(.data[[y_var]], na.rm = TRUE), .groups = "drop") %>%
    mutate(
      periodo_norm   = normalise_period(periodo),
      period_display = ifelse(periodo_norm == "summer", "Verão", "Inverno")
    )

  if (y_relative) {
    y_axis_label <- paste0(y_label, " (%)")
    bar_pos      <- position_fill(reverse = FALSE)
    y_scale      <- scale_y_continuous(
      labels = function(x) round(x * 100),
      breaks = seq(0, 1, 0.2),
      expand = expansion(mult = c(0, 0.02))
    )
    y_coord      <- coord_cartesian(ylim = c(0, 1))
  } else {
    y_axis_label <- y_label
    bar_pos      <- position_stack()
    y_scale      <- scale_y_continuous(expand = expansion(mult = c(0, 0.03)))
    y_coord      <- NULL
  }

  groups_present <- unique(df[[fill_var]])
  cols_plot      <- col_map[groups_present]
  missing_cols   <- is.na(cols_plot)
  if (any(missing_cols))
    cols_plot[missing_cols] <- scales::hue_pal()(sum(missing_cols))

  make_season_bar <- function(season_filter, panel_letter) {
    df_sub <- df %>% filter(period_display == season_filter)
    if (nrow(df_sub) == 0) return(NULL)
    p <- ggplot(df_sub, aes(x = factor(ano), y = value, fill = .data[[fill_var]])) +
      geom_bar(stat = "identity", position = bar_pos,
               colour = "black", linewidth = 0.25) +
      scale_fill_manual(values = cols_plot, name = legend_title,
                        limits = names(cols_plot)) +
      y_scale +
      labs(x = "Ano", y = y_axis_label,
           title = paste0(panel_letter, ". ", season_filter)) +
      theme_report() +
      theme(
        axis.text.x        = element_text(angle = 45, hjust = 1),
        panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        panel.grid.major.x = element_blank(),
        legend.position    = "none",
        plot.title         = element_text(face = "bold", hjust = 0, size = 20)
      )
    if (!is.null(y_coord)) p <- p + y_coord
    p
  }

  p_summer <- make_season_bar("Verão",   "A")
  p_winter <- make_season_bar("Inverno", "B")

  p_leg <- ggplot(df, aes(x = factor(ano), y = value, fill = .data[[fill_var]])) +
    geom_bar(stat = "identity") +
    scale_fill_manual(values = cols_plot, name = legend_title,
                      limits = names(cols_plot)) +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    theme(
      legend.position = "bottom",
      legend.key.size = unit(1, "cm"),
      legend.title    = element_text(face = "bold", size = 18),
      legend.text     = element_text(size = 16, face = "bold")
    )
  shared_legend <- cowplot::get_legend(p_leg)

  panels <- Filter(Negate(is.null), list(p_summer, p_winter))
  if (length(panels) == 0) return(NULL)

  wrap_plots(panels, ncol = 1) /
    wrap_elements(shared_legend) +
    plot_layout(heights = c(rep(5, length(panels)), 1)) +
    plot_annotation(title = title_text,
                    theme = theme(plot.title = element_text(face = "bold",
                                                            hjust = 0.5, size = 22)))
}

# ---------------------------------------------------------------------------
# 8.3  plot_boxplot_annual()
#      Annual boxplot with sampling station names on the x-axis.
#      Station labels replace the jittered individual points used in
#      standard boxplots, making it easier to identify outlier stations.
#
# Parameters:
#   data          [data.frame] long-format with columns: station, <y_var>
#                              (optionally: period, ano)
#   y_var         [chr]  column for the numeric variable
#   y_label       [chr]  y-axis label
#   title_text    [chr]  plot title
#   fill_by       [chr]  "period" (summer/winter fill), "year" (viridis),
#                        or NULL (single fill colour)
#   fill_col      [chr]  fill colour used when fill_by = NULL
#   facet_by_year [lgl]  if TRUE: one facet per year
# ---------------------------------------------------------------------------
plot_boxplot_annual <- function(
    data,
    y_var         = "value",
    y_label       = "Value",
    title_text    = "Annual Boxplot",
    fill_by       = NULL,
    fill_col      = "#969696",
    fill_col_map  = NULL,
    legend_title  = NULL,
    facet_by_year = FALSE,
    stations_sel  = NULL
) {
  if (!is.null(stations_sel)) data <- data %>% filter(station %in% stations_sel)
  st_order <- if (!is.null(stations_sel)) intersect(STATION_ORDER, stations_sel) else STATION_ORDER
  df <- data %>%
    filter(!is.na(.data[[y_var]])) %>%
    mutate(station = factor(station, levels = st_order))

  if (is.null(fill_by)) {
    p <- ggplot(df, aes(x = station, y = .data[[y_var]])) +
      geom_boxplot(fill = fill_col, colour = "black",
                   outlier.shape = NA, linewidth = 0.5, width = 0.65)
  } else if (fill_by == "period") {
    df <- df %>% mutate(period = factor(as.character(period),
                                        levels = c("Verão", "Inverno")))
    p  <- ggplot(df, aes(x = station, y = .data[[y_var]], fill = period)) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.4,
                   position = position_dodge(width = 0.8), width = 0.7) +
      scale_fill_manual(values = c("Verão" = col_summer, "Inverno" = col_winter),
                        name = "Período")
  } else if (fill_by == "year") {
    df <- df %>% mutate(ano = factor(ano))
    p  <- ggplot(df, aes(x = station, y = .data[[y_var]], fill = ano)) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.4,
                   position = position_dodge(width = 0.8), width = 0.7) +
      scale_fill_viridis_d(option = "viridis", name = "Ano")
  } else if (!is.null(fill_col_map)) {
    grps_present <- sort(unique(as.character(df[[fill_by]])))
    cols_use     <- fill_col_map[grps_present]
    na_idx       <- is.na(cols_use)
    if (any(na_idx)) cols_use[na_idx] <- scales::hue_pal()(sum(na_idx))
    df <- df %>% mutate(across(all_of(fill_by), ~ factor(.x, levels = grps_present)))
    leg_name <- if (!is.null(legend_title)) legend_title else fill_by
    p  <- ggplot(df, aes(x = station, y = .data[[y_var]],
                         fill = .data[[fill_by]])) +
      geom_boxplot(outlier.shape = NA, linewidth = 0.4,
                   position = position_dodge(width = 0.8), width = 0.7) +
      scale_fill_manual(values = cols_use, name = leg_name)
  } else {
    stop("fill_by must be NULL, 'period', 'year', or a column name with fill_col_map provided.")
  }

  p <- p +
    scale_x_discrete(labels = function(x) x) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Estação de coleta", y = y_label, title = title_text) +
    theme_report() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 20),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_blank()
    )

  if (facet_by_year) p <- p + facet_wrap(~ ano, scales = "free_y")

  p
}

# ---------------------------------------------------------------------------
# 8.4  plot_barplot_annual()
#      Annual bar plot of mean +/- SE for a continuous variable.
#      Bars are grouped by year on the x-axis, optionally coloured by group.
#
# Parameters:
#   data         [data.frame] long-format with columns: ano, <y_var> [, <group_var>]
#   y_var        [chr]  column for the numeric variable
#   group_var    [chr]  column for grouping/fill (e.g. "period", "grupo_taxonomico")
#                       set to NULL for ungrouped bars
#   col_map      [named chr] colours for group levels; NULL = automatic
#   legend_title [chr]  legend title; NULL = uses group_var name
#   y_label      [chr]  y-axis label
#   title_text   [chr]  plot title
#   show_error   [lgl]  draw SE error bars
# ---------------------------------------------------------------------------
plot_barplot_annual <- function(
    data,
    y_var        = "value",
    group_var    = NULL,
    col_map      = NULL,
    legend_title = NULL,
    y_label      = "Valor médio",
    title_text   = "Comparação série histórica 2002 a 2025",
    show_error   = TRUE,
    stations_sel = NULL
) {
  if (!is.null(stations_sel)) data <- data %>% filter(station %in% stations_sel)
  if (is.null(group_var)) {
    df <- data %>%
      group_by(ano) %>%
      summarise(
        mean_val = mean(.data[[y_var]], na.rm = TRUE),
        sd_val   = sd(.data[[y_var]],  na.rm = TRUE),
        n        = sum(!is.na(.data[[y_var]])),
        .groups  = "drop"
      ) %>%
      mutate(se_val = sd_val / sqrt(n))

    p <- ggplot(df, aes(x = factor(ano), y = mean_val)) +
      geom_col(fill = col_summer, colour = "black", linewidth = 0.3, width = 0.7)
    if (show_error)
      p <- p + geom_errorbar(
        aes(ymin = mean_val - se_val, ymax = mean_val + se_val),
        width = 0.25, linewidth = 0.6
      )
  } else {
    df <- data %>%
      group_by(ano, .data[[group_var]]) %>%
      summarise(
        mean_val = mean(.data[[y_var]], na.rm = TRUE),
        sd_val   = sd(.data[[y_var]],  na.rm = TRUE),
        n        = sum(!is.na(.data[[y_var]])),
        .groups  = "drop"
      ) %>%
      mutate(se_val = sd_val / sqrt(n))

    groups_present <- unique(df[[group_var]])
    if (is.null(col_map)) {
      cols_use <- setNames(scales::hue_pal()(length(groups_present)), groups_present)
    } else {
      cols_use <- col_map[groups_present]
      na_idx   <- is.na(cols_use)
      if (any(na_idx)) cols_use[na_idx] <- scales::hue_pal()(sum(na_idx))
    }

    leg_name <- if (!is.null(legend_title)) legend_title else group_var

    p <- ggplot(df, aes(x = factor(ano), y = mean_val,
                        fill = .data[[group_var]])) +
      geom_col(position = position_dodge(0.8), width = 0.7,
               colour = "black", linewidth = 0.3) +
      scale_fill_manual(values = cols_use, name = leg_name)
    if (show_error)
      p <- p + geom_errorbar(
        aes(ymin = mean_val - se_val, ymax = mean_val + se_val,
            group = .data[[group_var]]),
        position = position_dodge(0.8), width = 0.25, linewidth = 0.5
      )
  }

  p +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Ano", y = y_label, title = title_text) +
    theme_report() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 16),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_blank()
    )
}

# ---------------------------------------------------------------------------
# 8.5  plot_diversity_timeseries()
#      Multi-panel line plot: diversity indices per station across years,
#      coloured by season.  One facet per sampling station.
#
# Parameters:
#   div_df     [data.frame] output of calc_diversity_quant() or _qual()
#   indices    [chr] vector of column names to plot
#              valid options: "n_species", "N_total", "shannon",
#                             "margalef", "pielou"
#   title_text [chr] overall plot title
# ---------------------------------------------------------------------------
plot_diversity_timeseries <- function(
    div_df,
    indices    = c("n_species"),
    title_text = "Diversity Over Time"
) {
  df <- div_df %>%
    mutate(
      station = factor(station, levels = STATION_ORDER),
      period  = factor(as.character(period), levels = c("Verão", "Inverno"))
    )

  cols_period   <- c("Verão" = col_summer, "Inverno" = col_winter)
  panel_letters <- LETTERS[seq_along(indices)]

  panels <- lapply(seq_along(indices), function(i) {
    idx <- indices[i]
    if (!idx %in% names(df)) {
      message("  [warning] Column '", idx, "' not found -- skipped.")
      return(NULL)
    }
    y_label <- switch(idx,
      n_species = "Número de espécies",
      N_total   = "Abundância total",
      shannon   = "Diversidade de Shannon-Wiener",
      margalef  = "Riqueza de Margalef",
      pielou    = "Equitabilidade de Pielou",
      idx
    )
    ggplot(df, aes(x = ano, y = .data[[idx]],
                   colour = period,
                   group  = interaction(station, period))) +
      geom_line(linewidth = 0.8, alpha = 0.7) +
      geom_point(size = 2.5, alpha = 0.9) +
      scale_colour_manual(values = cols_period, name = "Período") +
      scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.06))) +
      facet_wrap(~ station, scales = "free_y") +
      labs(x = "Ano", y = y_label,
           title = paste0(panel_letters[i], ". ", y_label)) +
      theme_report(axis_text_size = 12, axis_title_size = 14,
                   strip_size = 13, title_size = 16) +
      theme(
        panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.4),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.2),
        legend.position    = if (i == 1) "bottom" else "none"
      )
  })

  panels <- Filter(Negate(is.null), panels)
  if (length(panels) == 0) return(NULL)

  wrap_plots(panels, ncol = 1) +
    plot_annotation(title = title_text,
                    theme = theme(plot.title = element_text(face = "bold",
                                                            hjust = 0.5, size = 20))) +
    plot_layout(guides = "collect") &
    theme(legend.position = "bottom")
}

# ---------------------------------------------------------------------------
# 8.6  plot_boxplot_labeled_stations()
#      Boxplot grouped by year. Individual station observations are displayed
#      as uppercase station-name text labels so that outliers are identifiable.
#
# Parameters:
#   data         [data.frame] must contain: ano, station, <y_var>
#                             (and 'period' when fill_by = "period")
#   y_var        [chr]  column for the numeric variable
#   y_label      [chr]  y-axis label
#   title_text   [chr]  plot title
#   fill_by      [chr]  "period" (default) or NULL for ungrouped
#   facet_var    [chr]  optional column to facet the plot (e.g. "sediment_type")
#   stations_sel [chr]  optional station subset (NULL = all)
# ---------------------------------------------------------------------------
plot_boxplot_labeled_stations <- function(
    data,
    y_var        = "value",
    y_label      = "Value",
    title_text   = "Distribution by Year",
    fill_by      = "period",
    facet_var    = NULL,
    stations_sel = NULL
) {
  if (!is.null(stations_sel)) data <- data %>% filter(station %in% stations_sel)
  df <- data %>%
    filter(!is.na(.data[[y_var]])) %>%
    mutate(station = toupper(station))

  cols_period <- c("Verão" = col_summer, "Inverno" = col_winter)
  if (!is.null(fill_by) && fill_by == "period") {
    df <- df %>% mutate(
      period = factor(as.character(period), levels = c("Verão", "Inverno"))
    )
    p <- ggplot(df, aes(x = factor(ano), y = .data[[y_var]], fill = period)) +
      geom_boxplot(
        outlier.shape = NA, linewidth = 0.4,
        position = position_dodge(width = 0.8), width = 0.7, alpha = 0.5
      ) +
      geom_text(
        aes(label = station, colour = period, group = period),
        position    = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
        size        = 2.8, fontface = "bold", show.legend = FALSE
      ) +
      scale_fill_manual(values = cols_period, name = "Período") +
      scale_colour_manual(
        values = c("Verão" = "#b87200", "Inverno" = "#1a6b9e"),
        guide  = "none"
      )
  } else {
    p <- ggplot(df, aes(x = factor(ano), y = .data[[y_var]])) +
      geom_boxplot(
        fill = "#969696", colour = "black", outlier.shape = NA,
        linewidth = 0.5, width = 0.65, alpha = 0.5
      ) +
      geom_text(
        aes(label = station),
        position  = position_jitter(width = 0.15),
        size = 2.8, fontface = "bold"
      )
  }

  if (!is.null(facet_var))
    p <- p + facet_wrap(as.formula(paste("~", facet_var)), scales = "free_y")

  p +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.1))) +
    labs(x = "Ano", y = y_label, title = title_text) +
    theme_report() +
    theme(
      axis.text.x        = element_text(angle = 45, hjust = 1, size = 20),
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_blank()
    )
}

# ---------------------------------------------------------------------------
# 8.7  plot_diversity_4panel()
#      Four-panel line plot: mean ± SE of four diversity indices per year,
#      aggregated across sampling stations, with separate lines per season.
#      Panels: A = Número de espécies
#              B = Abundância total
#              C = Diversidade de Shannon-Wiener
#              D = Equitabilidade de Pielou
#
# Parameters:
#   div_df       [data.frame] output of calc_diversity_quant()
#   title_text   [chr] overall plot title
#   stations_sel [chr] optional station subset (NULL = all)
# ---------------------------------------------------------------------------
plot_diversity_4panel <- function(
    div_df,
    title_text   = "Diversity Over Time",
    stations_sel = NULL
) {
  if (!is.null(stations_sel))
    div_df <- div_df %>% filter(station %in% stations_sel)

  df_sum <- div_df %>%
    mutate(period = factor(as.character(period), levels = c("Verão", "Inverno"))) %>%
    group_by(ano, period) %>%
    summarise(
      n_species_m  = mean(n_species, na.rm = TRUE),
      n_species_se = sd(n_species,   na.rm = TRUE) / sqrt(sum(!is.na(n_species))),
      N_total_m    = mean(N_total,   na.rm = TRUE),
      N_total_se   = sd(N_total,     na.rm = TRUE) / sqrt(sum(!is.na(N_total))),
      shannon_m    = mean(shannon,   na.rm = TRUE),
      shannon_se   = sd(shannon,     na.rm = TRUE) / sqrt(sum(!is.na(shannon))),
      pielou_m     = mean(pielou,    na.rm = TRUE),
      pielou_se    = sd(pielou,      na.rm = TRUE) / sqrt(sum(!is.na(pielou))),
      .groups      = "drop"
    )

  cols_period <- c("Verão" = col_summer, "Inverno" = col_winter)

  make_panel <- function(mean_col, se_col, y_label, panel_letter) {
    ggplot(df_sum,
           aes(x = ano, y = .data[[mean_col]],
               colour = period, fill = period, group = period)) +
      geom_ribbon(
        aes(ymin = .data[[mean_col]] - .data[[se_col]],
            ymax = .data[[mean_col]] + .data[[se_col]]),
        alpha = 0.15, colour = NA
      ) +
      geom_line(linewidth = 1) +
      geom_point(size = 2.5) +
      scale_colour_manual(values = cols_period, name = "Período") +
      scale_fill_manual(  values = cols_period, name = "Período") +
      scale_x_continuous(breaks = scales::pretty_breaks(n = 7)) +
      scale_y_continuous(expand = expansion(mult = c(0.02, 0.07))) +
      labs(x = "Ano", y = y_label,
           title = paste0(panel_letter, ". ", y_label)) +
      theme_report(title_size = 18) +
      theme(
        panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
        panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
        panel.grid.minor.x = element_blank(),
        legend.position    = "none"
      )
  }

  pA <- make_panel("n_species_m", "n_species_se",
                   "Número de espécies",        "A")
  pB <- make_panel("N_total_m",   "N_total_se",
                   "Abundância total",            "B")
  pC <- make_panel("shannon_m",   "shannon_se",
                   "Diversidade de Shannon-Wiener",             "C")
  pD <- make_panel("pielou_m",    "pielou_se",
                   "Equitabilidade de Pielou",  "D")

  (pA | pB) / (pC | pD) +
    plot_annotation(
      title = title_text,
      theme = theme(plot.title = element_text(face = "bold",
                                              hjust = 0.5, size = 22))
    ) +
    plot_layout(guides = "collect") &
    theme(
      legend.position = "bottom",
      legend.title    = element_text(face = "bold", size = 18),
      legend.text     = element_text(size = 16, face = "bold")
    )
}

# ==============================================================================
# SECTION 10: GENERATE PLOTS
# ==============================================================================

create_output_dirs(output_folder)

# ---------------------------------------------------------------------------
# Helper: generate and save both all-stations and current-stations versions.
# fn      : plotting function (must accept `stations_sel` parameter)
# fn_args : named list of arguments (without stations_sel)
# fname   : label used in build_filename()
# ---------------------------------------------------------------------------
save_both_versions <- function(fn, fn_args, fname, data_type,
                               height       = PLOT_HEIGHT,
                               width        = PLOT_WIDTH,
                               station_sets = list(
                                 list(sel = CURRENT_STATIONS, tag = "current_stations")
                               )) {
  for (ss in station_sets) {
    p <- tryCatch(
      do.call(fn, c(fn_args, list(stations_sel = ss$sel))),
      error = function(e) { message("  [error] ", e$message); NULL }
    )
    save_plot(p, build_filename(fname, data_type = data_type,
                                station_set = ss$tag),
              height = height, width = width)
  }
}

# ---------------------------------------------------------------------------
# PLOTS_TO_RUN
# Comment/uncomment entries to suppress entire plot categories.
# A category is generated only when its name appears in BOTH this vector
# AND the 'plots' argument of save_univariate_plots() / save_stacked_plots().
# ---------------------------------------------------------------------------
PLOTS_TO_RUN <- c(
  # Universal univariate types (apply to every save_univariate_plots() call)
  "boxplot_stations",
  "barplot_annual",
  "barplot_seasons",
  "boxplot_labeled_stations",
  # Stacked bar types (apply to every save_stacked_plots() call)
  "stacked_timeseries",
  "stacked_seasons_interleaved",
  "stacked_seasons_panels",
  # Zoobenthos-specific types (checked directly in Section 10)
  "richness_boxplot_stations",
  "diversity_timeseries",
  "diversity_4panel",
  "richness_timeseries"
)

# ---------------------------------------------------------------------------
# save_univariate_plots()
# Generates boxplot, barplot, and labeled-boxplot outputs for a single
# continuous response variable, calling save_both_versions() for each
# requested plot type that is active in PLOTS_TO_RUN.
#
# plots:           character vector of types to request for this call:
#   "boxplot_stations"         -> plot_boxplot_annual()
#   "barplot_annual"           -> plot_barplot_annual() (grouped or ungrouped)
#   "barplot_seasons"          -> plot_barplot_annual(group_var = "period")
#   "boxplot_labeled_stations" -> plot_boxplot_labeled_stations()
# fname_prefix:    optional string prepended to the output file base name
#                  (e.g. "density" -> "density_boxplot_stations_quanti_...").
# ---------------------------------------------------------------------------
save_univariate_plots <- function(
    data,
    data_type,
    y_var,
    y_label,
    title_text,
    plots            = c("boxplot_stations", "barplot_annual",
                         "barplot_seasons", "boxplot_labeled_stations"),
    fill_by          = "period",
    fill_col_map     = NULL,
    legend_title     = NULL,
    group_var_annual = NULL,
    col_map_annual   = NULL,
    leg_title_annual = NULL,
    facet_var        = NULL,
    fname_prefix     = NULL,
    height           = PLOT_HEIGHT,
    width            = PLOT_WIDTH,
    height_labeled   = PLOT_HEIGHT,
    station_sets     = list(list(sel = CURRENT_STATIONS, tag = "current_stations"))
) {
  active <- intersect(plots, PLOTS_TO_RUN)
  if (length(active) == 0) return(invisible(NULL))

  mk_fname <- function(base)
    if (!is.null(fname_prefix)) paste0(fname_prefix, "_", base) else base

  if ("boxplot_stations" %in% active)
    save_both_versions(
      fn      = plot_boxplot_annual,
      fn_args = list(data = data, y_var = y_var, y_label = y_label,
                     title_text = title_text, fill_by = fill_by,
                     fill_col_map = fill_col_map, legend_title = legend_title),
      fname        = mk_fname("boxplot_stations"),
      data_type    = data_type, height = height, width = width,
      station_sets = station_sets
    )

  if ("barplot_annual" %in% active)
    save_both_versions(
      fn      = plot_barplot_annual,
      fn_args = list(data = data, y_var = y_var, y_label = y_label,
                     title_text = title_text, group_var = group_var_annual,
                     col_map = col_map_annual, legend_title = leg_title_annual),
      fname        = mk_fname("barplot_annual"),
      data_type    = data_type, height = height, width = width,
      station_sets = station_sets
    )

  if ("barplot_seasons" %in% active)
    save_both_versions(
      fn      = plot_barplot_annual,
      fn_args = list(data = data, y_var = y_var, y_label = y_label,
                     title_text = title_text, group_var = "period",
                     col_map      = c("Verão" = col_summer, "Inverno" = col_winter),
                     legend_title = "Período"),
      fname        = mk_fname("barplot_seasons"),
      data_type    = data_type, height = height, width = width,
      station_sets = station_sets
    )

  if ("boxplot_labeled_stations" %in% active)
    save_both_versions(
      fn      = plot_boxplot_labeled_stations,
      fn_args = list(data = data, y_var = y_var, y_label = y_label,
                     title_text = title_text, facet_var = facet_var),
      fname        = mk_fname("boxplot_labeled_stations"),
      data_type    = data_type, height = height_labeled, width = width,
      station_sets = station_sets
    )
}

# ---------------------------------------------------------------------------
# save_stacked_plots()
# Generates stacked bar time-series outputs. Only types listed in PLOTS_TO_RUN
# are generated.
#
# plots:        character vector of types to request for this call:
#   "stacked_timeseries"          -> plot_stacked_bar_timeseries()
#   "stacked_seasons_interleaved" -> plot_stacked_bar_seasons_interleaved()
#   "stacked_seasons_panels"      -> plot_stacked_bar_seasons_panels()
# fname_prefix: string prepended to the output file base name.
# fname_suffix: string appended to the output file base name (e.g. "absolute",
#               "relative") to distinguish multiple calls for the same data.
# ---------------------------------------------------------------------------
save_stacked_plots <- function(
    data,
    data_type,
    y_var,
    fill_var,
    col_map,
    y_label,
    legend_title,
    title_text,
    y_relative    = FALSE,
    agg_fn        = sum,
    plots         = c("stacked_timeseries", "stacked_seasons_interleaved",
                      "stacked_seasons_panels"),
    fname_prefix  = NULL,
    fname_suffix  = NULL,
    height        = PLOT_HEIGHT,
    width         = PLOT_WIDTH,
    height_panels = 14,
    stations_sel  = CURRENT_STATIONS,
    station_set   = "current_stations"
) {
  active <- intersect(plots, PLOTS_TO_RUN)
  if (length(active) == 0) return(invisible(NULL))

  if (!is.null(stations_sel) && "station" %in% names(data))
    data <- data %>% filter(station %in% stations_sel)

  common_args <- list(
    data         = data,      y_var        = y_var,   fill_var     = fill_var,
    col_map      = col_map,   y_label      = y_label, legend_title = legend_title,
    y_relative   = y_relative, agg_fn      = agg_fn,  title_text   = title_text
  )

  mk_fname <- function(base) {
    result <- base
    if (!is.null(fname_prefix)) result <- paste0(fname_prefix, "_", result)
    if (!is.null(fname_suffix)) result <- paste0(result, "_", fname_suffix)
    result
  }

  if ("stacked_timeseries" %in% active)
    save_plot(
      do.call(plot_stacked_bar_timeseries, common_args),
      build_filename(mk_fname("stacked_timeseries"), data_type = data_type,
                     station_set = station_set),
      height = height, width = width
    )

  if ("stacked_seasons_interleaved" %in% active)
    save_plot(
      do.call(plot_stacked_bar_seasons_interleaved, common_args),
      build_filename(mk_fname("stacked_seasons_interleaved"), data_type = data_type,
                     station_set = station_set),
      height = height, width = width
    )

  if ("stacked_seasons_panels" %in% active)
    save_plot(
      do.call(plot_stacked_bar_seasons_panels, common_args),
      build_filename(mk_fname("stacked_seasons_panels"), data_type = data_type,
                     station_set = station_set),
      height = height_panels, width = width
    )
}

# ---------------------------------------------------------------------------
# DIAGNÓSTICO: Barras relativas ausentes
#
# Identifica anos/períodos onde a soma da variável Y é 0 ou negativa nos
# conjuntos de dados dos gráficos de proporção. Quando a soma de todos os
# grupos num determinado ano é 0, position_fill() produz 0/0 = NaN e a
# barra não é renderizada (aparece ausente no gráfico).
#
# Causa mais comum: anos sem registros no arquivo de dados de entrada.
# Os anos sem dados não são um erro de código; o gráfico está correto.
# Barras realmente problemáticas seriam causadas por valores negativos ou
# duplicatas não esperadas no pipeline de importação.
#
# O relatório é salvo em: results/tables/diagnostico_barras_relativas.xlsx
# ---------------------------------------------------------------------------
.diag_stacked <- function(data, y_var, grp_var, label, per_col = "periodo") {
  x_cols  <- intersect(c("ano", per_col), names(data))
  agg_var <- c(x_cols, grp_var)
  data %>%
    mutate(ano = as.integer(ano)) %>%
    group_by(across(all_of(agg_var))) %>%
    summarise(total = sum(.data[[y_var]], na.rm = TRUE), .groups = "drop") %>%
    group_by(across(all_of(x_cols))) %>%
    summarise(
      soma_grupos  = sum(total,       na.rm = TRUE),
      grupos_zeros = sum(total == 0,  na.rm = TRUE),
      grupos_na    = sum(is.na(total)),
      .groups      = "drop"
    ) %>%
    mutate(
      dataset  = label,
      situacao = dplyr::case_when(
        soma_grupos <  0 ~ "PROBLEMA: valor negativo (possível excesso de 100%)",
        soma_grupos == 0 ~ "AUSENTE: soma = 0 — sem dados neste ano/período",
        TRUE             ~ "OK"
      )
    ) %>%
    select(dataset, everything())
}

diag_df <- bind_rows(
  .diag_stacked(abundance_by_group,    "abundance",  "grupo_taxonomico",
                "Zoobentos quantitativo — abundância"),
  .diag_stacked(zoo_qual_long,          "presence",   "grupo_taxonomico",
                "Zoobentos qualitativo — presença"),
  .diag_stacked(algae_biomass_by_group, "biomass",    "grupo_taxonomico",
                "Biomassa de algas"),
  .diag_stacked(algae_occ_long,         "occurrence", "grupo_taxonomico",
                "Ocorrência de algas")
)

# Augment: add rows for year-season combinations completely absent from each dataset
.add_absent <- function(diag_result, data, label, per_col = "periodo") {
  if (!per_col %in% names(data)) return(diag_result)
  all_combos <- expand.grid(
    ano     = sort(unique(as.integer(data$ano))),
    periodo = sort(unique(data[[per_col]])),
    stringsAsFactors = FALSE
  )
  names(all_combos)[2] <- per_col
  present <- diag_result %>% filter(dataset == label) %>%
    select(ano, any_of(per_col))
  absent  <- anti_join(all_combos, present, by = c("ano", per_col)) %>%
    mutate(
      dataset      = label,
      soma_grupos  = NA_real_,
      grupos_zeros = NA_integer_,
      grupos_na    = NA_integer_,
      situacao     = "AUSENTE: ano/período sem linhas no dataset"
    ) %>%
    select(dataset, everything())
  bind_rows(diag_result, absent)
}

diag_df <- diag_df %>%
  .add_absent(abundance_by_group,    "Zoobentos quantitativo — abundância") %>%
  .add_absent(zoo_qual_long,          "Zoobentos qualitativo — presença") %>%
  .add_absent(algae_biomass_by_group, "Biomassa de algas") %>%
  .add_absent(algae_occ_long,         "Ocorrência de algas") %>%
  arrange(dataset, ano, periodo)

{
  wb_d <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb_d, "Problemas_e_ausencias")
  openxlsx::addWorksheet(wb_d, "Todos_os_anos")
  openxlsx::writeData(wb_d, "Problemas_e_ausencias",
                      diag_df %>% filter(situacao != "OK"))
  openxlsx::writeData(wb_d, "Todos_os_anos", diag_df)
  openxlsx::saveWorkbook(
    wb_d,
    file.path(output_folder, "tables", "diagnostico_barras_relativas.xlsx"),
    overwrite = TRUE
  )
}
message("  [diagnostic] Relatório: tables/diagnostico_barras_relativas.xlsx — ",
        nrow(diag_df %>% filter(situacao != "OK")), " ocorrência(s) identificada(s).")

# ---------------------------------------------------------------------------
# 10.1  Granulometry
# ---------------------------------------------------------------------------

save_stacked_plots(
  data         = granulometry_long,
  data_type    = "granulometry",
  y_var        = "percentage",
  fill_var     = "sediment_type",
  col_map      = col_sediment,
  y_label      = "Porcentagem média (%)",
  legend_title = "Granulometria",
  title_text   = "Série histórica de 2002 a 2025 da granulometria",
  y_relative   = FALSE,
  agg_fn       = mean
)

save_univariate_plots(
  data             = granulometry_long,
  data_type        = "granulometry",
  y_var            = "percentage",
  y_label          = "Porcentagem (%)",
  title_text       = "Série histórica de 2002 a 2025 da granulometria",
  fill_by          = "sediment_type",
  fill_col_map     = col_sediment,
  legend_title     = "Granulometria",
  group_var_annual = "sediment_type",
  col_map_annual   = col_sediment,
  leg_title_annual = "Granulometria",
  facet_var        = "sediment_type",
  height_labeled   = 16
)

# ---------------------------------------------------------------------------
# 10.2  Algae biomass
# ---------------------------------------------------------------------------

# Full-year stacked timeseries (absolute + relative)
save_stacked_plots(
  data         = algae_biomass_by_group,
  data_type    = "algae_biomass",
  y_var        = "biomass",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Biomassa total",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica de 2002 a 2025 da biomassa das algas",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute"
)

save_stacked_plots(
  data         = algae_biomass_by_group,
  data_type    = "algae_biomass",
  y_var        = "biomass",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Biomassa relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica de 2002 a 2025 da biomassa das algas",
  y_relative   = TRUE,
  fname_suffix = "relative"
)

save_univariate_plots(
  data       = algae_biomass_total,
  data_type  = "algae_biomass",
  y_var      = "total_biomass",
  y_label    = "Biomassa total",
  title_text = "Série histórica de 2002 a 2025 da biomassa das algas"
)

# ---------------------------------------------------------------------------
# 10.3  Algae occurrence (species richness)
# ---------------------------------------------------------------------------

# Full-year stacked timeseries (absolute + relative) -- current stations only
save_stacked_plots(
  data         = algae_occ_species_year_current,
  data_type    = "algae",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Número de espécies",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica fitobentônica de 2002 a 2025",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute"
)

save_stacked_plots(
  data         = algae_occ_species_year_current,
  data_type    = "algae",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica fitobentônica de 2002 a 2025",
  y_relative   = TRUE,
  plots        = "stacked_timeseries",
  fname_suffix = "relative"
)

# Season-split stacked bars (relative) -- current stations only
save_stacked_plots(
  data         = algae_occ_species_period_current,
  data_type    = "algae",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica fitobentônica de 2002 a 2025",
  y_relative   = TRUE,
  plots        = c("stacked_seasons_interleaved", "stacked_seasons_panels")
)

save_univariate_plots(
  data       = algae_richness,
  data_type  = "algae",
  y_var      = "richness",
  y_label    = "Número de espécies",
  title_text = "Série histórica fitobentônica de 2002 a 2025"
)

# ---------------------------------------------------------------------------
# 10.4  Zoobenthos quantitative (abundance)
# ---------------------------------------------------------------------------

# Stacked bars -- abundance (absolute: timeseries + interleaved; relative: all three)
save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "abundance",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Abundância total",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
  y_relative   = FALSE,
  plots        = c("stacked_timeseries", "stacked_seasons_interleaved"),
  fname_suffix = "absolute"
)

save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "abundance",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Abundância relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
  y_relative   = TRUE,
  fname_suffix = "relative"
)

# Univariate -- total abundance
save_univariate_plots(
  data       = zoo_quant_abundance,
  data_type  = "quanti",
  y_var      = "total_abundance",
  y_label    = "Abundância total",
  title_text = "Série histórica zoobentônica (quantitativa) de 2002 a 2025"
)

# Richness boxplot
if ("richness_boxplot_stations" %in% PLOTS_TO_RUN)
  save_both_versions(
    fn      = plot_boxplot_annual,
    fn_args = list(data = diversity_quant, y_var = "n_species",
                   y_label      = "Número de espécies",
                   title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
                   fill_by      = "period"),
    fname     = "richness_boxplot_stations",
    data_type = "quanti"
  )

# Diversity time-series (all indices)
if ("diversity_timeseries" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_timeseries(
      div_df     = diversity_quant %>% filter(station %in% CURRENT_STATIONS),
      indices    = c("n_species", "shannon", "margalef", "pielou"),
      title_text = "Série histórica zoobentônica (quantitativa) de 2002 a 2025"
    ),
    build_filename("diversity_timeseries", data_type = "quanti",
                   station_set = "current_stations"),
    height = 22, width = 20
  )

# Diversity 4-panel: n_species / N_total / Shannon / Pielou (mean ± SE by season)
if ("diversity_4panel" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_4panel(
      div_df       = diversity_quant,
      title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
      stations_sel = CURRENT_STATIONS
    ),
    build_filename("diversity_4panel", data_type = "quanti",
                   station_set = "current_stations"),
    height = 14, width = 18
  )

# Stacked bars -- density (ind./m², absolute only)
save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "density",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Densidade (ind./m²)",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
  y_relative   = FALSE,
  agg_fn       = mean,
  fname_prefix = "density",
  fname_suffix = "absolute"
)

# Univariate -- density
save_univariate_plots(
  data         = zoo_quant_abundance,
  data_type    = "quanti",
  y_var        = "density",
  y_label      = "Densidade (ind./m²)",
  title_text   = "Série histórica zoobentônica (quantitativa) de 2002 a 2025",
  fname_prefix = "density"
)

# ---------------------------------------------------------------------------
# 10.5  Zoobenthos qualitative (presence / absence)
# ---------------------------------------------------------------------------

# Full-year stacked timeseries (absolute + relative) -- current stations only
save_stacked_plots(
  data         = zoo_qual_species_year_current,
  data_type    = "quali",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Número de espécies",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (qualitativa) de 2002 a 2025",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute"
)

save_stacked_plots(
  data         = zoo_qual_species_year_current,
  data_type    = "quali",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (qualitativa) de 2002 a 2025",
  y_relative   = TRUE,
  plots        = "stacked_timeseries",
  fname_suffix = "relative"
)

# Season-split stacked bars (relative) -- current stations only
save_stacked_plots(
  data         = zoo_qual_species_period_current,
  data_type    = "quali",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica (qualitativa) de 2002 a 2025",
  y_relative   = TRUE,
  plots        = c("stacked_seasons_interleaved", "stacked_seasons_panels")
)

# Richness boxplot
if ("richness_boxplot_stations" %in% PLOTS_TO_RUN)
  save_both_versions(
    fn      = plot_boxplot_annual,
    fn_args = list(data = diversity_qual, y_var = "n_species",
                   y_label      = "Número de espécies",
                   title_text   = "Série histórica zoobentônica (qualitativa) de 2002 a 2025",
                   fill_by      = "period"),
    fname     = "richness_boxplot_stations",
    data_type = "quali"
  )

# Univariate -- richness (barplot_annual, barplot_seasons, boxplot_labeled_stations)
save_univariate_plots(
  data       = zoo_qual_richness,
  data_type  = "quali",
  y_var      = "richness",
  y_label    = "Número de espécies",
  title_text = "Série histórica zoobentônica (qualitativa) de 2002 a 2025",
  plots      = c("barplot_annual", "barplot_seasons", "boxplot_labeled_stations")
)

# Richness time-series
if ("richness_timeseries" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_timeseries(
      div_df     = diversity_qual %>% filter(station %in% CURRENT_STATIONS),
      indices    = c("n_species"),
      title_text = "Série histórica zoobentônica (qualitativa) de 2002 a 2025"
    ),
    build_filename("richness_timeseries", data_type = "quali",
                   station_set = "current_stations"),
    height = 8, width = 20
  )
# ==============================================================================
# SECTION 10.6: OLD STATIONS (A6, G5, L5) — EARLY CAMPAIGN DATA
# All plots here are filtered to OLD_STATIONS only and saved with the
# "old_stations" tag so they never overwrite current-station outputs.
# ==============================================================================

OLD_SETS <- list(list(sel = OLD_STATIONS, tag = "old_stations"))

# --- Granulometry (old stations) -------------------------------------------
save_stacked_plots(
  data         = granulometry_long,
  data_type    = "granulometry",
  y_var        = "percentage",
  fill_var     = "sediment_type",
  col_map      = col_sediment,
  y_label      = "Porcentagem média (%)",
  legend_title = "Granulometria",
  title_text   = "Série histórica de 2002 a 2025 da granulometria (A6, G5, L5)",
  y_relative   = FALSE,
  agg_fn       = mean,
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_univariate_plots(
  data             = granulometry_long,
  data_type        = "granulometry",
  y_var            = "percentage",
  y_label          = "Porcentagem (%)",
  title_text       = "Série histórica de 2002 a 2025 da granulometria (A6, G5, L5)",
  fill_by          = "sediment_type",
  fill_col_map     = col_sediment,
  legend_title     = "Granulometria",
  group_var_annual = "sediment_type",
  col_map_annual   = col_sediment,
  leg_title_annual = "Granulometria",
  facet_var        = "sediment_type",
  height_labeled   = 16,
  station_sets     = OLD_SETS
)

# --- Algae biomass (old stations) ------------------------------------------
save_stacked_plots(
  data         = algae_biomass_by_group,
  data_type    = "algae_biomass",
  y_var        = "biomass",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Biomassa total",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica de 2002 a 2025 da biomassa das algas (A6, G5, L5)",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute",
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_stacked_plots(
  data         = algae_biomass_by_group,
  data_type    = "algae_biomass",
  y_var        = "biomass",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Biomassa relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica de 2002 a 2025 da biomassa das algas (A6, G5, L5)",
  y_relative   = TRUE,
  fname_suffix = "relative",
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_univariate_plots(
  data         = algae_biomass_total,
  data_type    = "algae_biomass",
  y_var        = "total_biomass",
  y_label      = "Biomassa total",
  title_text   = "Série histórica de 2002 a 2025 da biomassa das algas (A6, G5, L5)",
  station_sets = OLD_SETS
)

# --- Algae occurrence (old stations) ---------------------------------------
save_stacked_plots(
  data         = algae_occ_species_year_old,
  data_type    = "algae",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Número de espécies",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica fitobentônica de 2002 a 2025 (A6, G5, L5)",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute",
  station_set  = "old_stations"
)

save_stacked_plots(
  data         = algae_occ_species_period_old,
  data_type    = "algae",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_algae_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica fitobentônica de 2002 a 2025 (A6, G5, L5)",
  y_relative   = TRUE,
  plots        = c("stacked_seasons_interleaved", "stacked_seasons_panels"),
  station_set  = "old_stations"
)

save_univariate_plots(
  data         = algae_richness,
  data_type    = "algae",
  y_var        = "richness",
  y_label      = "Número de espécies",
  title_text   = "Série histórica fitobentônica de 2002 a 2025 (A6, G5, L5)",
  station_sets = OLD_SETS
)

# --- Zoobenthos quantitative (old stations) --------------------------------
save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "abundance",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Abundância total",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
  y_relative   = FALSE,
  plots        = c("stacked_timeseries", "stacked_seasons_interleaved"),
  fname_suffix = "absolute",
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "abundance",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Abundância relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
  y_relative   = TRUE,
  fname_suffix = "relative",
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_univariate_plots(
  data         = zoo_quant_abundance,
  data_type    = "quanti",
  y_var        = "total_abundance",
  y_label      = "Abundância total",
  title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
  station_sets = OLD_SETS
)

if ("richness_boxplot_stations" %in% PLOTS_TO_RUN)
  save_both_versions(
    fn      = plot_boxplot_annual,
    fn_args = list(data = diversity_quant, y_var = "n_species",
                   y_label    = "Número de espécies",
                   title_text = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
                   fill_by    = "period"),
    fname        = "richness_boxplot_stations",
    data_type    = "quanti",
    station_sets = OLD_SETS
  )

if ("diversity_timeseries" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_timeseries(
      div_df     = diversity_quant %>% filter(station %in% OLD_STATIONS),
      indices    = c("n_species", "shannon", "margalef", "pielou"),
      title_text = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)"
    ),
    build_filename("diversity_timeseries", data_type = "quanti",
                   station_set = "old_stations"),
    height = 12, width = 20
  )

if ("diversity_4panel" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_4panel(
      div_df       = diversity_quant,
      title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
      stations_sel = OLD_STATIONS
    ),
    build_filename("diversity_4panel", data_type = "quanti",
                   station_set = "old_stations"),
    height = 14, width = 18
  )

save_stacked_plots(
  data         = abundance_by_group,
  data_type    = "quanti",
  y_var        = "density",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Densidade (ind./m\u00b2)",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
  y_relative   = FALSE,
  agg_fn       = mean,
  fname_prefix = "density",
  fname_suffix = "absolute",
  stations_sel = OLD_STATIONS,
  station_set  = "old_stations"
)

save_univariate_plots(
  data         = zoo_quant_abundance,
  data_type    = "quanti",
  y_var        = "density",
  y_label      = "Densidade (ind./m\u00b2)",
  title_text   = "Série histórica zoobentônica quantitativa de 2002 a 2025 (A6, G5, L5)",
  fname_prefix = "density",
  station_sets = OLD_SETS
)

# --- Zoobenthos qualitative (old stations) ---------------------------------
save_stacked_plots(
  data         = zoo_qual_species_year_old,
  data_type    = "quali",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Número de espécies",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica qualitativa de 2002 a 2025 (A6, G5, L5)",
  y_relative   = FALSE,
  plots        = "stacked_timeseries",
  fname_suffix = "absolute",
  station_set  = "old_stations"
)

save_stacked_plots(
  data         = zoo_qual_species_period_old,
  data_type    = "quali",
  y_var        = "n_species",
  fill_var     = "grupo_taxonomico",
  col_map      = col_zoo_groups,
  y_label      = "Riqueza relativa",
  legend_title = "Grupo taxonômico",
  title_text   = "Série histórica zoobentônica qualitativa de 2002 a 2025 (A6, G5, L5)",
  y_relative   = TRUE,
  plots        = c("stacked_seasons_interleaved", "stacked_seasons_panels"),
  station_set  = "old_stations"
)

if ("richness_boxplot_stations" %in% PLOTS_TO_RUN)
  save_both_versions(
    fn      = plot_boxplot_annual,
    fn_args = list(data = diversity_qual, y_var = "n_species",
                   y_label    = "Número de espécies",
                   title_text = "Série histórica zoobentônica qualitativa de 2002 a 2025 (A6, G5, L5)",
                   fill_by    = "period"),
    fname        = "richness_boxplot_stations",
    data_type    = "quali",
    station_sets = OLD_SETS
  )

save_univariate_plots(
  data         = zoo_qual_richness,
  data_type    = "quali",
  y_var        = "richness",
  y_label      = "Número de espécies",
  title_text   = "Série histórica zoobentônica qualitativa de 2002 a 2025 (A6, G5, L5)",
  plots        = c("barplot_annual", "barplot_seasons", "boxplot_labeled_stations"),
  station_sets = OLD_SETS
)

if ("richness_timeseries" %in% PLOTS_TO_RUN)
  save_plot(
    plot_diversity_timeseries(
      div_df     = diversity_qual %>% filter(station %in% OLD_STATIONS),
      indices    = c("n_species"),
      title_text = "Série histórica zoobentônica qualitativa de 2002 a 2025 (A6, G5, L5)"
    ),
    build_filename("richness_timeseries", data_type = "quali",
                   station_set = "old_stations"),
    height = 8, width = 20
  )

# ==============================================================================
# SECTION 11: EXPORT TABLES
# ==============================================================================

# Diversity -- quantitative
save_table(diversity_quant,
           build_filename("diversity_by_station",      data_type = "quanti", ext = "xlsx"))
save_table(div_quant_by_station,
           build_filename("diversity_summary_station", data_type = "quanti", ext = "xlsx"))
save_table(div_quant_by_period,
           build_filename("diversity_summary_period",  data_type = "quanti", ext = "xlsx"))
save_table(div_quant_by_year,
           build_filename("diversity_summary_year",    data_type = "quanti", ext = "xlsx"))

# Diversity -- qualitative
save_table(diversity_qual,
           build_filename("diversity_by_station",      data_type = "quali", ext = "xlsx"))
save_table(div_qual_by_station,
           build_filename("diversity_summary_station", data_type = "quali", ext = "xlsx"))
save_table(div_qual_by_period,
           build_filename("diversity_summary_period",  data_type = "quali", ext = "xlsx"))
save_table(div_qual_by_year,
           build_filename("diversity_summary_year",    data_type = "quali", ext = "xlsx"))

# ==============================================================================
# SECTION 11.5: CURVAS DO COLETOR (espécies acumuladas por amostra)
#
# Gráficos gerados:
#   11.5.1 — Cronológica única: todas as estações + todos os anos.
#   11.5.2 — Cronológica painel por estação amostral (CURRENT_STATIONS).
#   11.5.3 — Aleatória única: todas as estações + todos os anos (média ± SE).
#   11.5.4 — Aleatória painel por estação amostral.
#   11.5.5 — Painel combinado: cronológica + aleatória lado a lado.
#
# Fonte de dados:
#   Zoo qualitativo  -> zoo_qual_matrix
#   Algas ocorrência -> algae_occ_matrix
# ==============================================================================

# ---------------------------------------------------------------------------
# 11.5.0  Helper: curva do coletor → data frame tidy
# ---------------------------------------------------------------------------
.collector_df <- function(wide_df,
                          id_cols  = c("ano", "periodo", "station"),
                          stations = CURRENT_STATIONS) {
  if (!is.null(stations) && "station" %in% names(wide_df))
    wide_df <- wide_df %>% filter(station %in% stations)
  # Sort samples chronologically so accumulation follows real collection order
  sort_key <- paste0(
    sprintf("%04d", as.integer(wide_df$ano)),
    "_",
    ifelse(normalise_period(wide_df$periodo) == "summer", "1", "2")
  )
  wide_df <- wide_df[order(sort_key), ]
  comm <- wide_df %>% select(-all_of(id_cols)) %>% as.matrix()
  keep <- rowSums(comm) > 0
  comm <- comm[keep, , drop = FALSE]
  if (nrow(comm) < 2L) return(NULL)
  sp <- vegan::specaccum(comm, method = "collector")
  tibble(
    sites   = sp$sites,
    richness = sp$richness
  )
}

# Per-station version: returns a list of tidy data frames, one per station
.collector_by_station <- function(wide_df,
                                   id_cols  = c("ano", "periodo", "station"),
                                   stations = CURRENT_STATIONS) {
  purrr::map(stations, function(st) {
    df_st <- wide_df %>% filter(station == st)
    sort_key <- paste0(
      sprintf("%04d", as.integer(df_st$ano)),
      "_",
      ifelse(normalise_period(df_st$periodo) == "summer", "1", "2")
    )
    df_st <- df_st[order(sort_key), ]
    comm  <- df_st %>% select(-all_of(id_cols)) %>% as.matrix()
    keep  <- rowSums(comm) > 0
    comm  <- comm[keep, , drop = FALSE]
    if (nrow(comm) < 2L) return(NULL)
    sp <- vegan::specaccum(comm, method = "collector")
    tibble(station = st, sites = sp$sites, richness = sp$richness)
  }) %>%
    purrr::discard(is.null) %>%
    bind_rows()
}

# ---------------------------------------------------------------------------
# 11.5.1  Curva única — todas as estações e todos os anos
# ---------------------------------------------------------------------------
# Zoo qualitativo
.zql_all  <- .collector_df(zoo_qual_matrix)
# Algas ocorrência
.ao_all   <- .collector_df(algae_occ_matrix)

if (!is.null(.zql_all) && !is.null(.ao_all)) {
  .acc_all <- bind_rows(
    .zql_all %>% mutate(dataset = "Zoobentos qualitativo"),
    .ao_all  %>% mutate(dataset = "Ocorrência de algas")
  )
  p_acc_all <- ggplot(.acc_all,
                      aes(x = sites, y = richness, colour = dataset)) +
    geom_step(linewidth = 1.2) +
    scale_colour_manual(
      values = c("Zoobentos qualitativo" = "#003f97",
                 "Ocorrência de algas"   = "#32CD32"),
      name   = "Conjunto de dados"
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 8)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 8),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(
      x     = "Número de amostras (ordem cronológica)",
      y     = "Riqueza acumulada (nº de espécies)",
      title = "Curva do coletor — todas as estações e anos (2002–2025)"
    ) +
    theme_report() +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      legend.position = "bottom"
    )
  save_plot(p_acc_all,
            build_filename("collector_curve_all"),
            height = 10, width = 14)
}

# ---------------------------------------------------------------------------
# 11.5.2  Painel por estação amostral (CURRENT_STATIONS)
# ---------------------------------------------------------------------------
.zql_st <- .collector_by_station(zoo_qual_matrix)
.ao_st  <- .collector_by_station(algae_occ_matrix)

if (nrow(.zql_st) > 0L && nrow(.ao_st) > 0L) {
  .acc_st <- bind_rows(
    .zql_st %>% mutate(dataset = "Zoobentos qualitativo"),
    .ao_st  %>% mutate(dataset = "Ocorrência de algas")
  ) %>%
    mutate(station = factor(station, levels = CURRENT_STATIONS))

  p_acc_st <- ggplot(.acc_st,
                     aes(x = sites, y = richness, colour = dataset)) +
    geom_step(linewidth = 0.9) +
    facet_wrap(~ station, scales = "free") +
    scale_colour_manual(
      values = c("Zoobentos qualitativo" = "#003f97",
                 "Ocorrência de algas"   = "#32CD32"),
      name   = "Conjunto de dados"
    ) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5),
                       expand = expansion(mult = c(0, 0.06))) +
    labs(
      x     = "Número de amostras",
      y     = "Riqueza acumulada",
      title = "Curva do coletor por estação amostral (2002–2025)"
    ) +
    theme_report(axis_text_size = 13, axis_title_size = 15,
                 strip_size = 14, title_size = 18) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      legend.position = "bottom"
    )
  save_plot(p_acc_st,
            build_filename("collector_curve_by_station"),
            height = 16, width = 20)
}

# ---------------------------------------------------------------------------
# 11.5.0b  Helper: curva ALEATÓRIA → data frame tidy (média ± SE)
# ---------------------------------------------------------------------------

# Global random accumulation
.random_df <- function(wide_df,
                       id_cols      = c("ano", "periodo", "station"),
                       stations     = CURRENT_STATIONS,
                       permutations = 999L) {
  if (!is.null(stations) && "station" %in% names(wide_df))
    wide_df <- wide_df %>% filter(station %in% stations)
  comm <- wide_df %>% select(-all_of(id_cols)) %>% as.matrix()
  keep <- rowSums(comm) > 0
  comm <- comm[keep, , drop = FALSE]
  if (nrow(comm) < 2L) return(NULL)
  sp <- vegan::specaccum(comm, method = "random",
                         permutations = permutations)
  tibble(
    sites    = sp$sites,
    richness = sp$richness,
    sd       = sp$sd,
    se       = sp$sd / sqrt(permutations)
  )
}

# Per-station random accumulation
.random_by_station <- function(wide_df,
                                id_cols      = c("ano", "periodo", "station"),
                                stations     = CURRENT_STATIONS,
                                permutations = 999L) {
  purrr::map(stations, function(st) {
    df_st <- wide_df %>% filter(station == st)
    comm  <- df_st %>% select(-all_of(id_cols)) %>% as.matrix()
    keep  <- rowSums(comm) > 0
    comm  <- comm[keep, , drop = FALSE]
    if (nrow(comm) < 2L) return(NULL)
    sp <- vegan::specaccum(comm, method = "random",
                           permutations = permutations)
    tibble(
      station  = st,
      sites    = sp$sites,
      richness = sp$richness,
      sd       = sp$sd,
      se       = sp$sd / sqrt(permutations)
    )
  }) %>%
    purrr::discard(is.null) %>%
    bind_rows()
}

.zql_rand_all <- .random_df(zoo_qual_matrix)
.ao_rand_all  <- .random_df(algae_occ_matrix)
.zql_rand_st  <- .random_by_station(zoo_qual_matrix)
.ao_rand_st   <- .random_by_station(algae_occ_matrix)

# ---------------------------------------------------------------------------
# 11.5.3  Curva ALEATÓRIA única — todas as estações e todos os anos
# ---------------------------------------------------------------------------
if (!is.null(.zql_rand_all) && !is.null(.ao_rand_all)) {
  .rand_all <- bind_rows(
    .zql_rand_all %>% mutate(dataset = "Zoobentos qualitativo"),
    .ao_rand_all  %>% mutate(dataset = "Ocorr\u00eancia de algas")
  )
  col_vals <- c("Zoobentos qualitativo" = "#003f97",
                "Ocorr\u00eancia de algas"   = "#32CD32")
  p_rand_all <- ggplot(.rand_all,
                       aes(x = sites, colour = dataset, fill = dataset)) +
    geom_ribbon(aes(ymin = richness - se, ymax = richness + se),
                alpha = 0.20, colour = NA) +
    geom_line(aes(y = richness), linewidth = 1.2) +
    scale_colour_manual(values = col_vals, name = "Conjunto de dados") +
    scale_fill_manual(  values = col_vals, name = "Conjunto de dados") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 8)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 8),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(
      x     = "N\u00famero de amostras",
      y     = "Riqueza acumulada m\u00e9dia (\u00b1 SE)",
      title = "Curva de acumula\u00e7\u00e3o aleat\u00f3ria \u2014 todas as esta\u00e7\u00f5es e anos (2002\u20132025)"
    ) +
    theme_report() +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      legend.position = "bottom"
    )
  save_plot(p_rand_all,
            build_filename("random_curve_all"),
            height = 10, width = 14)
}

# ---------------------------------------------------------------------------
# 11.5.4  Curva ALEATÓRIA painel por estação
# ---------------------------------------------------------------------------

if (nrow(.zql_rand_st) > 0L && nrow(.ao_rand_st) > 0L) {
  .rand_st <- bind_rows(
    .zql_rand_st %>% mutate(dataset = "Zoobentos qualitativo"),
    .ao_rand_st  %>% mutate(dataset = "Ocorr\u00eancia de algas")
  ) %>%
    mutate(station = factor(station, levels = CURRENT_STATIONS))
  col_vals <- c("Zoobentos qualitativo" = "#003f97",
                "Ocorr\u00eancia de algas"   = "#32CD32")
  p_rand_st <- ggplot(.rand_st,
                      aes(x = sites, colour = dataset, fill = dataset)) +
    geom_ribbon(aes(ymin = richness - se, ymax = richness + se),
                alpha = 0.22, colour = NA) +
    geom_line(aes(y = richness), linewidth = 0.9) +
    facet_wrap(~ station, scales = "free") +
    scale_colour_manual(values = col_vals, name = "Conjunto de dados") +
    scale_fill_manual(  values = col_vals, name = "Conjunto de dados") +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 4)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 5),
                       expand = expansion(mult = c(0, 0.06))) +
    labs(
      x     = "N\u00famero de amostras",
      y     = "Riqueza acumulada m\u00e9dia (\u00b1 SE)",
      title = "Curva de acumula\u00e7\u00e3o aleat\u00f3ria por esta\u00e7\u00e3o (2002\u20132025)"
    ) +
    theme_report(axis_text_size = 13, axis_title_size = 15,
                 strip_size = 14, title_size = 18) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.4),
      legend.position = "bottom"
    )
  save_plot(p_rand_st,
            build_filename("random_curve_by_station"),
            height = 16, width = 20)
}

# ---------------------------------------------------------------------------
# 11.5.5  Painel combinado: cronológica (esq.) + aleatória (dir.)
# ---------------------------------------------------------------------------

.make_combined_panel <- function(chrono_df, rand_df, dataset_label, colour) {
  # Chronological plot (left)
  p_c <- ggplot(chrono_df, aes(x = sites, y = richness)) +
    geom_step(colour = colour, linewidth = 1.2) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 6),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(
      x     = "N\u00famero de amostras (ordem cronol\u00f3gica)",
      y     = "Riqueza acumulada",
      title = "A. Ordem cronol\u00f3gica"
    ) +
    theme_report(title_size = 18) +
    theme(
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3)
    )
  # Random plot (right)
  p_r <- ggplot(rand_df,
                aes(x = sites)) +
    geom_ribbon(aes(ymin = richness - se, ymax = richness + se),
                fill = colour, alpha = 0.22) +
    geom_line(aes(y = richness), colour = colour, linewidth = 1.2) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 6)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 6),
                       expand = expansion(mult = c(0, 0.05))) +
    labs(
      x     = "N\u00famero de amostras",
      y     = "Riqueza acumulada m\u00e9dia (\u00b1 SE)",
      title = "B. Ordem aleat\u00f3ria (999 permuta\u00e7\u00f5es)"
    ) +
    theme_report(title_size = 18) +
    theme(
      panel.border       = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3)
    )
  (p_c | p_r) +
    plot_annotation(
      title = dataset_label,
      theme = theme(plot.title = element_text(face = "bold",
                                              hjust = 0.5, size = 20))
    )
}

if (!is.null(.zql_all) && !is.null(.zql_rand_all))
  save_plot(
    .make_combined_panel(.zql_all, .zql_rand_all,
                         "Curva do coletor \u2014 Zoobentos qualitativo (2002\u20132025)",
                         "#003f97"),
    build_filename("collector_combined_quali"),
    height = 10, width = 22)

if (!is.null(.ao_all) && !is.null(.ao_rand_all))
  save_plot(
    .make_combined_panel(.ao_all, .ao_rand_all,
                         "Curva do coletor \u2014 Ocorr\u00eancia de algas (2002\u20132025)",
                         "#32CD32"),
    build_filename("collector_combined_algae"),
    height = 10, width = 22)
