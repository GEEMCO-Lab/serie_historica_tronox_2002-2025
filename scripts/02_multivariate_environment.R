# ==============================================================================
# Multivariate and environmental analyses, TRONOX monitoring series (2002-2025)
# Author: Eduardo HC Galvao - eduardohcgalvao@gmail.com
# ==============================================================================

source("scripts/00_setup.R")
load_analysis_packages(c(
  "tidyverse", "janitor", "vegan", "ape", "ggdendro", "patchwork",
  "scales", "writexl", "readxl", "mgcv", "forcats"
))
options(
  tronox.output_prefix = "tronox_temporal",
  tronox.capitalise_table_names = FALSE
)

file_algae_occ <- detect_file("data/ocorrencia_algas_tronox_2002_a_2025")
file_zoo_qual <- detect_file("data/zoobentos_qualitativo_tronox_2002_a_2025")
file_zoo_quant <- detect_file("data/zoobentos_quantitativo_tronox_2002_a_2025")
# ==============================================================================
# SECTION 4: DATA IMPORT AND PREPARATION
# ==============================================================================

# Fixed community table columns (after clean_names)
FIXED_COLS <- c("ano", "periodo", "grupo_taxonomico", "especie")

# Import raw data
algae_occ_raw  <- janitor::clean_names(read_table(file_algae_occ))
zoo_qual_raw   <- janitor::clean_names(read_table(file_zoo_qual))
zoo_quant_raw  <- janitor::clean_names(read_table(file_zoo_quant))

# Detect station columns
stations_zoo_quant <- setdiff(names(zoo_quant_raw), FIXED_COLS)
stations_zoo_qual  <- setdiff(names(zoo_qual_raw),  FIXED_COLS)
stations_algae_occ <- setdiff(names(algae_occ_raw),
                               c("ano", "periodo", "grupo_taxonomico", "especie"))

# Normalise period column
normalise_period_col <- function(df) {
  if ("periodo" %in% names(df)) df$periodo <- normalise_period(df$periodo)
  df
}
algae_occ_raw <- normalise_period_col(algae_occ_raw)
zoo_qual_raw  <- normalise_period_col(zoo_qual_raw)
zoo_quant_raw <- normalise_period_col(zoo_quant_raw)

# Standardise text fields
zoo_quant_raw$grupo_taxonomico <- title_case_simple(zoo_quant_raw$grupo_taxonomico)
zoo_quant_raw$especie          <- title_case_simple(zoo_quant_raw$especie)
zoo_qual_raw$grupo_taxonomico  <- title_case_simple(zoo_qual_raw$grupo_taxonomico)
zoo_qual_raw$especie           <- title_case_simple(zoo_qual_raw$especie)
if (all(c("grupo_taxonomico", "especie") %in% names(algae_occ_raw))) {
  algae_occ_raw$grupo_taxonomico <- title_case_simple(algae_occ_raw$grupo_taxonomico)
  algae_occ_raw$especie          <- title_case_simple(algae_occ_raw$especie)
}

# Convert station columns to correct types
zoo_quant_raw <- zoo_quant_raw %>%
  mutate(across(all_of(stations_zoo_quant),
                ~ replace_na(suppressWarnings(as.numeric(.x)), 0)))

zoo_qual_raw <- zoo_qual_raw %>%
  mutate(across(all_of(stations_zoo_qual), ~ {
    v <- suppressWarnings(as.numeric(.x))
    replace_na(as.integer(v > 0), 0L)
  }))

# ==============================================================================
# SECTION 5: BUILD COMMUNITY MATRICES
# ==============================================================================

# --- 5.1  Zoobenthos qualitative (presence/absence) --------------------------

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

zoo_qual_matrix <- zoo_qual_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = presence,
    values_fill = 0,
    values_fn   = max
  )

# --- 5.2  Zoobenthos quantitative (abundance) --------------------------------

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

zoo_quant_matrix <- zoo_quant_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = abundance,
    values_fill = 0,
    values_fn   = sum
  )

# --- 5.3  Algae occurrence (presence/absence) --------------------------------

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

algae_occ_matrix <- algae_occ_long %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = especie,
    values_from = occurrence,
    values_fill = 0,
    values_fn   = max
  )

# ==============================================================================
# SECTION 6: AGGREGATION AND STATION FILTERING
#
# Abundances / occurrences are summed across CURRENT_STATIONS only (OLD_STATIONS
# removed) to obtain one composite sample per year × period.  The resulting
# matrices are the inputs for all multivariate analyses.
# ==============================================================================

# ---------------------------------------------------------------------------
# 6.1  Zoobenthos quantitative — sum abundances across CURRENT_STATIONS
# ---------------------------------------------------------------------------
# Long → filter → sum per year × period × species
zoo_quant_agg <- zoo_quant_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, especie) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop")

# Wide community matrix (rows = year×period, columns = species)
zoo_quant_agg_matrix <- zoo_quant_agg %>%
  pivot_wider(
    id_cols     = c(ano, periodo),
    names_from  = especie,
    values_from = abundance,
    values_fill = 0
  )

# ---------------------------------------------------------------------------
# 6.2  Zoobenthos qualitative — sum presences across CURRENT_STATIONS
#      (row = year×period is present if species found in ≥ 1 station)
# ---------------------------------------------------------------------------
zoo_qual_agg <- zoo_qual_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, especie) %>%
  summarise(presence = max(presence, na.rm = TRUE), .groups = "drop")

zoo_qual_agg_matrix <- zoo_qual_agg %>%
  pivot_wider(
    id_cols     = c(ano, periodo),
    names_from  = especie,
    values_from = presence,
    values_fill = 0
  )

# ---------------------------------------------------------------------------
# 6.3  Algae occurrence — max occurrence across CURRENT_STATIONS
# ---------------------------------------------------------------------------
algae_occ_agg <- algae_occ_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, especie) %>%
  summarise(occurrence = max(occurrence, na.rm = TRUE), .groups = "drop")

algae_occ_agg_matrix <- algae_occ_agg %>%
  pivot_wider(
    id_cols     = c(ano, periodo),
    names_from  = especie,
    values_from = occurrence,
    values_fill = 0
  )
# ==============================================================================
# SECTION 7: NMDS ANALYSES
#
# Dissimilarity metrics:
#   Zoo quantitative  — Bray-Curtis on fourth-root transformed abundances
#   Zoo qualitative   — Jaccard (binary)
#   Algae occurrence  — Jaccard (binary)
#
# NMDS is run with vegan::metaMDS() using k = 2 dimensions.
# Points are labelled with the last 2 digits of the year and coloured by season.
# Plot titles report the NMDS stress value.  Plots saved to results/plots/.
# ==============================================================================

create_output_dirs(output_folder)

# ---------------------------------------------------------------------------
# 7.0  Helper functions
# ---------------------------------------------------------------------------

.prep_agg <- function(wide_df, id_cols = c("ano", "periodo")) {
  meta <- wide_df %>%
    select(all_of(id_cols)) %>%
    mutate(
      ano       = as.integer(ano),
      sample_id = paste(ano, normalise_period(periodo), sep = "_"),
      label2    = sprintf("%02d", as.integer(ano) %% 100L),
      period    = factor(period_label(normalise_period(periodo)),
                         levels = c("Verão", "Inverno"))
    )

  comm <- wide_df %>%
    select(-all_of(id_cols)) %>%
    mutate(across(everything(),
                  ~ replace_na(suppressWarnings(as.numeric(.x)), 0))) %>%
    as.matrix()

  rownames(comm) <- meta$sample_id

  keep <- rowSums(comm, na.rm = TRUE) > 0

  list(
    comm = comm[keep, , drop = FALSE],
    meta = meta[keep, , drop = FALSE]
  )
}

.run_nmds <- function(dist_obj, k = 2, trymax = 200, seed = 123) {
  set.seed(seed)

  vegan::metaMDS(
    dist_obj,
    k             = k,
    trymax        = trymax,
    autotransform = FALSE,
    trace         = FALSE
  )
}

.plot_nmds <- function(nmds_res, meta, title_text) {
  scores_mat <- vegan::scores(nmds_res, display = "sites")

  if (is.null(scores_mat) || ncol(scores_mat) < 2) {
    return(NULL)
  }

  df <- tibble(
    NMDS1  = scores_mat[, 1],
    NMDS2  = scores_mat[, 2],
    label2 = meta$label2,
    period = meta$period
  )

  cols <- c("Verão" = col_summer, "Inverno" = col_winter)

  p <- ggplot(df, aes(NMDS1, NMDS2, colour = period, label = label2)) +
    geom_text(size = 4.5, fontface = "bold") +
    annotate(
      "text",
      x        = Inf,
      y        = Inf,
      label    = paste0("Stress = ", round(nmds_res$stress, 3)),
      hjust    = 1.1,
      vjust    = 1.5,
      fontface = "bold",
      size     = 5,
      colour   = "black"
    ) +
    scale_colour_manual(values = cols, name = "Período") +
    labs(
      x     = "NMDS1",
      y     = "NMDS2",
      title = title_text
    ) +
    theme_report() +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      aspect.ratio    = 1,
      legend.position = "bottom"
    )

  ellipse_ok <- df %>%
    count(period) %>%
    summarise(ok = all(n >= 3), .groups = "drop") %>%
    pull(ok)

  if (isTRUE(ellipse_ok)) {
    p <- p +
      stat_ellipse(aes(group = period), type = "t", level = 0.95,
                   linetype = 2, linewidth = 0.7, show.legend = FALSE)
  }

  p
}

.plot_upgma <- function(dist_obj, meta, title_text,
                        dist_name = "Bray-Curtis") {

  # UPGMA clustering
  hc        <- hclust(dist_obj, method = "average")
  dend_data <- ggdendro::dendro_data(hc, type = "rectangle")
  segs      <- dend_data$segments

  # Build leaf label lookup: sample_id -> short display label + period
  label_lookup <- meta %>%
    mutate(
      disp_label = paste0(
        label2,
        dplyr::case_when(period == "Ver\u00e3o" ~ "V", TRUE ~ "I")
      )
    ) %>%
    select(sample_id, disp_label, period)

  leaf_df <- dend_data$labels %>%
    mutate(sample_id = as.character(label)) %>%
    left_join(label_lookup, by = "sample_id") %>%
    mutate(period = factor(period, levels = c("Ver\u00e3o", "Inverno")))

  # ── Node x-positions computed directly from the hclust merge matrix ─────────
  # This guarantees exactly ONE label per merge, regardless of how ggdendro
  # splits horizontal bars into sub-segments internally.
  n_leaves     <- nrow(dend_data$labels)
  # dend_data$labels$label is in left-to-right dendrogram order (hc$order)
  leaf_x_named <- setNames(dend_data$labels$x,
                            as.character(dend_data$labels$label))
  # Map hclust leaf index i (1..n) to its x-position via hc$labels[i]
  leaf_by_idx  <- leaf_x_named[hc$labels]

  node_x_vec <- numeric(n_leaves - 1L)
  get_x <- function(idx) {
    if (idx < 0L) unname(leaf_by_idx[-idx]) else node_x_vec[idx]
  }
  for (i in seq_len(n_leaves - 1L)) {
    node_x_vec[i] <- (get_x(hc$merge[i, 1L]) + get_x(hc$merge[i, 2L])) / 2
  }

  horiz <- tibble(
    node_x  = node_x_vec,
    node_y  = hc$height,
    pct_lab = paste0(round(hc$height * 100, 1), "%")
  )
  # ─────────────────────────────────────────────────────────────────────────────

  cols <- c("Ver\u00e3o" = col_summer, "Inverno" = col_winter)

  ggplot() +
    # Dendrogram branches
    geom_segment(
      data        = segs,
      aes(x = x, y = y, xend = xend, yend = yend),
      colour      = "black",
      linewidth   = 0.4,
      inherit.aes = FALSE
    ) +
    # Node height labels (one per merge, at the midpoint of the horizontal bar)
    geom_text(
      data          = horiz,
      aes(x = node_x, y = node_y, label = pct_lab),
      size          = 2.5,
      vjust         = -0.3,
      fontface      = "bold",
      colour        = "black",
      check_overlap = TRUE,
      inherit.aes   = FALSE
    ) +
    # Red dashed line at 50% dissimilarity
    geom_hline(
      yintercept = 0.50,
      linetype   = "dashed",
      colour     = "red",
      linewidth  = 0.8
    ) +
    # Leaf labels coloured by period — placed at y = -0.18 (inside extended limits)
    geom_text(
      data        = leaf_df,
      aes(x = x, y = -0.02, label = disp_label, colour = period),
      angle       = 90,
      hjust       = 1,
      vjust       = 0.4,
      size        = 3.2,
      fontface    = "bold",
      inherit.aes = FALSE
    ) +
    scale_colour_manual(values = cols, name = "Per\u00edodo") +
    # Extend lower limit to -0.25 so rotated leaf labels sit fully inside the
    # panel — this eliminates clipping at the device edge entirely.
    # Only show y-axis ticks/labels from 0 to 1.
    scale_y_continuous(
      name     = paste0("Dissimilaridade de ", dist_name),
      limits   = c(-0.25, 1.05),
      breaks   = seq(0, 1, 0.25),
      labels   = as.character(seq(0, 1, 0.25)),
      sec.axis = sec_axis(
        ~ (1 - .) * 100,
        name   = paste0("Similaridade de ", dist_name, " (%)"),
        breaks = c(0, 30, 60, 90),
        labels = c("0", "30", "60", "90")
      )
    ) +
    scale_x_continuous(expand = expansion(mult = 0.02)) +
    coord_cartesian(clip = "off") +
    labs(title = title_text, x = NULL) +
    theme_report(
      axis_text_size  = 14,
      axis_title_size = 16,
      legend_tit_size = 16,
      legend_txt_size = 14
    ) +
    theme(
      axis.text.x     = element_blank(),
      axis.ticks.x    = element_blank(),
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      legend.position = "bottom",
      plot.margin     = margin(t = 10, r = 90, b = 20, l = 10, unit = "pt")
    )
}

# ---------------------------------------------------------------------------
# 7.1  Zoo quantitative — Bray-Curtis (fourth-root transformation)
# ---------------------------------------------------------------------------

.zqr     <- .prep_agg(zoo_quant_agg_matrix)
comm_4rt <- .zqr$comm ^ 0.25
dist_zqr <- vegan::vegdist(comm_4rt, method = "bray")
nmds_zqr <- .run_nmds(dist_zqr)

message("  NMDS stress — zoo quantitative: ", round(nmds_zqr$stress, 4))

save_plot(
  .plot_nmds(nmds_zqr, .zqr$meta,
             "NMDS — Zoobentos quantitativo (Bray-Curtis, ⁴√abundância)"),
  build_filename("nmds_bray_4rt", data_type = "quanti"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 7.2  Zoo qualitative — Jaccard (binary)
# ---------------------------------------------------------------------------

.zql      <- .prep_agg(zoo_qual_agg_matrix)
dist_zql  <- vegan::vegdist(.zql$comm, method = "jaccard", binary = TRUE)
nmds_zql  <- .run_nmds(dist_zql)

message("  NMDS stress — zoo qualitative: ", round(nmds_zql$stress, 4))

save_plot(
  .plot_nmds(nmds_zql, .zql$meta,
             "NMDS — Zoobentos qualitativo (Jaccard)"),
  build_filename("nmds_jaccard", data_type = "quali"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 7.3  Algae occurrence — Jaccard (binary)
# ---------------------------------------------------------------------------

.ao      <- .prep_agg(algae_occ_agg_matrix)
dist_ao  <- vegan::vegdist(.ao$comm, method = "jaccard", binary = TRUE)
nmds_ao  <- .run_nmds(dist_ao)

message("  NMDS stress — algae occurrence: ", round(nmds_ao$stress, 4))

save_plot(
  .plot_nmds(nmds_ao, .ao$meta,
             "NMDS — Ocorr\u00eancia de algas (Jaccard)"),
  build_filename("nmds_jaccard", data_type = "algae"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 7.4  UPGMA dendrogram — Zoo quantitative (Bray-Curtis, ⁴√)
# ---------------------------------------------------------------------------

save_plot(
  .plot_upgma(dist_zqr, .zqr$meta,
              "UPGMA — Zoobentos quantitativo (Bray-Curtis, \u2074\u221aabund\u00e2ncia)"),
  build_filename("upgma_bray_4rt", data_type = "quanti"),
  height = 12, width = 20
)

# ---------------------------------------------------------------------------
# 7.5  UPGMA dendrogram — Zoo qualitative (Jaccard)
# ---------------------------------------------------------------------------

save_plot(
  .plot_upgma(dist_zql, .zql$meta,
              "UPGMA — Zoobentos qualitativo (Jaccard)",
              dist_name = "Jaccard"),
  build_filename("upgma_jaccard", data_type = "quali"),
  height = 12, width = 20
)

# ---------------------------------------------------------------------------
# 7.6  UPGMA dendrogram — Algae occurrence (Jaccard)
# ---------------------------------------------------------------------------

save_plot(
  .plot_upgma(dist_ao, .ao$meta,
              "UPGMA — Ocorr\u00eancia de algas (Jaccard)",
              dist_name = "Jaccard"),
  build_filename("upgma_jaccard", data_type = "algae"),
  height = 12, width = 20
)

# ==============================================================================
# SECTION 8: ENVIRONMENTAL DATA – IMPORT, CLEANING AND VARIABLE SELECTION
#
# Input:  data/parametros_fisico_quimicos_tronox_2002_a_2025.*
#
# Steps:
#   8.1  Import and normalise period labels
#   8.2  Pivot to long format; remove OLD_STATIONS
#   8.3  Parse "< X" below-detection-limit values -> X / 2
#   8.4  Build unique variable names  (matrix prefix + clean parameter name)
#   8.5  Aggregate: mean across CURRENT_STATIONS per year × period × variable
#   8.6  Pivot to wide matrix (rows = year × period)
#   8.7  Retain variables with ≥ 70 % non-missing observations
#   8.8  Iterative VIF selection (remove highest VIF > 3 until none remain)
# ==============================================================================

# --- 8.1  Import and normalise -----------------------------------------------
file_env <- detect_file("data/parametros_fisico_quimicos_tronox_2002_a_2025")

env_raw <- read_table(file_env) %>%
  janitor::clean_names()   # -> ano, periodo, matriz, parametro, a6, g5, ...

env_station_cols <- setdiff(names(env_raw),
                             c("ano", "periodo", "matriz", "parametro"))

env_raw <- env_raw %>%
  mutate(periodo = normalise_period(periodo))

# --- 8.2  Pivot long; remove OLD_STATIONS ------------------------------------
env_long <- env_raw %>%
  pivot_longer(
    cols      = all_of(env_station_cols),
    names_to  = "station",
    values_to = "value_raw"
  ) %>%
  mutate(station = toupper(station)) %>%
  filter(station %in% CURRENT_STATIONS)

# --- 8.3  Parse values: "< X"  ->  X / 2  (half detection limit) ------------
env_long <- env_long %>%
  mutate(
    is_bdl = grepl("^\\s*<", as.character(value_raw)),
    value  = {
      num_str <- gsub("[^0-9.eE+\\-]", "", as.character(value_raw))
      num     <- suppressWarnings(as.numeric(num_str))
      ifelse(is_bdl, num / 2, suppressWarnings(as.numeric(value_raw)))
    }
  ) %>%
  select(-value_raw, -is_bdl)

# --- 8.4  Build unique variable names ----------------------------------------
# Build lookup on UNIQUE (matriz, parametro) pairs so that make_clean_names()
# is never called on a repeated vector (which would append _2, _3, … suffixes).
var_name_lookup <- env_long %>%
  distinct(matriz, parametro) %>%
  mutate(
    prefix      = dplyr::case_when(
      grepl("fundo",    tolower(matriz)) ~ "agua_",
      grepl("sediment", tolower(matriz)) ~ "sed_",
      TRUE                               ~ "env_"
    ),
    clean_param = janitor::make_clean_names(parametro),
    var_name    = paste0(prefix, clean_param)
  ) %>%
  select(matriz, parametro, var_name)

env_long <- env_long %>%
  left_join(var_name_lookup, by = c("matriz", "parametro"))

# ==============================================================================
# SECTION 8.X: GRANULOMETRY — COMPOSITIONAL ILR TRANSFORMATION
#
# Raw fractions areia, cascalho and lama sum to ~100 %, making them perfectly
# collinear.  Two independent ILR (isometric log-ratio) coordinates are derived
# so they can enter the VIF filter and dbRDA without inflating collinearity.
#
# ILR1  sed_grain_ilr_sand_vs_gravel_mud
#   Sandiness relative to the geometric mean of cascalho and lama.
#   High positive values = sandy sediment.
#
# ILR2  sed_grain_ilr_gravel_vs_mud
#   Gravel vs mud contrast.
#   Positive = more cascalho; negative = more lama.
#
# Zeros are replaced by a small pseudo-count (0.5 %) before log-transforms.
# ==============================================================================

file_grain <- detect_file("data/granulometria_tronox_2002_a_2025")

grain_raw <- read_table(file_grain) %>%
  janitor::clean_names()
# Expected columns after clean_names:
# ano, tipo_de_sedimento, periodo, h3, h4, h5, i3, i4, i5, j3, j4, j5, l3, l4, o1

grain_station_cols <- setdiff(
  names(grain_raw),
  c("ano", "tipo_de_sedimento", "periodo")
)

grain_long <- grain_raw %>%
  mutate(
    periodo       = normalise_period(periodo),
    # Use tolower(trimws()) instead of make_clean_names() to normalise the
    # category labels (areia / cascalho / lama) without any janitor version
    # dependency. make_clean_names() appends _2, _3 ... suffixes when the
    # same label appears on multiple rows unless allow_dupes = TRUE, which
    # is only available in janitor >= 2.1.0.
    tipo_de_sedimento = tolower(trimws(as.character(tipo_de_sedimento)))
  ) %>%
  pivot_longer(
    cols      = all_of(grain_station_cols),
    names_to  = "station",
    values_to = "pct"
  ) %>%
  mutate(
    ano     = as.integer(ano),
    station = toupper(station),
    pct     = suppressWarnings(as.numeric(pct))
  ) %>%
  filter(station %in% CURRENT_STATIONS) %>%
  pivot_wider(
    id_cols     = c(ano, periodo, station),
    names_from  = tipo_de_sedimento,
    values_from = pct,
    values_fn   = list(pct = dplyr::first)
  )

grain_parts <- c("areia", "cascalho", "lama")
missing_grain_parts <- setdiff(grain_parts, names(grain_long))
if (length(missing_grain_parts) > 0) {
  stop("Missing granulometry fractions: ",
       paste(missing_grain_parts, collapse = ", "))
}

# --- Diagnostic: fractions should sum to ~100 --------------------------------
grain_sum_diag <- grain_long %>%
  mutate(
    across(all_of(grain_parts), ~ suppressWarnings(as.numeric(.x))),
    grain_sum_raw    = rowSums(pick(all_of(grain_parts)), na.rm = FALSE),
    grain_sum_status = case_when(
      is.na(grain_sum_raw)             ~ "missing_fraction",
      abs(grain_sum_raw - 100) > 5     ~ "check_sum",
      TRUE                             ~ "ok"
    )
  )

save_table(
  grain_sum_diag %>% filter(grain_sum_status != "ok"),
  build_filename("granulometry_sum_diagnostics", ext = "xlsx")
)

# --- ILR transformation -------------------------------------------------------
pseudo_grain <- 0.5   # half-percentage-point pseudo-count for zero replacement

grain_ilr <- grain_sum_diag %>%
  filter(grain_sum_status == "ok") %>%
  mutate(
    areia_z    = areia    + pseudo_grain,
    cascalho_z = cascalho + pseudo_grain,
    lama_z     = lama     + pseudo_grain,
    grain_sum_z = areia_z + cascalho_z + lama_z,
    areia_p    = areia_z    / grain_sum_z,
    cascalho_p = cascalho_z / grain_sum_z,
    lama_p     = lama_z     / grain_sum_z,
    sed_grain_ilr_sand_vs_gravel_mud =
      sqrt(2 / 3) * log(areia_p / sqrt(cascalho_p * lama_p)),
    sed_grain_ilr_gravel_vs_mud =
      sqrt(1 / 2) * log(cascalho_p / lama_p)
  )

# --- Convert to the same long format used by env_long ------------------------
grain_ilr_long <- grain_ilr %>%
  select(
    ano, periodo, station,
    sed_grain_ilr_sand_vs_gravel_mud,
    sed_grain_ilr_gravel_vs_mud
  ) %>%
  pivot_longer(
    cols      = starts_with("sed_grain_ilr"),
    names_to  = "var_name",
    values_to = "value"
  ) %>%
  mutate(
    matriz    = "Granulometria",
    parametro = var_name
  ) %>%
  select(ano, periodo, matriz, parametro, station, value, var_name)

# --- Append to env_long so the ILR variables flow through steps 8.5 – 8.8 ---
env_long <- bind_rows(env_long, grain_ilr_long)

message("  Granulometry ILR variables appended to env_long (",
        nrow(grain_ilr_long), " rows).")

# --- 8.5  Aggregate: mean across CURRENT_STATIONS ----------------------------
env_agg <- env_long %>%
  filter(!is.na(value)) %>%
  group_by(ano, periodo, var_name) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop")

# --- 8.6  Wide matrix --------------------------------------------------------
env_wide <- env_agg %>%
  pivot_wider(
    id_cols     = c(ano, periodo),
    names_from  = var_name,
    values_from = value
  ) %>%
  mutate(
    ano       = as.integer(ano),
    sample_id = paste(ano, periodo, sep = "_")
  ) %>%
  arrange(ano, periodo)

# --- 8.7  Coverage filter (≥ 70 %) -------------------------------------------
env_vars_all <- setdiff(names(env_wide), c("ano", "periodo", "sample_id"))

coverage <- vapply(
  env_vars_all,
  function(v) mean(!is.na(env_wide[[v]])),
  numeric(1)
)

vars_70 <- names(coverage[coverage >= 0.70])

message("  Variables >= 70% coverage: ",
        length(vars_70), " of ", length(coverage), " retained.")

save_table(
  tibble(
    variable     = names(coverage),
    coverage_pct = round(coverage * 100, 1),
    kept         = names(coverage) %in% vars_70
  ),
  build_filename("env_variable_coverage", ext = "xlsx")
)

env_sel <- env_wide %>%
  select(ano, periodo, sample_id, all_of(vars_70))

# --- 8.8  VIF stepwise removal (threshold > 3) --------------------------------

# Use only complete cases for VIF computation
env_cc <- env_sel %>%
  select(all_of(vars_70)) %>%
  na.omit() %>%
  as.data.frame()

# VIF_i = 1 / (1 - R²_i),  where R²_i = R² of lm(var_i ~ all others)
calc_vif <- function(df) {
  vapply(names(df), function(v) {
    others <- setdiff(names(df), v)
    if (length(others) == 0L) return(1)
    form <- as.formula(
      paste0("`", v, "` ~ ",
             paste0("`", others, "`", collapse = " + "))
    )
    tryCatch({
      r2 <- summary(lm(form, data = df))$r.squared
      if (is.na(r2) || r2 >= 1 - .Machine$double.eps) Inf
      else 1 / (1 - r2)
    }, error = function(e) Inf)
  }, numeric(1))
}

vif_log    <- list()
env_vif_df <- env_cc

repeat {
  if (ncol(env_vif_df) < 2L) break
  vif_vals <- calc_vif(env_vif_df)
  vif_log  <- c(vif_log,
                list(tibble(step     = length(vif_log) + 1L,
                            variable = names(vif_vals),
                            vif      = vif_vals)))
  max_vif <- max(vif_vals, na.rm = TRUE)
  if (max_vif <= 3) break
  worst       <- names(which.max(vif_vals))
  message("  VIF step: removing '", worst,
          "' (VIF = ", round(max_vif, 2), ")")
  env_vif_df  <- env_vif_df[, names(env_vif_df) != worst, drop = FALSE]
}

final_env_vars <- names(env_vif_df)
message("  Final env vars (", length(final_env_vars), "): ",
        paste(final_env_vars, collapse = ", "))

# Save final VIF table
save_table(
  tibble(variable = final_env_vars,
         vif      = round(calc_vif(env_vif_df), 3)),
  build_filename("env_vif_final", ext = "xlsx")
)

# Final environmental data frame (all year × period rows + selected vars)
env_for_rda <- env_sel %>%
  select(ano, periodo, sample_id, all_of(final_env_vars))

diagnose_dbrda_samples <- function(dist_obj, env_df, final_env_vars) {
  
  dist_labels <- labels(dist_obj)
  
  env_status <- env_df %>%
    mutate(
      in_community_dist = sample_id %in% dist_labels,
      n_missing_env = rowSums(is.na(select(., all_of(final_env_vars)))),
      complete_env = n_missing_env == 0,
      used_in_dbrda = in_community_dist & complete_env,
      reason_removed = case_when(
        !in_community_dist ~ "Removed: absent from community distance matrix",
        !complete_env ~ paste0("Removed: missing ", n_missing_env, " environmental variable(s)"),
        TRUE ~ "Used"
      )
    ) %>%
    select(ano, periodo, sample_id, in_community_dist,
           n_missing_env, complete_env, used_in_dbrda, reason_removed)
  
  env_status
}

dbrda_diag_zql <- diagnose_dbrda_samples(dist_zql, env_for_rda, final_env_vars)

print(dbrda_diag_zql, n = Inf)

save_table(
  dbrda_diag_zql,
  build_filename("dbrda_sample_diagnostics_quali", ext = "xlsx")
)

env_for_rda %>%
  mutate(n_missing = rowSums(is.na(select(., all_of(final_env_vars))))) %>%
  filter(n_missing > 0) %>%
  select(ano, periodo, sample_id, all_of(final_env_vars)) %>%
  print(n = Inf)

# ==============================================================================
# SECTION 9: dbRDA ANALYSES
#
# Distance-based redundancy analysis links the community dissimilarity matrices
# from Section 7 to the environmental predictors selected in Section 8.
#
# Three dbRDA models:
#   9.1  Zoo quantitative — Bray-Curtis (fourth-root transformed abundances)
#   9.2  Zoo qualitative  — Jaccard (binary)
#   9.3  Algae occurrence — Jaccard (binary)
#
# Plots show year-label site scores coloured by season, biplot arrows for
# environmental predictors, and R² / R²adj annotated in the upper-right corner.
# ==============================================================================

# ---------------------------------------------------------------------------
# 9.0  Helper functions
# ---------------------------------------------------------------------------

.run_dbrda <- function(dist_obj, env_df, vars = final_env_vars) {
  dist_labels <- labels(dist_obj)

  # Keep only rows present in the distance matrix AND with complete env data
  env_match <- env_df %>%
    filter(sample_id %in% dist_labels) %>%
    filter(complete.cases(select(., all_of(vars))))

  common_ids <- intersect(dist_labels, env_match$sample_id)

  if (length(common_ids) < 4L) {
    message("  [warning] Only ", length(common_ids),
            " matching complete samples — dbRDA skipped.")
    return(NULL)
  }

  # Subset and reorder distance matrix to match env row order
  idx      <- match(common_ids, dist_labels)
  dist_sub <- as.dist(as.matrix(dist_obj)[idx, idx])

  env_sub <- env_match %>%
    arrange(match(sample_id, common_ids))

  env_mat <- env_sub %>%
    select(all_of(vars)) %>%
    mutate(across(everything(), ~ as.numeric(scale(.x)))) %>%
    as.data.frame()

  formula_str <- paste(
    "dist_sub ~",
    paste(paste0("`", vars, "`"), collapse = " + ")
  )
  rda_obj <- vegan::dbrda(as.formula(formula_str), data = env_mat)

  # Overall permutation test (999 permutations)
  set.seed(123)
  pval <- anova(rda_obj, permutations = 999)[1, "Pr(>F)"]

  list(model = rda_obj, env = env_sub, common_ids = common_ids, pval = pval)
}

.plot_dbrda <- function(rda_list, title_text) {
  if (is.null(rda_list)) return(NULL)

  rda_obj <- rda_list$model
  env_sub <- rda_list$env

  # Need at least 2 constrained axes
  if (is.null(rda_obj$CCA) || length(rda_obj$CCA$eig) < 2L) {
    message("  [warning] Fewer than 2 constrained dbRDA axes — plot skipped.")
    return(NULL)
  }

  # Scores
  site_sc <- vegan::scores(rda_obj, display = "sites", choices = 1:2)
  bp_sc   <- vegan::scores(rda_obj, display = "bp",    choices = 1:2)

  if (is.null(site_sc) || ncol(site_sc) < 2L ||
      is.null(bp_sc)   || nrow(bp_sc)   == 0L) return(NULL)

  # Axis labels: % of total inertia
  ax1_pct <- round(rda_obj$CCA$eig[[1]] / rda_obj$tot.chi * 100, 1)
  ax2_pct <- round(rda_obj$CCA$eig[[2]] / rda_obj$tot.chi * 100, 1)

  # R² / p-value annotation
  r2_obj <- vegan::RsquareAdj(rda_obj)
  pval   <- rda_list$pval
  r2_lab <- paste0(
    "R\u00b2 = ",         round(r2_obj$r.squared,     3),
    "  |  R\u00b2adj = ", round(r2_obj$adj.r.squared, 3),
    "  |  ",              format_pvalue(pval)
  )

  df_sites <- tibble(
    dbRDA1 = site_sc[, 1],
    dbRDA2 = site_sc[, 2],
    label2 = sprintf("%02d", as.integer(env_sub$ano) %% 100L),
    period = factor(period_label(env_sub$periodo),
                    levels = c("Verão", "Inverno"))
  )

  # Scale arrows to ≈ 80 % of site score range
  site_range  <- max(abs(c(df_sites$dbRDA1, df_sites$dbRDA2)))
  arrow_max   <- max(sqrt(rowSums(bp_sc ^ 2)))
  arrow_scale <- if (arrow_max > 0) site_range * 0.8 / arrow_max else 1

  df_arrows <- tibble(
    variable = rownames(bp_sc),
    x        = bp_sc[, 1] * arrow_scale,
    y        = bp_sc[, 2] * arrow_scale
  )

  cols <- c("Verão" = col_summer, "Inverno" = col_winter)

  p <- ggplot() +
    geom_segment(
      data        = df_arrows,
      aes(x = 0, y = 0, xend = x, yend = y),
      arrow       = arrow(length = unit(0.25, "cm"), type = "closed"),
      colour      = "grey40",
      linewidth   = 0.55,
      inherit.aes = FALSE
    ) +
    geom_text(
      data        = df_arrows,
      aes(x = x * 1.18, y = y * 1.18, label = variable),
      colour      = "grey20",
      size        = 3.5,
      fontface    = "italic",
      inherit.aes = FALSE
    ) +
    geom_text(
      data     = df_sites,
      aes(dbRDA1, dbRDA2, colour = period, label = label2),
      size     = 4.5,
      fontface = "bold"
    ) +
    annotate(
      "text",
      x        = Inf, y        = Inf,
      label    = r2_lab,
      hjust    = 1.05, vjust   = 1.5,
      fontface = "bold",
      size     = 4.5,
      colour   = "black"
    ) +
    scale_colour_manual(values = cols, name = "Período") +
    labs(
      x     = paste0("dbRDA1 (", ax1_pct, "%)"),
      y     = paste0("dbRDA2 (", ax2_pct, "%)"),
      title = title_text
    ) +
    theme_report() +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      aspect.ratio    = 1,
      legend.position = "bottom"
    )

  ellipse_ok <- df_sites %>%
    count(period) %>%
    summarise(ok = all(n >= 3), .groups = "drop") %>%
    pull(ok)

  if (isTRUE(ellipse_ok)) {
    p <- p +
      stat_ellipse(
        data        = df_sites,
        aes(dbRDA1, dbRDA2, group = period, colour = period),
        type        = "t",
        level       = 0.95,
        linetype    = 2,
        linewidth   = 0.7,
        show.legend = FALSE
      )
  }

  p
}

# ---------------------------------------------------------------------------
# 9.1  dbRDA — Zoo quantitative (Bray-Curtis, ⁴√)
# ---------------------------------------------------------------------------

rda_zqr <- .run_dbrda(dist_zqr, env_for_rda)

save_plot(
  .plot_dbrda(rda_zqr,
              "dbRDA — Zoobentos quantitativo (Bray-Curtis, ⁴√abundância)"),
  build_filename("dbrda_bray_4rt", data_type = "quanti"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 9.2  dbRDA — Zoo qualitative (Jaccard)
# ---------------------------------------------------------------------------

rda_zql <- .run_dbrda(dist_zql, env_for_rda)

save_plot(
  .plot_dbrda(rda_zql, "dbRDA — Zoobentos qualitativo (Jaccard)"),
  build_filename("dbrda_jaccard", data_type = "quali"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 9.3  dbRDA — Algae occurrence (Jaccard)
# ---------------------------------------------------------------------------

rda_ao <- .run_dbrda(dist_ao, env_for_rda)

save_plot(
  .plot_dbrda(rda_ao, "dbRDA — Ocorrência de algas (Jaccard)"),
  build_filename("dbrda_jaccard", data_type = "algae"),
  height = 12, width = 13
)

# ---------------------------------------------------------------------------
# 9.4  dbRDA manual — user-selected variables (+ titanium)
# ---------------------------------------------------------------------------

final_env_vars_manual <- c(
  "agua_temperatura_c",
  "agua_salinidade_percent",
  "agua_p_h",
  "agua_oxigenio_dissolvido_mg_l",
  "agua_profundidade_do_fundo_m",
  "sed_fe_mg_kg",
  "sed_mn_mg_kg",
  "sed_zn_mg_kg",
  "sed_ti_mg_kg",
  "sed_grain_ilr_sand_vs_gravel_mud",  # ILR1: sandiness vs gravel+mud
  "sed_grain_ilr_gravel_vs_mud"        # ILR2: gravel vs mud
)

# Keep only those that are actually present in env_sel
final_env_vars_manual <- intersect(final_env_vars_manual, names(env_sel))
message("  Manual env vars available (",
        length(final_env_vars_manual), "): ",
        paste(final_env_vars_manual, collapse = ", "))

env_for_rda_manual <- env_sel %>%
  select(ano, periodo, sample_id, all_of(final_env_vars_manual))

rda_zqr_man <- .run_dbrda(dist_zqr, env_for_rda_manual,
                           vars = final_env_vars_manual)

save_plot(
  .plot_dbrda(rda_zqr_man,
              "dbRDA manual — Zoobentos quantitativo (Bray-Curtis, ⁴√abundância)"),
  build_filename("dbrda_manual_bray_4rt", data_type = "quanti"),
  height = 12, width = 13
)

rda_zql_man <- .run_dbrda(dist_zql, env_for_rda_manual,
                           vars = final_env_vars_manual)

save_plot(
  .plot_dbrda(rda_zql_man, "dbRDA manual — Zoobentos qualitativo (Jaccard)"),
  build_filename("dbrda_manual_jaccard", data_type = "quali"),
  height = 12, width = 13
)

rda_ao_man <- .run_dbrda(dist_ao, env_for_rda_manual,
                          vars = final_env_vars_manual)

save_plot(
  .plot_dbrda(rda_ao_man, "dbRDA manual — Ocorr\u00eancia de algas (Jaccard)"),
  build_filename("dbrda_manual_jaccard", data_type = "algae"),
  height = 12, width = 13
)

# ==============================================================================
# SECTION 10: PER-STATION ANALYSES — NMDS, UPGMA, dbRDA
#
# For each of the 12 CURRENT_STATIONS, community data is filtered to that
# station only.  Each observation = ano × período (rows), species (columns).
# Three datasets × 12 stations = up to 36 outputs per analysis type.
#
# Environmental predictors: final_env_vars_manual
# ==============================================================================

# ---------------------------------------------------------------------------
# 10.0  Per-station environmental data
#       One value per ano × período × station (no cross-station averaging)
# ---------------------------------------------------------------------------

vars_sta <- intersect(final_env_vars_manual, names(env_sel))
message("  Per-station env vars (", length(vars_sta), "): ",
        paste(vars_sta, collapse = ", "))

env_sta_wide <- env_long %>%
  filter(!is.na(value), var_name %in% vars_sta) %>%
  group_by(ano, periodo, station, var_name) %>%
  summarise(value = mean(value, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(id_cols     = c(ano, periodo, station),
              names_from  = var_name,
              values_from = value) %>%
  mutate(
    ano       = as.integer(ano),
    station   = toupper(station),
    sample_id = paste(ano, periodo, sep = "_")
  )

# ---------------------------------------------------------------------------
# 10.1  Dataset definitions
# ---------------------------------------------------------------------------

.datasets_sta <- list(
  quanti = list(
    long      = zoo_quant_long,
    val_col   = "abundance",
    agg_fn    = sum,
    transform = function(m) m ^ 0.25,
    dist_meth = "bray",
    dist_bin  = FALSE,
    label     = "Bray-Curtis, \u2074\u221aabund\u00e2ncia",
    title     = "Zoobentos quantitativo"
  ),
  quali = list(
    long      = zoo_qual_long,
    val_col   = "presence",
    agg_fn    = max,
    transform = identity,
    dist_meth = "jaccard",
    dist_bin  = TRUE,
    label     = "Jaccard",
    title     = "Zoobentos qualitativo"
  ),
  algae = list(
    long      = algae_occ_long,
    val_col   = "occurrence",
    agg_fn    = max,
    transform = identity,
    dist_meth = "jaccard",
    dist_bin  = TRUE,
    label     = "Jaccard",
    title     = "Algas"
  )
)

# ---------------------------------------------------------------------------
# 10.2  Main loop: station × dataset → NMDS + UPGMA + dbRDA
# ---------------------------------------------------------------------------

summary_sta_rows <- list()

for (dset_nm in names(.datasets_sta)) {
  dset <- .datasets_sta[[dset_nm]]

  for (sta in CURRENT_STATIONS) {
    message("  Station ", sta, " — ", dset_nm)

    # ── Build per-station community wide matrix ───────────────────────────
    sta_long <- dset$long %>%
      filter(station == sta) %>%
      group_by(ano, periodo, especie) %>%
      summarise(val = dset$agg_fn(!!sym(dset$val_col), na.rm = TRUE),
                .groups = "drop")

    if (nrow(sta_long) == 0L || sum(sta_long$val) == 0L) {
      message("    [skip] no data")
      summary_sta_rows[[length(summary_sta_rows) + 1L]] <- tibble(
        station = sta, data_type = dset_nm, n_samples = NA_integer_,
        n_env_vars = length(vars_sta),
        R2 = NA_real_, R2adj = NA_real_, p_value = NA_real_)
      next
    }

    sta_wide <- sta_long %>%
      pivot_wider(id_cols     = c(ano, periodo),
                  names_from  = especie,
                  values_from = val,
                  values_fill = 0)

    prep <- .prep_agg(sta_wide)
    comm <- prep$comm
    meta <- prep$meta

    if (nrow(comm) < 4L) {
      message("    [skip] only ", nrow(comm), " non-empty samples")
      summary_sta_rows[[length(summary_sta_rows) + 1L]] <- tibble(
        station = sta, data_type = dset_nm, n_samples = nrow(comm),
        n_env_vars = length(vars_sta),
        R2 = NA_real_, R2adj = NA_real_, p_value = NA_real_)
      next
    }

    comm_t   <- dset$transform(comm)
    dist_sta <- vegan::vegdist(comm_t, method = dset$dist_meth,
                               binary = dset$dist_bin)

    title_suffix <- paste0(sta, " \u2014 ", dset$title,
                           " (", dset$label, ")")

    # ── NMDS ─────────────────────────────────────────────────────────────
    nmds_sta <- tryCatch(.run_nmds(dist_sta), error = function(e) NULL)
    if (!is.null(nmds_sta)) {
      message("    NMDS stress: ", round(nmds_sta$stress, 4))
      save_plot(
        .plot_nmds(nmds_sta, meta, paste0("NMDS \u2014 ", title_suffix)),
        build_filename(paste0("nmds_", tolower(sta)), data_type = dset_nm),
        height = 12, width = 13
      )
    }

    # ── UPGMA ────────────────────────────────────────────────────────────
    upgma_plot <- tryCatch(
      .plot_upgma(dist_sta, meta,
                  paste0("UPGMA \u2014 ", title_suffix),
                  dist_name = if (dset$dist_bin) "Jaccard" else "Bray-Curtis"),
      error = function(e) NULL
    )
    save_plot(
      upgma_plot,
      build_filename(paste0("upgma_", tolower(sta)), data_type = dset_nm),
      height = 12, width = 20
    )

    # ── dbRDA ────────────────────────────────────────────────────────────
    # Build env data for this station with matching sample_id = ano_periodo
    env_for_sta <- env_sta_wide %>%
      filter(station == sta) %>%
      select(ano, periodo, sample_id, all_of(vars_sta))

    rda_res <- tryCatch(
      .run_dbrda(dist_sta, env_for_sta, vars = vars_sta),
      error = function(e) {
        message("    [dbRDA error] ", conditionMessage(e)); NULL
      }
    )

    if (!is.null(rda_res)) {
      r2_obj <- vegan::RsquareAdj(rda_res$model)
      summary_sta_rows[[length(summary_sta_rows) + 1L]] <- tibble(
        station    = sta,
        data_type  = dset_nm,
        n_samples  = length(rda_res$common_ids),
        n_env_vars = length(vars_sta),
        R2         = round(r2_obj$r.squared,     3),
        R2adj      = round(r2_obj$adj.r.squared, 3),
        p_value    = round(rda_res$pval,          3)
      )
      save_plot(
        .plot_dbrda(rda_res, paste0("dbRDA \u2014 ", title_suffix)),
        build_filename(paste0("dbrda_", tolower(sta)), data_type = dset_nm),
        height = 12, width = 13
      )
    } else {
      summary_sta_rows[[length(summary_sta_rows) + 1L]] <- tibble(
        station    = sta,
        data_type  = dset_nm,
        n_samples  = nrow(comm),
        n_env_vars = length(vars_sta),
        R2 = NA_real_, R2adj = NA_real_, p_value = NA_real_
      )
    }
  }
}

summary_sta_rda <- bind_rows(summary_sta_rows)
save_table(summary_sta_rda,
           build_filename("dbrda_station_summary", ext = "xlsx"))
message("  Per-station dbRDA summary saved (", nrow(summary_sta_rda), " rows).")

# ==============================================================================
# SECTION 11: DIVERSITY SUMMARY STATISTICS
#
# Indices computed from zoo_quant at ano × período × station level
# (CURRENT_STATIONS only), then summarised by:
#   11.1  Year
#   11.2  Period
#   11.3  Sampling station
#   11.4  Period × station
#
# Metrics:
#   N       total abundance
#   S       number of species (richness)
#   H       Shannon-Wiener diversity  (H' = -Σ pi × ln pi)
#   J       Pielou equitability       (J' = H' / ln S)
#   D_marg  Margalef richness index   (D = (S-1) / ln N)
# ==============================================================================

# ---------------------------------------------------------------------------
# 11.0  Raw indices per ano × período × station
# ---------------------------------------------------------------------------

zoo_div <- zoo_quant_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(
    N      = sum(abundance),
    S      = sum(abundance > 0L),
    H      = {
      ab <- abundance[abundance > 0]
      if      (length(ab) >= 2L) vegan::diversity(ab, index = "shannon")
      else if (length(ab) == 1L) 0
      else                       NA_real_
    },
    J      = if (!is.na(H) && S > 1L) H / log(S) else NA_real_,
    D_marg = if (N > 1  && S > 0L)   (S - 1L) / log(N) else NA_real_,
    .groups = "drop"
  )

# ---------------------------------------------------------------------------
# 11.1  Summary helper
# ---------------------------------------------------------------------------

.div_summary <- function(df, group_vars) {
  df %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      n_samples = n(),
      across(
        c(N, S, H, J, D_marg),
        list(
          mean = ~ round(mean(.x, na.rm = TRUE), 3),
          sd   = ~ round(sd(.x,   na.rm = TRUE), 3),
          se   = ~ round(sd(.x,   na.rm = TRUE) /
                           sqrt(sum(!is.na(.x))), 3)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
}

div_by_year           <- .div_summary(zoo_div, "ano")
div_by_period         <- .div_summary(zoo_div, "periodo")
div_by_station        <- .div_summary(zoo_div, "station")
div_by_period_station <- .div_summary(zoo_div, c("periodo", "station"))

save_table(div_by_year,
           build_filename("diversity_by_year",           ext = "xlsx"))
save_table(div_by_period,
           build_filename("diversity_by_period",         ext = "xlsx"))
save_table(div_by_station,
           build_filename("diversity_by_station",        ext = "xlsx"))
save_table(div_by_period_station,
           build_filename("diversity_by_period_station", ext = "xlsx"))

# ==============================================================================
# SECTION 12: GAM — BIOLOGICAL METRICS vs. GRANULOMETRY (%)
#
# Model per response × granulometry fraction:
#   resp ~ s(pct, k = 5) + s(station, bs = "re")
#
#   s(pct, k = 5)        : smooth relationship between the grain fraction (%)
#                          and the biological response; k limits wiggliness.
#   s(station, bs = "re"): penalised random intercept per station, accounting
#                          for repeated observations across years and seasons.
#   Note: year is not explicitly included. To account for temporal trends,
#   add s(ano) or s(ano, bs = "re") as an additional term.
#
# Sampling unit: one row = one real observation (ano x periodo x station).
# bio_grain is built with full_join so that no biological sample is dropped
# solely because it is absent from one of the other biological datasets.
#
# Fitted with mgcv::gam() + REML. Predictions are at population level
# (station random effect excluded via exclude = "s(station)").
#
# Six response variables:
#   Zoobentos quantitativo : N (total abundance), H (Shannon),
#                            D_marg (Margalef), J (Pielou)
#   Zoobentos qualitativo  : S_qual (species richness)
#   Algas ocorrência       : S_algae (species richness)
#
# Output: one 1x3 panel figure per response variable, saved to results/plots/.
#   Panel A = Areia (%)  |  Panel B = Cascalho (%)  |  Panel C = Lama (%)
#   Upper-left  -> panel letter (A / B / C)
#   Upper-right -> deviance explained (%) + p-value of s(pct) smooth + n
# ==============================================================================

# ---------------------------------------------------------------------------
# 12.0  Prepare data
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# All datasets normalised to uppercase stations and canonical period labels
# ("summer" / "winter") before joining, ensuring a consistent join key.
# bio_grain uses full_join so samples present in any source are retained.
# ---------------------------------------------------------------------------

# Qualitative species richness per station x year x period
zoo_qual_rich_sta <- zoo_qual_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(S_qual = sum(presence > 0L, na.rm = TRUE), .groups = "drop") %>%
  mutate(ano     = as.integer(ano),
         station = toupper(station),
         periodo = normalise_period(periodo))

# Algae species richness per station x year x period
algae_rich_sta <- algae_occ_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(S_algae = sum(occurrence > 0L, na.rm = TRUE), .groups = "drop") %>%
  mutate(ano     = as.integer(ano),
         station = toupper(station),
         periodo = normalise_period(periodo))

# Raw granulometry percentages (areia, cascalho, lama) from Section 8.X.
# Source directly from grain_long (now correctly structured) and keep only
# rows where all three fractions are non-missing. The sum-to-100 check in
# grain_sum_diag is a data-quality diagnostic, not a hard filter here, since
# minor deviations from 100 % do not affect the grain ~ biology GAMs.
grain_pct <- grain_long %>%
  select(ano, periodo, station, areia, cascalho, lama) %>%
  filter(station %in% CURRENT_STATIONS,
         !is.na(areia), !is.na(cascalho), !is.na(lama)) %>%
  mutate(ano     = as.integer(ano),
         station = toupper(station),
         periodo = normalise_period(periodo))

message("  grain_pct rows: ", nrow(grain_pct),
        " | years: ",    n_distinct(grain_pct$ano),
        " | stations: ", n_distinct(grain_pct$station))

# Quantitative diversity metrics from Section 11, normalised to same key
zoo_div_join <- zoo_div %>%
  mutate(ano     = as.integer(ano),
         station = toupper(station),
         periodo = normalise_period(periodo))

# Full join: grain_pct as anchor; biological datasets added so that samples
# present in any source are not discarded (missing columns filled with NA).
bio_grain <- grain_pct %>%
  full_join(zoo_div_join,      by = c("ano", "periodo", "station")) %>%
  full_join(zoo_qual_rich_sta, by = c("ano", "periodo", "station")) %>%
  full_join(algae_rich_sta,    by = c("ano", "periodo", "station")) %>%
  filter(station %in% CURRENT_STATIONS) %>%
  mutate(station = factor(toupper(station), levels = CURRENT_STATIONS))

message("  bio_grain rows: ", nrow(bio_grain),
        " | stations: ", n_distinct(as.character(bio_grain$station)),
        " | years: ",    n_distinct(bio_grain$ano))

# ---------------------------------------------------------------------------
# 12.1  Diagnostic table — observations per response x grain combination
#
# Saved to: tronox_temporal_granulometry_gam_sample_diagnostics.xlsx
# ---------------------------------------------------------------------------

.response_cols_diag <- c("N", "H", "D_marg", "J", "S_qual", "S_algae")
.grain_cols_diag    <- c("areia", "cascalho", "lama")

gam_diag_rows <- lapply(.response_cols_diag, function(rc) {
  lapply(.grain_cols_diag, function(gc) {
    df_sub <- bio_grain %>%
      filter(
        !is.na(.data[[rc]]), is.finite(as.numeric(.data[[rc]])),
        !is.na(.data[[gc]]), is.finite(as.numeric(.data[[gc]]))
      )
    tibble(
      response_col     = rc,
      grain_col        = gc,
      n_rows_bio_grain = nrow(bio_grain),
      n_complete_cases = nrow(df_sub),
      n_years          = n_distinct(df_sub$ano),
      n_periods        = n_distinct(df_sub$periodo),
      n_stations       = n_distinct(as.character(df_sub$station)),
      min_year         = if (nrow(df_sub) > 0) min(df_sub$ano, na.rm = TRUE)
                         else NA_integer_,
      max_year         = if (nrow(df_sub) > 0) max(df_sub$ano, na.rm = TRUE)
                         else NA_integer_
    )
  })
})

gam_diag_tbl <- bind_rows(unlist(gam_diag_rows, recursive = FALSE))

save_table(
  gam_diag_tbl,
  build_filename("granulometry_gam_sample_diagnostics", ext = "xlsx")
)

# ---------------------------------------------------------------------------
# 12.2  GAM fitting helper
#
# Returns a named list:
#   $model  - fitted mgcv::gam object (or NULL if fitting failed / n < 10)
#   $n_obs  - number of complete observations actually used in fitting
#
# Model: resp ~ s(pct, k = 5) + s(station, bs = "re")
#   s(pct, k = 5)        : smooth effect of grain fraction on the response.
#   s(station, bs = "re"): penalised random intercept for station.
#   Year excluded here; add s(ano) if temporal trends need to be modelled.
# ---------------------------------------------------------------------------

.fit_gam_grain <- function(df, response_col, grain_col) {
  df_fit <- df %>%
    transmute(
      resp    = as.numeric(.data[[response_col]]),
      pct     = as.numeric(.data[[grain_col]]),
      station = factor(station),
      periodo = normalise_period(as.character(periodo))
    ) %>%
    filter(!is.na(resp), !is.na(pct), is.finite(resp), is.finite(pct))

  n_obs <- nrow(df_fit)

  if (n_obs < 10L || length(unique(df_fit$station)) < 2L) {
    return(list(model = NULL, n_obs = n_obs))
  }

  model <- tryCatch(
    mgcv::gam(
      resp ~ s(pct, k = 5) + s(station, bs = "re"),
      family = gaussian(),
      data   = df_fit,
      method = "REML"
    ),
    error = function(e) {
      message("    [GAM error] ", conditionMessage(e))
      NULL
    }
  )

  list(model = model, n_obs = n_obs)
}

# ---------------------------------------------------------------------------
# 12.3  Single-panel plotting helper
#
# Points are jittered to reveal overlapping observations.
# Colour encodes sampling station; shape encodes season (period).
# For integer responses (S_qual, S_algae) pass jitter_height > 0 to spread
# points vertically and avoid stacking on integer grid lines.
# ---------------------------------------------------------------------------

.plot_gam_grain_panel <- function(model, df_obs, response_col, grain_col,
                                    x_lab, y_lab, panel_letter,
                                    dev_expl, pval_str, n_obs,
                                    jitter_height = 0) {
  df_plot <- df_obs %>%
    transmute(
      resp    = as.numeric(.data[[response_col]]),
      pct     = as.numeric(.data[[grain_col]]),
      station = factor(station, levels = levels(df_obs$station)),
      periodo = factor(
        period_label(normalise_period(as.character(periodo))),
        levels = c("Ver\u00e3o", "Inverno")
      )
    ) %>%
    filter(!is.na(resp), !is.na(pct), is.finite(resp), is.finite(pct))

  # Upper-right annotation: deviance explained, p-value, and sample size
  ann <- paste0(
    if (!is.na(dev_expl))
      paste0("Dev. expl. = ", round(dev_expl * 100, 1), "%\n")
    else "",
    pval_str, "\nn = ", n_obs
  )

  # Population-level prediction (station random effect excluded)
  pred_df <- NULL
  if (!is.null(model)) {
    ref_sta <- levels(df_plot$station)[1]
    pct_seq <- seq(min(df_plot$pct), max(df_plot$pct), length.out = 200)
    pred    <- tryCatch(
      predict(
        model,
        newdata = data.frame(pct = pct_seq, station = ref_sta),
        exclude = "s(station)",
        se.fit  = TRUE
      ),
      error = function(e) NULL
    )
    if (!is.null(pred)) {
      pred_df <- tibble(
        pct = pct_seq,
        fit = pred$fit,
        lwr = pred$fit - 1.96 * pred$se.fit,
        upr = pred$fit + 1.96 * pred$se.fit
      )
    }
  }

  # Shape mapping: filled circle = summer (Verao), filled triangle = winter
  shape_vals <- c("Ver\u00e3o" = 16L, "Inverno" = 17L)

  p <- ggplot()

  if (!is.null(pred_df)) {
    p <- p +
      geom_ribbon(
        data        = pred_df,
        aes(x = pct, ymin = lwr, ymax = upr),
        fill        = "steelblue",
        alpha       = 0.20,
        inherit.aes = FALSE
      )
  }

  # Jittered points: colour = station, shape = period.
  # width jitter spreads grain-% values slightly to reduce overplotting.
  # height jitter is used only for integer responses (S_qual, S_algae).
  p <- p +
    geom_jitter(
      data        = df_plot,
      aes(x = pct, y = resp, colour = station, shape = periodo),
      width       = 0.4,
      height      = jitter_height,
      alpha       = 0.65,
      size        = 2,
      inherit.aes = FALSE
    )

  if (!is.null(pred_df)) {
    p <- p +
      geom_line(
        data        = pred_df,
        aes(x = pct, y = fit),
        colour      = "steelblue3",
        linewidth   = 1.1,
        inherit.aes = FALSE
      )
  }

  p +
    annotate(
      "text",
      x        = -Inf, y = Inf,
      label    = panel_letter,
      hjust    = -0.3, vjust = 1.3,
      fontface = "bold", size = 7, colour = "black"
    ) +
    annotate(
      "text",
      x        = Inf, y = Inf,
      label    = ann,
      hjust    = 1.05, vjust = 1.2,
      fontface = "bold", size = 3.8, colour = "black"
    ) +
    scale_colour_viridis_d(
      name   = "Esta\u00e7\u00e3o",
      option = "turbo",
      end    = 0.90
    ) +
    scale_shape_manual(values = shape_vals, name = "Per\u00edodo") +
    guides(colour = guide_legend(nrow = 2, ncol = 6, byrow = TRUE)) +
    labs(x = x_lab, y = y_lab) +
    theme_report(
      axis_text_size  = 14,
      axis_title_size = 15,
      legend_tit_size = 14,
      legend_txt_size = 12,
      strip_size      = 14,
      title_size      = 16
    ) +
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5)
    )
}

# ---------------------------------------------------------------------------
# 12.4  Response and granulometry definitions
# ---------------------------------------------------------------------------

.response_defs <- list(
  list(
    col           = "N",
    label         = "Zoobentos quantitativo \u2014 Abund\u00e2ncia total",
    y_lab         = "Abund\u00e2ncia total (ind.)",
    file          = "abund_total",
    jitter_height = 0
  ),
  list(
    col           = "H",
    label         = "Zoobentos quantitativo \u2014 Diversidade de Shannon (H')",
    y_lab         = "H' (nats)",
    file          = "shannon",
    jitter_height = 0
  ),
  list(
    col           = "D_marg",
    label         = "Zoobentos quantitativo \u2014 Riqueza de Margalef (D)",
    y_lab         = "D (Margalef)",
    file          = "margalef",
    jitter_height = 0
  ),
  list(
    col           = "J",
    label         = "Zoobentos quantitativo \u2014 Equitabilidade de Pielou (J')",
    y_lab         = "J' (Pielou)",
    file          = "pielou",
    jitter_height = 0
  ),
  list(
    col           = "S_qual",
    label         = "Zoobentos qualitativo \u2014 N\u00famero de esp\u00e9cies",
    y_lab         = "N\u00ba de esp\u00e9cies",
    file          = "s_quali",
    jitter_height = 0.15   # integer response: small vertical jitter
  ),
  list(
    col           = "S_algae",
    label         = "Algas ocorr\u00eancia \u2014 N\u00famero de esp\u00e9cies",
    y_lab         = "N\u00ba de esp\u00e9cies",
    file          = "s_algae",
    jitter_height = 0.15   # integer response: small vertical jitter
  )
)

.grain_defs <- list(
  list(col = "areia",    x_lab = "Areia (%)",    letter = "A"),
  list(col = "cascalho", x_lab = "Cascalho (%)", letter = "B"),
  list(col = "lama",     x_lab = "Lama (%)",     letter = "C")
)

# ---------------------------------------------------------------------------
# 12.5  Fit + plot loop
# ---------------------------------------------------------------------------

for (resp in .response_defs) {
  message("  GAM: ", resp$label)
  panels <- vector("list", 3L)

  for (i in seq_along(.grain_defs)) {
    gd <- .grain_defs[[i]]
    message("    grain: ", gd$col)

    fit_res <- .fit_gam_grain(bio_grain, resp$col, gd$col)
    m       <- fit_res$model
    n_obs   <- fit_res$n_obs

    if (!is.null(m)) {
      sm     <- summary(m)
      dev_ex <- sm$dev.expl
      prow   <- grep("^s\\(pct\\)", rownames(sm$s.table), value = TRUE)[1]
      pval   <- if (!is.na(prow)) sm$s.table[prow, "p-value"] else NA_real_
      pval_t <- if (!is.na(pval)) format_pvalue(pval) else "p = NA"
    } else {
      dev_ex <- NA_real_
      pval_t <- if (n_obs < 10L) "model failed (n < 10)" else "model failed"
    }

    panels[[i]] <- .plot_gam_grain_panel(
      model         = m,
      df_obs        = bio_grain,
      response_col  = resp$col,
      grain_col     = gd$col,
      x_lab         = gd$x_lab,
      y_lab         = resp$y_lab,
      panel_letter  = gd$letter,
      dev_expl      = dev_ex,
      pval_str      = pval_t,
      n_obs         = n_obs,
      jitter_height = resp$jitter_height
    )
  }

  combined <- patchwork::wrap_plots(panels, nrow = 1) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = resp$label,
      theme = theme(
        plot.title      = element_text(face = "bold", hjust = 0.5, size = 18),
        legend.position = "bottom"
      )
    )

  save_plot(
    combined,
    build_filename(paste0("gam_", resp$file), data_type = "granulometry"),
    height = 9,
    width  = 20
  )
}

# ==============================================================================
# SECTION 13: SIMPER — SEASONAL DISSIMILARITY BETWEEN SUMMER AND WINTER
#
# Goal: identify which species most explain the dissimilarity between Verão
# (summer) and Inverno (winter) using vegan::simper().
#
# Sampling units: ano × periodo × station (replicates within each season).
# Pooling strategy: all years together.
#
# Station scopes analysed:
#   all_current_stations     — all 12 CURRENT_STATIONS
#   focal_I4_H4_I5_J5        — stations I4, H4, I5, J5
#   remaining_current_stations — CURRENT_STATIONS minus the four focal ones
#
# Datasets:
#   quanti — Bray-Curtis on fourth-root-transformed abundances
#   quali  — binary presence/absence (Jaccard-compatible input)
#   algae  — binary occurrence (Jaccard-compatible input)
#
# Outputs (results/tables/):
#   tronox_temporal_simper_summer_winter_all_results.xlsx
#   tronox_temporal_simper_summer_winter_top70.xlsx
# ==============================================================================

# ---------------------------------------------------------------------------
# 13.0  Station scope definitions
# ---------------------------------------------------------------------------

SIMPER_FOCAL     <- c("I4", "H4", "I5", "J5")
SIMPER_REMAINING <- setdiff(CURRENT_STATIONS, SIMPER_FOCAL)

simper_scopes <- list(
  all_current_stations      = CURRENT_STATIONS,
  focal_I4_H4_I5_J5         = SIMPER_FOCAL,
  remaining_current_stations = SIMPER_REMAINING
)

# ---------------------------------------------------------------------------
# 13.1  Helper: build a community matrix from a long-format data frame
#
# Arguments:
#   long_df     — long-format data frame with columns ano, periodo, station,
#                 especie, and <value_col>
#   value_col   — name of the value column ("abundance", "presence", "occurrence")
#   agg_fn      — aggregation function applied per ano × periodo × station × especie
#                 (sum for quantitative; max for qualitative/algae)
#   transform   — optional transformation applied to the matrix (e.g. ^0.25)
#   stations    — character vector of stations to keep
#
# Returns a list with:
#   comm        — species × sample matrix (rows = samples, columns = species)
#   group       — named character vector with "summer" or "winter" per row
# ---------------------------------------------------------------------------

.build_simper_matrix <- function(long_df, value_col, agg_fn, transform = identity,
                                  stations) {
  df <- long_df %>%
    mutate(
      station = toupper(station),
      periodo = normalise_period(periodo)
    ) %>%
    filter(station %in% stations, periodo %in% c("summer", "winter")) %>%
    group_by(ano, periodo, station, especie) %>%
    summarise(val = agg_fn(!!sym(value_col), na.rm = TRUE), .groups = "drop")

  if (nrow(df) == 0L) return(NULL)

  # Pivot to wide (samples × species)
  wide <- df %>%
    pivot_wider(
      id_cols     = c(ano, periodo, station),
      names_from  = especie,
      values_from = val,
      values_fill = 0
    ) %>%
    arrange(ano, periodo, station)

  # Row names: ano_periodo_station
  row_ids <- paste(wide$ano, wide$periodo, wide$station, sep = "_")
  group   <- wide$periodo   # "summer" or "winter"

  comm <- wide %>%
    select(-ano, -periodo, -station) %>%
    mutate(across(everything(), ~ replace_na(suppressWarnings(as.numeric(.x)), 0))) %>%
    as.matrix()

  rownames(comm) <- row_ids

  # Remove rows with zero total (empty samples)
  keep <- rowSums(comm, na.rm = TRUE) > 0
  if (sum(keep) < 2L) return(NULL)
  comm  <- comm[keep, , drop = FALSE]
  group <- group[keep]

  # Apply transformation (e.g. fourth-root for Bray-Curtis)
  comm <- transform(comm)

  list(comm = comm, group = group)
}

# ---------------------------------------------------------------------------
# 13.2  Helper: run vegan::simper() with a safety wrapper
# ---------------------------------------------------------------------------

.run_simper <- function(comm, group, permutations = 999) {
  # Need at least 2 samples in each group
  tab <- table(group)
  if (any(tab < 2L)) {
    warning("  [SIMPER skip] Fewer than 2 samples in one season: ",
            paste(names(tab), "=", tab, collapse = ", "))
    return(NULL)
  }
  tryCatch(
    vegan::simper(comm, group = group, permutations = permutations),
    error = function(e) {
      message("  [SIMPER error] ", conditionMessage(e))
      NULL
    }
  )
}

# ---------------------------------------------------------------------------
# 13.3  Helper: tidy vegan::simper() output into a data frame
#
# vegan names the comparison "summer_winter" or "winter_summer" depending on
# factor order — we detect the correct key regardless of direction.
# ---------------------------------------------------------------------------

.tidy_simper <- function(simper_obj, data_type, station_scope) {
  if (is.null(simper_obj)) return(NULL)

  # Find the summer-vs-winter key (could be either order)
  keys      <- names(simper_obj)
  sw_key    <- keys[grepl("summer", keys) & grepl("winter", keys)]
  if (length(sw_key) == 0L) {
    message("  [SIMPER tidy] no summer/winter comparison found in output.")
    return(NULL)
  }
  sw_key <- sw_key[1]

  res <- simper_obj[[sw_key]]

  # vegan returns a list; convert to data frame
  df <- tibble(
    species                = names(res$average),
    average_contribution   = as.numeric(res$average),
    sd                     = as.numeric(res$sd),
    ratio                  = as.numeric(res$ratio),
    ava                    = as.numeric(res$ava),
    avb                    = as.numeric(res$avb),
    p_value                = if (!is.null(res$p)) as.numeric(res$p) else NA_real_
  ) %>%
    arrange(desc(average_contribution)) %>%
    mutate(
      cumulative_contribution = cumsum(average_contribution),
      contribution_percent    = average_contribution /
                                  sum(average_contribution, na.rm = TRUE) * 100,
      data_type               = data_type,
      station_scope           = station_scope,
      comparison              = gsub("_", " vs ", sw_key)
    ) %>%
    select(
      data_type, station_scope, comparison,
      species, average_contribution, sd, ratio,
      ava, avb, cumulative_contribution, contribution_percent,
      p_value
    )

  df
}

# ---------------------------------------------------------------------------
# 13.4  Dataset definitions for SIMPER
# ---------------------------------------------------------------------------

.simper_datasets <- list(
  quanti = list(
    long      = zoo_quant_long,
    value_col = "abundance",
    agg_fn    = sum,
    transform = function(m) m ^ 0.25,
    label     = "quanti"
  ),
  quali = list(
    long      = zoo_qual_long,
    value_col = "presence",
    agg_fn    = max,
    transform = identity,
    label     = "quali"
  ),
  algae = list(
    long      = algae_occ_long,
    value_col = "occurrence",
    agg_fn    = max,
    transform = identity,
    label     = "algae"
  )
)

# ---------------------------------------------------------------------------
# 13.5  Main SIMPER loop
# ---------------------------------------------------------------------------

simper_all_rows <- list()

for (dset_nm in names(.simper_datasets)) {
  dset <- .simper_datasets[[dset_nm]]
  message("  SIMPER: dataset = ", dset_nm)

  for (scope_nm in names(simper_scopes)) {
    stations_scope <- simper_scopes[[scope_nm]]
    message("    scope: ", scope_nm,
            " (", length(stations_scope), " stations)")

    # Build community matrix
    mat_obj <- .build_simper_matrix(
      long_df   = dset$long,
      value_col = dset$value_col,
      agg_fn    = dset$agg_fn,
      transform = dset$transform,
      stations  = stations_scope
    )

    if (is.null(mat_obj)) {
      message("    [skip] insufficient data for this scope.")
      next
    }

    # Run SIMPER
    sim_obj <- .run_simper(mat_obj$comm, mat_obj$group, permutations = 999)
    if (is.null(sim_obj)) next

    # Tidy results
    tidy_df <- .tidy_simper(sim_obj, data_type = dset_nm, station_scope = scope_nm)
    if (!is.null(tidy_df) && nrow(tidy_df) > 0L) {
      simper_all_rows[[length(simper_all_rows) + 1L]] <- tidy_df
    }
  }
}

# ---------------------------------------------------------------------------
# 13.6  Combine, filter and export
# ---------------------------------------------------------------------------

if (length(simper_all_rows) > 0L) {

  simper_all <- bind_rows(simper_all_rows)

  # Top-70% cumulative contribution per dataset × scope
  simper_top70 <- simper_all %>%
    group_by(data_type, station_scope, comparison) %>%
    arrange(desc(average_contribution), .by_group = TRUE) %>%
    mutate(cum_pct = cumsum(contribution_percent)) %>%
    # Keep the row that first exceeds 70 % AND all rows before it
    filter(
      lag(cum_pct, default = 0) < 70 | row_number() == 1L
    ) %>%
    ungroup() %>%
    select(-cum_pct)

  save_table(
    simper_all,
    "tronox_temporal_simper_summer_winter_all_results.xlsx"
  )

  save_table(
    simper_top70,
    "tronox_temporal_simper_summer_winter_top70.xlsx"
  )

  message(
    "  SIMPER complete. ",
    nrow(simper_all),  " species rows (all); ",
    nrow(simper_top70), " rows (top 70%)."
  )

} else {
  message("  [SIMPER] No results were produced — check data availability.")
}

# ==============================================================================
# SECTION 13 (cont.): SIMPER PLOTS
#
# One horizontal bar chart per dataset × station scope, plus one faceted plot
# per dataset combining all three scopes.
# Top-N species are selected per group so figures remain readable.
# ==============================================================================

# ---------------------------------------------------------------------------
# 13.7  Configuration
# ---------------------------------------------------------------------------

# Maximum number of species shown per panel (adjust as needed)
SIMPER_PLOT_TOP_N <- 15L

# Friendly labels for station scope in subtitles / facet strips
.scope_labels <- c(
  all_current_stations       = "Todas as esta\u00e7\u00f5es atuais",
  focal_I4_H4_I5_J5          = "Esta\u00e7\u00f5es focais (I4, H4, I5, J5)",
  remaining_current_stations = "Esta\u00e7\u00f5es restantes"
)

# Friendly labels for data type
.dtype_labels <- c(
  quanti = "Zoobentos quantitativo",
  quali  = "Zoobentos qualitativo",
  algae  = "Algas"
)

# Colour palette for station scopes (colour-blind-safe)
.scope_colours <- c(
  all_current_stations       = "#0072B2",
  focal_I4_H4_I5_J5          = "#E69F00",
  remaining_current_stations = "#009E73"
)

# ---------------------------------------------------------------------------
# 13.8  Helper: single horizontal bar plot for one dataset × scope
# ---------------------------------------------------------------------------

.plot_simper_bar <- function(df_scope, data_type, scope_nm) {
  if (is.null(df_scope) || nrow(df_scope) == 0L) return(NULL)

  scope_lbl <- .scope_labels[scope_nm]
  dtype_lbl <- .dtype_labels[data_type]

  # Reorder species by contribution within this panel
  df_plot <- df_scope %>%
    mutate(species = forcats::fct_reorder(species, contribution_percent))

  bar_colour <- .scope_colours[scope_nm]

  ggplot(df_plot,
         aes(x = contribution_percent, y = species)) +
    geom_col(fill = bar_colour, width = 0.7, colour = "white") +
    geom_text(
      aes(label = paste0(round(contribution_percent, 1), "%")),
      hjust     = -0.15,
      size      = 3.8,
      fontface  = "bold",
      colour    = "black"
    ) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.18)),
      limits = c(0, NA)
    ) +
    labs(
      x        = "Contribui\u00e7\u00e3o para a dissimilaridade (%)",
      y        = "Esp\u00e9cie",
      title    = paste0(
        "SIMPER \u2014 esp\u00e9cies que mais contribuem para a ",
        "dissimilaridade Ver\u00e3o \u00d7 Inverno"
      ),
      subtitle = paste0(dtype_lbl, " | ", scope_lbl)
    ) +
    theme_report(
      axis_text_size  = 13,
      axis_title_size = 14,
      legend_tit_size = 13,
      legend_txt_size = 12,
      strip_size      = 13,
      title_size      = 15
    ) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA,
                                     linewidth = 0.5),
      plot.subtitle   = element_text(size = 13, hjust = 0.5),
      axis.text.y     = element_text(face = "italic")
    )
}

# ---------------------------------------------------------------------------
# 13.9  Helper: faceted plot combining all three scopes for one data type
# ---------------------------------------------------------------------------

.plot_simper_faceted <- function(df_type, data_type) {
  if (is.null(df_type) || nrow(df_type) == 0L) return(NULL)

  dtype_lbl <- .dtype_labels[data_type]

  # Reorder species within each facet independently via interaction label
  df_plot <- df_type %>%
    mutate(
      scope_label = factor(
        .scope_labels[station_scope],
        levels = .scope_labels
      ),
      # Create a unique id for species × scope so reordering works per facet
      species_scope = interaction(station_scope, species, sep = "___")
    )

  # Build ordering: within each scope, sort by contribution
  order_df <- df_plot %>%
    arrange(station_scope, contribution_percent) %>%
    mutate(order_key = row_number())

  df_plot <- df_plot %>%
    left_join(
      order_df %>% select(species_scope, order_key),
      by = "species_scope"
    ) %>%
    mutate(species_ord = reorder(species_scope, order_key))

  ggplot(df_plot,
         aes(x = contribution_percent,
             y = species_ord,
             fill = station_scope)) +
    geom_col(width = 0.7, colour = "white") +
    geom_text(
      aes(label = paste0(round(contribution_percent, 1), "%")),
      hjust    = -0.15,
      size     = 3.2,
      fontface = "bold",
      colour   = "black"
    ) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.18)),
      limits = c(0, NA)
    ) +
    scale_y_discrete(
      labels = function(x) sub("^.*___", "", x)   # strip the scope prefix
    ) +
    scale_fill_manual(
      values = .scope_colours,
      labels = .scope_labels,
      name   = "Escopo"
    ) +
    facet_wrap(~ scope_label, scales = "free_y", ncol = 1) +
    labs(
      x        = "Contribui\u00e7\u00e3o para a dissimilaridade (%)",
      y        = "Esp\u00e9cie",
      title    = paste0(
        "SIMPER \u2014 esp\u00e9cies que mais contribuem para a ",
        "dissimilaridade Ver\u00e3o \u00d7 Inverno"
      ),
      subtitle = dtype_lbl
    ) +
    theme_report(
      axis_text_size  = 12,
      axis_title_size = 13,
      legend_tit_size = 13,
      legend_txt_size = 12,
      strip_size      = 13,
      title_size      = 15
    ) +
    theme(
      panel.border    = element_rect(colour = "black", fill = NA,
                                     linewidth = 0.5),
      plot.subtitle   = element_text(size = 13, hjust = 0.5),
      axis.text.y     = element_text(face = "italic"),
      legend.position = "none"   # scope is already shown via facet label
    )
}

# ---------------------------------------------------------------------------
# 13.10  Build plot data and generate figures
# ---------------------------------------------------------------------------

if (exists("simper_all") && nrow(simper_all) > 0L) {

  # Select top-N species per dataset × scope (by contribution %)
  simper_plot_df <- simper_all %>%
    group_by(data_type, station_scope, comparison) %>%
    slice_max(order_by = contribution_percent,
              n         = SIMPER_PLOT_TOP_N,
              with_ties = FALSE) %>%
    ungroup()

  # ---- Individual plots (one per dataset × scope) --------------------------
  for (dset_nm in names(.simper_datasets)) {
    for (scope_nm in names(simper_scopes)) {

      df_sub <- simper_plot_df %>%
        filter(data_type == dset_nm, station_scope == scope_nm)

      if (nrow(df_sub) == 0L) {
        message("  [SIMPER plot] no data for ", dset_nm, " / ", scope_nm,
                " — skipped.")
        next
      }

      p <- .plot_simper_bar(df_sub, dset_nm, scope_nm)

      n_spp    <- nrow(df_sub)
      fig_h    <- max(5, 1.5 + n_spp * 0.40)   # scale height to species count

      save_plot(
        p,
        build_filename(
          paste0("simper_summer_winter_top", SIMPER_PLOT_TOP_N, "_",
                 scope_nm),
          data_type = dset_nm
        ),
        height = fig_h,
        width  = 12
      )
    }
  }

  # ---- Faceted plots (all scopes combined, one per dataset) ----------------
  for (dset_nm in names(.simper_datasets)) {

    df_type <- simper_plot_df %>%
      filter(data_type == dset_nm)

    if (nrow(df_type) == 0L) next

    p_fac <- .plot_simper_faceted(df_type, dset_nm)

    n_spp_total <- df_type %>%
      group_by(station_scope) %>%
      summarise(n = n(), .groups = "drop") %>%
      pull(n) %>%
      sum()

    fig_h_fac <- max(10, 2 + n_spp_total * 0.35)

    save_plot(
      p_fac,
      build_filename(
        paste0("simper_summer_winter_top", SIMPER_PLOT_TOP_N, "_faceted"),
        data_type = dset_nm
      ),
      height = fig_h_fac,
      width  = 14
    )
  }

  message("  SIMPER plots complete.")

} else {
  message("  [SIMPER plots] simper_all not available — plots skipped.")
}

# ==============================================================================
# SECTION 14: GENERAL BIOLOGICAL SUMMARY TABLES
#
# Creates one combined summary table with:
#   - One overall row (all current stations × all years × both periods)
#   - One row per CURRENT_STATION (all years × both periods)
#
# Metrics computed per scope:
#   Part 1  Species richness (unique species with at least one record)
#   Part 2  Total individuals / presence records / occurrence records
#   Part 3  Shannon-Wiener diversity (mean, SD, SE, n valid samples)
#           computed at the ano × periodo × station sample level, then
#           summarised across samples within each scope
#
# Output:
#   tronox_temporal_general_biological_summary_overall_and_by_station.xlsx
# ==============================================================================

# ---------------------------------------------------------------------------
# 14.1  Helper: species richness per scope
#
# Arguments:
#   long_df   — long-format data frame
#   val_col   — value column to test > 0
#   stations  — character vector of stations to include
#   by_station — if TRUE, return one row per station; if FALSE, one overall row
# ---------------------------------------------------------------------------

.species_richness <- function(long_df, val_col, stations, by_station = FALSE) {
  df <- long_df %>%
    mutate(station = toupper(station)) %>%
    filter(station %in% stations)

  # Keep only positive records
  df <- df %>%
    filter(.data[[val_col]] > 0)

  if (by_station) {
    df %>%
      group_by(station) %>%
      summarise(n_species = n_distinct(especie), .groups = "drop") %>%
      mutate(station = toupper(station))
  } else {
    tibble(station = "all_current_stations",
           n_species = n_distinct(df$especie))
  }
}

# ---------------------------------------------------------------------------
# 14.2  Helper: total abundance / presence / occurrence per scope
# ---------------------------------------------------------------------------

.total_records <- function(long_df, val_col, stations, by_station = FALSE) {
  df <- long_df %>%
    mutate(station = toupper(station)) %>%
    filter(station %in% stations)

  if (by_station) {
    df %>%
      group_by(station) %>%
      summarise(total = sum(.data[[val_col]], na.rm = TRUE), .groups = "drop") %>%
      mutate(station = toupper(station))
  } else {
    tibble(station = "all_current_stations",
           total   = sum(df[[val_col]], na.rm = TRUE))
  }
}

# ---------------------------------------------------------------------------
# 14.3  Helper: Shannon-Wiener diversity per scope
#
# Diversity is computed at the ano × periodo × station sample level, then
# summarised (mean, sd, se, n) within the requested scope.
# ---------------------------------------------------------------------------

.shannon_summary <- function(long_df, val_col, stations, by_station = FALSE) {

  # Compute H' per sample (ano × periodo × station)
  sample_h <- long_df %>%
    mutate(station = toupper(station)) %>%
    filter(station %in% stations) %>%
    group_by(ano, periodo, station) %>%
    summarise(
      H = {
        v <- .data[[val_col]]
        v <- v[!is.na(v) & v > 0]
        if (length(v) >= 2L) vegan::diversity(v, index = "shannon")
        else if (length(v) == 1L) 0
        else NA_real_
      },
      .groups = "drop"
    )

  # Summarise across samples
  .summarise_h <- function(df) {
    vals <- df$H[!is.na(df$H)]
    n    <- length(vals)
    tibble(
      shannon_mean = if (n > 0) round(mean(vals), 4)              else NA_real_,
      shannon_sd   = if (n > 1) round(sd(vals),   4)              else NA_real_,
      shannon_se   = if (n > 1) round(sd(vals) / sqrt(n), 4)      else NA_real_,
      shannon_n    = n
    )
  }

  if (by_station) {
    sample_h %>%
      group_by(station) %>%
      group_modify(~ .summarise_h(.x)) %>%
      ungroup() %>%
      mutate(station = toupper(station))
  } else {
    .summarise_h(sample_h) %>%
      mutate(station = "all_current_stations") %>%
      select(station, everything())
  }
}

# ---------------------------------------------------------------------------
# 14.4  Build rows for one scope set (overall OR by-station)
# ---------------------------------------------------------------------------

.build_bio_rows <- function(by_station) {
  stations <- CURRENT_STATIONS

  # ── Part 1: species richness ──────────────────────────────────────────────
  rich_qual  <- .species_richness(zoo_qual_long,  "presence",   stations, by_station)
  rich_quant <- .species_richness(zoo_quant_long, "abundance",  stations, by_station)
  rich_algae <- .species_richness(algae_occ_long, "occurrence", stations, by_station)

  # ── Part 2: totals ────────────────────────────────────────────────────────
  tot_qual   <- .total_records(zoo_qual_long,  "presence",   stations, by_station)
  tot_quant  <- .total_records(zoo_quant_long, "abundance",  stations, by_station)
  tot_algae  <- .total_records(algae_occ_long, "occurrence", stations, by_station)

  # ── Part 3: Shannon ───────────────────────────────────────────────────────
  shan_quant <- .shannon_summary(zoo_quant_long, "abundance",  stations, by_station)
  shan_qual  <- .shannon_summary(zoo_qual_long,  "presence",   stations, by_station)
  shan_algae <- .shannon_summary(algae_occ_long, "occurrence", stations, by_station)

  # ── Join all parts by station ─────────────────────────────────────────────
  rows <- rich_quant %>%
    rename(zoo_quant_species_total = n_species) %>%
    full_join(
      rich_qual  %>% rename(zoo_qual_species_total  = n_species),
      by = "station"
    ) %>%
    full_join(
      rich_algae %>% rename(algae_species_total = n_species),
      by = "station"
    ) %>%
    full_join(
      tot_quant %>% rename(zoo_quant_total_individuals        = total),
      by = "station"
    ) %>%
    full_join(
      tot_qual  %>% rename(zoo_qual_total_presence_records    = total),
      by = "station"
    ) %>%
    full_join(
      tot_algae %>% rename(algae_total_occurrence_records     = total),
      by = "station"
    ) %>%
    full_join(
      shan_quant %>%
        rename(zoo_quant_shannon_mean = shannon_mean,
               zoo_quant_shannon_sd   = shannon_sd,
               zoo_quant_shannon_se   = shannon_se,
               zoo_quant_shannon_n    = shannon_n),
      by = "station"
    ) %>%
    full_join(
      shan_qual %>%
        rename(zoo_qual_shannon_mean = shannon_mean,
               zoo_qual_shannon_sd   = shannon_sd,
               zoo_qual_shannon_se   = shannon_se,
               zoo_qual_shannon_n    = shannon_n),
      by = "station"
    ) %>%
    full_join(
      shan_algae %>%
        rename(algae_shannon_mean = shannon_mean,
               algae_shannon_sd   = shannon_sd,
               algae_shannon_se   = shannon_se,
               algae_shannon_n    = shannon_n),
      by = "station"
    )

  rows
}

# ---------------------------------------------------------------------------
# 14.5  Assemble final table
# ---------------------------------------------------------------------------

# Overall row (all stations pooled)
overall_row <- .build_bio_rows(by_station = FALSE) %>%
  mutate(summary_scope = "overall_all_stations")

# Per-station rows
station_rows <- .build_bio_rows(by_station = TRUE) %>%
  mutate(summary_scope = station)

# Bind and impose station order
general_bio_summary <- bind_rows(overall_row, station_rows) %>%
  mutate(
    station       = factor(station,
                           levels = c("all_current_stations", CURRENT_STATIONS)),
    summary_scope = factor(summary_scope,
                           levels = c("overall_all_stations", CURRENT_STATIONS))
  ) %>%
  arrange(station) %>%
  mutate(station       = as.character(station),
         summary_scope = as.character(summary_scope)) %>%
  select(
    summary_scope, station,
    zoo_quant_species_total, zoo_qual_species_total, algae_species_total,
    zoo_quant_total_individuals, zoo_qual_total_presence_records,
    algae_total_occurrence_records,
    zoo_quant_shannon_mean, zoo_quant_shannon_sd,
    zoo_quant_shannon_se,  zoo_quant_shannon_n,
    zoo_qual_shannon_mean,  zoo_qual_shannon_sd,
    zoo_qual_shannon_se,   zoo_qual_shannon_n,
    algae_shannon_mean,    algae_shannon_sd,
    algae_shannon_se,      algae_shannon_n
  )

# ---------------------------------------------------------------------------
# 14.6  Export
# ---------------------------------------------------------------------------

save_table(
  general_bio_summary,
  build_filename("general_biological_summary_overall_and_by_station",
                 ext = "xlsx")
)

message(
  "  Section 14 complete. Summary table saved (",
  nrow(general_bio_summary), " rows, ",
  ncol(general_bio_summary), " columns)."
)
