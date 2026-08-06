# ==============================================================================
# Metal and trace-element GAMs, TRONOX monitoring series (2002-2025)
# Author: Eduardo HC Galvao - eduardohcgalvao@gmail.com
#
# This workflow is independently executable. It imports the environmental and
# biological inputs needed by its temporal and metal-biology GAMs.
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
# ==============================================================================
# SECTION 4: CREATE OUTPUT DIRECTORIES
# ==============================================================================

create_output_dirs(output_folder)

# ==============================================================================
# SECTION 5: ENVIRONMENTAL DATA IMPORT (env_long)
#
# Reads data/parametros_fisico_quimicos_tronox_2002_a_2025.*
# Pivots long; removes OLD_STATIONS; parses "< X" below-detection values.
# ==============================================================================

file_env <- detect_file("data/parametros_fisico_quimicos_tronox_2002_a_2025")

env_raw <- read_table(file_env) %>%
  janitor::clean_names()

env_station_cols <- setdiff(names(env_raw),
                             c("ano", "periodo", "matriz", "parametro"))

env_raw <- env_raw %>%
  mutate(periodo = normalise_period(periodo))

# Pivot long; keep only CURRENT_STATIONS
env_long <- env_raw %>%
  pivot_longer(
    cols      = all_of(env_station_cols),
    names_to  = "station",
    values_to = "value_raw"
  ) %>%
  mutate(station = toupper(station)) %>%
  filter(station %in% CURRENT_STATIONS)

# Parse "< X" below-detection-limit values -> X / 2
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

# Build unique variable names (matrix prefix + clean parameter name)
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

message("  env_long ready: ", nrow(env_long), " rows | ",
        n_distinct(env_long$parametro), " parameters | ",
        n_distinct(env_long$station), " stations.")

# ==============================================================================
# SECTION 6: GAM HELPER FUNCTIONS
# (same modelling helper used in Section 12 of 02_multivariate_environment.R)
# ==============================================================================

# --- 6.1  GAM fitting helper -------------------------------------------------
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

# --- 6.2  Single-panel plotting helper ---------------------------------------
.plot_gam_grain_panel <- function(model, df_obs, response_col, grain_col,
                                    x_lab, y_lab, panel_letter,
                                    dev_expl, pval_str, n_obs,
                                    jitter_height = 0,
                                    inv_transform = identity,
                                    family_label  = NULL) {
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

  ann <- paste0(
    if (!is.na(dev_expl))
      paste0("Dev. expl. = ", round(dev_expl * 100, 1), "%\n")
    else "",
    pval_str, "\nn = ", n_obs,
    if (!is.null(family_label)) paste0("\nFamily: ", family_label) else ""
  )

  pred_df <- NULL
  if (!is.null(model)) {
    ref_sta <- levels(df_plot$station)[1]
    pct_seq <- seq(min(df_plot$pct), max(df_plot$pct), length.out = 200)
    pred    <- tryCatch(
      predict(
        model,
        newdata = data.frame(pct = pct_seq, station = ref_sta),
        exclude = "s(station)",
        se.fit  = TRUE,
        type    = "link"
      ),
      error = function(e) NULL
    )
    if (!is.null(pred)) {
      # Apply inverse link to back-transform predictions to response scale:
      # identity for Gaussian, exp for Gamma(log), pmax(0,expm1()) for log1p.
      pred_df <- tibble(
        pct = pct_seq,
        fit = inv_transform(pred$fit),
        lwr = inv_transform(pred$fit - 1.96 * pred$se.fit),
        upr = inv_transform(pred$fit + 1.96 * pred$se.fit)
      )
    }
  }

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
      x = -Inf, y = Inf,
      label    = panel_letter,
      hjust    = -0.3, vjust = 1.3,
      fontface = "bold", size = 7, colour = "black"
    ) +
    annotate(
      "text",
      x = Inf, y = Inf,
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

# ==============================================================================
# SECTION M.1: METAL DATA PREPARATION HELPER
#
# .prep_metal_df()
#   Filters env_long by:
#     param_rx  — regex matching the `parametro` column (case-insensitive).
#     matrix_rx — regex matching the `matriz`    column (case-insensitive).
#   Returns a data frame with columns:
#     ano, periodo, station, value
#   suitable for direct use with .fit_gam_grain(df, "value", "ano") and
#   .plot_gam_grain_panel(model, df, "value", "ano", ...).
#
# convert_mgkg_to_pct:
#   When TRUE, rows where value > 100 are divided by 10 000, converting
#   sediment-Fe concentrations from mg/Kg (2002 only) to % (2003+).
#   Threshold 100 safely separates the two units because Fe % is always ≤ 100
#   while Fe mg/Kg in the dataset ranges from ~1 000 to ~70 000.
# ==============================================================================

.prep_metal_df <- function(param_rx, matrix_rx,
                            convert_mgkg_to_pct = FALSE) {

  df <- env_long %>%
    filter(
      grepl(param_rx,  parametro, ignore.case = TRUE),
      grepl(matrix_rx, matriz,    ignore.case = TRUE),
      station %in% CURRENT_STATIONS,
      !is.na(value)
    ) %>%
    select(ano, periodo, station, value) %>%
    mutate(
      ano     = as.integer(ano),
      station = factor(toupper(station), levels = CURRENT_STATIONS),
      periodo = normalise_period(as.character(periodo)),
      value   = as.numeric(value)
    ) %>%
    filter(is.finite(value))

  if (convert_mgkg_to_pct) {
    # Convert 2002 mg/Kg records to % so the full time series is in one unit.
    df <- df %>%
      mutate(value = ifelse(value > 100, value / 1e4, value))
  }

  df
}

# ==============================================================================
# SECTION M.2: METAL PANEL DEFINITIONS
#
# Each element in .metal_panel_defs defines one combined PNG figure:
#   element   — identifier used in log messages
#   title     — figure-level title (passed to plot_annotation())
#   file      — used in build_filename() to construct the output filename
#   panels    — list of per-panel specifications:
#       param_rx    : regex matched against the `parametro` column
#       matrix_rx   : regex matched against the `matriz` column
#       y_lab       : Y-axis label
#       letter      : panel letter (A, B, C …) displayed top-left
#       subtitle    : panel title added via labs(title = …)
#       convert     : logical — apply unit harmonisation in .prep_metal_df()
#
# Matching strategy:
#   Water Fe    — param_rx "^Fe\\s*\\(mg" excludes "FeD" (D would follow "Fe")
#   Water FeD   — param_rx "^FeD" is unambiguous
#   Sediment Fe — param_rx "^Fe\\b" matches both "Fe (mg/Kg)" and "Fe (%)"
#                  while correctly excluding "FeD" (no word boundary after FeD)
#   All others  — param_rx "^<symbol>\\b" with matrix_rx to separate matrices
#
# Metals NOT in the dataset: Mg, Ca, V, Ni, Ar (Ag?), Hg — excluded.
# ==============================================================================

.metal_panel_defs <- list(

  # ---------------------------------------------------------------------------
  # FERRO (Fe + FeD)
  #   Panel A — Fe (mg/L)  water (Agua de fundo)
  #   Panel B — FeD (mg/L) water (Agua de fundo)
  #   Panel C — Fe (%)     sediment (2003+); 2002 mg/Kg converted to %
  # ---------------------------------------------------------------------------
  list(
    element = "ferro",
    title   = "Par\u00e2metros ambientais \u2014 Ferro",
    file    = "ferro",
    panels  = list(
      list(
        param_rx  = "^Fe\\s*\\(mg",   # "Fe (mg/L)" only; excludes "FeD (mg/L)"
        matrix_rx = "fundo",
        y_lab     = "Fe (mg/L)",
        letter    = "A",
        subtitle  = "\u00c1gua de Fundo \u2014 Fe (mg/L)",
        convert   = FALSE
      ),
      list(
        param_rx  = "^FeD",           # "FeD (mg/L)" — dissolved iron
        matrix_rx = "fundo",
        y_lab     = "FeD (mg/L)",
        letter    = "B",
        subtitle  = "\u00c1gua de Fundo \u2014 FeD (mg/L)",
        convert   = FALSE
      ),
      list(
        param_rx  = "^Fe\\s*\\(mg",   # "Fe (mg/Kg)" only — excludes "Fe (%)"
        matrix_rx = "sedimento",
        y_lab     = "Fe (mg/Kg)",
        letter    = "C",
        subtitle  = "Sedimento \u2014 Fe (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # TIT\u00c2NIO (Ti)
  #   Panel A — Ti (mg/L)  water
  #   Panel B — Ti (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "titanio",
    title   = "Par\u00e2metros ambientais \u2014 Tit\u00e2nio",
    file    = "titanio",
    panels  = list(
      list(
        param_rx  = "^Ti\\b",
        matrix_rx = "sedimento",
        y_lab     = "Ti (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Ti (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # ALUM\u00cdNIO (Al)
  #   Present in water from 2003 and sediment from 2003/2004 onwards.
  #   Panel A — Al (mg/L)  water
  #   Panel B — Al (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "aluminio",
    title   = "Par\u00e2metros ambientais \u2014 Alum\u00ednio",
    file    = "aluminio",
    panels  = list(
      list(
        param_rx  = "^Al\\b",
        matrix_rx = "sedimento",
        y_lab     = "Al (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Al (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # MANGAN\u00caS (Mn)
  #   Panel A — Mn (mg/L)  water
  #   Panel B — Mn (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "manganes",
    title   = "Par\u00e2metros ambientais \u2014 Mangan\u00eas",
    file    = "manganes",
    panels  = list(
      list(
        param_rx  = "^Mn\\b",
        matrix_rx = "sedimento",
        y_lab     = "Mn (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Mn (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # CROMO (Cr)
  #   Panel A — Cr (mg/L)  water
  #   Panel B — Cr (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "cromo",
    title   = "Par\u00e2metros ambientais \u2014 Cromo",
    file    = "cromo",
    panels  = list(
      list(
        param_rx  = "^Cr\\b",
        matrix_rx = "sedimento",
        y_lab     = "Cr (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Cr (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # ZINCO (Zn)
  #   Panel A — Zn (mg/L)  water
  #   Panel B — Zn (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "zinco",
    title   = "Par\u00e2metros ambientais \u2014 Zinco",
    file    = "zinco",
    panels  = list(
      list(
        param_rx  = "^Zn\\b",
        matrix_rx = "sedimento",
        y_lab     = "Zn (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Zn (mg/Kg)",
        convert   = FALSE
      )
    )
  ),

  # ---------------------------------------------------------------------------
  # CHUMBO (Pb)
  #   Panel A — Pb (mg/L)  water
  #   Panel B — Pb (mg/Kg) sediment
  # ---------------------------------------------------------------------------
  list(
    element = "chumbo",
    title   = "Par\u00e2metros ambientais \u2014 Chumbo",
    file    = "chumbo",
    panels  = list(
      list(
        param_rx  = "^Pb\\b",
        matrix_rx = "sedimento",
        y_lab     = "Pb (mg/Kg)",
        letter    = "A",
        subtitle  = "Sedimento \u2014 Pb (mg/Kg)",
        convert   = FALSE
      )
    )
  )

)

# ==============================================================================
# SECTION M.2.5: MODEL SELECTION HELPER FOR METAL TEMPORAL GAMs
#
# .fit_select_metal_gam(df, element, panel_letter, matrix_label, param_label,
#                        diag_dir)
#
# For each metal x matrix panel, fits 2-3 candidate GAMs, runs basis-dimension
# and residual diagnostics, performs 5-fold blocked cross-validation by year,
# and selects the best model by minimum blocked-CV RMSE.
#
# Candidates (response ~ s(ano, k=5) + s(station, bs="re"), REML):
#   1. Gaussian(identity)  — original concentration scale (always)
#   2. Gamma(log)          — only when all values are strictly > 0
#   3. Gaussian(identity)  — log1p-transformed scale (always)
#
# Basis-dimension rule (k.check):
#   k-index < 0.90 AND p < 0.05  =>  refit with k = 7.
#   Retain refitted model only when k-index improves and model converges.
#
# Model selection:
#   1. Exclude candidates that failed to converge.
#   2. Select lowest blocked-CV RMSE; break ties with MAE.
#   3. If all CV values are NA, flag "diagnostic_warning" and fall back
#      to the first converged candidate.
#   CV errors are always computed on the ORIGINAL concentration scale.
#
# Returns a list with: model, n_obs, dev_expl, pval_str, family_label,
#                      inv_transform (link->response), is_log1p, diag_all_rows.
# ==============================================================================

.fit_select_metal_gam <- function(df, element, panel_letter,
                                   matrix_label, param_label, diag_dir) {

  # ---- Prepare shared modelling data frame (complete cases) ----------------
  df_fit <- df %>%
    transmute(
      resp    = as.numeric(value),
      pct     = as.numeric(ano),
      station = factor(station),
      periodo = normalise_period(as.character(periodo))
    ) %>%
    filter(!is.na(resp), !is.na(pct), is.finite(resp), is.finite(pct))

  n_obs         <- nrow(df_fit)
  df_fit$log1p_resp <- log1p(df_fit$resp)
  all_pos       <- all(df_fit$resp > 0)

  # ---- Helper: empty result on early failure --------------------------------
  .fail <- function(msg) {
    list(
      model = NULL, n_obs = n_obs, dev_expl = NA_real_,
      pval_str = msg, family_label = "none",
      inv_transform = identity, is_log1p = FALSE,
      diag_all_rows = data.frame(
        element = element, panel_letter = panel_letter,
        matrix = matrix_label, parametro = param_label,
        candidate = "none", selected = FALSE,
        family = "none", transformation = "none",
        n_obs = n_obs, final_k = NA_integer_,
        converged = FALSE, basis_flag = NA,
        min_k_index = NA_real_, k_pvalue = NA_real_,
        dev_expl = NA_real_, AIC = NA_real_, BIC = NA_real_,
        cv_rmse = NA_real_, cv_mae = NA_real_,
        diag_status = msg, stringsAsFactors = FALSE
      )
    )
  }

  if (n_obs < 10L || length(unique(as.character(df_fit$station))) < 2L)
    return(.fail("n < 10 or < 2 stations"))

  # ---- Candidate specifications --------------------------------------------
  .cands <- list(
    list(name = "Gaussian_raw",   resp_col = "resp",
         family = gaussian(),         family_lab = "Gaussian",
         transform = "none",          inv_fn = identity)
  )
  if (all_pos)
    .cands <- append(.cands, list(
      list(name = "Gamma_log",    resp_col = "resp",
           family = Gamma(link = "log"), family_lab = "Gamma(log)",
           transform = "none",          inv_fn = exp)
    ))
  .cands <- append(.cands, list(
    list(name = "Gaussian_log1p", resp_col = "log1p_resp",
         family = gaussian(),         family_lab = "Gaussian [log1p]",
         transform = "log1p",         inv_fn = function(x) pmax(0, expm1(x)))
  ))

  # ---- 5-fold blocked CV by year -------------------------------------------
  years_u <- sort(unique(df_fit$pct))
  n_yrs   <- length(years_u)
  n_folds <- min(5L, n_yrs)
  set.seed(123)
  fold_id <- rep(seq_len(n_folds), length.out = n_yrs)[sample(n_yrs)]

  .blocked_cv <- function(fam_obj, rcol, k_cv) {
    inv_cv <- if (rcol == "log1p_resp")              function(x) pmax(0, expm1(x)) else
               if (isTRUE(fam_obj$family == "Gamma"))                          exp  else
                                                                           identity
    rmse_v <- mae_v <- numeric(n_folds)
    for (fi in seq_len(n_folds)) {
      te_yrs <- years_u[fold_id == fi]
      is_te  <- df_fit$pct %in% te_yrs
      df_tr  <- df_fit[!is_te, ]; df_te <- df_fit[is_te, ]
      if (nrow(df_tr) < 8L || nrow(df_te) == 0L) {
        rmse_v[fi] <- NA_real_; mae_v[fi] <- NA_real_; next
      }
      fml_cv <- as.formula(sprintf(
        '%s ~ s(pct, k=%d) + s(station, bs="re")', rcol, k_cv))
      m_cv <- tryCatch(
        mgcv::gam(fml_cv, family = fam_obj, data = df_tr, method = "REML"),
        error = function(e) NULL
      )
      if (is.null(m_cv)) { rmse_v[fi] <- NA_real_; mae_v[fi] <- NA_real_; next }
      pr_lnk <- tryCatch(
        predict(m_cv, newdata = df_te, exclude = "s(station)",
                type = "link", se.fit = FALSE),
        error = function(e) rep(NA_real_, nrow(df_te))
      )
      pred_o <- inv_cv(pr_lnk)
      obs_o  <- if (rcol == "log1p_resp") expm1(df_te[[rcol]]) else df_te[[rcol]]
      err    <- pred_o - obs_o
      rmse_v[fi] <- sqrt(mean(err^2, na.rm = TRUE))
      mae_v[fi]  <- mean(abs(err),   na.rm = TRUE)
    }
    c(RMSE = mean(rmse_v, na.rm = TRUE), MAE = mean(mae_v, na.rm = TRUE))
  }

  # ---- Fit each candidate, run diagnostics ---------------------------------
  results <- vector("list", length(.cands))

  for (.ci in seq_along(.cands)) {
    .c   <- .cands[[.ci]]
    rcol <- .c$resp_col
    k    <- 5L

    fml5 <- as.formula(sprintf(
      '%s ~ s(pct, k=5) + s(station, bs="re")', rcol))
    .m <- tryCatch(
      mgcv::gam(fml5, family = .c$family, data = df_fit, method = "REML"),
      error = function(e) {
        message("    [fit error] ", .c$name, ": ", conditionMessage(e)); NULL
      }
    )
    conv <- !is.null(.m)
    min_ki <- NA_real_; kp <- NA_real_; bas_flag <- FALSE

    if (conv) {
      # k.check — suppress console output, retain matrix
      kc <- tryCatch({
        invisible(utils::capture.output(kmat <- mgcv::k.check(.m))); kmat
      }, error = function(e) NULL)

      if (!is.null(kc)) {
        pr <- grep("pct", rownames(kc), ignore.case = TRUE)[1L]
        if (!is.na(pr)) {
          min_ki   <- kc[pr, "k-index"]
          kp       <- kc[pr, "p-value"]
          bas_flag <- !is.na(min_ki) && !is.na(kp) &&
                      min_ki < 0.90 && kp < 0.05
        }
      }

      # Refit with k = 7 if basis is inadequate
      if (bas_flag) {
        fml7 <- as.formula(sprintf(
          '%s ~ s(pct, k=7) + s(station, bs="re")', rcol))
        .m7 <- tryCatch(
          mgcv::gam(fml7, family = .c$family, data = df_fit, method = "REML"),
          error = function(e) NULL
        )
        if (!is.null(.m7)) {
          kc7 <- tryCatch({
            invisible(utils::capture.output(k7 <- mgcv::k.check(.m7))); k7
          }, error = function(e) NULL)
          improved <- FALSE
          if (!is.null(kc7)) {
            p7 <- grep("pct", rownames(kc7), ignore.case = TRUE)[1L]
            improved <- !is.na(p7) && !is.na(kc7[p7, "k-index"]) &&
                        kc7[p7, "k-index"] > min_ki
          }
          if (improved && isTRUE(.m7$converged)) {
            .m <- .m7; k <- 7L
            kc <- if (!is.null(kc7)) kc7 else kc
            p7 <- grep("pct", rownames(kc), ignore.case = TRUE)[1L]
            if (!is.na(p7)) {
              min_ki   <- kc[p7, "k-index"]
              kp       <- kc[p7, "p-value"]
              bas_flag <- !is.na(min_ki) && !is.na(kp) &&
                          min_ki < 0.90 && kp < 0.05
            }
          }
        }
      }

      # Save gam.check() diagnostic PNG
      .png <- file.path(diag_dir,
        sprintf("gam_check_%s_%s_%s.png",
                element, panel_letter,
                gsub("[^A-Za-z0-9]", "_", .c$name)))
      tryCatch({
        grDevices::png(.png, width = 800, height = 800, res = 100)
        graphics::par(mfrow = c(2, 2))
        invisible(utils::capture.output(
          mgcv::gam.check(.m, rep.iter = 500)))
        grDevices::dev.off()
      }, error = function(e) {
        tryCatch(grDevices::dev.off(), error = function(e2) NULL)
      })

      .sm <- summary(.m)
      dex <- .sm$dev.expl
      aic <- AIC(.m);  bic <- BIC(.m)
      cv  <- tryCatch(.blocked_cv(.c$family, rcol, k),
                      error = function(e) c(RMSE = NA_real_, MAE = NA_real_))
    } else {
      dex <- NA_real_; aic <- NA_real_; bic <- NA_real_
      cv  <- c(RMSE = NA_real_, MAE = NA_real_)
    }

    results[[.ci]] <- list(
      name = .c$name, family_lab = .c$family_lab,
      transform = .c$transform,
      model = if (conv) .m else NULL,
      k = k, conv = conv, bas_flag = bas_flag,
      min_ki = min_ki, kp = kp,
      dev_expl = dex, aic = aic, bic = bic,
      cv_rmse = cv["RMSE"], cv_mae = cv["MAE"],
      inv_fn = .c$inv_fn,
      is_log1p = (.c$transform == "log1p")
    )
  }

  # ---- Model selection: lowest blocked-CV RMSE ----------------------------
  eligible <- Filter(function(r) r$conv && !is.na(r$cv_rmse), results)
  d_warn   <- length(eligible) == 0L
  if (d_warn) eligible <- Filter(function(r) r$conv, results)
  if (length(eligible) == 0L) return(.fail("all candidates failed"))

  eligible <- eligible[order(
    vapply(eligible, function(r) r$cv_rmse, numeric(1L)),
    vapply(eligible, function(r) r$cv_mae,  numeric(1L)),
    na.last = TRUE
  )]
  best   <- eligible[[1L]]
  d_stat <- if (d_warn) "diagnostic_warning" else "acceptable"

  pval_t <- tryCatch({
    sm_b <- summary(best$model)
    prow <- grep("^s\\(pct\\)", rownames(sm_b$s.table), value = TRUE)[1L]
    pval <- if (!is.na(prow)) sm_b$s.table[prow, "p-value"] else NA_real_
    if (!is.na(pval)) format_pvalue(pval) else "p = NA"
  }, error = function(e) "p = NA")

  message("    Selected: ", best$family_lab,
          " | CV RMSE = ", round(best$cv_rmse, 4L),
          " | CV MAE = ",  round(best$cv_mae,  4L),
          " | k = ", best$k, " | status = ", d_stat)

  diag_df <- do.call(rbind, lapply(results, function(r) {
    data.frame(
      element = element, panel_letter = panel_letter,
      matrix = matrix_label, parametro = param_label,
      candidate = r$name, selected = (r$name == best$name),
      family = r$family_lab, transformation = r$transform,
      n_obs = n_obs, final_k = r$k,
      converged = r$conv, basis_flag = r$bas_flag,
      min_k_index = r$min_ki, k_pvalue = r$kp,
      dev_expl = r$dev_expl, AIC = r$aic, BIC = r$bic,
      cv_rmse = r$cv_rmse, cv_mae = r$cv_mae,
      diag_status = if (r$name == best$name) d_stat else "not_selected",
      stringsAsFactors = FALSE
    )
  }))

  list(
    model         = best$model,
    n_obs         = n_obs,
    dev_expl      = best$dev_expl,
    pval_str      = pval_t,
    family_label  = best$family_lab,
    inv_transform = best$inv_fn,
    is_log1p      = best$is_log1p,
    diag_all_rows = diag_df
  )
}

# ==============================================================================
# SECTION M.3: GAM FITTING, MODEL SELECTION, AND FIGURE GENERATION LOOP
#
# Calls .fit_select_metal_gam() for each panel defined in .metal_panel_defs.
# The helper fits up to 3 candidate families, selects by 5-fold blocked CV
# RMSE, and returns the best model together with its inverse-link transform.
#
# .plot_gam_grain_panel() receives inv_transform and family_label so that
# prediction ribbons and lines are always plotted on the original concentration
# scale, regardless of the winning family.
#
# Figure width scales with the number of non-empty panels:
#   1 panel -> 9 in | 2 panels -> 14 in | 3 panels -> 20 in
# ==============================================================================

# Diagnostics dir + accumulation containers (populated by M.2.5 helper)
.diag_dir  <- file.path(output_folder, "plots", "diagnostics")
if (!dir.exists(.diag_dir)) dir.create(.diag_dir, recursive = TRUE)
.diag_rows <- data.frame()   # one row per candidate per panel
.sed_cache <- list()          # cache sedimento results for Section M.3.5

for (.metal in .metal_panel_defs) {

  message("\n--- Metal GAM: ", .metal$element, " ---")

  .n_panels <- length(.metal$panels)
  .panels   <- vector("list", .n_panels)

  for (.i in seq_len(.n_panels)) {

    .pd <- .metal$panels[[.i]]
    message("  panel ", .pd$letter, " | parametro ~ \"", .pd$param_rx,
            "\" | matriz ~ \"", .pd$matrix_rx, "\"")

    # ---- Prepare data -------------------------------------------------------
    .df <- .prep_metal_df(
      param_rx            = .pd$param_rx,
      matrix_rx           = .pd$matrix_rx,
      convert_mgkg_to_pct = .pd$convert
    )

    if (nrow(.df) == 0) {
      message("    [skip] No data found — panel omitted.")
      .panels[[.i]] <- NULL
      next
    }

    message("    n = ", nrow(.df),
            " | stations = ", n_distinct(as.character(.df$station)),
            " | years = ",    n_distinct(.df$ano))

    # ---- Model selection (Section M.2.5): fit candidates, run CV ----------
    .sel   <- .fit_select_metal_gam(
      df           = .df,
      element      = .metal$element,
      panel_letter = .pd$letter,
      matrix_label = .pd$matrix_rx,
      param_label  = .pd$y_lab,
      diag_dir     = .diag_dir
    )
    .m      <- .sel$model
    .n_obs  <- .sel$n_obs
    .dev_ex <- .sel$dev_expl
    .pval_t <- .sel$pval_str
    .diag_rows <- dplyr::bind_rows(.diag_rows, .sel$diag_all_rows)

    # Cache sedimento results for Section M.3.5 (avoids re-fitting)
    if (.pd$matrix_rx == "sedimento") {
      .sed_cache[[.metal$file]] <- list(
        model         = .sel$model,
        n_obs         = .sel$n_obs,
        dev_expl      = .sel$dev_expl,
        pval_str      = .sel$pval_str,
        inv_transform = .sel$inv_transform,
        family_label  = .sel$family_label
      )
    }

    # ---- Build panel (back-transformed to response scale) -------------------
    .p <- .plot_gam_grain_panel(
      model         = .m,
      df_obs        = .df,
      response_col  = "value",
      grain_col     = "ano",
      x_lab         = "Ano",
      y_lab         = .pd$y_lab,
      panel_letter  = .pd$letter,
      dev_expl      = .dev_ex,
      pval_str      = .pval_t,
      n_obs         = .n_obs,
      jitter_height = 0,
      inv_transform = .sel$inv_transform,
      family_label  = .sel$family_label
    )

    # Append panel title (matrix + parameter label) without modifying the
    # shared helper function.
    .panels[[.i]] <- .p +
      labs(title = .pd$subtitle) +
      theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5,
                                      margin = margin(b = 4)))
  }

  # ---- Combine non-empty panels into one figure ----------------------------
  .panels <- Filter(Negate(is.null), .panels)

  if (length(.panels) == 0) {
    message("  [skip] All panels empty for: ", .metal$element)
    next
  }

  .combined <- patchwork::wrap_plots(.panels, nrow = 1) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = .metal$title,
      theme = theme(
        plot.title      = element_text(face = "bold", hjust = 0.5, size = 18),
        legend.position = "bottom"
      )
    )

  # Width: 20 in for 3 panels (same as grain GAMs), 14 in for 2 panels.
  .fig_width <- if (length(.panels) >= 3) 20 else 14

  save_plot(
    .combined,
    build_filename(paste0("gam_metal_", .metal$file), data_type = "ambiental"),
    height = 9,
    width  = .fig_width
  )
}

# ==============================================================================
# SECTION M.3.5: COMBINED SEDIMENTO FIGURE (all metals, temporal trend)
#
# One patchwork figure with all 7 sedimento metals arranged in 2 rows × 4
# columns.  Re-runs the full fitting + plotting pipeline for each sedimento
# metal so this section is fully self-contained within the script.
#
# X = Ano (year),  Y = concentration (mg/Kg)
# Output: tronox_temporal_ambiental_gam_metais_sedimento.png
# ==============================================================================

message("\n--- Combined sedimento figure ---")

# Each entry has a file_key that matches .metal$file in M.3 for .sed_cache lookup.
.sed_defs <- list(
  list(param_rx = "^Fe\\s*\\(mg", y_lab = "Fe (mg/Kg)",  letter = "A",
       title = "Ferro",          file_key = "ferro"),
  list(param_rx = "^Ti\\b",       y_lab = "Ti (mg/Kg)",  letter = "B",
       title = "Tit\u00e2nio",   file_key = "titanio"),
  list(param_rx = "^Al\\b",       y_lab = "Al (mg/Kg)",  letter = "C",
       title = "Alum\u00ednio",  file_key = "aluminio"),
  list(param_rx = "^Mn\\b",       y_lab = "Mn (mg/Kg)",  letter = "D",
       title = "Mangan\u00eas",  file_key = "manganes"),
  list(param_rx = "^Cr\\b",       y_lab = "Cr (mg/Kg)",  letter = "E",
       title = "Cromo",          file_key = "cromo"),
  list(param_rx = "^Zn\\b",       y_lab = "Zn (mg/Kg)",  letter = "F",
       title = "Zinco",          file_key = "zinco"),
  list(param_rx = "^Pb\\b",       y_lab = "Pb (mg/Kg)",  letter = "G",
       title = "Chumbo",         file_key = "chumbo")
)

.sed_panels <- lapply(.sed_defs, function(.pd) {
  .df     <- .prep_metal_df(.pd$param_rx, "sedimento")
  if (nrow(.df) == 0) { message("  [skip] ", .pd$title, " — no data"); return(NULL) }
  # Reuse model already selected in Section M.3 (avoids duplicate CV runs)
  .cached <- .sed_cache[[.pd$file_key]]
  if (is.null(.cached)) {
    message("  [warn] No cache for ", .pd$title, " — refitting with model selection")
    .sel    <- .fit_select_metal_gam(.df, .pd$file_key, .pd$letter,
                                      "sedimento", .pd$y_lab, .diag_dir)
    .cached <- list(model = .sel$model, n_obs = .sel$n_obs,
                    dev_expl = .sel$dev_expl, pval_str = .sel$pval_str,
                    inv_transform = .sel$inv_transform,
                    family_label  = .sel$family_label)
  }
  .plot_gam_grain_panel(
    model         = .cached$model,
    df_obs        = .df,
    response_col  = "value",
    grain_col     = "ano",
    x_lab         = "Ano",
    y_lab         = .pd$y_lab,
    panel_letter  = .pd$letter,
    dev_expl      = .cached$dev_expl,
    pval_str      = .cached$pval_str,
    n_obs         = .cached$n_obs,
    inv_transform = .cached$inv_transform,
    family_label  = .cached$family_label
  ) +
    labs(title = .pd$title) +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
})

.sed_panels <- Filter(Negate(is.null), .sed_panels)

if (length(.sed_panels) > 0) {
  .sed_combined <- patchwork::wrap_plots(.sed_panels, nrow = 2) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = "Par\u00e2metros ambientais \u2014 Metais no Sedimento",
      theme = theme(
        plot.title      = element_text(face = "bold", hjust = 0.5, size = 18),
        legend.position = "bottom"
      )
    )
  save_plot(.sed_combined,
            build_filename("gam_metais_sedimento", data_type = "ambiental"),
            height = 14, width = 28)
}

# ---- Save consolidated model diagnostics table ----------------------------
if (nrow(.diag_rows) > 0) {
  .diag_path <- file.path(output_folder, "tables",
    "tronox_temporal_ambiental_gam_metal_model_diagnostics.xlsx")
  writexl::write_xlsx(.diag_rows, .diag_path)
  message("  Model diagnostics table saved: ", basename(.diag_path))
}

# ==============================================================================
# SECTION M.4: BIOLOGICAL DATA IMPORT AND METRICS
#
# Imports the three biological files and computes per-(ano, periodo, station)
# metrics without any dependency on the ambiental.R session:
#
#   Zoobenthos quantitativo:  N, H (Shannon), J (Pielou), D_marg (Margalef)
#   Zoobenthos qualitativo:   S_qual (species richness)
#   Algas ocorrência:         S_algae (species richness),
#                             N_algae (total occurrence; proxy for biomass/cover)
#
# N_algae == S_algae when occurrence is binary (0/1); if the file stores
# cover percentages or counts, they will differ.
# ==============================================================================

message("\n--- Importing biological data for metal vs biology GAMs ---")

FIXED_COLS_BIO <- c("ano", "periodo", "grupo_taxonomico", "especie")

.normalise_col <- function(df) {
  if ("periodo" %in% names(df)) df$periodo <- normalise_period(df$periodo)
  df
}

# --- M.4.1  Algae occurrence --------------------------------------------------
file_algae_occ <- detect_file("data/ocorrencia_algas_tronox_2002_a_2025")
algae_occ_raw  <- janitor::clean_names(read_table(file_algae_occ)) %>% .normalise_col()
stations_algae <- setdiff(names(algae_occ_raw),
                           c("ano", "periodo", "grupo_taxonomico", "especie"))

algae_long <- algae_occ_raw %>%
  pivot_longer(cols = all_of(stations_algae),
               names_to = "station", values_to = "occurrence") %>%
  filter(!is.na(occurrence)) %>%
  mutate(occurrence = suppressWarnings(as.integer(as.numeric(occurrence))),
         station    = toupper(station),
         ano        = as.integer(ano))

algae_sta <- algae_long %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(
    S_algae = sum(occurrence > 0L, na.rm = TRUE),
    N_algae = sum(occurrence,      na.rm = TRUE),
    .groups = "drop"
  )

message("  algae_sta: ", nrow(algae_sta), " rows | ",
        n_distinct(algae_sta$station), " stations")

# --- M.4.2  Zoobenthos qualitative -------------------------------------------
file_zoo_qual <- detect_file("data/zoobentos_qualitativo_tronox_2002_a_2025")
zoo_qual_raw  <- janitor::clean_names(read_table(file_zoo_qual)) %>% .normalise_col()
stations_zqual <- setdiff(names(zoo_qual_raw), FIXED_COLS_BIO)

zoo_qual_sta <- zoo_qual_raw %>%
  mutate(across(all_of(stations_zqual), ~ {
    v <- suppressWarnings(as.numeric(.x))
    replace_na(as.integer(v > 0), 0L)
  })) %>%
  pivot_longer(cols = all_of(stations_zqual),
               names_to = "station", values_to = "presence") %>%
  mutate(station = toupper(station), ano = as.integer(ano)) %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(S_qual = sum(presence > 0L, na.rm = TRUE), .groups = "drop")

message("  zoo_qual_sta: ", nrow(zoo_qual_sta), " rows")

# --- M.4.3  Zoobenthos quantitative ------------------------------------------
file_zoo_quant <- detect_file("data/zoobentos_quantitativo_tronox_2002_a_2025")
zoo_quant_raw  <- janitor::clean_names(read_table(file_zoo_quant)) %>% .normalise_col()
stations_zquant <- setdiff(names(zoo_quant_raw), FIXED_COLS_BIO)

zoo_quant_long_bio <- zoo_quant_raw %>%
  mutate(across(all_of(stations_zquant),
                ~ replace_na(suppressWarnings(as.numeric(.x)), 0))) %>%
  pivot_longer(cols = all_of(stations_zquant),
               names_to = "station", values_to = "abundance") %>%
  mutate(station = toupper(station), ano = as.integer(ano)) %>%
  group_by(ano, periodo, grupo_taxonomico, especie, station) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop")

zoo_quant_sta <- zoo_quant_long_bio %>%
  filter(station %in% CURRENT_STATIONS) %>%
  group_by(ano, periodo, station) %>%
  summarise(
    N      = sum(abundance, na.rm = TRUE),
    S_q    = sum(abundance > 0, na.rm = TRUE),
    H      = {
      ab <- abundance[abundance > 0 & !is.na(abundance)]
      if      (length(ab) >= 2L) vegan::diversity(ab, "shannon")
      else if (length(ab) == 1L) 0
      else                       NA_real_
    },
    J      = if (!is.na(H) && S_q > 1L) H / log(S_q) else NA_real_,
    D_marg = if (N > 1 && S_q > 0L)    (S_q - 1L) / log(N) else NA_real_,
    .groups = "drop"
  )

message("  zoo_quant_sta: ", nrow(zoo_quant_sta), " rows")

# --- M.4.4  Combine ----------------------------------------------------------
bio_sta <- zoo_quant_sta %>%
  full_join(zoo_qual_sta, by = c("ano", "periodo", "station")) %>%
  full_join(algae_sta,    by = c("ano", "periodo", "station")) %>%
  filter(station %in% CURRENT_STATIONS) %>%
  mutate(station = factor(toupper(station), levels = CURRENT_STATIONS))

message("  bio_sta: ", nrow(bio_sta), " rows | ",
        n_distinct(as.character(bio_sta$station)), " stations | ",
        n_distinct(bio_sta$ano), " years")

# Tidy frames needed by Section M.5 -----------------------------------------
diversity_quant <- zoo_quant_sta %>%
  transmute(
    ano, periodo, station,
    N_total   = N,
    shannon   = H,
    pielou    = J,
    margalef  = D_marg,
    n_species = S_q
  )

algae_richness <- algae_sta %>%
  transmute(ano, periodo, station, richness = S_algae)

message("  diversity_quant: ", nrow(diversity_quant), " rows | ",
        n_distinct(as.character(diversity_quant$station)), " stations")
message("  algae_richness: ",  nrow(algae_richness),  " rows | ",
        n_distinct(as.character(algae_richness$station)), " stations")

# ==============================================================================
# SECTION M.5: METAL vs BIOLOGY GAMs
#
# For each metal (all sedimento + Fe agua de fundo):
#   bio_metric ~ s(metal_conc, k = 5) + s(station, bs = "re")
#
# X = metal concentration (predictor); Y = biological response.
# Data are joined by (ano, periodo, station) via inner_join so only samples
# with both metal and biological measurements contribute to each model.
#
# Seven biological metrics (panels A–G per figure):
#   A — N        total zoobenthos abundance
#   B — H        Shannon-Wiener diversity
#   C — J        Pielou equitability
#   D — D_marg   Margalef richness
#   E — S_qual   zoobenthos qualitative species richness
#   F — S_algae  algae species richness
#   G — N_algae  total algae occurrence (equals S_algae for 0/1 data)
#
# Output: one PNG per metal — 8 figures total.
# ==============================================================================

message("\n--- Metal vs Biology GAMs (revised: family selection per response) ---")

# ---- Helper: placeholder panel for failed or skipped models ----------------
.make_placeholder_panel <- function(letter, bio_label,
                                     reason = "model could not be fitted") {
  ggplot() +
    annotate("text", x = 0.5, y = 0.62,
             label    = paste0(letter, "  \u2014  ", bio_label),
             fontface = "bold", size = 4, hjust = 0.5, colour = "grey30") +
    annotate("text", x = 0.5, y = 0.38,
             label    = reason,
             size = 3.2, hjust = 0.5, colour = "grey55") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void() +
    theme(
      panel.border = element_rect(colour = "grey70", fill = NA, linewidth = 0.7),
      plot.margin  = unit(c(4, 6, 4, 4), "mm")
    )
}

# ---- Helper: Metal x Biology GAM fitting with per-family model selection ---
.fit_metal_biology_gam <- function(df_joint, bio_col_name, ftype,
                                    element, panel_letter,
                                    metal_label, matrix_label, bio_label,
                                    diag_dir_bio) {
  # df_joint columns: metal_value, resp_val, ano, periodo, station
  df_fit <- df_joint %>%
    transmute(
      resp        = as.numeric(resp_val),
      metal_value = as.numeric(metal_value),
      periodo     = factor(normalise_period(as.character(periodo))),
      ano         = as.integer(ano),
      station     = factor(toupper(station), levels = CURRENT_STATIONS)
    ) %>%
    filter(!is.na(resp), !is.na(metal_value),
           is.finite(resp), is.finite(metal_value))

  n_obs   <- nrow(df_fit)
  n_yrs   <- length(unique(df_fit$ano))
  all_pos <- isTRUE(all(df_fit$resp > 0))
  df_fit$resp_plot <- df_fit$resp  # original scale preserved for plotting

  .fail <- function(msg) {
    list(
      model = NULL, n_obs = n_obs, dev_expl = NA_real_,
      pval_str = msg, family_label = "none",
      inv_transform = identity, is_adj = FALSE, conc_warn = FALSE,
      df_fit = data.frame(),
      diag_df = data.frame(
        metal_element = element, metal_param = metal_label,
        matrix        = matrix_label, bio_response = bio_col_name,
        bio_param     = bio_label, panel_letter = panel_letter,
        candidate     = "none", selected = FALSE,
        family        = "none", transformation = "none",
        n_obs = n_obs, final_k = NA_integer_,
        converged = FALSE, basis_flag = NA,
        min_k_index = NA_real_, k_pvalue = NA_real_,
        dev_expl = NA_real_, AIC = NA_real_, BIC = NA_real_,
        focal_pval = NA_real_, cv_rmse = NA_real_, cv_mae = NA_real_,
        concurvity_warning = FALSE, diag_status = msg,
        model_status = "failed", stringsAsFactors = FALSE
      )
    )
  }

  if (n_obs < 10L || length(unique(as.character(df_fit$station))) < 2L)
    return(.fail("n < 10 or < 2 stations"))

  if (ftype == "beta") {
    df_fit$resp_adj <- (df_fit$resp * (n_obs - 1L) + 0.5) / n_obs
    if (!all(df_fit$resp_adj > 0 & df_fit$resp_adj < 1))
      return(.fail("Pielou adjusted values out of (0,1)"))
  }

  has_periodo <- length(unique(df_fit$periodo)) > 1L
  ano_k       <- if (n_yrs >= 5L) 5L else if (n_yrs >= 3L) 3L else NA_integer_
  ano_term    <- if (!is.na(ano_k)) sprintf("s(ano, k=%d)", ano_k) else NULL

  .build_fml <- function(rcol, k_metal) {
    terms <- c(
      sprintf("s(metal_value, k=%d)", k_metal),
      if (has_periodo) "periodo" else NULL,
      ano_term,
      's(station, bs="re")'
    )
    as.formula(sprintf("%s ~ %s", rcol, paste(terms, collapse = " + ")))
  }

  if (ftype == "count") {
    .cands <- list(list(
      name = "NegBin_log", family = mgcv::nb(),
      family_lab = "Negative binomial (log)",
      resp_col = "resp", inv_fn = exp, is_adj = FALSE
    ))
  } else if (ftype == "beta") {
    .cands <- list(list(
      name = "Beta_logit", family = mgcv::betar(link = "logit"),
      family_lab = "Beta (logit)",
      resp_col = "resp_adj", inv_fn = plogis, is_adj = TRUE
    ))
  } else {
    .cands <- list(list(
      name = "Gaussian", family = gaussian(),
      family_lab = "Gaussian (identity)",
      resp_col = "resp", inv_fn = identity, is_adj = FALSE
    ))
    if (all_pos) {
      .cands <- append(.cands, list(list(
        name = "Gamma_log", family = Gamma(link = "log"),
        family_lab = "Gamma (log)",
        resp_col = "resp", inv_fn = exp, is_adj = FALSE
      )))
    }
  }

  years_u <- sort(unique(df_fit$ano))
  n_folds <- min(5L, n_yrs)
  set.seed(123)
  fold_id <- rep(seq_len(n_folds), length.out = n_yrs)[sample(n_yrs)]

  .blocked_cv <- function(fam_obj, rcol, k_cv, inv_cv) {
    rmse_v <- mae_v <- numeric(n_folds)
    for (fi in seq_len(n_folds)) {
      te_yrs <- years_u[fold_id == fi]
      is_te  <- df_fit$ano %in% te_yrs
      df_tr  <- df_fit[!is_te, ]; df_te <- df_fit[is_te, ]
      if (nrow(df_tr) < 8L || nrow(df_te) == 0L ||
          (has_periodo &&
           length(unique(df_tr$periodo)) < length(unique(df_fit$periodo)))) {
        rmse_v[fi] <- NA_real_; mae_v[fi] <- NA_real_; next
      }
      m_cv <- tryCatch(
        mgcv::gam(.build_fml(rcol, k_cv), family = fam_obj,
                  data = df_tr, method = "REML"),
        error = function(e) NULL
      )
      if (is.null(m_cv)) { rmse_v[fi] <- NA_real_; mae_v[fi] <- NA_real_; next }
      pr_lnk <- tryCatch(
        predict(m_cv, newdata = df_te, exclude = "s(station)",
                type = "link", se.fit = FALSE),
        error = function(e) rep(NA_real_, nrow(df_te))
      )
      pred_o <- inv_cv(pr_lnk)
      obs_o  <- if (rcol == "resp_adj") df_te$resp else df_te[[rcol]]
      err    <- pred_o - obs_o
      rmse_v[fi] <- sqrt(mean(err^2, na.rm = TRUE))
      mae_v[fi]  <- mean(abs(err),   na.rm = TRUE)
    }
    c(RMSE = mean(rmse_v, na.rm = TRUE), MAE = mean(mae_v, na.rm = TRUE))
  }

  results <- vector("list", length(.cands))
  for (.ci in seq_along(.cands)) {
    .c   <- .cands[[.ci]]
    rcol <- .c$resp_col
    k    <- 5L
    .m <- tryCatch(
      mgcv::gam(.build_fml(rcol, 5L), family = .c$family,
                data = df_fit, method = "REML"),
      error = function(e) {
        message("    [fit error] ", .c$name, ": ", conditionMessage(e)); NULL
      }
    )
    conv     <- !is.null(.m)
    min_ki   <- NA_real_; kp <- NA_real_; bas_flag <- FALSE; conc_warn <- FALSE
    dex      <- NA_real_; aic <- NA_real_; bic <- NA_real_
    fpval    <- NA_real_
    cv_res   <- c(RMSE = NA_real_, MAE = NA_real_)

    if (conv) {
      kc <- tryCatch({
        invisible(utils::capture.output(kmat <- mgcv::k.check(.m))); kmat
      }, error = function(e) NULL)
      if (!is.null(kc)) {
        pr <- grep("metal_value", rownames(kc), ignore.case = TRUE)
        if (length(pr) > 0L) {
          min_ki   <- kc[pr[1L], "k-index"]
          kp       <- kc[pr[1L], "p-value"]
          bas_flag <- !is.na(min_ki) && !is.na(kp) && min_ki < 0.90 && kp < 0.05
        }
      }

      if (bas_flag) {
        .m7 <- tryCatch(
          mgcv::gam(.build_fml(rcol, 7L), family = .c$family,
                    data = df_fit, method = "REML"),
          error = function(e) NULL
        )
        if (!is.null(.m7)) {
          kc7 <- tryCatch({
            invisible(utils::capture.output(k7 <- mgcv::k.check(.m7))); k7
          }, error = function(e) NULL)
          improved <- FALSE
          if (!is.null(kc7)) {
            p7 <- grep("metal_value", rownames(kc7), ignore.case = TRUE)
            improved <- length(p7) > 0L && !is.na(kc7[p7[1L], "k-index"]) &&
                        kc7[p7[1L], "k-index"] > min_ki
          }
          if (improved && isTRUE(.m7$converged)) {
            .m <- .m7; k <- 7L
            kc <- if (!is.null(kc7)) kc7 else kc
            p7 <- grep("metal_value", rownames(kc), ignore.case = TRUE)
            if (length(p7) > 0L) {
              min_ki   <- kc[p7[1L], "k-index"]
              kp       <- kc[p7[1L], "p-value"]
              bas_flag <- !is.na(min_ki) && !is.na(kp) && min_ki < 0.90 && kp < 0.05
            }
          }
        }
      }

      if (!is.null(ano_term)) {
        cc <- tryCatch(mgcv::concurvity(.m, full = FALSE), error = function(e) NULL)
        if (!is.null(cc)) {
          mr <- grep("metal_value", rownames(cc), ignore.case = TRUE)
          if (length(mr) > 0L) {
            cv_val    <- cc[mr[1L], "worst"]
            conc_warn <- !is.na(cv_val) && cv_val > 0.8
            if (conc_warn)
              message("    [concurvity] ", .c$name,
                      ": s(metal_value) worst = ", round(cv_val, 3),
                      " -- metal effect may be confounded with year trend")
          }
        }
      }

      .png <- file.path(diag_dir_bio,
        sprintf("gam_check_%s_%s_%s.png",
                gsub("[^A-Za-z0-9]", "_", element), panel_letter,
                gsub("[^A-Za-z0-9]", "_", .c$name)))
      tryCatch({
        grDevices::png(.png, width = 800, height = 800, res = 100)
        graphics::par(mfrow = c(2, 2))
        invisible(utils::capture.output(mgcv::gam.check(.m, rep.iter = 500)))
        grDevices::dev.off()
      }, error = function(e) {
        tryCatch(grDevices::dev.off(), error = function(e2) NULL)
      })

      .sm  <- summary(.m)
      dex  <- .sm$dev.expl
      aic  <- AIC(.m); bic <- BIC(.m)
      cv_res <- tryCatch(
        .blocked_cv(.c$family, rcol, k, .c$inv_fn),
        error = function(e) c(RMSE = NA_real_, MAE = NA_real_)
      )
      prow  <- grep("^s\\(metal_value\\)", rownames(.sm$s.table), value = TRUE)
      fpval <- if (length(prow) > 0L) .sm$s.table[prow[1L], "p-value"] else NA_real_
    }

    results[[.ci]] <- list(
      name = .c$name, family_lab = .c$family_lab,
      model = if (conv) .m else NULL,
      k = k, conv = conv, bas_flag = bas_flag,
      min_ki = min_ki, kp = kp, conc_warn = conc_warn,
      dev_expl = dex, aic = aic, bic = bic,
      cv_rmse = cv_res["RMSE"], cv_mae = cv_res["MAE"],
      focal_pval = fpval,
      inv_fn = .c$inv_fn, is_adj = .c$is_adj
    )
  }

  eligible <- Filter(function(r) r$conv && !is.na(r$cv_rmse), results)
  d_warn   <- length(eligible) == 0L
  if (d_warn) eligible <- Filter(function(r) r$conv, results)
  if (length(eligible) == 0L) return(.fail("all candidates failed"))

  eligible <- eligible[order(
    vapply(eligible, function(r) r$cv_rmse, numeric(1L)),
    vapply(eligible, function(r) r$cv_mae,  numeric(1L)),
    na.last = TRUE
  )]
  best   <- eligible[[1L]]
  d_stat <- if (d_warn) "diagnostic_warning" else "acceptable"
  pval_t <- if (!is.na(best$focal_pval)) format_pvalue(best$focal_pval) else "p = NA"

  message("    [", panel_letter, "] Selected: ", best$family_lab,
          " | CV RMSE = ", round(best$cv_rmse, 4L),
          " | k = ", best$k,
          if (best$conc_warn) " | [concurvity WARNING]" else "")

  diag_df <- do.call(rbind, lapply(results, function(r) {
    data.frame(
      metal_element = element, metal_param = metal_label,
      matrix        = matrix_label, bio_response = bio_col_name,
      bio_param     = bio_label, panel_letter = panel_letter,
      candidate     = r$name, selected = (r$name == best$name),
      family        = r$family_lab, transformation = "none",
      n_obs = n_obs, final_k = r$k,
      converged = r$conv, basis_flag = r$bas_flag,
      min_k_index = r$min_ki, k_pvalue = r$kp,
      dev_expl = r$dev_expl, AIC = r$aic, BIC = r$bic,
      focal_pval = r$focal_pval, cv_rmse = r$cv_rmse, cv_mae = r$cv_mae,
      concurvity_warning = r$conc_warn,
      diag_status  = if (r$name == best$name) d_stat else "not_selected",
      model_status = if (r$conv) "fitted" else "failed",
      stringsAsFactors = FALSE
    )
  }))

  list(
    model         = best$model,
    n_obs         = n_obs,
    dev_expl      = best$dev_expl,
    pval_str      = pval_t,
    family_label  = best$family_lab,
    inv_transform = best$inv_fn,
    is_adj        = best$is_adj,
    conc_warn     = best$conc_warn,
    df_fit        = df_fit,
    diag_df       = diag_df
  )
}

# ---- Helper: draw one Metal x Biology panel --------------------------------
.plot_metal_bio_panel <- function(sel, x_lab, y_lab, panel_letter,
                                   jitter_height = 0) {
  model         <- sel$model
  inv_transform <- sel$inv_transform
  family_label  <- sel$family_label
  dev_expl      <- sel$dev_expl
  pval_str      <- sel$pval_str
  n_obs         <- sel$n_obs
  df_fit        <- sel$df_fit

  df_plot <- df_fit %>%
    mutate(
      periodo = factor(
        period_label(as.character(periodo)),
        levels = c("Ver\u00e3o", "Inverno")
      )
    ) %>%
    filter(!is.na(resp_plot), is.finite(resp_plot),
           !is.na(metal_value), is.finite(metal_value))

  metal_seq   <- seq(min(df_fit$metal_value), max(df_fit$metal_value), length.out = 200)
  ref_periodo <- as.character(levels(df_fit$periodo)[1])
  ref_ano     <- as.integer(median(df_fit$ano))
  ref_station <- as.character(levels(df_fit$station)[1])

  pred_newdata <- data.frame(
    metal_value = metal_seq,
    periodo     = factor(ref_periodo, levels = levels(df_fit$periodo)),
    ano         = ref_ano,
    station     = factor(ref_station, levels = levels(df_fit$station))
  )

  pred_lnk <- tryCatch(
    predict(model, newdata = pred_newdata, exclude = "s(station)",
            type = "link", se.fit = TRUE),
    error = function(e) NULL
  )

  pred_df <- NULL
  if (!is.null(pred_lnk)) {
    pred_df <- tibble(
      metal = metal_seq,
      fit   = inv_transform(pred_lnk$fit),
      lwr   = inv_transform(pred_lnk$fit - 1.96 * pred_lnk$se.fit),
      upr   = inv_transform(pred_lnk$fit + 1.96 * pred_lnk$se.fit)
    )
  }

  ann <- paste0(
    "Family: ", family_label, "\n",
    if (!is.na(dev_expl)) paste0("Dev. expl. = ", round(dev_expl * 100, 1), "%\n") else "",
    pval_str, "\nn = ", n_obs
  )

  shape_vals <- c("Ver\u00e3o" = 16L, "Inverno" = 17L)

  p <- ggplot()
  if (!is.null(pred_df)) {
    p <- p +
      geom_ribbon(data = pred_df,
                  aes(x = metal, ymin = lwr, ymax = upr),
                  fill = "steelblue", alpha = 0.20, inherit.aes = FALSE)
  }
  p <- p +
    geom_jitter(data = df_plot,
                aes(x = metal_value, y = resp_plot, colour = station, shape = periodo),
                width = 0.4, height = jitter_height, alpha = 0.65, size = 2,
                inherit.aes = FALSE)
  if (!is.null(pred_df)) {
    p <- p +
      geom_line(data = pred_df, aes(x = metal, y = fit),
                colour = "steelblue3", linewidth = 1.1, inherit.aes = FALSE)
  }
  p +
    annotate("text", x = -Inf, y = Inf, label = panel_letter,
             hjust = -0.3, vjust = 1.3, fontface = "bold", size = 7,
             colour = "black") +
    annotate("text", x = Inf, y = Inf, label = ann,
             hjust = 1.05, vjust = 1.2, fontface = "bold", size = 3.5,
             colour = "black") +
    scale_colour_viridis_d(name = "Esta\u00e7\u00e3o", option = "turbo", end = 0.90) +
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
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5),
      plot.margin  = unit(c(4, 6, 4, 4), "mm")
    )
}

# ---- Metal x Biology: panel definitions ------------------------------------
.bio_metal_defs <- list(
  list(element = "ferro_sed",
       param_rx = "^Fe\\s*\\(mg", matrix_rx = "sedimento",
       x_lab = "Fe sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Ferro (Sedimento)",
       file  = "gam_bio_ferro_sedimento"),
  list(element = "titanio_sed",
       param_rx = "^Ti\\b", matrix_rx = "sedimento",
       x_lab = "Ti sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Tit\u00e2nio (Sedimento)",
       file  = "gam_bio_titanio_sedimento"),
  list(element = "aluminio_sed",
       param_rx = "^Al\\b", matrix_rx = "sedimento",
       x_lab = "Al sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Alum\u00ednio (Sedimento)",
       file  = "gam_bio_aluminio_sedimento"),
  list(element = "manganes_sed",
       param_rx = "^Mn\\b", matrix_rx = "sedimento",
       x_lab = "Mn sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Mangan\u00eas (Sedimento)",
       file  = "gam_bio_manganes_sedimento"),
  list(element = "cromo_sed",
       param_rx = "^Cr\\b", matrix_rx = "sedimento",
       x_lab = "Cr sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Cromo (Sedimento)",
       file  = "gam_bio_cromo_sedimento"),
  list(element = "zinco_sed",
       param_rx = "^Zn\\b", matrix_rx = "sedimento",
       x_lab = "Zn sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Zinco (Sedimento)",
       file  = "gam_bio_zinco_sedimento"),
  list(element = "chumbo_sed",
       param_rx = "^Pb\\b", matrix_rx = "sedimento",
       x_lab = "Pb sed. (mg/Kg)",
       title = "Metal vs. Biologia \u2014 Chumbo (Sedimento)",
       file  = "gam_bio_chumbo_sedimento"),
  list(element = "ferro_agua",
       param_rx = "^Fe\\s*\\(mg", matrix_rx = "fundo",
       x_lab = "Fe \u00e1gua fundo (mg/L)",
       title = "Metal vs. Biologia \u2014 Ferro (\u00c1gua de Fundo)",
       file  = "gam_bio_ferro_agua")
)

# 6 biological response panels (A-F): count / gaussian_gamma / beta
.bio_resp_defs <- list(
  list(col = "N_total",   src = "diversity_quant",
       y_lab = "N\u00famero de indiv\u00edduos (Zoobentos)",
       letter = "A", ftype = "count"),
  list(col = "shannon",   src = "diversity_quant",
       y_lab = "Shannon-Wiener (Zoobentos)",
       letter = "B", ftype = "gaussian_gamma"),
  list(col = "pielou",    src = "diversity_quant",
       y_lab = "Equitabilidade de Pielou (Zoobentos)",
       letter = "C", ftype = "beta"),
  list(col = "margalef",  src = "diversity_quant",
       y_lab = "Riqueza de Margalef (Zoobentos)",
       letter = "D", ftype = "gaussian_gamma"),
  list(col = "n_species", src = "diversity_quant",
       y_lab = "N\u00famero de esp\u00e9cies (Zoobentos)",
       letter = "E", ftype = "count"),
  list(col = "richness",  src = "algae_richness",
       y_lab = "N\u00famero de esp\u00e9cies (Algas)",
       letter = "F", ftype = "count")
)

# Diagnostics directory for metal-biology GAMs
.diag_dir_bio <- file.path(output_folder, "plots", "diagnostics", "metal_biology")
if (!dir.exists(.diag_dir_bio)) dir.create(.diag_dir_bio, recursive = TRUE)

.bio_diag_rows <- data.frame()

# ---- Main loop: one figure per metal x matrix combination ------------------
for (.bm in .bio_metal_defs) {

  message("\n  Metal vs bio: ", .bm$element)

  .metal_df <- tryCatch(
    .prep_metal_df(.bm$param_rx, .bm$matrix_rx) %>%
      rename(metal_value = value),
    error = function(e) data.frame()
  )

  if (nrow(.metal_df) == 0L) {
    message("    [skip] No metal data for: ", .bm$element)
    next
  }

  .bio_panels <- vector("list", length(.bio_resp_defs))

  for (.ri in seq_along(.bio_resp_defs)) {
    .rd      <- .bio_resp_defs[[.ri]]
    .bio_src <- if (.rd$src == "diversity_quant") diversity_quant else algae_richness

    .df_joint <- tryCatch({
      .metal_df %>%
        inner_join(
          .bio_src %>%
            mutate(resp_val = as.numeric(.data[[.rd$col]])) %>%
            select(ano, periodo, station, resp_val) %>%
            filter(!is.na(resp_val), is.finite(resp_val)),
          by = c("ano", "periodo", "station")
        ) %>%
        filter(is.finite(metal_value))
    }, error = function(e) data.frame())

    if (nrow(.df_joint) < 10L) {
      .msg <- if (nrow(.df_joint) == 0L) "no matching observations" else "n < 10"
      message("    [skip] ", .rd$letter, " (", .rd$col, "): ", .msg)
      .bio_panels[[.ri]] <- .make_placeholder_panel(.rd$letter, .rd$y_lab, .msg)
      next
    }

    .sel <- tryCatch(
      .fit_metal_biology_gam(
        df_joint     = .df_joint,
        bio_col_name = .rd$col,
        ftype        = .rd$ftype,
        element      = .bm$element,
        panel_letter = .rd$letter,
        metal_label  = .bm$x_lab,
        matrix_label = .bm$matrix_rx,
        bio_label    = .rd$y_lab,
        diag_dir_bio = .diag_dir_bio
      ),
      error = function(e) {
        message("    [error] ", .rd$letter, " (", .rd$col, "): ", conditionMessage(e))
        NULL
      }
    )

    if (!is.null(.sel) && !is.null(.sel$diag_df) && nrow(.sel$diag_df) > 0L)
      .bio_diag_rows <- dplyr::bind_rows(.bio_diag_rows, .sel$diag_df)

    if (is.null(.sel) || is.null(.sel$model)) {
      .reason <- if (is.null(.sel)) "error during fitting" else .sel$pval_str
      .bio_panels[[.ri]] <- .make_placeholder_panel(.rd$letter, .rd$y_lab, .reason)
      next
    }

    .bio_panels[[.ri]] <- tryCatch(
      .plot_metal_bio_panel(
        sel          = .sel,
        x_lab        = .bm$x_lab,
        y_lab        = .rd$y_lab,
        panel_letter = .rd$letter
      ),
      error = function(e) {
        message("    [plot error] ", .rd$letter, ": ", conditionMessage(e))
        .make_placeholder_panel(.rd$letter, .rd$y_lab, "plot failed")
      }
    )
  }

  # Fill any remaining NULL slots to preserve the 2 x 3 layout
  for (.ri in seq_along(.bio_panels)) {
    if (is.null(.bio_panels[[.ri]])) {
      .rd <- .bio_resp_defs[[.ri]]
      .bio_panels[[.ri]] <- .make_placeholder_panel(.rd$letter, .rd$y_lab)
    }
  }

  # Combine 6 panels in 2 rows x 3 columns
  .bio_combined <- patchwork::wrap_plots(.bio_panels, ncol = 3, byrow = TRUE) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = .bm$title,
      theme = theme(
        plot.title      = element_text(face = "bold", hjust = 0.5, size = 18),
        legend.position = "bottom"
      )
    )

  save_plot(
    .bio_combined,
    build_filename(.bm$file, data_type = "ambiental"),
    height = 13,
    width  = 20
  )
}

# Save metal-biology diagnostics table
if (nrow(.bio_diag_rows) > 0L) {
  .bio_diag_path <- file.path(output_folder, "tables",
    "tronox_temporal_ambiental_metal_biology_gam_diagnostics.xlsx")
  writexl::write_xlsx(.bio_diag_rows, .bio_diag_path)
  message("  Metal-biology diagnostics table saved: ", basename(.bio_diag_path))
}

message("\nAll GAM analyses complete.")
