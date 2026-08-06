# ==============================================================================
# Shared configuration and helper functions
# ==============================================================================

# Run analyses from the repository root (the folder containing data/ and scripts/).
if (!dir.exists("data") || !dir.exists("scripts")) {
  stop(
    "Run the analysis from the repository root. Open ",
    "serie_historica_tronox_2002-2025.Rproj in RStudio, or set the working ",
    "directory once to the repository folder before sourcing a script.",
    call. = FALSE
  )
}

load_analysis_packages <- function(packages) {
  missing_packages <- packages[
    !vapply(packages, requireNamespace, logical(1), quietly = TRUE)
  ]

  if (length(missing_packages) > 0L) {
    install_command <- paste0(
      "install.packages(c(",
      paste(sprintf("\"%s\"", missing_packages), collapse = ", "),
      "))"
    )
    stop(
      "Missing required packages: ", paste(missing_packages, collapse = ", "),
      ". Install them with:\n", install_command,
      call. = FALSE
    )
  }

  invisible(lapply(packages, function(package) {
    suppressPackageStartupMessages(
      library(package, character.only = TRUE)
    )
  }))
}

# One reproducibility seed is used by every independently run workflow.
set.seed(123)

output_folder <- "results"

STATION_ORDER <- c(
  "A6", "G5", "H3", "H4", "H5", "I3", "I4", "I5",
  "J3", "J4", "J5", "L3", "L4", "L5", "O1"
)
OLD_STATIONS <- c("A6", "G5", "L5")
CURRENT_STATIONS <- setdiff(STATION_ORDER, OLD_STATIONS)

col_summer <- "#E69F00"
col_winter <- "#56B4E9"

DPI <- 1200
PLOT_WIDTH <- 18
PLOT_HEIGHT <- 14

detect_file <- function(base) {
  candidates <- paste0(base, ".", c("xlsx", "xls", "csv"))
  existing <- candidates[file.exists(candidates)]

  if (length(existing) == 0L) {
    stop(
      "File not found: '", base, "' (.xlsx, .xls or .csv).",
      call. = FALSE
    )
  }

  existing[[1]]
}

create_output_dirs <- function(base = output_folder) {
  subdirectories <- file.path(base, c("plots", "tables"))
  invisible(lapply(
    subdirectories,
    dir.create,
    recursive = TRUE,
    showWarnings = FALSE
  ))
}

build_filename <- function(
    ...,
    data_type = NULL,
    station_set = NULL,
    ext = "png",
    prefix = getOption("tronox.output_prefix", "tronox_temporal")
) {
  if (!is.null(data_type)) prefix <- paste0(prefix, "_", data_type)
  parts <- c(prefix, ...)
  if (!is.null(station_set)) parts <- c(parts, station_set)
  paste0(paste(parts, collapse = "_"), ".", ext)
}

theme_report <- function(
    base_size = 12,
    axis_text_size = 18,
    axis_title_size = 20,
    legend_tit_size = 20,
    legend_txt_size = 18,
    strip_size = 18,
    title_size = 22
) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.text = ggplot2::element_text(
        colour = "black", size = axis_text_size, face = "bold"
      ),
      axis.title = ggplot2::element_text(
        colour = "black", face = "bold", size = axis_title_size
      ),
      strip.text = ggplot2::element_text(face = "bold", size = strip_size),
      strip.background = ggplot2::element_blank(),
      legend.title = ggplot2::element_text(
        face = "bold", size = legend_tit_size
      ),
      legend.text = ggplot2::element_text(size = legend_txt_size),
      plot.title = ggplot2::element_text(
        face = "bold", hjust = 0.5, size = title_size
      ),
      plot.subtitle = ggplot2::element_text(
        hjust = 0.5, size = strip_size - 2
      ),
      panel.grid.major.y = ggplot2::element_line(
        colour = "grey90", linewidth = 0.3
      )
    )
}

title_case_simple <- function(x) {
  x <- trimws(x)
  paste0(toupper(substr(x, 1, 1)), tolower(substr(x, 2, nchar(x))))
}

normalise_period <- function(x) {
  x <- trimws(tolower(as.character(x)))
  x <- gsub("\u00e3", "a", x)
  x <- gsub("\u00e9", "e", x)
  x <- gsub("\u00ea", "e", x)

  dplyr::case_when(
    x %in% c("verao", "summer") ~ "summer",
    x %in% c("inverno", "winter") ~ "winter",
    grepl("^ver|^sum", x) ~ "summer",
    grepl("^inv|^win", x) ~ "winter",
    TRUE ~ x
  )
}

period_label <- function(x) {
  dplyr::case_when(
    x == "summer" ~ "Verão",
    x == "winter" ~ "Inverno",
    TRUE ~ x
  )
}

parse_bdl <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA")] <- NA_character_
  is_bdl <- !is.na(x) & grepl("^<", x)
  threshold <- suppressWarnings(as.numeric(sub("^<\\s*", "", x)))
  result <- suppressWarnings(as.numeric(x))
  result[is_bdl] <- threshold[is_bdl] / 2
  result
}

format_pvalue <- function(p) {
  p <- p[[1]]
  if (is.na(p)) return("p = NA")
  if (p < 0.001) "p < 0.001" else paste("p =", round(p, 3))
}

summary_stats <- function(x) {
  n <- sum(!is.na(x))
  tibble::tibble(
    mean = mean(x, na.rm = TRUE),
    sd = stats::sd(x, na.rm = TRUE),
    se = stats::sd(x, na.rm = TRUE) / sqrt(n),
    min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    n = n
  )
}

save_plot <- function(
    obj,
    name,
    subdir = "plots",
    width = PLOT_WIDTH,
    height = PLOT_HEIGHT,
    dpi = DPI
) {
  if (is.null(obj)) {
    warning("NULL plot skipped: ", name, call. = FALSE)
    return(invisible(NULL))
  }

  path <- file.path(output_folder, subdir, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(
    path,
    plot = obj,
    width = width,
    height = height,
    dpi = dpi,
    bg = "white"
  )
  invisible(path)
}

save_table <- function(df, name, subdir = "tables") {
  if (is.null(df) || nrow(df) == 0L) {
    warning("Empty or NULL table skipped: ", name, call. = FALSE)
    return(invisible(NULL))
  }

  if (isTRUE(getOption("tronox.capitalise_table_names", FALSE))) {
    names(df) <- vapply(
      names(df),
      function(x) paste0(toupper(substr(x, 1, 1)), substr(x, 2, nchar(x))),
      character(1)
    )
  }

  path <- file.path(output_folder, subdir, name)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writexl::write_xlsx(df, path)
  invisible(path)
}

read_table <- function(file) {
  extension <- tolower(tools::file_ext(file))

  if (extension == "csv") {
    readr::read_csv(file, show_col_types = FALSE)
  } else if (extension %in% c("xlsx", "xls")) {
    readxl::read_excel(file)
  } else {
    stop(
      "Unsupported format: '", extension, "'. Use .csv, .xlsx or .xls.",
      call. = FALSE
    )
  }
}
