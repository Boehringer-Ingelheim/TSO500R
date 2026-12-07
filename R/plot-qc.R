#' Plot an overview of the key QC metrics of the DNA or RNA libraries
#'
#' @description One figure with a panel per key QC metric and samples as rows, either
#' for the DNA or the RNA libraries. Panels are ordered by QC section (run, library,
#' small variants and TMB, MSI, CNV, expanded metrics). By default, the key metrics are
#' all metrics with an LSL or USL guideline, i.e. the metrics used for QC pass/fail,
#' plus `extra_metrics`. Metrics reported in several sections are shown once. Limits
#' are drawn as dashed lines and samples outside them
#' are highlighted. As in [make_qc_table()], a contamination score above its limit
#' only counts if its p-value is at or below the p-value limit, and the p-value itself
#' is not flagged.
#'
#' @param qmo_data a combined.quality.metrics.output object or a list of them,
#' e.g. from [read_qmo_data()]
#' @param analyte `"DNA"` (default) or `"RNA"`: which library metrics to show. Run
#' metrics are shown in both, for the samples of the selected analyte.
#' @param extra_metrics metrics without guidelines to show in addition, given with or
#' without unit (default: total reads and median insert size)
#' @param metrics metrics to show instead of the defaults, given with or without unit
#' @param ncol number of panel columns
#'
#' @details All panels share the sample axis, so sample names are only shown in the first
#' column. The figure needs about 0.6 inches plus 0.12 inches per sample for each row of
#' panels, e.g. `ggplot2::ggsave(..., width = 7, height = 6, dpi = 300)` for 6 samples
#' and 4 rows.
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_vline scale_colour_manual facet_wrap vars
#' @importFrom ggplot2 labs theme element_text scale_x_continuous
#' @importFrom scales label_number cut_short_scale breaks_extended
#' @importFrom rlang .data
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' plot_qc_overview(qmo_data)
#' plot_qc_overview(qmo_data, analyte = "RNA")
plot_qc_overview <- function(qmo_data, analyte = c("DNA", "RNA"),
                             extra_metrics = c("TOTAL_PF_READS", "MEDIAN_INSERT_SIZE"),
                             metrics = NULL, ncol = 4) {
  analyte <- match.arg(analyte)
  plot_df <- qc_values(qmo_data, analyte)
  metric_base <- sub("\\s*\\(.*\\)$", "", plot_df$metric)
  if (is.null(metrics)) {
    has_limit <- tapply(!is.na(plot_df$lsl) | !is.na(plot_df$usl), plot_df$metric, any)
    keep <- plot_df$metric %in% names(has_limit)[has_limit] |
      plot_df$metric %in% extra_metrics | metric_base %in% extra_metrics
  } else {
    keep <- plot_df$metric %in% metrics | metric_base %in% metrics
  }
  plot_df <- plot_df[keep, , drop = FALSE]
  if (nrow(plot_df) == 0) {
    stop("None of the selected QC metrics are present", call. = FALSE)
  }

  if (length(unique(plot_df$run)) > 1 && anyDuplicated(unique(plot_df[c("run", "sample_id")])$sample_id)) {
    plot_df$sample_id <- paste0(plot_df$run, ": ", plot_df$sample_id)
  }
  plot_df$section <- factor(plot_df$section, levels = c("Run", names(qc_sections(analyte))))
  plot_df <- plot_df[order(plot_df$section), , drop = FALSE]
  in_several_sections <- tapply(plot_df$section, plot_df$metric, function(x) length(unique(x)) > 1)
  plot_df$panel <- ifelse(
    in_several_sections[plot_df$metric],
    paste0(wrap_metric_name(plot_df$metric), "\n", plot_df$section),
    wrap_metric_name(plot_df$metric)
  )
  plot_df$panel <- factor(plot_df$panel, levels = unique(plot_df$panel))
  plot_df$sample_id <- factor(plot_df$sample_id, levels = rev(unique(plot_df$sample_id)))
  plot_df$status <- factor(plot_df$status, levels = c("Within limits", "Outside limits"))

  limits_df <- unique(rbind(
    data.frame(panel = plot_df$panel, limit = plot_df$lsl),
    data.frame(panel = plot_df$panel, limit = plot_df$usl)
  ))
  limits_df <- limits_df[!is.na(limits_df$limit), , drop = FALSE]
  n_samples <- nlevels(plot_df$sample_id)
  y_text_size <- if (n_samples > 24) 6 else 7

  ggplot(plot_df, aes(x = .data$value, y = .data$sample_id, colour = .data$status)) +
    geom_vline(
      data = limits_df, aes(xintercept = .data$limit),
      linetype = "dashed", colour = "grey40", linewidth = 0.4, inherit.aes = FALSE
    ) +
    # show.legend = TRUE draws the key of unused levels (drop = FALSE) since ggplot2 3.5.0
    geom_point(size = 1.2, show.legend = TRUE) +
    facet_wrap(vars(.data$panel), ncol = ncol, scales = "free_x") +
    scale_x_continuous(
      breaks = breaks_extended(n = 3),
      labels = label_number(scale_cut = cut_short_scale())
    ) +
    scale_colour_manual(values = c("Within limits" = "grey40", "Outside limits" = "#E31A1C"), drop = FALSE) +
    labs(x = NULL, y = NULL, colour = NULL) +
    theme_tso500(base_size = 9) +
    theme(
      strip.text = element_text(face = "plain", hjust = 0, size = 7, lineheight = 1),
      axis.text.x = element_text(size = 6.5),
      axis.text.y = element_text(size = y_text_size),
      panel.spacing.x = grid::unit(8, "pt")
    )
}

#' Plot QC metrics over several runs as control chart
#'
#' @description Values of selected QC metrics per run, one panel per metric, to monitor
#' the assay over time: each point is a sample, colored by whether it is within the
#' guidelines (dashed lines), and the black line connects the run medians. The solid and
#' dotted grey lines mark the median and median +/- 3 standard deviations of all values,
#' so runs outside this range or a drift of the run medians stand out.
#'
#' Runs are ordered by the output date in the header of their `MetricsOutput.tsv`; runs
#' without a valid date keep their order in `qmo_data`.
#'
#' @param qmo_data a list of combined.quality.metrics.output objects, e.g. from
#' `read_qmo_data(directory, recursive = TRUE)`; list names are used as run names
#' @param metrics metrics to show, given with or without unit, e.g. `"MEDIAN_INSERT_SIZE"`
#' @param analyte `"DNA"` (default) or `"RNA"`: whether to show the values of DNA or RNA samples
#' @param ncol number of panel columns
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_hline geom_point geom_line position_jitter scale_colour_manual
#' @importFrom ggplot2 scale_linetype_manual scale_y_continuous facet_wrap vars labs theme element_text
#' @importFrom scales label_number cut_short_scale
#' @importFrom stats median sd aggregate
#' @importFrom rlang .data
#' @examples
#' qmo_data <- read_qmo_data(tso500r_example("qc_runs"), recursive = TRUE)
#' plot_qc_trend(qmo_data, c("MEDIAN_INSERT_SIZE", "MEDIAN_EXON_COVERAGE"))
plot_qc_trend <- function(qmo_data, metrics, analyte = c("DNA", "RNA"), ncol = 1) {
  analyte <- match.arg(analyte)
  plot_df <- qc_values(qmo_data, analyte)
  metric_base <- sub("\\s*\\(.*\\)$", "", plot_df$metric)
  plot_df <- plot_df[plot_df$metric %in% metrics | metric_base %in% metrics, , drop = FALSE]
  if (nrow(plot_df) == 0) {
    stop("None of the selected QC metrics are present", call. = FALSE)
  }

  runs <- unique(plot_df[c("run", "run_date")])
  run_levels <- runs$run[order(runs$run_date, seq_len(nrow(runs)), na.last = TRUE)]
  run_labels <- sub("/?MetricsOutput$", "", run_levels)
  run_labels[run_labels == ""] <- run_levels[run_labels == ""]
  plot_df$run <- factor(plot_df$run, levels = run_levels, labels = run_labels)
  plot_df$status <- factor(plot_df$status, levels = c("Within limits", "Outside limits"))

  run_medians <- aggregate(value ~ run + metric, data = plot_df, FUN = median)
  reference_df <- do.call(rbind, lapply(split(plot_df, plot_df$metric), function(metric_df) {
    center <- median(metric_df$value)
    spread <- 3 * sd(metric_df$value)
    guidelines <- unique(stats::na.omit(c(metric_df$lsl, metric_df$usl)))
    data.frame(
      metric = metric_df$metric[1],
      value = c(center, center - spread, center + spread, guidelines),
      type = c("Median", "Median +/- 3 SD", "Median +/- 3 SD", rep("Guideline", length(guidelines)))
    )
  }))
  reference_df <- reference_df[!is.na(reference_df$value), , drop = FALSE]

  ggplot(plot_df, aes(x = .data$run, y = .data$value)) +
    geom_hline(data = reference_df, aes(yintercept = .data$value, linetype = .data$type), colour = "grey45", linewidth = 0.4) +
    geom_point(
      aes(colour = .data$status),
      position = position_jitter(width = 0.15, height = 0, seed = 1), size = 1.2, alpha = 0.8, show.legend = TRUE
    ) +
    geom_line(data = run_medians, aes(group = 1), colour = "black", linewidth = 0.5) +
    geom_point(data = run_medians, colour = "black", size = 1.5, shape = 18) +
    scale_colour_manual(values = c("Within limits" = "grey40", "Outside limits" = "#E31A1C"), drop = FALSE) +
    scale_linetype_manual(values = c("Guideline" = "dashed", "Median" = "solid", "Median +/- 3 SD" = "dotted")) +
    scale_y_continuous(labels = label_number(scale_cut = cut_short_scale())) +
    facet_wrap(vars(.data$metric), ncol = ncol, scales = "free_y") +
    labs(x = "Run", y = NULL, colour = NULL, linetype = NULL) +
    theme_tso500(base_size = 9) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
}

#' QC sections of one analyte with their getter functions
#'
#' @param analyte `"DNA"` or `"RNA"`
#'
#' @return named list of getter functions, in plot order
#'
#' @noRd
qc_sections <- function(analyte) {
  if (analyte == "DNA") {
    list(
      "DNA library" = get_dna_qc_metrics,
      "Small variants and TMB" = get_dna_qc_metrics_snvtmb,
      "MSI" = get_dna_qc_metrics_msi,
      "CNV" = get_dna_qc_metrics_cnv,
      "DNA expanded" = get_dna_expanded_metrics
    )
  } else {
    list(
      "RNA library" = get_rna_qc_metrics,
      "RNA expanded" = get_rna_expanded_metrics
    )
  }
}

#' All numeric QC values of the DNA or RNA samples of one or several runs
#'
#' @param qmo_data a combined.quality.metrics.output object or a list of them
#' @param analyte `"DNA"` or `"RNA"`
#'
#' @return data frame in the format of qc_long_format() with the columns section, run
#' and run_date; run metrics are included for the samples of the run
#'
#' @noRd
qc_values <- function(qmo_data, analyte) {
  if (inherits(qmo_data, "combined.quality.metrics.output")) {
    qmo_data <- list(qmo_data)
  }
  is_qmo <- vapply(qmo_data, inherits, logical(1), "combined.quality.metrics.output")
  if (!is.list(qmo_data) || length(qmo_data) == 0 || !all(is_qmo)) {
    stop("`qmo_data` must be a combined.quality.metrics.output object or a list of them, e.g. from read_qmo_data()",
      call. = FALSE
    )
  }
  runs <- if (is.null(names(qmo_data))) as.character(seq_along(qmo_data)) else names(qmo_data)
  sections <- qc_sections(analyte)

  values_df <- do.call(rbind, lapply(seq_along(qmo_data), function(i) {
    run_df <- do.call(rbind, lapply(names(sections), function(section) {
      qc_df <- sections[[section]](qmo_data[[i]])
      if (!"sample_id" %in% names(qc_df)) {
        return(NULL)
      }
      section_df <- qc_long_format(qc_df)
      if (nrow(section_df) == 0) {
        return(NULL)
      }
      section_df$section <- section
      section_df
    }))
    if (is.null(run_df)) {
      return(NULL)
    }
    run_df <- rbind(run_qc_long_format(qmo_data[[i]], unique(run_df$sample_id)), run_df)
    run_df$run <- runs[i]
    output_date <- qmo_data[[i]]$header$output_date
    run_df$run_date <- if (is.null(output_date)) as.Date(NA) else as.Date(output_date, optional = TRUE)
    run_df
  }))
  if (is.null(values_df)) {
    stop("`qmo_data` contains no numeric ", analyte, " QC metrics", call. = FALSE)
  }

  # metrics reported in several sections (e.g. MEDIAN_EXON_COVERAGE) are kept in the first one
  values_df[!duplicated(values_df[c("run", "sample_id", "metric")]), , drop = FALSE]
}

#' Wrap metric names at underscores and before the unit, so they fit narrow panel titles
#'
#' @param metric metric names, e.g. `MEDIAN_EXON_COVERAGE (Count)`
#' @param width maximum line length
#'
#' @return character vector with line breaks
#'
#' @noRd
wrap_metric_name <- function(metric, width = 20) {
  vapply(metric, function(m) {
    lines <- strwrap(gsub("_", "_ ", m, fixed = TRUE), width = width)
    paste(gsub("_ ", "_", lines, fixed = TRUE), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

#' Reshape a QC table into one row per sample and metric with pass/fail status
#'
#' @param qc_df QC table with rows `lsl_guideline`, `usl_guideline` and one row per sample
#' @param id_col column holding the sample identifiers
#'
#' @return data frame with columns sample_id, metric, value, lsl, usl, status
#'
#' @noRd
qc_long_format <- function(qc_df, id_col = "sample_id") {
  p_value_field <- "CONTAMINATION_P_VALUE (NA)"
  contamination_field <- "CONTAMINATION_SCORE (NA)"

  ids <- as.character(qc_df[[id_col]])
  samples <- qc_df[!ids %in% c("lsl_guideline", "usl_guideline"), , drop = FALSE]
  sample_ids <- as.character(samples[[id_col]])
  metrics <- setdiff(names(qc_df), id_col)
  get_limit <- function(guideline, metric) {
    values <- suppressWarnings(as.numeric(qc_df[[metric]][ids == guideline]))
    if (length(values) == 0) NA_real_ else values[1]
  }

  long_df <- do.call(rbind, lapply(metrics, function(metric) {
    data.frame(
      sample_id = sample_ids,
      metric = rep(metric, length(sample_ids)),
      value = suppressWarnings(as.numeric(samples[[metric]])),
      lsl = rep(get_limit("lsl_guideline", metric), length(sample_ids)),
      usl = rep(get_limit("usl_guideline", metric), length(sample_ids))
    )
  }))
  if (is.null(long_df)) {
    return(data.frame(
      sample_id = character(), metric = character(), value = numeric(),
      lsl = numeric(), usl = numeric(), status = character()
    ))
  }
  long_df <- long_df[!is.na(long_df$value), , drop = FALSE]

  below <- !is.na(long_df$lsl) & long_df$value < long_df$lsl
  above <- !is.na(long_df$usl) & long_df$value > long_df$usl
  if (p_value_field %in% metrics) {
    is_contamination <- long_df$metric == contamination_field
    p_values <- suppressWarnings(as.numeric(samples[[p_value_field]]))[match(long_df$sample_id, sample_ids)]
    significant <- (p_values <= get_limit("usl_guideline", p_value_field)) %in% TRUE
    above[is_contamination] <- above[is_contamination] & significant[is_contamination]
  }
  outside <- (below | above) & long_df$metric != p_value_field
  long_df$status <- ifelse(outside, "Outside limits", "Within limits")
  long_df
}

#' Run QC metrics of a QC object, repeated for every sample of the run
#'
#' @param qmo_obj combined.quality.metrics.output object
#' @param sample_ids samples of the run
#'
#' @return data frame in the format of qc_long_format() with section "Run"
#'
#' @noRd
run_qc_long_format <- function(qmo_obj, sample_ids) {
  run_qc <- get_run_qc_metrics(qmo_obj)
  if (nrow(run_qc) == 0 || !all(c("metric_uom", "lsl_guideline", "usl_guideline", "value") %in% names(run_qc))) {
    return(NULL)
  }
  qc_df <- as.data.frame(t(run_qc[, c("lsl_guideline", "usl_guideline", "value")]), stringsAsFactors = FALSE)
  names(qc_df) <- run_qc$metric_uom
  qc_df <- qc_df[c(1, 2, rep(3, length(sample_ids))), , drop = FALSE]
  qc_df <- cbind(sample_id = c("lsl_guideline", "usl_guideline", sample_ids), qc_df)
  run_df <- qc_long_format(qc_df)
  if (nrow(run_df) == 0) {
    return(NULL)
  }
  run_df$section <- "Run"
  run_df
}
