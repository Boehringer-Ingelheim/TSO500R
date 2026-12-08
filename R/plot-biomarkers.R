#' Plot TMB and MSI per sample
#'
#' @description Lollipop chart of tumor mutational burden and microsatellite
#' instability, one panel per metric with samples as shared rows (sorted by TMB if
#' available). Metrics are taken from the columns `total_tmb`,
#' `percent_unstable_msi_sites` and `sum_jsd` (ctDNA), as far as present. The cutoff
#' of a metric is shown in the panel title and as a dashed line, and samples at or
#' above it are highlighted.
#'
#' @param metrics_df Data frame with column `sample_id` and metric columns, e.g. from
#' [get_metrics_df()]
#' @param thresholds named vector of cutoffs per metric column. The defaults are
#' 10 mutations/Mb for TMB and 20\% unstable sites for MSI; check them against
#' your assay. Metrics without cutoff are drawn without highlighting.
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_segment geom_vline scale_colour_manual
#' @importFrom ggplot2 scale_x_continuous expansion expand_limits facet_wrap vars labs theme element_blank
#' @importFrom rlang .data
#' @examples
#' metrics <- get_metrics_df(read_cvo_data(tso500r_example("dragen_run")))
#' plot_tmb_msi(metrics)
plot_tmb_msi <- function(metrics_df, thresholds = c(total_tmb = 10, percent_unstable_msi_sites = 20)) {
  metric_labels <- c(
    total_tmb = "TMB (mutations/Mb)",
    percent_unstable_msi_sites = "MSI (% unstable sites)",
    sum_jsd = "MSI (SUM_JSD)"
  )
  check_plot_columns(metrics_df, "sample_id")
  metrics <- intersect(names(metric_labels), names(metrics_df))
  if (length(metrics) == 0) {
    stop("Input contains none of the metric columns: ", paste(names(metric_labels), collapse = ", "), call. = FALSE)
  }

  above <- "\u2265 cutoff"
  below <- "< cutoff"
  panel_labels <- vapply(metrics, function(metric) {
    if (metric %in% names(thresholds)) {
      paste0(metric_labels[[metric]], ", cutoff ", format(thresholds[[metric]]))
    } else {
      metric_labels[[metric]]
    }
  }, character(1))

  plot_df <- do.call(rbind, lapply(metrics, function(metric) {
    data.frame(
      sample_id = as.character(metrics_df$sample_id),
      metric = panel_labels[[metric]],
      value = suppressWarnings(as.numeric(metrics_df[[metric]])),
      threshold = if (metric %in% names(thresholds)) thresholds[[metric]] else NA_real_
    )
  }))
  plot_df <- plot_df[!is.na(plot_df$value), , drop = FALSE]
  plot_df$metric <- factor(plot_df$metric, levels = panel_labels)
  plot_df$status <- ifelse(is.na(plot_df$threshold), "No cutoff", ifelse(plot_df$value >= plot_df$threshold, above, below))

  # first factor level is drawn at the bottom, so the highest TMB ends up on top
  sample_ids <- unique(as.character(metrics_df$sample_id))
  if ("total_tmb" %in% metrics) {
    tmb <- suppressWarnings(as.numeric(metrics_df$total_tmb))[match(sample_ids, metrics_df$sample_id)]
    sample_levels <- sample_ids[order(tmb, na.last = FALSE)]
  } else {
    sample_levels <- rev(sample_ids)
  }
  plot_df$sample_id <- factor(plot_df$sample_id, levels = sample_levels)
  threshold_df <- unique(plot_df[!is.na(plot_df$threshold), c("metric", "threshold")])

  ggplot(plot_df, aes(x = .data$value, y = .data$sample_id, colour = .data$status)) +
    geom_vline(
      data = threshold_df, aes(xintercept = .data$threshold),
      linetype = "dashed", colour = "grey40", linewidth = 0.4, inherit.aes = FALSE
    ) +
    geom_segment(aes(x = 0, xend = .data$value, yend = .data$sample_id), linewidth = 0.8) +
    geom_point(size = 2.5) +
    facet_wrap(vars(.data$metric), nrow = 1, scales = "free_x") +
    scale_colour_manual(
      values = stats::setNames(c("#E31A1C", "grey55", "grey30"), c(above, below, "No cutoff")),
      breaks = c(above, below)
    ) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
    expand_limits(x = 0) +
    labs(x = NULL, y = NULL, colour = NULL) +
    theme_tso500() +
    theme(panel.grid.major.y = element_blank())
}

#' Plot TMB against MSI per sample
#'
#' @description Scatter plot of tumor mutational burden (`total_tmb`) against
#' microsatellite instability (`percent_unstable_msi_sites`, or `sum_jsd` for ctDNA),
#' one labelled point per sample. Dashed lines mark the cutoffs and points are
#' colored by which cutoffs they reach. Labels are placed with ggrepel if it is
#' installed. For many samples, [plot_tmb_msi()] is easier to read.
#'
#' @param metrics_df Data frame with columns `sample_id`, `total_tmb` and an MSI
#' column, e.g. from [get_metrics_df()]
#' @param thresholds named vector of cutoffs per metric column. The defaults are
#' 10 mutations/Mb for TMB and 20\% unstable sites for MSI; check them against
#' your assay.
#' @param label_samples whether to label points with the sample ID (default: TRUE)
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_text geom_hline geom_vline scale_colour_manual
#' @importFrom ggplot2 expand_limits labs
#' @importFrom dplyr case_when
#' @importFrom rlang .data
#' @examples
#' metrics <- get_metrics_df(read_cvo_data(tso500r_example("dragen_run")))
#' plot_tmb_vs_msi(metrics)
plot_tmb_vs_msi <- function(metrics_df, thresholds = c(total_tmb = 10, percent_unstable_msi_sites = 20),
                            label_samples = TRUE) {
  msi_labels <- c(percent_unstable_msi_sites = "MSI (% unstable sites)", sum_jsd = "MSI (SUM_JSD)")
  check_plot_columns(metrics_df, c("sample_id", "total_tmb"))
  msi_column <- intersect(names(msi_labels), names(metrics_df))[1]
  if (is.na(msi_column)) {
    stop("Input contains none of the MSI columns: ", paste(names(msi_labels), collapse = ", "), call. = FALSE)
  }

  plot_df <- data.frame(
    sample_id = as.character(metrics_df$sample_id),
    tmb = suppressWarnings(as.numeric(metrics_df$total_tmb)),
    msi = suppressWarnings(as.numeric(metrics_df[[msi_column]]))
  )
  plot_df <- plot_df[!is.na(plot_df$tmb) & !is.na(plot_df$msi), , drop = FALSE]

  tmb_cutoff <- if ("total_tmb" %in% names(thresholds)) thresholds[["total_tmb"]] else NA_real_
  msi_cutoff <- if (msi_column %in% names(thresholds)) thresholds[[msi_column]] else NA_real_
  tmb_above <- plot_df$tmb >= tmb_cutoff
  msi_above <- plot_df$msi >= msi_cutoff

  status_colors <- c(
    "TMB and MSI \u2265 cutoff" = "#E31A1C",
    "TMB \u2265 cutoff" = "#FF7F00",
    "MSI \u2265 cutoff" = "#6A3D9A",
    "Below cutoffs" = "grey55",
    "No cutoff" = "grey30"
  )
  status <- case_when(
    is.na(tmb_cutoff) & is.na(msi_cutoff) ~ "No cutoff",
    tmb_above %in% TRUE & msi_above %in% TRUE ~ "TMB and MSI \u2265 cutoff",
    tmb_above %in% TRUE ~ "TMB \u2265 cutoff",
    msi_above %in% TRUE ~ "MSI \u2265 cutoff",
    TRUE ~ "Below cutoffs"
  )
  plot_df$status <- factor(status, levels = names(status_colors))

  g <- ggplot(plot_df, aes(x = .data$tmb, y = .data$msi, colour = .data$status))
  if (!is.na(tmb_cutoff)) {
    g <- g + geom_vline(xintercept = tmb_cutoff, linetype = "dashed", colour = "grey40", linewidth = 0.4)
  }
  if (!is.na(msi_cutoff)) {
    g <- g + geom_hline(yintercept = msi_cutoff, linetype = "dashed", colour = "grey40", linewidth = 0.4)
  }
  g <- g +
    geom_point(size = 2.5) +
    scale_colour_manual(values = status_colors, breaks = setdiff(names(status_colors), "No cutoff"), drop = TRUE) +
    expand_limits(x = 0, y = 0) +
    labs(x = "TMB (mutations/Mb)", y = msi_labels[[msi_column]], colour = NULL) +
    theme_tso500()

  if (label_samples) {
    label_aes <- aes(label = .data$sample_id)
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      g <- g + ggrepel::geom_text_repel(label_aes, size = 3, show.legend = FALSE, seed = 1)
    } else {
      g <- g + geom_text(label_aes, size = 3, vjust = -0.8, show.legend = FALSE)
    }
  }
  g
}

#' Plot the allele frequencies of the TMB trace variants
#'
#' @description Histogram of the variant allele frequencies (VAF) of all variants in
#' the TMB trace files, one panel per sample, colored by whether a variant counts
#' towards TMB or was removed as germline variant by the database or the proxi filter.
#' Panel titles show how many variants were counted. The plot explains a TMB value:
#' e.g. germline variants clustering at VAF 0.5 and 1.0 that were not filtered, or many
#' counted variants at low VAF, which can point to artefacts.
#'
#' @param tmb_trace_df TMB trace data, e.g. from [read_tmb_trace_data()], with columns
#' `sample_id`, `VAF`, `IncludedInTMBNumerator`, `GermlineFilterDatabase` and
#' `GermlineFilterProxi`
#' @param binwidth width of the VAF bins
#' @param ncol number of panel columns
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_histogram geom_vline scale_fill_manual scale_x_continuous
#' @importFrom ggplot2 coord_cartesian facet_wrap vars labs theme element_text
#' @importFrom rlang .data
#' @examples
#' tmb_trace <- read_tmb_trace_data(tso500r_example("dragen_run"))
#' plot_tmb_variants(tmb_trace)
plot_tmb_variants <- function(tmb_trace_df, binwidth = 0.02, ncol = 3) {
  check_plot_columns(tmb_trace_df, c(
    "sample_id", "VAF", "IncludedInTMBNumerator", "GermlineFilterDatabase", "GermlineFilterProxi"
  ))
  flag <- function(column) as.logical(tmb_trace_df[[column]]) %in% TRUE
  counted <- flag("IncludedInTMBNumerator")
  status <- ifelse(
    counted, "Counted for TMB",
    ifelse(flag("GermlineFilterDatabase"), "Germline (database)",
      ifelse(flag("GermlineFilterProxi"), "Germline (proxi)", "Not counted")
    )
  )

  sample_ids <- as.character(tmb_trace_df$sample_id)
  n_counted <- tapply(counted, sample_ids, sum)
  n_total <- table(sample_ids)
  panel_labels <- paste0(names(n_total), "\n", n_counted[names(n_total)], " of ", n_total, " counted")
  plot_df <- data.frame(
    sample = factor(sample_ids, levels = names(n_total), labels = panel_labels),
    vaf = suppressWarnings(as.numeric(tmb_trace_df$VAF)),
    status = factor(status, levels = names(tmb_status_colors))
  )
  plot_df <- plot_df[!is.na(plot_df$vaf), , drop = FALSE]

  ggplot(plot_df, aes(x = .data$vaf, fill = .data$status)) +
    geom_vline(xintercept = c(0.5, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_histogram(binwidth = binwidth, boundary = 0, show.legend = TRUE) +
    scale_fill_manual(values = tmb_status_colors, drop = FALSE) +
    scale_x_continuous(breaks = seq(0, 1, 0.25)) +
    coord_cartesian(xlim = c(0, 1)) +
    facet_wrap(vars(.data$sample), ncol = ncol) +
    labs(x = "Variant allele frequency", y = "Number of variants", fill = NULL) +
    theme_tso500(base_size = 9) +
    theme(strip.text = element_text(size = 8, lineheight = 1))
}

tmb_status_colors <- c(
  "Counted for TMB" = "#B2182B",
  "Germline (database)" = "#2166AC",
  "Germline (proxi)" = "#92C5DE",
  "Not counted" = "grey75"
)
