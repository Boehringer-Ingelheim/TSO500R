#' Plot allele frequencies of small variants per sample
#'
#' @description Allele frequencies per sample, colored by variant class
#' ([classify_variant_consequences()]). Points are jittered horizontally only, so
#' allele frequencies are shown unchanged. Dashed lines mark VAF 0.5 and 1.0, where
#' heterozygous and homozygous germline variants cluster.
#'
#' @param small_variant_df Data frame containing small variants with columns
#' `sample_id`, `allele_frequency` and `consequence_s`
#' @param facet_by_class whether to show one panel per variant class (default: FALSE)
#' @param ncol number of panel columns if `facet_by_class = TRUE`
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hline position_jitter scale_colour_manual
#' @importFrom ggplot2 scale_y_continuous coord_cartesian labs theme element_text facet_wrap vars
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' plot_af_per_sample(small_variants)
#' plot_af_per_sample(small_variants, facet_by_class = TRUE)
plot_af_per_sample <- function(small_variant_df, facet_by_class = FALSE, ncol = 4) {
  check_plot_columns(small_variant_df, c("sample_id", "allele_frequency", "consequence_s"))
  small_variant_df$variant_class <- variant_class_factor(small_variant_df$consequence_s)

  g <- ggplot(small_variant_df, aes(x = .data$sample_id, y = .data$allele_frequency, colour = .data$variant_class)) +
    geom_hline(yintercept = c(0.5, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(position = position_jitter(width = 0.25, height = 0, seed = 1), size = 1, alpha = 0.6) +
    scale_colour_manual(values = variant_class_colors(), drop = TRUE) +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = NULL, y = "Variant allele frequency", colour = "Variant class") +
    theme_tso500() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))

  if (facet_by_class) {
    g <- g +
      facet_wrap(vars(.data$variant_class), ncol = ncol) +
      theme(legend.position = "none")
  }
  g
}

#' Plot allele frequency against sequencing depth of small variants
#'
#' @description Allele frequency vs. depth (log scale), one panel per sample, colored
#' by variant class ([classify_variant_consequences()]). Helps to spot low-coverage
#' calls and germline variants, which cluster at VAF 0.5 and 1.0 (dashed lines).
#' Variants with missing or zero depth are not shown.
#'
#' @param small_variant_df Data frame containing small variants with columns
#' `sample_id`, `allele_frequency`, `depth` and `consequence_s`
#' @param depth_threshold optional minimum depth, drawn as a vertical dashed line
#' @param ncol number of panel columns
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_point geom_hline geom_vline scale_colour_manual scale_x_log10
#' @importFrom ggplot2 scale_y_continuous coord_cartesian labs facet_wrap vars
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' plot_af_vs_depth(small_variants, depth_threshold = 250)
plot_af_vs_depth <- function(small_variant_df, depth_threshold = NULL, ncol = 4) {
  check_plot_columns(small_variant_df, c("sample_id", "allele_frequency", "depth", "consequence_s"))
  small_variant_df <- small_variant_df[!is.na(small_variant_df$depth) & small_variant_df$depth > 0, , drop = FALSE]
  small_variant_df$variant_class <- variant_class_factor(small_variant_df$consequence_s)

  g <- ggplot(small_variant_df, aes(x = .data$depth, y = .data$allele_frequency, colour = .data$variant_class)) +
    geom_hline(yintercept = c(0.5, 1), linetype = "dashed", colour = "grey50", linewidth = 0.3) +
    geom_point(size = 1, alpha = 0.6) +
    scale_colour_manual(values = variant_class_colors(), drop = TRUE) +
    scale_x_log10() +
    scale_y_continuous(breaks = seq(0, 1, 0.25)) +
    coord_cartesian(ylim = c(0, 1)) +
    facet_wrap(vars(.data$sample_id), ncol = ncol) +
    labs(x = "Depth (log scale)", y = "Variant allele frequency", colour = "Variant class") +
    theme_tso500()

  if (!is.null(depth_threshold)) {
    g <- g + geom_vline(xintercept = depth_threshold, linetype = "dashed", colour = "grey30", linewidth = 0.3)
  }
  g
}

#' Plot number of small variants per sample and variant class
#'
#' @description Horizontal stacked bars with the number (or share) of small variants
#' per sample, split by variant class ([classify_variant_consequences()]) in the
#' colors of [variant_class_colors()]. Samples are sorted by number of variants,
#' highest at the top. Variants without consequence count as `Other`.
#'
#' @param small_variant_df Data frame containing small variants with columns
#' `sample_id` and `consequence_s`
#' @param proportion whether to show the share of each class instead of counts (default: FALSE)
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_bar position_fill position_stack scale_fill_manual
#' @importFrom ggplot2 scale_x_continuous expansion waiver labs theme element_blank
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' plot_variant_classes(small_variants)
#' plot_variant_classes(small_variants, proportion = TRUE)
plot_variant_classes <- function(small_variant_df, proportion = FALSE) {
  check_plot_columns(small_variant_df, c("sample_id", "consequence_s"))
  sample_ids <- as.character(small_variant_df$sample_id)
  # first factor level is drawn at the bottom, so the sample with most variants ends up on top
  plot_df <- data.frame(
    sample_id = factor(sample_ids, levels = names(sort(table(sample_ids)))),
    variant_class = variant_class_factor(small_variant_df$consequence_s)
  )

  ggplot(plot_df, aes(y = .data$sample_id, fill = .data$variant_class)) +
    geom_bar(position = if (proportion) position_fill(reverse = TRUE) else position_stack(reverse = TRUE), width = 0.7) +
    scale_fill_manual(values = variant_class_colors(), drop = TRUE) +
    scale_x_continuous(
      expand = expansion(mult = c(0, 0.05)),
      labels = if (proportion) function(x) paste0(x * 100, "%") else waiver()
    ) +
    labs(x = if (proportion) "Share of variants" else "Number of variants", y = NULL, fill = "Variant class") +
    theme_tso500() +
    theme(panel.grid.major.y = element_blank())
}
