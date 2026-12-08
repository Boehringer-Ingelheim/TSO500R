#' Plot copy number fold changes as gene x sample heatmap
#'
#' @description Heatmap of reported copy number variants with genes as rows and
#' samples as columns, colored by fold change on a log2 scale (blue: loss, red: gain)
#' and labelled with the fold change. Genes are sorted by the number of samples
#' with a copy number variant, cells without a reported variant are grey.
#'
#' @param amplification_df Data frame with columns `sample_id`, `gene` and
#' `fold_change`, e.g. from [read_gene_amplifications()]
#' @param samples optional sample IDs to show, including samples without copy number
#' variants (e.g. `names(cvo_data)`); default: samples present in `amplification_df`
#' @param label_values whether to print the fold change in each cell (default: TRUE)
#'
#' @return ggplot object
#'
#' @export
#'
#' @importFrom ggplot2 ggplot aes geom_tile geom_text scale_fill_gradient2 labs theme
#' @importFrom ggplot2 element_text element_blank
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' plot_cnv_fold_change(read_gene_amplifications(cvo_data), samples = names(cvo_data))
plot_cnv_fold_change <- function(amplification_df, samples = NULL, label_values = TRUE) {
  check_plot_columns(amplification_df, c("sample_id", "gene", "fold_change"))
  cnv_df <- data.frame(
    sample_id = as.character(amplification_df$sample_id),
    gene = as.character(amplification_df$gene),
    fold_change = suppressWarnings(as.numeric(amplification_df$fold_change))
  )
  cnv_df <- cnv_df[!is.na(cnv_df$fold_change) & cnv_df$fold_change > 0 & !is.na(cnv_df$gene) & cnv_df$gene != "", ]
  cnv_df <- cnv_df[!duplicated(cnv_df[c("sample_id", "gene")]), , drop = FALSE]
  if (nrow(cnv_df) == 0) {
    stop("Input contains no copy number variants with fold change", call. = FALSE)
  }

  if (is.null(samples)) {
    samples <- unique(cnv_df$sample_id)
  }
  samples <- unique(c(as.character(samples), setdiff(cnv_df$sample_id, samples)))
  gene_counts <- table(cnv_df$gene)
  # first factor level is drawn at the bottom, so the most frequently altered gene ends up on top
  genes <- rev(names(gene_counts)[order(-as.integer(gene_counts), names(gene_counts))])

  plot_df <- merge(
    expand.grid(sample_id = samples, gene = genes, stringsAsFactors = FALSE),
    cnv_df,
    all.x = TRUE
  )
  plot_df$log2_fold_change <- log2(plot_df$fold_change)
  plot_df$sample_id <- factor(plot_df$sample_id, levels = samples)
  plot_df$gene <- factor(plot_df$gene, levels = genes)

  limit <- max(abs(plot_df$log2_fold_change), na.rm = TRUE)
  if (limit == 0) limit <- 1
  breaks <- log2(c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16))
  breaks <- breaks[abs(breaks) <= limit]

  g <- ggplot(plot_df, aes(x = .data$sample_id, y = .data$gene, fill = .data$log2_fold_change)) +
    geom_tile(colour = "white", linewidth = 0.5) +
    scale_fill_gradient2(
      low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0,
      limits = c(-limit, limit), breaks = breaks, labels = function(x) format(2^x, drop0trailing = TRUE),
      na.value = "grey92", name = "Fold change"
    ) +
    labs(x = NULL, y = NULL) +
    theme_tso500() +
    theme(
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
      axis.text.y = element_text(face = "italic"),
      panel.grid = element_blank(),
      panel.border = element_blank()
    )

  if (label_values) {
    g <- g + geom_text(
      data = plot_df[!is.na(plot_df$fold_change), , drop = FALSE],
      aes(label = sprintf("%.2f", .data$fold_change)), size = 3
    )
  }
  g
}
