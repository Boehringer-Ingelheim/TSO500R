#' Plot OncoPrint plot (heatmap) for variants
#'
#' @description Plot an OncoPrint of the most frequently altered genes in the style of
#' cBioPortal: grey background cells, copy number alterations filling the whole
#' cell and mutations drawn as narrower bars on top, with the number of alterations
#' per sample on top, per gene on the right and the share of altered samples on the
#' left. With the defaults, each variant class from [prepare_dataframe_for_oncoprint()]
#' gets a fixed color ([variant_class_colors()]). Gene names are printed in italics
#' with a font size adapted to the number of genes. Optionally, the TMB per sample
#' is shown as bar chart with values on top.
#'
#' @param variant_matrix gene x sample matrix, e.g. from [prepare_dataframe_for_oncoprint()]
#' @param column_title Title of OncoPrint plot
#' @param alter_list List with alter_graphics functions for variant types.
#' Default: rectangles in the colors of `variant_colors`.
#' @param variant_colors Named vector of colors for variant types. Default:
#' [variant_class_colors()]; types without a color get one from a qualitative palette.
#' @param heatmap_legend List containing legend specs (title, at, labels)
#' @param top Plot top x genes (by number of altered samples) for given variant matrix (default: 30)
#' @param tmb optional TMB per sample, as named numeric vector (names: sample IDs) or
#' data frame with columns `sample_id` and `total_tmb`, e.g. from [get_metrics_df()]
#' @param row_fontsize font size of gene names (default: adapted to the number of genes)
#' @param column_fontsize font size of sample names (default: adapted to the number of samples)
#' @param ... further arguments passed to [ComplexHeatmap::oncoPrint()],
#' e.g. `top_annotation` or `right_annotation`
#'
#' @return ComplexHeatmap object; draw it with [ComplexHeatmap::draw()], e.g. with
#' `heatmap_legend_side = "bottom"`
#'
#' @export
#'
#' @importFrom ComplexHeatmap oncoPrint HeatmapAnnotation anno_oncoprint_barplot anno_barplot
#' @importFrom grid unit gpar grid.rect
#' @examples
#' \donttest{
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' variants <- add_amplification_data(read_small_variants(cvo_data), read_gene_amplifications(cvo_data))
#' oncoprint_matrix <- prepare_dataframe_for_oncoprint(variants, variant_type_column = "variant_type")
#' plot_onco_print(oncoprint_matrix, tmb = get_metrics_df(cvo_data))
#' }
plot_onco_print <- function(variant_matrix, column_title = NULL, alter_list = NULL, variant_colors = NULL,
                            heatmap_legend = list(title = "Alterations"), top = 30, tmb = NULL,
                            row_fontsize = NULL, column_fontsize = NULL, ...) {
  if (!is.matrix(variant_matrix) || nrow(variant_matrix) == 0 || ncol(variant_matrix) == 0) {
    stop("`variant_matrix` must be a non-empty matrix, e.g. from prepare_dataframe_for_oncoprint()", call. = FALSE)
  }
  if (!is.numeric(top) || length(top) != 1 || is.na(top) || top < 1) {
    stop("`top` must be a single number >= 1", call. = FALSE)
  }

  # get top x genes
  n_altered <- apply(variant_matrix, 1, function(x) sum(x != ""))
  top_index <- order(n_altered, decreasing = TRUE)[seq_len(min(top, nrow(variant_matrix)))]
  variant_matrix_top <- variant_matrix[top_index, , drop = FALSE]

  # same splitting as ComplexHeatmap's default get_type
  types <- unique(unlist(strsplit(variant_matrix_top[variant_matrix_top != ""], "\\s*[;:,|]\\s*")))
  palette <- variant_class_colors()
  types <- c(intersect(names(palette), types), sort(setdiff(types, names(palette))))

  if (is.null(variant_colors)) {
    variant_colors <- palette[intersect(names(palette), types)]
    unknown <- setdiff(types, names(palette))
    if (length(unknown) > 0) {
      variant_colors <- c(variant_colors, stats::setNames(grDevices::hcl.colors(length(unknown), "Dark 3"), unknown))
    }
  }
  args <- list(...)
  if (is.null(alter_list)) {
    alter_list <- oncoprint_alter_fun(types, variant_colors)
    args$alter_fun_is_vectorized <- TRUE
  }
  if (is.null(heatmap_legend$at)) {
    heatmap_legend$at <- types
    heatmap_legend$labels <- types
  }

  n_rows <- nrow(variant_matrix_top)
  if (is.null(row_fontsize)) row_fontsize <- oncoprint_label_fontsize(n_rows, 250)
  if (is.null(column_fontsize)) column_fontsize <- oncoprint_label_fontsize(ncol(variant_matrix_top), 400)

  if (is.null(args$top_annotation)) {
    annotations <- list(cbar = anno_oncoprint_barplot(height = unit(1.5, "cm"), border = FALSE))
    if (!is.null(tmb)) {
      # annotations are stacked top-down, so TMB ends up directly above the oncoprint
      annotations <- c(annotations, list(TMB = tmb_annotation(tmb, colnames(variant_matrix_top))))
    }
    args$top_annotation <- do.call(HeatmapAnnotation, c(annotations, list(
      show_annotation_name = names(annotations) == "TMB",
      annotation_label = c(TMB = "TMB\n(mut/Mb)", cbar = "")[names(annotations)],
      annotation_name_side = "left",
      annotation_name_gp = gpar(fontsize = 8),
      gap = unit(2, "mm")
    )))
  }

  do.call(oncoPrint, c(
    list(
      variant_matrix_top,
      alter_fun = alter_list,
      col = variant_colors,
      column_title = if (is.null(column_title)) character(0) else column_title,
      show_column_names = TRUE,
      row_names_gp = gpar(fontsize = row_fontsize, fontface = "italic"),
      pct_gp = gpar(fontsize = row_fontsize),
      column_names_gp = gpar(fontsize = column_fontsize),
      remove_empty_rows = TRUE,
      heatmap_legend_param = heatmap_legend
    ),
    args
  ))
}

#' Font size for oncoprint labels, shrinking with the number of labels
#'
#' @param n number of labels
#' @param scale font size times number of labels that still fit
#'
#' @return font size between 4 and 10
#'
#' @noRd
oncoprint_label_fontsize <- function(n, scale) {
  max(4, min(10, scale / n))
}

#' Default alter_fun for plot_onco_print()
#'
#' @param types variant types
#' @param colors named vector of colors per type
#'
#' @return list of functions as expected by ComplexHeatmap::oncoPrint()
#'
#' @noRd
oncoprint_alter_fun <- function(types, colors) {
  cnv <- intersect(cnv_classes, types)
  # the largest mutation bar is drawn first, so several mutation classes in one cell stay visible
  mutations <- rev(setdiff(types, cnv_classes))
  max_height <- if (length(cnv) > 0) 0.4 else 0.9
  heights <- c(
    stats::setNames(rep(0.9, length(cnv)), cnv),
    stats::setNames(seq(max_height, max_height / 2, length.out = length(mutations)), mutations)
  )

  # list order is the drawing order: copy number classes first, mutations on top
  alter_fun <- list(background = function(x, y, w, h) {
    grid.rect(x, y, w * 0.9, h * 0.9, gp = gpar(fill = "#E0E0E0", col = NA))
  })
  for (type in names(heights)) {
    alter_fun[[type]] <- local({
      fill <- colors[[type]]
      height <- heights[[type]]
      function(x, y, w, h) grid.rect(x, y, w * 0.9, h * height, gp = gpar(fill = fill, col = NA))
    })
  }
  alter_fun
}

#' TMB bar chart annotation for plot_onco_print()
#'
#' @param tmb named numeric vector or data frame with columns sample_id and total_tmb
#' @param sample_ids samples in the column order of the oncoprint matrix
#'
#' @return ComplexHeatmap annotation function
#'
#' @importFrom ComplexHeatmap anno_barplot
#' @importFrom grid unit gpar
#' @noRd
tmb_annotation <- function(tmb, sample_ids) {
  if (is.data.frame(tmb)) {
    check_plot_columns(tmb, c("sample_id", "total_tmb"))
    tmb <- stats::setNames(suppressWarnings(as.numeric(tmb$total_tmb)), as.character(tmb$sample_id))
  }
  if (!is.numeric(tmb) || is.null(names(tmb))) {
    stop("`tmb` must be a named numeric vector or a data frame with columns sample_id and total_tmb, e.g. from get_metrics_df()",
      call. = FALSE
    )
  }

  bar_args <- list(
    unname(tmb[sample_ids]),
    height = unit(1.5, "cm"), border = TRUE,
    gp = gpar(fill = "grey60", col = NA), axis_param = list(gp = gpar(fontsize = 7))
  )
  # value labels need a recent ComplexHeatmap version
  if ("add_numbers" %in% names(formals(anno_barplot))) {
    bar_args <- c(bar_args, list(add_numbers = TRUE, numbers_gp = gpar(fontsize = 7), numbers_rot = 0))
  }
  do.call(anno_barplot, bar_args)
}
