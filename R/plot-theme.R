#' Theme for tso500R plots
#'
#' @description Minimal theme with light panel borders, left-aligned panel titles
#' without background and the legend at the bottom. All tso500R plots use it;
#' add it to your own ggplots with `+` for a consistent look.
#'
#' @param base_size base font size (default: 10)
#'
#' @return ggplot2 theme object
#'
#' @export
#'
#' @importFrom ggplot2 theme_minimal theme element_text element_blank element_rect
#' @importFrom grid unit
#' @examples
#' library(ggplot2)
#' ggplot(mtcars, aes(wt, mpg)) +
#'   geom_point() +
#'   theme_tso500()
theme_tso500 <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.border = element_rect(fill = NA, colour = "grey85"),
      strip.text = element_text(face = "bold", hjust = 0),
      legend.position = "bottom",
      plot.title.position = "plot",
      panel.spacing = unit(1, "lines")
    )
}

#' Stop with an informative error if plot input lacks required columns
#'
#' @param df input data frame
#' @param columns required column names
#'
#' @noRd
check_plot_columns <- function(df, columns) {
  if (!is.data.frame(df)) {
    stop("Input must be a data frame", call. = FALSE)
  }
  missing_columns <- setdiff(columns, names(df))
  if (length(missing_columns) > 0) {
    stop("Input is missing required column(s): ", paste(missing_columns, collapse = ", "), call. = FALSE)
  }
}

#' Variant classes as factor in legend order, missing consequences as "Other"
#'
#' @param consequences character vector of consequences
#'
#' @noRd
variant_class_factor <- function(consequences) {
  variant_class <- classify_variant_consequences(consequences)
  variant_class[is.na(variant_class)] <- "Other"
  factor(variant_class, levels = names(variant_class_colors()))
}
