#' Read in a *CopyNumberVariants.vcf file and store as an object
#'
#' @description Read in a *CopyNumberVariants.vcf file
#'
#' @param cnv_file_path a file path to a *CopyNumberVariants.vcf file
#' @param local_app deprecated and ignored; CNV files are read the same way for all pipelines
#'
#' @return A cnv.output object
#'
#' @export
#' @examples
#' cnv_file <- file.path(tso500r_example("dragen_run"), "Results", "SAMPLE03", "SAMPLE03.cnv.vcf")
#' cnv(cnv_file)
cnv <- function(cnv_file_path, local_app = FALSE) {
  if (!missing(local_app)) {
    warning("`local_app` is deprecated and ignored by cnv()", call. = FALSE)
  }
  new_cnv_output(cnv_file_path)
}

#' Constructor function for combined.cnv.output objects
#' Not to be called directly
#'
#' @param cnv_file_path a file path to a *CopyNumberVariants.vcf file
#'
#' @return A combined.cnv.output object
#'
#' @importFrom tibble tibble
#' @importFrom dplyr mutate select relocate
#' @importFrom tidyr unnest
#' @importFrom stringr str_remove
#' @importFrom rlang .data
new_cnv_output <- function(cnv_file_path) {
  cnv_data <- tibble(file = cnv_file_path) |>
    mutate(data = lapply(.data$file, parse_vcf_to_df)) |>
    unnest("data") |>
    mutate(sample_id = str_remove(basename(.data$file), "(_CopyNumberVariants|[._]cnv)\\.vcf$")) |>
    select(-"file") |>
    relocate("sample_id")

  structure(cnv_data, class = c("combined.cnv.output", class(cnv_data)))
}

#' Read in a batch of *CopyNumberVariants.vcf files into a list of CNV objects
#'
#' @param cnv_directory a file path to a directory containing one of more *CopyNumberVariants.vcf files
#' @param local_app deprecated and ignored; CNV files are read the same way for all pipelines
#' @param recursive whether to search subdirectories of `cnv_directory` (default: TRUE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `cnv_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A named list of combined.cnv.output objects. Names are derived from
#' the file names, or from the relative file paths if file names are not unique.
#'
#' @export
#'
#' @importFrom purrr map set_names
#' @examples
#' cnv_data <- read_cnv_data(tso500r_example("dragen_run"))
#' names(cnv_data)
read_cnv_data <- function(cnv_directory, local_app = FALSE, recursive = TRUE, pattern = NULL) {
  if (!missing(local_app)) {
    warning("`local_app` is deprecated and ignored by read_cnv_data()", call. = FALSE)
  }
  cnv_files <- list_tso500_files(
    directory = cnv_directory,
    default_pattern = "*cnv\\.vcf$|*CopyNumberVariants\\.vcf$",
    recursive = recursive,
    pattern = pattern
  )
  cnv_data <- map(cnv_files, new_cnv_output) |>
    set_names(name_tso500_files(cnv_files, cnv_directory, "\\.vcf$"))
  cnv_data
}

#' Read in a batch of *CopyNumberVariants.vcf files into one dataframe
#'
#' @param cnv_directory a file path to a directory containing one of more
#' *tmb.json files
#' @param recursive whether to search subdirectories of `cnv_directory` (default: TRUE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `cnv_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A dataframe with the read CNV data
#'
#' @export
#'
#' @importFrom tibble tibble
#' @importFrom stringr str_remove
#' @importFrom tidyr unnest
#' @importFrom dplyr relocate mutate select
#' @importFrom rlang .data
#' @examples
#' cnv_summary <- summarize_cnv_data(tso500r_example("dragen_run"))
#' table(cnv_summary$sample_id, cnv_summary$ALT)
summarize_cnv_data <- function(cnv_directory, recursive = TRUE, pattern = NULL) {
  cnv_files <- list_tso500_files(
    directory = cnv_directory,
    default_pattern = "*cnv\\.vcf$|*CopyNumberVariants\\.vcf$",
    recursive = recursive,
    pattern = pattern
  )

  cnv_data <- tibble(file = cnv_files) |>
    mutate(data = lapply(.data$file, parse_vcf_to_df)) |>
    unnest("data") |>
    mutate(sample_id = str_remove(basename(.data$file), "(_CopyNumberVariants|[._]cnv)\\.vcf$")) |>
    select(-"file") |>
    relocate("sample_id")

  cnv_data
}
