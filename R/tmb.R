#' Read in a TMB_trace.tsv file and store as an object
#'
#' @description Read in a TMB_trace.tsv file
#'
#' @param tmb_file_path a file path to a TMB_trace.tsv file
#'
#' @return A tmb.variant.output object
#'
#' @export
#' @examples
#' trace_file <- file.path(tso500r_example("dragen_run"), "Results", "SAMPLE01", "SAMPLE01.tmb.trace.tsv")
#' tmb_obj <- tmb(trace_file)
#' head(get_tmb_data(tmb_obj))
tmb <- function(tmb_file_path) {
  new_tmb_variant_output(tmb_file_path)
}

#' Constructor function for tmb.variant.output objects
#' Not to be called directly
#'
#' @param tmb_file_path a file path to a TMB_trace.tsv file
#'
#' @return A tmb.variant.output object
#'
#' @importFrom readr read_tsv
new_tmb_variant_output <- function(tmb_file_path) {
  tmb_data <- read_tsv(tmb_file_path)
  structure(tmb_data, class = c("tmb.variant.output", class(tmb_data)))
}

#' Extract TMB data from tmb.variant.output object
#'
#' @param tmb_obj A tmb.variant.output object
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with TMB data
#'
#' @export
#' @examples
#' trace_file <- file.path(tso500r_example("dragen_run"), "Results", "SAMPLE01", "SAMPLE01.tmb.trace.tsv")
#' head(get_tmb_data(tmb(trace_file)))
get_tmb_data <- function(tmb_obj, ...) {
  UseMethod("get_tmb_data", tmb_obj)
}

#' Extract TMB data from tmb.variant.output object
#'
#' @param tmb_obj A tmb.variant.output object
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with TMB data
#' @method get_tmb_data tmb.variant.output
#'
#' @export
get_tmb_data.tmb.variant.output <- function(tmb_obj, ...) {
  as.data.frame(tmb_obj)
}

#' Read in a batch of TMB_trace.tsv files into a list
#'
#' @param tmb_directory a file path to a directory containing one of more
#' TMB_trace.tsv files
#' @param recursive whether to search subdirectories of `tmb_directory` (default: TRUE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `tmb_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A data frame with the TMB trace data of all files; header-only files
#' contribute no rows
#'
#' @export
#'
#' @importFrom readr read_tsv type_convert cols col_character col_guess
#' @importFrom tidyr unnest
#' @importFrom dplyr mutate relocate select
#' @importFrom stringr str_replace
#' @importFrom tibble tibble
#' @importFrom rlang .data
#' @examples
#' tmb_trace <- read_tmb_trace_data(tso500r_example("dragen_run"))
#' table(tmb_trace$sample_id, tmb_trace$IncludedInTMBNumerator)
read_tmb_trace_data <- function(tmb_directory, recursive = TRUE, pattern = NULL) {
  tmb_files <- list_tso500_files(
    directory = tmb_directory,
    default_pattern = "*TMB_Trace\\.tsv$|tmb.trace\\.tsv$",
    recursive = recursive,
    pattern = pattern
  )

  if (length(tmb_files) == 0) {
    warning("No TMB trace files found in directory: ", tmb_directory)
    return(tibble())
  }

  # types are guessed once on the combined data, so header-only files cannot cause type conflicts
  tmb_data <- tibble(file = tmb_files) |>
    mutate(data = lapply(.data$file, read_tsv, col_types = cols(.default = col_character()))) |>
    unnest("data") |>
    type_convert(col_types = cols(.default = col_guess())) |>
    mutate(sample_id = str_replace(basename(.data$file), "_TMB_Trace\\.tsv|.tmb.trace\\.tsv", "")) |>
    select(-"file") |>
    relocate("sample_id")

  tmb_data
}

#' Read in a batch of *tmb.json files into a list
#'
#' @param tmb_directory a file path to a directory containing one of more
#' *tmb.json files
#' @param recursive whether to search subdirectories of `tmb_directory` (default: FALSE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `tmb_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A named list of data frame objects
#'
#' @export
#'
#' @importFrom jsonlite read_json
#' @importFrom tidyr unnest_wider
#' @importFrom dplyr mutate relocate select
#' @importFrom stringr str_replace
#' @importFrom tibble tibble
#' @importFrom rlang .data
#' @examples
#' \dontrun{
#' # the example run contains no *tmb.json files
#' read_tmb_details_data("path/to/dragen/output", recursive = TRUE)
#' }
read_tmb_details_data <- function(tmb_directory, recursive = FALSE, pattern = NULL) {
  tmb_files <- list_tso500_files(
    directory = tmb_directory,
    default_pattern = "*tmb.json",
    recursive = recursive,
    pattern = pattern
  )

  if (length(tmb_files) == 0) {
    warning("No TMB JSON files found in directory: ", tmb_directory)
    return(data.frame())
  }

  tmb_data <- tibble(file = tmb_files) |>
    mutate(data = lapply(tmb_files, read_json)) |>
    unnest_wider("data") |>
    unnest_wider("Settings") |>
    mutate(sample_id = str_replace(basename(.data$file), "\\.tmb\\.json", "")) |>
    select(-"file") |>
    relocate("sample_id")

  tmb_data
}

#' Read in a batch of *tmb.metrics.csv files into a list
#'
#' @param tmb_directory a file path to a directory containing one of more
#' *tmb.metrics.csv files
#' @param recursive whether to search subdirectories of `tmb_directory` (default: FALSE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `tmb_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A data frame with TMB metrics data
#'
#' @export
#'
#' @importFrom dplyr mutate select relocate
#' @importFrom tidyr unnest_longer unnest pivot_wider
#' @importFrom tibble tibble
#' @importFrom stringr str_replace
#' @importFrom rlang .data
#' @examples
#' \dontrun{
#' # the example run contains no *tmb.metrics.csv files
#' read_tmb_details_data_csv("path/to/dragen/output", recursive = TRUE)
#' }
read_tmb_details_data_csv <- function(tmb_directory, recursive = FALSE, pattern = NULL) {
  tmb_files <- list_tso500_files(
    directory = tmb_directory,
    default_pattern = "*tmb.metrics.csv",
    recursive = recursive,
    pattern = pattern
  )

  if (length(tmb_files) == 0) {
    warning("No TMB metrics CSV files found in directory: ", tmb_directory)
    return(data.frame())
  }

  tmb_data <- tibble(file = tmb_files) |>
    mutate(data = lapply(tmb_files, read.table, header = FALSE, sep = ",")) |>
    unnest_longer("data") |>
    unnest("data") |>
    select(-c("V1", "V2")) |>
    pivot_wider(names_from = "V3", values_from = "V4") |>
    mutate(sample_id = str_replace(basename(.data$file), "\\.tmb\\.metrics\\.csv", "")) |>
    select(-"file") |>
    relocate("sample_id")

  tmb_data
}
