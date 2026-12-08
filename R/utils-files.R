#' List TSO500 output files in a directory
#'
#' @param directory a directory to search
#' @param default_pattern built-in regex matched against file names
#' @param recursive whether to search subdirectories
#' @param pattern optional regex matched against paths relative to `directory`;
#' applied in addition to `default_pattern`
#'
#' @return A character vector of file paths
#'
#' @noRd
list_tso500_files <- function(directory, default_pattern, recursive, pattern = NULL) {
  if (!(isTRUE(recursive) || isFALSE(recursive))) {
    stop("`recursive` must be TRUE or FALSE")
  }
  if (!is.null(pattern) && (!is.character(pattern) || length(pattern) != 1 || is.na(pattern))) {
    stop("`pattern` must be NULL or a single regular expression string")
  }

  rel_paths <- list.files(
    path = directory,
    pattern = default_pattern,
    recursive = recursive,
    full.names = FALSE
  )
  if (!is.null(pattern)) {
    rel_paths <- rel_paths[grepl(pattern, rel_paths)]
  }

  file.path(directory, rel_paths)
}

#' Derive list names for TSO500 output files
#'
#' @param files file paths as returned by `list_tso500_files()`
#' @param directory the directory passed to `list_tso500_files()`
#' @param ext_pattern regex removed from the end of each name
#'
#' @return A character vector of names; relative paths are used if file names are not unique
#'
#' @importFrom stringr str_remove
#' @noRd
name_tso500_files <- function(files, directory, ext_pattern) {
  ids <- str_remove(basename(files), ext_pattern)
  if (anyDuplicated(ids)) {
    # file.path() handles trailing separators differently on Windows
    rel_paths <- sub("^[/\\\\]+", "", substring(files, nchar(directory) + 1))
    ids <- str_remove(rel_paths, ext_pattern)
  }
  ids
}

#' Read a tab-separated table of a TSO500 output file section
#'
#' Unlike plain `read.table()`, columns containing only `T`/`F` (e.g. reference calls)
#' stay text, and quotes or `#` in fields are kept as they are.
#'
#' @param text the table as string, including the header line
#' @param clean whether to clean the column names with [janitor::clean_names()];
#' if `FALSE`, column names are kept exactly as in the file
#'
#' @return data frame
#'
#' @importFrom utils read.table type.convert
#' @importFrom janitor clean_names
#' @noRd
read_tso500_table <- function(text, clean = TRUE) {
  df <- read.table(
    text = text, sep = "\t", header = TRUE, fill = TRUE,
    colClasses = "character", quote = "", comment.char = "", check.names = clean
  )
  df[] <- lapply(df, function(x) {
    converted <- type.convert(x, as.is = TRUE)
    if (is.logical(converted) && any(x %in% c("T", "F"))) x else converted
  })
  if (clean) clean_names(df) else df
}

#' Check that the sections of a TSO500 output file were parsed under the right names
#'
#' @param element_names names assigned to the parsed sections (`NA` for unexpected sections)
#' @param section_titles section titles as found in the file, in the same order
#' @param title_patterns named vector of case-insensitive regular expressions that the
#' title of each named section must match
#' @param file_path path of the parsed file, used in the error message
#'
#' @return `TRUE` invisibly; stops with an error listing all mismatched sections otherwise
#'
#' @importFrom stringr str_detect regex
#' @noRd
check_section_titles <- function(element_names, section_titles, title_patterns, file_path) {
  patterns <- unname(title_patterns[element_names])
  ok <- !is.na(patterns) & !is.na(section_titles)
  if (any(ok)) {
    ok[ok] <- str_detect(section_titles[ok], regex(patterns[ok], ignore_case = TRUE))
  }

  if (!all(ok)) {
    parsed_as <- ifelse(is.na(element_names[!ok]), "unknown", element_names[!ok])
    stop(
      "Unexpected section(s) in ", file_path, ": ",
      paste0("'", section_titles[!ok], "' parsed as '", parsed_as, "'", collapse = ", "),
      ". Check the `local_app` and `ctdna` arguments.",
      call. = FALSE
    )
  }
  invisible(TRUE)
}
