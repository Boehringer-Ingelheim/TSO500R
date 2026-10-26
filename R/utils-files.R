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
    rel_paths <- substring(files, nchar(file.path(directory, "")) + 1)
    ids <- str_remove(rel_paths, ext_pattern)
  }
  ids
}
