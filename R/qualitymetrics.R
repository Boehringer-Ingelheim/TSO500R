#' Read in a MetricsOutput.tsv file and store as an object
#'
#' @description Read in a MetricsOutput.tsv file
#'
#' @param metrics_file_path a file path to a MetricsOutput.tsv file
#' @param local_app specifies whether quality metrics are coming from local app
#' @param ctdna specifies whether quality metrics have been generated using ctdna workflow
#'
#' @return A quality.metrics.output object
#'
#' @export
#' @examples
#' qmo_file <- file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv")
#' qmo_obj <- qualitymetrics(qmo_file)
#' names(qmo_obj)
qualitymetrics <- function(metrics_file_path, local_app = FALSE, ctdna = FALSE) {
  new_combined_quality_metrics_output(metrics_file_path, local_app, ctdna)
}

#' Constructor function for quality.metrics.output objects
#' Not to be called directly
#'
#' @param metrics_file_path a file path to a MetricsOutput.tsv file
#' @param local_app specifies whether quality metrics are coming from local app
#' @param ctdna specifies whether quality metrics have been generated using ctdna workflow
#'
#' @return A quality.metrics.output object
#'
#' @importFrom readr read_file
#' @importFrom stringr str_split str_extract
#' @importFrom purrr map
new_combined_quality_metrics_output <- function(metrics_file_path, local_app = FALSE, ctdna = FALSE) {
  qm_file <- read_file(metrics_file_path)
  split_qmo_string <- str_split(string = qm_file, pattern = "\\[") |> unlist()
  section_titles <- str_extract(split_qmo_string, "^[^\\]]*")

  # capped so that a wrong `ctdna` flag is reported by the validator instead of failing here
  notes_section_index <- min(ifelse(ctdna, 10, 12), length(split_qmo_string))
  record_indices <- c(2, notes_section_index)
  table_indices <- 3:(notes_section_index - 1)

  # handle the parts of the file that are structured as key-value pairs
  # i.e. header and notes sections
  records <- map(split_qmo_string[record_indices], parse_qmo_record)
  names(records) <- c("header", "notes")

  # handle the parts of the file that are structured as tabular data
  # i.e. run qc metrics, analysis status etc.
  tables <- map(split_qmo_string[table_indices], parse_qmo_table)

  # the order of tables is different between local app and DRAGEN analysis pipeline
  if (local_app) {
    table_names <- c(
      "run_qc_metrics", "analysis_status", "dna_qc_metrics", "dna_qc_metrics_snvtmb",
      "dna_qc_metrics_msi", "dna_qc_metrics_cnv", "dna_expanded_metrics", "rna_qc_metrics",
      "rna_expanded_metrics"
    )
  } else {
    if (ctdna) {
      table_names <- c(
        "run_qc_metrics", "analysis_status", "dna_qc_metrics", "dna_qc_metrics_snvtmb",
        "dna_qc_metrics_msi", "dna_qc_metrics_cnv", "dna_expanded_metrics"
      )
    } else {
      table_names <- c(
        "run_qc_metrics", "analysis_status", "dna_qc_metrics", "dna_qc_metrics_snvtmb",
        "dna_qc_metrics_msi", "dna_qc_metrics_cnv", "rna_qc_metrics", "dna_expanded_metrics",
        "rna_expanded_metrics"
      )
    }
  }
  names(tables) <- table_names[seq_along(tables)]

  qmo_obj <- structure(c(records, tables), class = "combined.quality.metrics.output")
  validate_tso500_qc(qmo_obj, section_titles[c(record_indices, table_indices)], metrics_file_path)
}

qmo_section_patterns <- c(
  header = "^Header$",
  notes = "^Notes$",
  run_qc_metrics = "^Run (QC )?Metrics$",
  analysis_status = "^Analysis Status$",
  dna_qc_metrics = "^DNA Library QC Metrics$",
  dna_qc_metrics_snvtmb = "^DNA Library QC Metrics for Small Variant",
  dna_qc_metrics_msi = "^DNA Library QC Metrics for MSI",
  dna_qc_metrics_cnv = "^DNA Library QC Metrics for CNV",
  dna_expanded_metrics = "^DNA Expanded Metrics$",
  rna_qc_metrics = "^RNA Library QC Metrics$",
  rna_expanded_metrics = "^RNA Expanded Metrics$"
)

#' Validator function for combined.quality.metrics.output objects
#' Not to be called directly
#'
#' Checks that each section was parsed under the name matching its title in the
#' file, which fails if `local_app` or `ctdna` do not fit the file.
#'
#' @param x a combined.quality.metrics.output object
#' @param section_titles titles of the parsed sections in the file, in the order of `x`
#' @param file_path path of the parsed file, used in error messages
#'
#' @return `x`, or an error listing the mismatched sections
validate_tso500_qc <- function(x, section_titles, file_path) {
  check_section_titles(names(x), section_titles, qmo_section_patterns, file_path)
  x
}

#' Read in a batch of MetricsOutput.tsv files into a list
#'
#' @param qmo_directory a file path to a directory containing one of more
#' MetricsOutput.tsv files
#' @param local_app specifies whether quality metrics are coming from local app (default: FALSE)
#' @param ctdna specifies whether quality metrics have been generated using ctdna workflow
#' @param recursive whether to search subdirectories of `qmo_directory` (default: FALSE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `qmo_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A named list of combined.quality.metrics.output objects. Names are
#' derived from the file names, or from the relative file paths if file names are not unique.
#'
#' @export
#'
#' @importFrom purrr map set_names
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' names(qmo_data)
read_qmo_data <- function(qmo_directory, local_app = FALSE, ctdna = FALSE, recursive = FALSE, pattern = NULL) {
  qmo_files <- list_tso500_files(
    directory = qmo_directory,
    default_pattern = "*MetricsOutput\\.tsv$",
    recursive = recursive,
    pattern = pattern
  )

  qmo_data <- map(qmo_files, qualitymetrics, local_app, ctdna) |>
    set_names(name_tso500_files(qmo_files, qmo_directory, "\\.tsv$"))

  qmo_data
}

#' Extract run qc metrics from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with run qc metrics
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_run_qc_metrics(qmo_obj)
get_run_qc_metrics <- function(qmo_obj, ...) {
  UseMethod("get_run_qc_metrics", qmo_obj)
}

#' Extract the analysis status from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with the analysis status
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_analysis_status(qmo_obj)
get_analysis_status <- function(qmo_obj, ...) {
  UseMethod("get_analysis_status", qmo_obj)
}

#' Extract dna qc metrics from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with the dna qc metrics
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_dna_qc_metrics(qmo_obj)
get_dna_qc_metrics <- function(qmo_obj, ...) {
  UseMethod("get_dna_qc_metrics", qmo_obj)
}

#' Extract dna qc metrics for small variants and tmb from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with dna qc metrics (small variants/TMB)
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_dna_qc_metrics_snvtmb(qmo_obj)
get_dna_qc_metrics_snvtmb <- function(qmo_obj, ...) {
  UseMethod("get_dna_qc_metrics_snvtmb", qmo_obj)
}

#' Extract dna qc metrics for msi from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with dna qc metrics (MSI)
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_dna_qc_metrics_msi(qmo_obj)
get_dna_qc_metrics_msi <- function(qmo_obj, ...) {
  UseMethod("get_dna_qc_metrics_msi", qmo_obj)
}

#' Extract dna qc metrics for CNV from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with dna qc metrics (CNV)
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_dna_qc_metrics_cnv(qmo_obj)
get_dna_qc_metrics_cnv <- function(qmo_obj, ...) {
  UseMethod("get_dna_qc_metrics_cnv", qmo_obj)
}

#' Extract expanded dna qc metrics from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with extended dna qc metrics
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_dna_expanded_metrics(qmo_obj)
get_dna_expanded_metrics <- function(qmo_obj, ...) {
  UseMethod("get_dna_expanded_metrics", qmo_obj)
}

#' Extract rna qc metrics from combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with rna qc metrics
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_rna_qc_metrics(qmo_obj)
get_rna_qc_metrics <- function(qmo_obj, ...) {
  UseMethod("get_rna_qc_metrics", qmo_obj)
}

#' Extract expanded rna qc metrics combined.quality.metrics.output object and
#' return in data frame format
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame with expanded rna qc metrics
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' get_rna_expanded_metrics(qmo_obj)
get_rna_expanded_metrics <- function(qmo_obj, ...) {
  UseMethod("get_rna_expanded_metrics", qmo_obj)
}

#' Get run qc metrics from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame
#' @method get_run_qc_metrics combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom dplyr select
get_run_qc_metrics.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$run_qc_metrics))) {
      run_qc_metrics_df <- data.frame()
    } else {
      run_qc_metrics_df <- qmo_obj$run_qc_metrics |>
        select("metric_uom", "lsl_guideline", "usl_guideline", "value")
    }
  )
  run_qc_metrics_df
}

#' Get analysis status from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_analysis_status combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom dplyr rename mutate across
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom tidyselect where
#' @importFrom rlang .data
get_analysis_status.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$analysis_status))) {
      analysis_status_df <- data.frame()
    } else {
      analysis_status_df <- qmo_obj$analysis_status |>
        rename(metric = "x") |>
        mutate(across(where(is.logical), ~ as.character(.x))) |> # otherwise pivot_longer will fail due to logical + character
        pivot_longer(!"metric", names_to = "sample_id") |>
        pivot_wider(names_from = "metric", values_from = "value")
    }
  )
  analysis_status_df
}

#' Get dna qc metrics from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_dna_qc_metrics combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_dna_qc_metrics.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$dna_qc_metrics))) {
      dna_qc_metrics_df <- data.frame()
    } else {
      dna_qc_metrics_df <- qmo_obj$dna_qc_metrics |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  dna_qc_metrics_df
}

#' Get dna qc metrics for small variants and tmb from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_dna_qc_metrics_snvtmb combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_dna_qc_metrics_snvtmb.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$dna_qc_metrics_snvtmb))) {
      dna_qc_metrics_snvtmb_df <- data.frame()
    } else {
      dna_qc_metrics_snvtmb_df <- qmo_obj$dna_qc_metrics_snvtmb |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  dna_qc_metrics_snvtmb_df
}

#' Get dna qc metrics for msi from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_dna_qc_metrics_msi combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_dna_qc_metrics_msi.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$dna_qc_metrics_msi))) {
      dna_qc_metrics_msi_df <- data.frame()
    } else {
      dna_qc_metrics_msi_df <- qmo_obj$dna_qc_metrics_msi |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  dna_qc_metrics_msi_df
}

#' Get dna qc metrics for cnv from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_dna_qc_metrics_cnv combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_dna_qc_metrics_cnv.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$dna_qc_metrics_cnv))) {
      dna_qc_metrics_cnv_df <- data.frame()
    } else {
      dna_qc_metrics_cnv_df <- qmo_obj$dna_qc_metrics_cnv |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  dna_qc_metrics_cnv_df
}

#' Get expanded dna qc metrics from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_dna_expanded_metrics combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_dna_expanded_metrics.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$dna_expanded_metrics))) {
      dna_expanded_metrics_df <- data.frame()
    } else {
      dna_expanded_metrics_df <- qmo_obj$dna_expanded_metrics |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  dna_expanded_metrics_df
}

#' Get rna qc metrics from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_rna_qc_metrics combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_rna_qc_metrics.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$rna_qc_metrics))) {
      rna_qc_metrics_df <- data.frame()
    } else {
      rna_qc_metrics_df <- qmo_obj$rna_qc_metrics |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  rna_qc_metrics_df
}

#' Get expanded rna qc metrics from combined.quality.metrics.output object
#'
#' @param qmo_obj qmo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_rna_expanded_metrics combined.quality.metrics.output
#'
#' @export
#'
#' @importFrom tidyr pivot_longer pivot_wider
#' @importFrom rlang .data
get_rna_expanded_metrics.combined.quality.metrics.output <- function(qmo_obj, ...) {
  suppressWarnings(
    if (all(is.na(qmo_obj$rna_expanded_metrics))) {
      rna_expanded_metrics_df <- data.frame()
    } else {
      rna_expanded_metrics_df <- qmo_obj$rna_expanded_metrics |>
        pivot_longer(!"metric_uom", names_to = "sample_id") |>
        pivot_wider(names_from = "metric_uom")
    }
  )
  rna_expanded_metrics_df
}

#' Helper function to parse key-value lines in MetricsOutput.tsv
#'
#' @param record_string the record content as string
#'
#' @return char vector
#'
#' @importFrom stringr str_split str_remove
#' @importFrom purrr map map_chr
#' @importFrom janitor make_clean_names
parse_qmo_record <- function(record_string) {
  intermediate <- record_string |>
    trim_qmo_header_and_footer() |>
    str_split("\n") |>
    unlist() |>
    str_remove("\\t$") |>
    str_split("\\t")

  record <- map(intermediate, ~ .x[2])
  record_names <- map_chr(intermediate, ~ .x[1])
  names(record) <- make_clean_names(record_names)
  record
}

#' Helper function to parse tabular data in MetricsOutput.tsv
#'
#' @param table_string the table as string
#'
#' @return data.frame
#'
#' @importFrom stringr str_extract str_detect str_replace_all
parse_qmo_table <- function(table_string) {
  intermediate <- table_string |>
    trim_qmo_header_and_footer()

  header_line <- str_extract(intermediate, ".+\n")

  if (str_detect(header_line, "\\t\\n")) {
    intermediate <- str_replace_all(
      string = intermediate,
      pattern = "\\t\\n",
      replacement = "\n"
    )
  }

  table_data <- intermediate |> handle_empty_qmo_table_values()
  table_data
}

#' Helper function to handle empty rows in MetricsOutput.tsv tabular data
#'
#' @param intermediate_tbl intermediate table string
#'
#' @return data.frame
#'
#' @importFrom stringr str_detect
handle_empty_qmo_table_values <- function(intermediate_tbl) {
  if (str_detect(string = intermediate_tbl, pattern = "\\nNA$")) {
    NA
  } else {
    # sample columns keep their IDs, so that they match the sample IDs of other files
    df <- read_tso500_table(intermediate_tbl, clean = FALSE)
    fixed <- match(names(df), qmo_fixed_columns)
    names(df)[!is.na(fixed)] <- names(qmo_fixed_columns)[fixed[!is.na(fixed)]]
    df
  }
}

qmo_fixed_columns <- c(
  x = "", metric_uom = "Metric (UOM)", lsl_guideline = "LSL Guideline",
  usl_guideline = "USL Guideline", value = "Value"
)

#' Helper function to remove header and footer from MetricsOutput.tsv
#'
#' @param string string with file content
#'
#' @return char vector
#'
#' @importFrom stringr str_remove str_remove_all
trim_qmo_header_and_footer <- function(string) {
  string |>
    str_remove(".+\\t\\t\\n") |>
    str_remove_all("[\\t]{2,}") |>
    str_remove("[\\n\\t]+$")
}

#' Visualize TSO500 QC results as gt-Table
#'
#' @param qc_df data frame generated with read_xxx_qc_metrics from tso500R package
#' @param id_col column containing the flowcell/run_id name when multiple qc data frames were merged.
#' @param group_name subheader for the subtable containing the actual QC metrics
#'
#' @importFrom dplyr filter mutate select distinct rename bind_rows case_when
#' @importFrom tidyr pivot_wider replace_na
#' @importFrom gt gt data_color
#' @importFrom rlang sym
#'
#' @export
#' @examples
#' qmo_obj <- qualitymetrics(file.path(tso500r_example("dragen_run"), "Results", "MetricsOutput.tsv"))
#' make_qc_table(get_dna_qc_metrics(qmo_obj))
make_qc_table <- function(qc_df, id_col = "sample_id", group_name = "samples") {
  # field names for contamination qc
  p_value_field <- "CONTAMINATION_P_VALUE (NA)"
  contamination_field <- "CONTAMINATION_SCORE (NA)"

  # lower QC limit for each metric.
  lsl <- qc_df |>
    filter((!!sym(id_col)) == "lsl_guideline") |>
    mutate(n_failed = NA) |>
    distinct()
  stopifnot(nrow(lsl) == 1)

  # upper QC limit for each metric
  usl <- qc_df |>
    filter((!!sym(id_col)) == "usl_guideline") |>
    mutate(n_failed = 0) |>
    distinct()
  stopifnot(nrow(usl) == 1)

  # QC metrics for each sample
  run_metrics_df <- qc_df |>
    filter(!(!!sym(id_col)) %in% c("lsl_guideline", "usl_guideline"))

  # simple vector with all metrics
  metrics <- colnames(select(run_metrics_df, -!!id_col))

  # Count the numbers of QC failures
  qc_failure_count <- rep(0, nrow(run_metrics_df))
  names(qc_failure_count) <- run_metrics_df[[id_col]]
  for (metric in metrics) {
    # ignore contamination p value since it is only relevant in case of failed
    # contamination score
    if (metric != p_value_field) {
      if (metric == contamination_field && (p_value_field %in% metrics)) {
        qc_failure_count <- qc_failure_count +
          replace_na(run_metrics_df[[metric]] < lsl[[metric]], 0) +
          replace_na(run_metrics_df[[metric]] > usl[[metric]] & run_metrics_df[[p_value_field]] <=
            usl[[p_value_field]], 0)
      } else {
        qc_failure_count <- qc_failure_count +
          replace_na(run_metrics_df[[metric]] < lsl[[metric]], 0) +
          replace_na(run_metrics_df[[metric]] > usl[[metric]], 0)
      }
    }
  }

  # Merge tables into one for GT
  merged_table <- bind_rows(
    lsl |> mutate(group = "thresholds"),
    usl |> mutate(group = "thresholds"),
    run_metrics_df |> mutate(group = group_name, n_failed = qc_failure_count)
  )

  table_out <- merged_table |>
    gt(rowname_col = id_col, groupname_col = "group")

  # Conditional formatting
  for (metric in c(metrics, "n_failed")) {
    table_out <- table_out |>
      data_color(
        columns = metric,
        rows = .data$group == group_name,
        fn = \(x) {
          if (metric == p_value_field) {
            return(rep("white", length(x)))
          }
          # a high contamination score only counts if its p-value is significant
          above <- x > usl[[metric]]
          if (metric == contamination_field && p_value_field %in% metrics) {
            above <- above & run_metrics_df[[p_value_field]] <= usl[[p_value_field]]
          }
          case_when(
            x < lsl[[metric]] ~ "#D2F2F7",
            above ~ "#F5CDB9",
            .default = "white"
          )
        }
      )
  }

  # separate the "n_failed" column visually
  table_out <- table_out |>
    gt::tab_style(
      style = gt::cell_borders(sides = "left", weight = "2px", color = "lightgrey"),
      locations = gt::cells_body(columns = "n_failed")
    )

  table_out
}
