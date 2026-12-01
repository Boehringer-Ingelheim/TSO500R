#' Read in a CombinedVariantOutput.tsv file and store as an object
#'
#' @description Read in a CombinedVariantOutput.tsv file
#'
#' @param cvo_file_path a file path to a CombinedVariantOutput.tsv file
#' @param local_app specifies whether data has been generated using the local app
#' @param ctdna specifies whether data has been generated using ctdna workflow
#'
#' @return A combined.variant.output object
#' @export
#'
#' @examples
#' cvo_file <- file.path(
#'   tso500r_example("dragen_run"), "Results", "SAMPLE01", "SAMPLE01_CombinedVariantOutput.tsv"
#' )
#' cvo_obj <- cvo(cvo_file)
#' names(cvo_obj)
#' cvo_obj$tmb$total_tmb
cvo <- function(cvo_file_path, local_app = FALSE, ctdna = FALSE) {
  new_combined_variant_output(cvo_file_path, local_app, ctdna)
}

#' Constructor function for combined.variant.output objects
#' Not to be called directly
#'
#' @param cvo_file_path a file path to a CombinedVariantOutput.tsv file
#' @param local_app specifies whether data has been generated using the local app
#' @param ctdna specifies whether data has been generated using ctdna workflow
#'
#' @return A combined.variant.output object
#'
#' @importFrom readr read_file
#' @importFrom stringr str_split str_extract
#' @importFrom purrr map
#' @importFrom stats na.omit
new_combined_variant_output <- function(cvo_file_path, local_app = FALSE, ctdna = FALSE) {
  ANALYSIS_DETAILS_STRING <- "Analysis Details"
  GENE_AMP_STRING <- c("Gene Amplifications", "Copy Number Variants")
  PERCENT_MSI_STRING <- "Percent Unstable MSI Sites|SUM_JSD"

  cvo_file <- read_file(cvo_file_path)
  split_cvo_string <- str_split(string = cvo_file, pattern = "\\[") |> unlist()
  section_titles <- str_extract(split_cvo_string, "^[^\\]]*")

  # parse analysis details, sequencing run details, TMB, and MSI part of provided CombinedVariantOutput file
  start_info <- which(grepl(ANALYSIS_DETAILS_STRING, split_cvo_string))
  end_info <- which(grepl(PERCENT_MSI_STRING, split_cvo_string))
  record_indices <- start_info:end_info

  # handle the parts of the file that are structured as key-value pairs
  # i.e. metadata and TMB/MSI sections
  records <- map(split_cvo_string[record_indices], parse_cvo_record)
  names(records) <- c("analysis_details", "sequencing_run_details", "tmb", "msi")[seq_along(records)]

  # handle the parts of the file that are structured as tabular data
  # i.e. gene amplifications, splice variants, fusions, and small variants
  start_data <- na.omit(pmatch(GENE_AMP_STRING, split_cvo_string))
  end_data <- length(split_cvo_string)
  table_indices <- start_data:end_data

  tables <- map(split_cvo_string[table_indices], parse_cvo_table)

  # the number of tables is different between local app and DRAGEN analysis pipeline
  if (local_app) {
    table_names <- c("gene_amplifications", "splice_variants", "fusions", "small_variants")
  } else {
    if (ctdna) {
      table_names <- c("copy_number_variants", "dna_fusions", "small_variants")
    } else {
      table_names <- c("gene_amplifications", "splice_variants", "fusions", "exon_level_cnvs", "small_variants")
    }
  }
  names(tables) <- table_names[seq_along(tables)]

  cvo_obj <- structure(c(records, tables), class = "combined.variant.output")
  validate_tso500(cvo_obj, section_titles[c(record_indices, table_indices)], cvo_file_path)
}

cvo_section_patterns <- c(
  analysis_details = "^Analysis Details$",
  sequencing_run_details = "^Sequencing Run Details$",
  tmb = "^TMB$",
  msi = "^MSI$",
  gene_amplifications = "^Gene Amplifications$",
  copy_number_variants = "^Copy Number Variants$",
  splice_variants = "^Splice Variants$",
  fusions = "^Fusions$",
  dna_fusions = "^DNA Fusions$",
  exon_level_cnvs = "^Exon Level CNVs$",
  small_variants = "^Small Variants$"
)

#' Validator function for combined.variant.output objects
#' Not to be called directly
#'
#' Checks that each section was parsed under the name matching its title in the
#' file, which fails if `local_app` or `ctdna` do not fit the file.
#'
#' @param x a combined.variant.output object
#' @param section_titles titles of the parsed sections in the file, in the order of `x`
#' @param file_path path of the parsed file, used in error messages
#'
#' @return `x`, or an error listing the mismatched sections
validate_tso500 <- function(x, section_titles, file_path) {
  check_section_titles(names(x), section_titles, cvo_section_patterns, file_path)
  x
}

#' Read in a batch of CombinedVariantOutput.tsv files into a list
#'
#' @param cvo_directory a file path to a directory containing one of more CombinedVariantOutput.tsv files
#' @param local_app specifies whether data has been generated using the local app
#' @param ctdna specifies whether data has been generated using ctdna workflow
#' @param recursive whether to search subdirectories of `cvo_directory` (default: TRUE)
#' @param pattern optional regular expression to further restrict the files read.
#' It is matched against the file path relative to `cvo_directory` (e.g. `"run1/"`).
#' Use [utils::glob2rx()] to convert glob patterns.
#'
#' @return A list of combined.variant.output objects named by Pair ID, or by
#' DNA Sample ID for ctDNA data or if the Pair ID is missing
#'
#' @export
#'
#' @importFrom purrr map map_chr
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' names(cvo_data)
read_cvo_data <- function(cvo_directory, local_app = FALSE, ctdna = FALSE, recursive = TRUE, pattern = NULL) {
  cvo_files <- list_tso500_files(
    directory = cvo_directory,
    default_pattern = "*CombinedVariantOutput\\.tsv$",
    recursive = recursive,
    pattern = pattern
  )
  cvo_data <- map(cvo_files, cvo, local_app, ctdna)
  names(cvo_data) <- map_chr(cvo_data, cvo_sample_id)
  cvo_data
}

#' Sample ID of a combined.variant.output object
#'
#' @param cvo_obj combined.variant.output object
#'
#' @return the Pair ID, or the DNA Sample ID for ctDNA data or if the Pair ID is missing
#'
#' @noRd
cvo_sample_id <- function(cvo_obj) {
  id <- cvo_obj$analysis_details$pair_id
  if (is.null(id) || is.na(id) || "copy_number_variants" %in% names(cvo_obj)) {
    id <- cvo_obj$analysis_details$dna_sample_id
  }
  as.character(id)
}

#' Extract small variants from combined.variant.output object and
#' return in data frame format
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame of small variants
#'
#' @export
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' head(get_small_variants(cvo_data$SAMPLE01))
get_small_variants <- function(cvo_obj, ...) {
  UseMethod("get_small_variants", cvo_obj)
}

#' Extract gene amplifications from combined.variant.output object and
#' return in data frame format
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame of gene amplifications
#'
#' @export
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_gene_amplifications(cvo_data$SAMPLE03)
get_gene_amplifications <- function(cvo_obj, ...) {
  UseMethod("get_gene_amplifications", cvo_obj)
}

#' Extract splice variants from combined.variant.output object and
#' return in data frame format
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame of splice variants
#'
#' @export
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_splice_variants(cvo_data$SAMPLE03)
get_splice_variants <- function(cvo_obj, ...) {
  UseMethod("get_splice_variants", cvo_obj)
}

#' Extract fusions from combined.variant.output object and
#' return in data frame format
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#'
#' @return A data frame of fusions
#'
#' @export
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_fusions(cvo_data$SAMPLE02)
get_fusions <- function(cvo_obj, ...) {
  UseMethod("get_fusions", cvo_obj)
}

#' Get small variants from combined.variant.output object
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_small_variants combined.variant.output
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom tidyr everything
#' @importFrom rlang .data
get_small_variants.combined.variant.output <- function(cvo_obj, ...) {
  suppressWarnings(
    if (all(is.na(cvo_obj$small_variants))) {
      small_variant_df <- data.frame()
    } else {
      small_variant_df <- cvo_obj$small_variants |>
        mutate(sample_id = cvo_sample_id(cvo_obj)) |>
        select("sample_id", everything())
    }
  )
  small_variant_df
}

#' Get gene amplifications from combined.variant.output object
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_gene_amplifications combined.variant.output
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom tidyr everything
#' @importFrom rlang .data
get_gene_amplifications.combined.variant.output <- function(cvo_obj, ...) {
  suppressWarnings(
    if (all(is.na(cvo_obj$gene_amplifications)) && all(is.na(cvo_obj$copy_number_variants))) {
      gene_amplification_df <- data.frame()
    } else {
      if (is.null(cvo_obj$gene_amplifications)) {
        gene_amplification_df <- cvo_obj$copy_number_variants
      } else {
        gene_amplification_df <- cvo_obj$gene_amplifications
      }

      gene_amplification_df <- gene_amplification_df |>
        mutate(sample_id = cvo_sample_id(cvo_obj)) |>
        select("sample_id", everything())
    }
  )
  gene_amplification_df
}

#' Get splice variants from combined.variant.output object
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_splice_variants combined.variant.output
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom tidyr everything
#' @importFrom rlang .data
get_splice_variants.combined.variant.output <- function(cvo_obj, ...) {
  suppressWarnings(
    if (all(is.na(cvo_obj$splice_variants))) {
      splice_variant_df <- data.frame()
    } else {
      splice_variant_df <- cvo_obj$splice_variants |>
        mutate(sample_id = cvo_sample_id(cvo_obj)) |>
        select("sample_id", everything())
    }
  )
  splice_variant_df
}

#' Get fusions from combined.variant.output object
#'
#' @param cvo_obj cvo_obj
#' @param ... Additional arguments (not used)
#' @return A data frame
#' @method get_fusions combined.variant.output
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom tidyr everything
#' @importFrom rlang .data
get_fusions.combined.variant.output <- function(cvo_obj, ...) {
  suppressWarnings(
    if (all(is.na(cvo_obj$fusions)) && all(is.na(cvo_obj$dna_fusions))) {
      fusion_df <- data.frame()
    } else {
      if (is.null(cvo_obj$fusions)) {
        fusion_df <- cvo_obj$dna_fusions
      } else {
        fusion_df <- cvo_obj$fusions
      }

      fusion_df <- fusion_df |>
        mutate(sample_id = cvo_sample_id(cvo_obj)) |>
        select("sample_id", everything())
    }
  )
  fusion_df
}

#' Helper function to parse key-value lines in CombinedVariantOutput.tsv
#'
#' @param record_string the record content as string
#'
#' @return char vector
#'
#' @keywords internal
#'
#' @importFrom stringr str_split str_remove str_detect
#' @importFrom purrr map map_chr
#' @importFrom janitor make_clean_names
parse_cvo_record <- function(record_string) {
  intermediate <- record_string |>
    trim_cvo_header_and_footer() |>
    str_split("\n") |>
    unlist() |>
    str_remove("\\t$") |>
    str_split("\\t") |>
    # replace all string NAs with NA to avoid warnings from as.numeric
    rapply(function(x) ifelse(x == "NA", NA, x), how = "replace")

  # the leading "[" of the section header was consumed when splitting the file
  if (str_detect(record_string, "^(TMB|MSI)\\]")) {
    record <- map(intermediate, ~ as.numeric(.x[2]))
  } else {
    record <- map(intermediate, ~ .x[2])
  }

  record_names <- map_chr(intermediate, ~ .x[1])
  names(record) <- make_clean_names(record_names)
  record
}

#' Helper function to parse tabular data in CombinedVariantOutput.tsv
#'
#' @param table_string the table as string
#'
#' @return data.frame
#'
#' @keywords internal
#'
#' @importFrom stringr str_extract str_detect str_replace_all
parse_cvo_table <- function(table_string) {
  intermediate <- table_string |> trim_cvo_header_and_footer()
  header_line <- str_extract(intermediate, ".+\n")

  if (str_detect(header_line, "\\t\\n")) {
    intermediate <- str_replace_all(
      string = intermediate,
      pattern = "\\t\\n",
      replacement = "\n"
    )
  }

  table_data <- intermediate |> handle_empty_cvo_table_values()
  table_data
}

#' Helper function to handle empty rows
#' in CombinedVariantOutput.tsv tabular data
#'
#' @param intermediate_tbl intermediate table string
#'
#' @return data.frame
#'
#' @keywords internal
#'
#' @importFrom stringr str_detect str_replace str_length
handle_empty_cvo_table_values <- function(intermediate_tbl) {
  if (str_detect(string = intermediate_tbl, pattern = "\\nNA$")) {
    cleaned_string <- str_replace(intermediate_tbl, "\\nNA", "")
    if (str_length(cleaned_string) > 0) {
      read_tso500_table(cleaned_string)
    } else {
      NA
    }
  } else {
    read_tso500_table(intermediate_tbl)
  }
}

#' Helper function to remove header and footer from CombinedVariantOutput.tsv
#'
#' @param string string with file content
#'
#' @return char vector
#'
#' @keywords internal
#'
#' @importFrom stringr str_remove
trim_cvo_header_and_footer <- function(string) {
  string |>
    str_remove(".+\\t\\t\\n") |>
    str_remove("[\\n\\t]+$")
}
