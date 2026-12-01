#' Read in a list of combined.variant.output objects
#' and return a data frame of small variants per sample
#'
#' @param cvo_list a list of combined.variant.output objects
#'
#' @return A data frame of small variants extracted from
#' each combined.variant.output object, per sample
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' small_variants <- read_small_variants(cvo_data)
#' table(small_variants$sample_id)
read_small_variants <- function(cvo_list) {
  small_variants <- map(cvo_list, get_small_variants) |>
    bind_rows()

  small_variants
}

#' Read in a list of combined.variant.output objects
#' and return a data frame of gene amplifications per sample
#'
#' @param cvo_list a list of combined.variant.output objects
#'
#' @return A data frame of gene amplifications extracted from
#' each combined.variant.output object, per sample
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' read_gene_amplifications(cvo_data)
read_gene_amplifications <- function(cvo_list) {
  gene_amplifications <- map(cvo_list, get_gene_amplifications) |>
    bind_rows()

  gene_amplifications
}

#' Read in a list of combined.variant.output objects
#' and return a data frame of fusions per sample
#'
#' @param cvo_list a list of combined.variant.output objects
#'
#' @return A data frame of fusions extracted from
#' each combined.variant.output object, per sample
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' read_fusions(cvo_data)
read_fusions <- function(cvo_list) {
  fusions <- map(cvo_list, get_fusions) |>
    bind_rows()

  fusions
}

#' Read in a list of combined.variant.output objects
#' and return a data frame of splice variants per sample
#'
#' @param cvo_list a list of combined.variant.output objects
#'
#' @return A data frame of splice variants extracted from
#' each combined.variant.output object, per sample
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' read_splice_variants(cvo_data)
read_splice_variants <- function(cvo_list) {
  splice_variants <- map(cvo_list, get_splice_variants) |>
    bind_rows()

  splice_variants
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of run qc metrics per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of small variants extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_run_qc_metrics(qmo_data)
read_run_qc_metrics <- function(qmo_list) {
  run_qc_metrics <- map(qmo_list, get_run_qc_metrics) |>
    bind_rows()

  run_qc_metrics
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of the analysis status per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of analysis status extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_analysis_status(qmo_data)
read_analysis_status <- function(qmo_list) {
  analysis_status <- map(qmo_list, get_analysis_status) |>
    bind_rows()

  analysis_status
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of dna qc metrics per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of dna qc metrics extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_dna_qc_metrics(qmo_data)
read_dna_qc_metrics <- function(qmo_list) {
  dna_qc_metrics <- map(qmo_list, get_dna_qc_metrics) |>
    bind_rows()

  dna_qc_metrics
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of dna qc metrics (small variants/tmb) per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of dna qc metrics (small variants/tmb) extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_dna_qc_metrics_snvtmb(qmo_data)
read_dna_qc_metrics_snvtmb <- function(qmo_list) {
  dna_qc_metrics_snvtmb <- map(qmo_list, get_dna_qc_metrics_snvtmb) |>
    bind_rows()

  dna_qc_metrics_snvtmb
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of dna qc metrics (msi) per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of dna qc metrics (msi) extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_dna_qc_metrics_msi(qmo_data)
read_dna_qc_metrics_msi <- function(qmo_list) {
  dna_qc_metrics_msi <- map(qmo_list, get_dna_qc_metrics_msi) |>
    bind_rows()

  dna_qc_metrics_msi
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of dna qc metrics (cnv) per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of dna qc metrics (cnv) extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_dna_qc_metrics_cnv(qmo_data)
read_dna_qc_metrics_cnv <- function(qmo_list) {
  dna_qc_metrics_cnv <- map(qmo_list, get_dna_qc_metrics_cnv) |>
    bind_rows()

  dna_qc_metrics_cnv
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of expanded dna qc metrics per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of expanded dna qc metrics extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_dna_expanded_metrics(qmo_data)
read_dna_expanded_metrics <- function(qmo_list) {
  dna_expanded_metrics <- map(qmo_list, get_dna_expanded_metrics) |>
    bind_rows()

  dna_expanded_metrics
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of rna qc metrics per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of rna qc metrics extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#'
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_rna_qc_metrics(qmo_data)
read_rna_qc_metrics <- function(qmo_list) {
  rna_qc_metrics <- map(qmo_list, get_rna_qc_metrics) |>
    bind_rows()

  rna_qc_metrics
}

#' Read in a list of combined.quality.metrics.output objects
#' and return a data frame of expanded rna qc metrics per timepoint
#'
#' @param qmo_list a list of combined.quality.metrics.output objects
#'
#' @return A data frame of expanded rna qc metrics extracted from
#' each combined.quality.metrics.output object, per timepoint
#'
#' @export
#' @importFrom purrr map
#' @importFrom dplyr bind_rows
#' @examples
#' qmo_data <- read_qmo_data(file.path(tso500r_example("dragen_run"), "Results"))
#' read_rna_expanded_metrics(qmo_data)
read_rna_expanded_metrics <- function(qmo_list) {
  rna_expanded_metrics <- map(qmo_list, get_rna_expanded_metrics) |>
    bind_rows()

  rna_expanded_metrics
}

#' Parse VCF files for a provided path and construct data frame.
#'
#' @param path path to VCF file in `*.vcf` or `*.vcf.gz` format
#'
#' @return {tibble} new data frame with all variants (fixed field and genotype information)
#'
#' @importFrom dplyr left_join
#' @importFrom vcfR read.vcfR vcfR2tidy
#' @importFrom tibble as_tibble
parse_vcf_to_df <- function(path) {
  vcf_tidy <- vcfR2tidy(read.vcfR(path, verbose = FALSE), verbose = FALSE)

  joined_vcf_df <- vcf_tidy$fix |>
    left_join(vcf_tidy$gt, by = c("ChromKey", "POS"))

  as_tibble(joined_vcf_df)
}

#' Process and filter small variant data-frame to requirements
#'
#' @description Processes small-variant data to comply with requirements for
#' further analysis. The function:
#'
#' \enumerate{
#'   \item filters for variants that:
#'     \itemize{
#'       \item have a consequence in a pre-defined list (see details)
#'       \item are present with depth > 0
#'     }
#'   \item extracts NP ID and protein information from the P Dot-notation column
#'   \item adds columns to faciliate addition of annotation data
#' }
#'
#' @details The following variant consequences are currently included:
#' \itemize{
#'  \item frameshift_variant
#'  \item inframe_deletion
#'  \item inframe_insertion
#'  \item missense_variant
#'  \item missense_variant:splice_region_variant
#'  \item splice_acceptor_variant
#'  \item splice_donor_variant
#'  \item splice_donor_variant:intron_variant
#'  \item start_lost
#'  \item stop_gained
#'  \item stop_gained:splice_region_variant
#'  \item stop_lost
#' }
#'
#' @param small_variant_df Data-frame of small variants
#'
#' @return processed and filtered data frame
#'
#' @export
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' processed <- process_and_filter_small_variant_data(small_variants)
#' table(processed$consequence_s)
process_and_filter_small_variant_data <- function(small_variant_df) {
  variant_consequences <- c(
    "3_prime_UTR_variant",
    "5_prime_UTR_variant",
    "downstream_gene_variant",
    "intron_variant",
    "splice_region_variant:intron_variant",
    "splice_region_variant:synonymous_variant",
    "synonymous_variant",
    "upstream_gene_variant"
  )

  updated_df <- small_variant_df |>
    filter_consequences(variant_consequences) |>
    filter_depth(depth_limit = 0) |>
    parse_p_dot_notation() |>
    update_annotation_join_columns()

  updated_df
}

#' Filters variant data for variant consequences. Removes
#' any variant with a consequence matching the list of submitted consequences
#' or an empty consequence field
#'
#' @param variant_df Data frame with variant data
#' @param consequences List of consequences to filter out
#' @param type_column Name of column with variant types (default: consequence_s)
#'
#' @return data frame with filtered consequences
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' coding <- filter_consequences(small_variants, c("intron_variant", "upstream_gene_variant"))
#' table(coding$consequence_s)
filter_consequences <- function(variant_df, consequences, type_column = "consequence_s") {
  filtered_df <- variant_df |>
    filter(!((.data[[type_column]] %in% consequences) | is.na(.data[[type_column]]) | .data[[type_column]] == ""))
  filtered_df
}

#' Filters for variant data for variant consequences. Keeps
#' any variant with a consequence matching the list of submitted consequences
#'
#' @param variant_df Data frame witgh variant data
#' @param consequences List of consequences to keep
#' @param type_column Name of column with variant types (default: consequence_s)
#'
#' @return data frame with consequences kept as specified
#'
#' @export
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' missense <- keep_consequences(small_variants, "missense_variant")
#' nrow(missense)
keep_consequences <- function(variant_df, consequences, type_column = "consequence_s") {
  filtered_df <- variant_df |>
    filter(.data[[type_column]] %in% consequences)
  filtered_df
}

#' Helper function to filter small variant data according
#' to specified depth
#'
#' @param small_variant_df data frame with small variants
#' @param depth_limit depth threshold
#'
#' @return data frame filtered by depth
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' nrow(filter_depth(small_variants, depth_limit = 500))
filter_depth <- function(small_variant_df, depth_limit = 0) {
  filtered_df <- filter(small_variant_df, .data$depth > depth_limit)
  filtered_df
}

#' Helper function to filter small variant data according
#' to the GermlineFilterDatabase filter
#'
#' @param small_variant_df data frame with small variants
#'
#' @return data frame filtered by germlineDB annotation
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' run_dir <- tso500r_example("dragen_run")
#' small_variants <- read_small_variants(read_cvo_data(run_dir)) |>
#'   add_tmb_variant_data(read_tmb_trace_data(run_dir))
#' nrow(filter_germline_db(small_variants))
filter_germline_db <- function(small_variant_df) {
  filtered_df <- filter(small_variant_df, !.data$GermlineFilterDatabase)
  filtered_df
}

#' Helper function to filter small variant data according
#' to the GermlineFilterProxi filter
#'
#' @param small_variant_df data frame with small variants
#'
#' @return data frame filtered by GermlineFilterProxi
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' run_dir <- tso500r_example("dragen_run")
#' small_variants <- read_small_variants(read_cvo_data(run_dir)) |>
#'   add_tmb_variant_data(read_tmb_trace_data(run_dir))
#' nrow(filter_germline_proxi(small_variants))
filter_germline_proxi <- function(small_variant_df) {
  filtered_df <- filter(small_variant_df, !.data$GermlineFilterProxi)
  filtered_df
}

#' Helper function to filter small variant data and keep
#' only variants with annotated COSMIC ID(s)
#'
#' @param small_variant_df data frame with small variants
#'
#' @return data frame filtered by COSMIC ID
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' variants <- data.frame(gene = c("GENEA", "GENEB"), CosmicIDs = c("COSM_FAKE01", NA))
#' filter_for_cosmic_id(variants)
filter_for_cosmic_id <- function(small_variant_df) {
  filtered_df <- filter(small_variant_df, !is.na(.data$CosmicIDs))
  filtered_df
}

#' Helper function to filter small variant data and keep
#' only variants that are included in TMB numerator
#'
#' @param small_variant_df data frame with small variants
#'
#' @return data frame filtered by TMB inclusion
#'
#' @export
#'
#' @importFrom dplyr filter
#' @importFrom rlang .data
#' @examples
#' run_dir <- tso500r_example("dragen_run")
#' small_variants <- read_small_variants(read_cvo_data(run_dir)) |>
#'   add_tmb_variant_data(read_tmb_trace_data(run_dir))
#' table(filter_for_included_in_tmb(small_variants)$sample_id)
filter_for_included_in_tmb <- function(small_variant_df) {
  filtered_df <- filter(small_variant_df, .data$IncludedInTMBNumerator)
  filtered_df
}

#' Parses P-Dot notation column, splitting it into distinct NP ID and
#' amino acid variant columns
#'
#' @param small_variant_df data frame with small variants
#'
#' @return parsed protein notation
#'
#' @export
#'
#' @importFrom tidyr extract
#' @examples
#' small_variants <- read_small_variants(read_cvo_data(tso500r_example("dragen_run")))
#' head(parse_p_dot_notation(small_variants)[c("p_dot_notation", "np_id", "protein")])
parse_p_dot_notation <- function(small_variant_df) {
  extract(
    data = small_variant_df,
    col = "p_dot_notation",
    into = c("np_id", "protein"),
    regex = "(NP_.+):.+\\((\\w{3}\\d+).+$",
    remove = FALSE
  )
}

#' Helper function to make small variant DF joinable to annotation data
#'
#' @param small_variant_df data frame with small variants
#'
#' @return data frame
#'
#' @importFrom dplyr mutate
#' @importFrom rlang .data
update_annotation_join_columns <- function(small_variant_df) {
  mutated_df <- small_variant_df |>
    mutate(
      protein = paste(.data$gene, .data$protein, sep = "_"),
      coord_id = paste(.data$chromosome, .data$genomic_position, sep = "_")
    )
  mutated_df
}

#' Adds GEL annotation data to small variant data
#'
#' @param small_variant_df data frame with small variants
#' @param annotation_data_list annotation data list
#'
#' @return data frame with annotation data
#'
#' @export
#'
#' @importFrom purrr reduce2
#' @examples
#' \dontrun{
#' # requires an annotation workbook with the expected seven sheets
#' annotations <- read_annotation_data("annotations.xlsx", sheet_names)
#' add_annotation_data(process_and_filter_small_variant_data(small_variants), annotations)
#' }
add_annotation_data <- function(small_variant_df, annotation_data_list) {
  key_order <- c("protein", "coord_id", "gene", "gene", "gene", "gene", "gene")
  to_join <- c(list(small_variant_df), annotation_data_list)
  joined_data <- reduce2(.x = to_join, .y = key_order, .f = left_join)
  joined_data
}

#' Adds information from TMB trace table to small variant data
#'
#' @param small_variant_df data frame with small variants
#' @param tmb_variant_df data frame with TMB trace information
#'
#' @return joined data frame
#'
#' @export
#'
#' @importFrom dplyr left_join
#' @examples
#' run_dir <- tso500r_example("dragen_run")
#' small_variants <- read_small_variants(read_cvo_data(run_dir))
#' with_tmb <- add_tmb_variant_data(small_variants, read_tmb_trace_data(run_dir))
#' table(with_tmb$IncludedInTMBNumerator)
add_tmb_variant_data <- function(small_variant_df, tmb_variant_df) {
  joined_data <- small_variant_df |>
    left_join(tmb_variant_df, by = c("sample_id", "chromosome" = "Chromosome", "genomic_position" = "Position", "reference_call" = "RefCall", "alternative_call" = "AltCall"))
  joined_data
}

#' Adds amplifications to small variant data,
#' variant type (consequence_s) column renamed to variant_type
#'
#' @param small_variant_df data frame with small variants
#' @param amplification_df data frame with amplifications
#'
#' @return joined data frame
#'
#' @export
#'
#' @importFrom dplyr mutate select rename bind_rows if_else
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' variants <- add_amplification_data(read_small_variants(cvo_data), read_gene_amplifications(cvo_data))
#' table(variants$variant_type %in% c("DUP", "DEL"))
add_amplification_data <- function(small_variant_df, amplification_df) {
  prepared_amplification_df <- amplification_df |>
    mutate(variant_type = if_else(.data$fold_change < 1.0, "DEL", "DUP")) |>
    select(-"fold_change")

  joined_data <- small_variant_df |>
    rename(variant_type = "consequence_s") |>
    bind_rows(prepared_amplification_df)
  joined_data
}

#' Helper function to extract TMB/MSI metrics from
#' list of combined.variant.output objects
#'
#' @param cvo_data CVO object
#' @param category category to extract, default: tmb
#'
#' @return data.frame
#'
#' @importFrom purrr map_dfr
extract_metrics <- function(cvo_data, category = "tmb") {
  df <- map_dfr(cvo_data, purrr::pluck, category)
  df
}

#' Extracts all TMB/MSI metrics from list of combined.variant.output
#' objects, returning a data frame of TMB/MSI per sample
#'
#' @param cvo_data CVO object
#'
#' @return data frame with TMB/MSI metrics
#'
#' @export
#'
#' @importFrom dplyr bind_cols mutate select
#' @importFrom purrr map_chr
#' @importFrom tidyr everything
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_metrics_df(cvo_data)
get_metrics_df <- function(cvo_data) {
  tmb_df <- extract_metrics(cvo_data, category = "tmb")
  msi_df <- extract_metrics(cvo_data, category = "msi")

  metrics_df <- bind_cols(tmb_df, msi_df) |>
    mutate(sample_id = map_chr(unname(cvo_data), cvo_sample_id)) |>
    select("sample_id", everything())
  metrics_df
}

#' Extracts all analysis details from list of combined.variant.output
#' objects, returning a data frame of analysis details per sample
#'
#' @param cvo_data CVO object
#'
#' @return data frame with analysis details
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom purrr map_chr
#' @importFrom tidyr everything
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_analysis_details_df(cvo_data)
get_analysis_details_df <- function(cvo_data) {
  analysis_details <- extract_metrics(cvo_data, category = "analysis_details")
  analysis_details_df <- analysis_details |>
    mutate(sample_id = map_chr(unname(cvo_data), cvo_sample_id)) |>
    select("sample_id", everything())
  analysis_details_df
}

#' Extracts all sequencing run details from list of combined.variant.output
#' objects, returning a data frame of sequencing run details per sample
#'
#' @param cvo_data CVO object
#'
#' @return data frame with sequencing run details
#'
#' @export
#'
#' @importFrom dplyr mutate select
#' @importFrom purrr map_chr
#' @importFrom tidyr everything
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_sequencing_run_details_df(cvo_data)
get_sequencing_run_details_df <- function(cvo_data) {
  sequencing_run_details <- extract_metrics(cvo_data, category = "sequencing_run_details")
  sequencing_run_details_df <- sequencing_run_details |>
    mutate(sample_id = map_chr(unname(cvo_data), cvo_sample_id)) |>
    select("sample_id", everything())
  sequencing_run_details_df
}

#' Helper function to extract summarized counts based on sample_id
#'
#' @param data_df data frame
#' @param column_name column name
#'
#' @return data.frame
#'
#' @importFrom dplyr group_by summarise select n
#' @importFrom tibble add_column
#' @importFrom rlang .data :=
get_summarised_statistics_df <- function(data_df, column_name) {
  if (!(nrow(data_df) == 0)) {
    summarized_data_df <- data_df |>
      group_by(.data$sample_id) |>
      summarise({{ column_name }} := n()) |>
      select("sample_id", {{ column_name }})
  } else {
    summarized_data_df <- data_df |>
      add_column(sample_id = "") |>
      add_column({{ column_name }} := "")
  }
  summarized_data_df
}

#' Extracts the counts of the different variant types from list of combined.variant.output
#' objects, returning a data frame of counts per sample
#'
#' @param cvo_data CVO object
#'
#' @return data frame with variant type statistics
#'
#' @export
#'
#' @importFrom dplyr mutate select full_join coalesce
#' @importFrom purrr map_chr
#' @importFrom tibble add_column
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' get_count_df(cvo_data)
get_count_df <- function(cvo_data) {
  # most of the following steps are taken to make sure that we get numbers for all samples and
  # variant types
  default_df <- extract_metrics(cvo_data, category = "sequencing_run_details") |>
    mutate(sample_id = map_chr(unname(cvo_data), cvo_sample_id)) |>
    select("sample_id") |>
    add_column(number_of_amplifications = NA) |>
    add_column(number_of_small_variants = NA) |>
    add_column(number_of_fusions = NA) |>
    add_column(number_of_splice_variants = NA)

  amps <- read_gene_amplifications(cvo_data) |>
    get_summarised_statistics_df("number_of_amplifications")
  small_variants <- read_small_variants(cvo_data) |>
    get_summarised_statistics_df("number_of_small_variants")
  fusions <- read_fusions(cvo_data) |>
    get_summarised_statistics_df("number_of_fusions")
  splice_variants <- read_splice_variants(cvo_data) |>
    get_summarised_statistics_df("number_of_splice_variants")

  counts_df <- default_df |>
    full_join(amps, by = "sample_id") |>
    mutate(number_of_amplifications = coalesce(.data$number_of_amplifications.x, .data$number_of_amplifications.y)) |>
    full_join(small_variants, by = "sample_id") |>
    mutate(number_of_small_variants = coalesce(.data$number_of_small_variants.x, .data$number_of_small_variants.y)) |>
    full_join(fusions, by = "sample_id") |>
    mutate(number_of_fusions = coalesce(.data$number_of_fusions.x, .data$number_of_fusions.y)) |>
    full_join(splice_variants, by = "sample_id") |>
    mutate(number_of_splice_variants = coalesce(.data$number_of_splice_variants.x, .data$number_of_splice_variants.y)) |>
    select("sample_id", "number_of_amplifications", "number_of_small_variants", "number_of_fusions", "number_of_splice_variants") |>
    mutate(
      number_of_amplifications = ifelse(is.na(.data$number_of_amplifications), 0, .data$number_of_amplifications),
      number_of_fusions = ifelse(is.na(.data$number_of_fusions), 0, .data$number_of_fusions),
      number_of_small_variants = ifelse(is.na(.data$number_of_small_variants), 0, .data$number_of_small_variants),
      number_of_splice_variants = ifelse(is.na(.data$number_of_splice_variants), 0, .data$number_of_splice_variants)
    )

  counts_df
}

#' Transforms data frame holding variant information to a matrix that can be used as OncoPrint input
#'
#' @description Variants without a gene (e.g. intergenic variants) are skipped.
#' By default, consequences are converted to variant classes with
#' [classify_variant_consequences()], frameshift and in-frame indels are combined
#' into `InDel`, and only the classes in `classes` are kept. Copy number values
#' (e.g. from [add_amplification_data()]) become `Amplification` and `Deletion`.
#' All classes of a gene in one sample are kept, separated by `;`.
#'
#' @param variant_data_frame Data frame holding variant information
#' @param id_column Column holding identifiers
#' @param gene_column Column holding genes
#' @param variant_type_column Column holding variant types
#' @param classify whether to convert consequences to variant classes (default: TRUE).
#' If FALSE, all values of `variant_type_column` are kept as they are, separated by `;`.
#' @param classes variant classes to keep (default: `Missense`, `InDel`,
#' `Amplification`, `Deletion`). If NULL, all classes of
#' [classify_variant_consequences()] are kept without combining indels.
#'
#' @return gene x sample matrix as needed for [plot_onco_print()]
#'
#' @export
#'
#' @importFrom tidyr pivot_wider
#' @importFrom dplyr all_of filter
#' @importFrom rlang .data
#' @examples
#' cvo_data <- read_cvo_data(tso500r_example("dragen_run"))
#' variants <- add_amplification_data(read_small_variants(cvo_data), read_gene_amplifications(cvo_data))
#' oncoprint_matrix <- prepare_dataframe_for_oncoprint(variants, variant_type_column = "variant_type")
#' oncoprint_matrix[1:4, ]
prepare_dataframe_for_oncoprint <- function(variant_data_frame, id_column = "sample_id", gene_column = "gene",
                                            variant_type_column = "consequence_s", classify = TRUE,
                                            classes = c("Missense", "InDel", "Amplification", "Deletion")) {
  variant_data_frame <- filter(variant_data_frame, !is.na(.data[[gene_column]]) & .data[[gene_column]] != "")
  if (classify) {
    variant_class <- classify_variant_consequences(variant_data_frame[[variant_type_column]])
    if (!is.null(classes)) {
      variant_class[variant_class %in% c("Frameshift", "In-frame indel")] <- "InDel"
      variant_class[!variant_class %in% classes] <- NA
    }
    variant_data_frame[[variant_type_column]] <- variant_class
    variant_data_frame <- filter(variant_data_frame, !is.na(.data[[variant_type_column]]))
    values_fn <- function(x) paste(c(intersect(cnv_classes, x), setdiff(unique(x), cnv_classes)), collapse = ";")
  } else {
    values_fn <- function(x) paste(x, collapse = ";")
  }

  oncoprint_df <- variant_data_frame |>
    pivot_wider(id_cols = all_of(id_column), names_from = all_of(gene_column), values_from = all_of(variant_type_column), values_fn = values_fn)

  oncoprint_matrix <- as.matrix(oncoprint_df)
  oncoprint_matrix[is.na(oncoprint_matrix)] <- ""
  rownames(oncoprint_matrix) <- oncoprint_matrix[, 1]
  oncoprint_matrix <- oncoprint_matrix[, -1, drop = FALSE]
  oncoprint_matrix <- t(as.matrix(oncoprint_matrix))

  oncoprint_matrix
}

#' Parses DRAGEN sample sheet and returns a dataframe
#'
#' @param samplesheet path to Illumina sample sheet
#'
#' @return names list of data frames (header, settings, data) holding sample sheet content
#'
#' @export
#'
#' @importFrom readr read_file read_csv
#' @importFrom stringr str_split
#' @importFrom purrr discard
#' @importFrom tidyr pivot_wider
#' @importFrom rlang .data
#' @examples
#' samplesheet <- parse_illumina_samplesheet(file.path(tso500r_example("dragen_run"), "SampleSheet.csv"))
#' samplesheet$data
parse_illumina_samplesheet <- function(samplesheet) {
  # illumina sample sheet sections
  HEADER_STRING <- "[Header]"
  CHEMISTRY_STRING <- "Chemistry"
  SETTINGS_STRING <- "[Settings]"
  OVERRIDE_CYCLES_STRING <- "OverrideCycles"
  DATA_STRING <- "[Data]"

  # Read text file into string
  samplesheet_file <- readr::read_file(samplesheet)
  split_samplesheet_string <- stringr::str_split(string = samplesheet_file, pattern = "\r?\n") |>
    unlist()

  # parse header part of provided sample sheet
  start_header <- pmatch(HEADER_STRING, split_samplesheet_string) + 1
  end_header <- which(grepl(CHEMISTRY_STRING, split_samplesheet_string))
  header <- read_csv(I(split_samplesheet_string[start_header:end_header]), col_names = FALSE) |>
    discard(~ all(is.na(.))) |>
    pivot_wider(names_from = "X1", values_from = "X2")

  # parse settings part of provided sample sheet
  start_settings <- pmatch(SETTINGS_STRING, split_samplesheet_string) + 1
  end_settings <- which(grepl(OVERRIDE_CYCLES_STRING, split_samplesheet_string))
  settings <- read_csv(I(split_samplesheet_string[start_settings:end_settings]), col_names = FALSE) |>
    discard(~ all(is.na(.))) |>
    pivot_wider(names_from = "X1", values_from = "X2")

  # prase data part of provided sample sheet
  start_data <- pmatch(DATA_STRING, split_samplesheet_string) + 1
  data <- read_csv(I(split_samplesheet_string[start_data:length(split_samplesheet_string)]))

  list(header = header, settings = settings, data = data)
}
