# Sequence Ontology consequence terms ordered by severity (Ensembl VEP), mapped to variant classes.
consequence_classes <- c(
    transcript_ablation = "Other",
    splice_acceptor_variant = "Splice site",
    splice_donor_variant = "Splice site",
    stop_gained = "Nonsense",
    frameshift_variant = "Frameshift",
    stop_lost = "Stop lost",
    start_lost = "Start lost",
    transcript_amplification = "Other",
    feature_elongation = "Other",
    feature_truncation = "Other",
    inframe_insertion = "In-frame indel",
    inframe_deletion = "In-frame indel",
    missense_variant = "Missense",
    protein_altering_variant = "Missense",
    splice_donor_5th_base_variant = "Splice region",
    splice_region_variant = "Splice region",
    splice_donor_region_variant = "Splice region",
    splice_polypyrimidine_tract_variant = "Splice region",
    incomplete_terminal_codon_variant = "Other",
    start_retained_variant = "Synonymous",
    stop_retained_variant = "Synonymous",
    synonymous_variant = "Synonymous",
    coding_sequence_variant = "Other",
    mature_miRNA_variant = "Non-coding",
    `5_prime_UTR_variant` = "Non-coding",
    `3_prime_UTR_variant` = "Non-coding",
    non_coding_transcript_exon_variant = "Non-coding",
    intron_variant = "Non-coding",
    NMD_transcript_variant = "Non-coding",
    non_coding_transcript_variant = "Non-coding",
    coding_transcript_variant = "Other",
    upstream_gene_variant = "Non-coding",
    downstream_gene_variant = "Non-coding",
    TFBS_ablation = "Non-coding",
    TFBS_amplification = "Non-coding",
    TF_binding_site_variant = "Non-coding",
    regulatory_region_ablation = "Non-coding",
    regulatory_region_amplification = "Non-coding",
    regulatory_region_variant = "Non-coding",
    intergenic_variant = "Non-coding"
)

cnv_classes <- c("Amplification", "Deletion")

#' Classify variant consequences into variant classes
#'
#' @description Maps Sequence Ontology consequence terms (e.g. `missense_variant`)
#' to variant classes used for plotting (e.g. `Missense`). For combined consequences
#' such as `missense_variant:splice_region_variant`, the most severe term (Ensembl VEP
#' order) determines the class. Copy number values `DUP`/`GAIN`/`AMP` and
#' `DEL`/`LOSS` (e.g. from [add_amplification_data()]) are classified as
#' `Amplification` and `Deletion`.
#'
#' @param consequences character vector of consequences
#'
#' @return character vector of variant classes; `NA` for missing or empty consequences,
#' `Other` for unknown terms
#'
#' @export
#' @examples
#' classify_variant_consequences(c(
#'     "missense_variant", "frameshift_variant", "splice_region_variant:intron_variant", "DUP", NA
#' ))
classify_variant_consequences <- function(consequences) {
    vapply(as.character(consequences), function(x) {
        if (is.na(x) || x == "") {
            return(NA_character_)
        }
        if (toupper(x) %in% c("DUP", "GAIN", "AMP", "AMPLIFICATION")) {
            return("Amplification")
        }
        if (toupper(x) %in% c("DEL", "LOSS", "DELETION")) {
            return("Deletion")
        }
        terms <- strsplit(x, "\\s*[:&,;|]\\s*")[[1]]
        severity <- match(terms, names(consequence_classes))
        if (all(is.na(severity))) {
            return("Other")
        }
        consequence_classes[[min(severity, na.rm = TRUE)]]
    }, character(1), USE.NAMES = FALSE)
}

#' Colors for variant classes
#'
#' @description Fixed colors for the variant classes returned by
#' [classify_variant_consequences()] and for `InDel` (frameshift and in-frame
#' indels combined, see [prepare_dataframe_for_oncoprint()]), used as defaults in
#' [plot_onco_print()]. The order defines the legend order.
#'
#' @return named character vector of colors
#'
#' @export
#' @examples
#' variant_class_colors()
variant_class_colors <- function() {
    c(
        "Missense" = "#33A02C",
        "Nonsense" = "#E31A1C",
        "Frameshift" = "#1F78B4",
        "Splice site" = "#FF7F00",
        "In-frame indel" = "#6A3D9A",
        "InDel" = "#993404",
        "Start lost" = "#B15928",
        "Stop lost" = "#FB9A99",
        "Splice region" = "#FDBF6F",
        "Synonymous" = "#B2DF8A",
        "Non-coding" = "#BDBDBD",
        "Other" = "#737373",
        "Amplification" = "#D6604D",
        "Deletion" = "#4393C3"
    )
}
