# Synthetic TSO500 output files, shaped after what the parsers expect.

# writeBin avoids CRLF translation on Windows; `eol` lets sample sheets use CRLF on purpose.
write_lines_raw <- function(lines, path, eol = "\n") {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeBin(charToRaw(paste0(paste(lines, collapse = eol), eol)), path)
    path
}

local_tempdir <- function(env = parent.frame()) {
    root <- tempfile("tso500r-")
    dir.create(root)
    withr::defer(unlink(root, recursive = TRUE), envir = env)
    root
}

dragen_cvo_tables <- c("Gene Amplifications", "Splice Variants", "Fusions", "Exon Level CNVs", "Small Variants")
local_app_cvo_tables <- c("Gene Amplifications", "Splice Variants", "Fusions", "Small Variants")
ctdna_cvo_tables <- c("Copy Number Variants", "DNA Fusions", "Small Variants")

cvo_table_section <- function(name) {
    body <- switch(name,
        "Gene Amplifications" = ,
        "Copy Number Variants" = c("Gene\tFold Change\t", "MYC\t2.5\t"),
        "Small Variants" = c(
            paste(
                "Gene", "Chromosome", "Genomic Position", "Reference Call", "Alternative Call",
                "Allele Frequency", "Depth", "P-Dot Notation", "C-Dot Notation", "Consequence(s)",
                "Affected Exon(s)",
                sep = "\t"
            ),
            "TP53\tchr17\t7674220\tC\tT\t0.25\t500\tNP_000537.3:p.(Arg248Gln)\tNM_000546.6:c.743G>A\tmissense_variant\t7/11",
            "KRAS\tchr12\t25245350\tC\tA\t0.1\t300\tNP_004976.2:p.(Gly12Val)\tNM_004985.5:c.35G>T\tmissense_variant\t2/5"
        ),
        c("Gene\tDetails\t", "NA\t\t")
    )
    c(paste0("[", name, "]\t\t"), body, "\t\t")
}

write_cvo <- function(path, pair_id, tables = dragen_cvo_tables, dna_sample_id = paste0(pair_id, "-DNA")) {
    lines <- c(
        "[Analysis Details]\t\t",
        if (!is.null(pair_id)) paste0("Pair ID\t", pair_id, "\t"),
        paste0("DNA Sample ID\t", dna_sample_id, "\t"),
        "RNA Sample ID\tNA\t",
        "\t\t",
        "[Sequencing Run Details]\t\t",
        "DNA Sequencing Run Name\tRUN1\t",
        "\t\t",
        "[TMB]\t\t",
        "Total TMB\t5.5\t",
        "Coding Region Size in Megabases\t1.3\t",
        "Number of Passing Eligible Variants\t7\t",
        "\t\t",
        "[MSI]\t\t",
        "Usable MSI Sites\t120\t",
        "Total MSI Sites Unstable\t3\t",
        "Percent Unstable MSI Sites\t2.5\t",
        "\t\t",
        unlist(lapply(tables, cvo_table_section))
    )
    write_lines_raw(lines, path)
}

qmo_metric_section <- function(name, rows) {
    c(
        paste0("[", name, "]\t\t\t\t"),
        "Metric (UOM)\tLSL Guideline\tUSL Guideline\tS1\tS2",
        rows,
        "\t\t\t\t"
    )
}

qmo_empty_section <- function(name) {
    c(paste0("[", name, "]\t\t\t"), "Metric (UOM)\tLSL Guideline\tUSL Guideline", "NA\t\t", "\t\t\t")
}

write_qmo <- function(path) {
    lines <- c(
        "[Header]\t\t",
        "Output Date\t2024-01-01\t",
        "Workflow Version\t2.5.2\t",
        "\t\t",
        "[Run QC Metrics]\t\t\t",
        "Metric (UOM)\tLSL Guideline\tUSL Guideline\tValue",
        "PCT_PF_READS (%)\t80\tNA\t95.5",
        "\t\t\t",
        "[Analysis Status]\t\t\t",
        "\tS1\tS2",
        "COMPLETED_ALL_STEPS\tTRUE\tTRUE",
        "FAILED_STEPS\tNA\tNA",
        "\t\t\t",
        qmo_metric_section("DNA Library QC Metrics", c(
            "MEDIAN_INSERT_SIZE (bp)\t70\tNA\t110\t120",
            "MEDIAN_EXON_COVERAGE (Count)\t150\tNA\t100\t900"
        )),
        qmo_metric_section("DNA Library QC Metrics for Small Variant Calling and TMB", "PCT_EXON_50X (%)\t90\tNA\t95.1\t96.2"),
        qmo_metric_section("DNA Library QC Metrics for MSI", "USABLE_MSI_SITES (Count)\t40\tNA\t110\t115"),
        qmo_metric_section("DNA Library QC Metrics for CNV", "MEDIAN_BIN_COUNT_CNV_TARGET (Count)\t1\tNA\t5.2\t6.1"),
        qmo_empty_section("RNA Library QC Metrics"),
        qmo_metric_section("DNA Expanded Metrics", "TOTAL_PF_READS (Count)\tNA\tNA\t1000000\t1200000"),
        qmo_empty_section("RNA Expanded Metrics"),
        "[Notes]\t\t",
        "Metric Info\tSynthetic test data\t"
    )
    write_lines_raw(lines, path)
}

write_cnv_vcf <- function(path, sample_id) {
    lines <- c(
        "##fileformat=VCFv4.2",
        "##contig=<ID=chr8,length=145138636>",
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=SM,Number=1,Type=Float,Description=\"Fold change\">",
        paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", sample_id, sep = "\t"),
        "chr8\t127735434\tDRAGEN:GAIN:chr8:127735434-127742951\tN\t<DUP>\t.\tPASS\tEND=127742951\tGT:SM\t./1:2.5"
    )
    write_lines_raw(lines, path)
}

write_samplesheet <- function(path, eol = "\r\n") {
    lines <- c(
        "[Header],,,,,,,,",
        "IEMFileVersion,4,,,,,,,",
        "InvestigatorName,tester,,,,,,,",
        "Chemistry,Default,,,,,,,",
        ",,,,,,,,",
        "[Reads],,,,,,,,",
        "101,,,,,,,,",
        ",,,,,,,,",
        "[Settings],,,,,,,,",
        "AdapterBehavior,trim,,,,,,,",
        "OverrideCycles,U7N1Y93,,,,,,,",
        ",,,,,,,,",
        "[Data],,,,,,,,",
        "Sample_ID,Sample_Name,Sample_Plate,Sample_Well,Index_ID,index,index2,Sample_Type,Pat_ID",
        "S1,S1,,,UDP0001,ATGTTGTTGG,TCATAGATTG,DNA,P1",
        "S2,S2,,,UDP0002,GCACCACCAA,ATCAGTACCA,DNA,P2"
    )
    write_lines_raw(lines, path, eol = eol)
}
