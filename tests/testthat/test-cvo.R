test_that("cvo parses a DRAGEN CombinedVariantOutput file", {
    root <- local_tempdir()
    cvo_obj <- cvo(write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "S1"))

    expect_s3_class(cvo_obj, "combined.variant.output")
    expect_named(cvo_obj, c(
        "analysis_details", "sequencing_run_details", "tmb", "msi",
        "gene_amplifications", "splice_variants", "fusions", "exon_level_cnvs", "small_variants"
    ))
    expect_equal(cvo_obj$analysis_details$pair_id, "S1")
    expect_equal(cvo_obj$analysis_details$dna_sample_id, "S1-DNA")
    expect_true(is.na(cvo_obj$analysis_details$rna_sample_id))
    expect_equal(cvo_obj$sequencing_run_details$dna_sequencing_run_name, "RUN1")
    expect_named(cvo_obj$tmb, c("total_tmb", "coding_region_size_in_megabases", "number_of_passing_eligible_variants"))
    expect_named(cvo_obj$msi, c("usable_msi_sites", "total_msi_sites_unstable", "percent_unstable_msi_sites"))
    expect_identical(cvo_obj$tmb$total_tmb, 5.5)
    expect_identical(cvo_obj$tmb$number_of_passing_eligible_variants, 7)
    expect_identical(cvo_obj$msi$percent_unstable_msi_sites, 2.5)
})

test_that("cvo tables are parsed with clean column names", {
    root <- local_tempdir()
    cvo_obj <- cvo(write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "S1"))

    expect_equal(cvo_obj$gene_amplifications$gene, "GENEE")
    expect_equal(cvo_obj$gene_amplifications$fold_change, 2.5)
    expect_equal(nrow(cvo_obj$fusions), 0)
    expect_named(cvo_obj$fusions, c("gene", "details"))
    expect_equal(cvo_obj$small_variants$gene, c("GENEA", "GENEB"))
    expect_true(all(c(
        "genomic_position", "reference_call", "alternative_call", "allele_frequency",
        "depth", "p_dot_notation", "consequence_s"
    ) %in% names(cvo_obj$small_variants)))
})

test_that("cvo handles local app and ctDNA table layouts", {
    root <- local_tempdir()

    local_obj <- cvo(write_cvo(file.path(root, "local.tsv"), "S1", local_app_cvo_tables), local_app = TRUE)
    expect_named(local_obj, c(
        "analysis_details", "sequencing_run_details", "tmb", "msi",
        "gene_amplifications", "splice_variants", "fusions", "small_variants"
    ))

    ctdna_obj <- cvo(write_cvo(file.path(root, "ctdna.tsv"), "S1", ctdna_cvo_tables), ctdna = TRUE)
    expect_named(ctdna_obj, c(
        "analysis_details", "sequencing_run_details", "tmb", "msi",
        "copy_number_variants", "dna_fusions", "small_variants"
    ))
    expect_equal(get_gene_amplifications(ctdna_obj)$gene, "GENEE")
    expect_equal(nrow(get_fusions(ctdna_obj)), 0)
})

test_that("cvo stops if local_app or ctdna do not match the file", {
    root <- local_tempdir()
    dragen_file <- write_cvo(file.path(root, "dragen.tsv"), "S1")
    local_file <- write_cvo(file.path(root, "local.tsv"), "S1", local_app_cvo_tables)
    ctdna_file <- write_cvo(file.path(root, "ctdna.tsv"), "S1", ctdna_cvo_tables)

    expect_error(cvo(dragen_file, local_app = TRUE), "'Exon Level CNVs' parsed as 'small_variants'")
    expect_error(cvo(dragen_file, ctdna = TRUE), "dragen\\.tsv.*local_app.*ctdna")
    expect_error(cvo(local_file), "'Small Variants' parsed as 'exon_level_cnvs'")
    expect_error(cvo(ctdna_file), "'DNA Fusions' parsed as 'splice_variants'")
})

test_that("cvo getters add sample_id as first column", {
    root <- local_tempdir()
    cvo_obj <- cvo(write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "S1"))

    small_variants <- get_small_variants(cvo_obj)
    expect_equal(names(small_variants)[1], "sample_id")
    expect_equal(unique(small_variants$sample_id), "S1")
    expect_equal(get_gene_amplifications(cvo_obj)$sample_id, "S1")
    expect_equal(nrow(get_fusions(cvo_obj)), 0)
    expect_equal(nrow(get_splice_variants(cvo_obj)), 0)
})

test_that("read_cvo_data names objects by pair ID, or DNA sample ID for ctDNA", {
    root <- local_tempdir()
    write_cvo(file.path(root, "runA", "S1_CombinedVariantOutput.tsv"), "S1")
    write_cvo(file.path(root, "runB", "S2_CombinedVariantOutput.tsv"), "S2")

    expect_named(read_cvo_data(root), c("S1", "S2"))
    expect_named(read_cvo_data(root, pattern = "^runB/"), "S2")

    ctdna_root <- local_tempdir()
    write_cvo(file.path(ctdna_root, "S1_CombinedVariantOutput.tsv"), "S1", ctdna_cvo_tables)
    expect_named(read_cvo_data(ctdna_root, ctdna = TRUE), "S1-DNA")
})

test_that("read_cvo_data falls back to DNA sample ID if pair ID is missing", {
    root <- local_tempdir()
    write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "S1")
    write_cvo(file.path(root, "S2_CombinedVariantOutput.tsv"), NULL, dna_sample_id = "S2-DNA")

    expect_named(read_cvo_data(root), c("S1", "S2-DNA"))
})

test_that("getters use the same sample_id as read_cvo_data", {
    root <- local_tempdir()
    write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "NA", dna_sample_id = "S1-DNA")
    cvo_data <- read_cvo_data(root)

    expect_named(cvo_data, "S1-DNA")
    expect_equal(unique(read_small_variants(cvo_data)$sample_id), "S1-DNA")
    expect_equal(get_metrics_df(cvo_data)$sample_id, "S1-DNA")
    expect_equal(get_analysis_details_df(cvo_data)$sample_id, "S1-DNA")
    expect_equal(get_count_df(cvo_data)$sample_id, "S1-DNA")

    ctdna_root <- local_tempdir()
    write_cvo(file.path(ctdna_root, "S2_CombinedVariantOutput.tsv"), "S2", ctdna_cvo_tables)
    ctdna_data <- read_cvo_data(ctdna_root, ctdna = TRUE)
    expect_equal(unique(read_small_variants(ctdna_data)$sample_id), "S2-DNA")
    expect_equal(get_gene_amplifications(ctdna_data[[1]])$sample_id, "S2-DNA")
})

test_that("CVO tables keep T/F calls as text and tolerate quotes", {
    tbl <- handle_empty_cvo_table_values(
        "Gene\tReference Call\tAlternative Call\tNote\nGENEA\tT\tF\t5' end\nGENEB\tT\tTRUE\t#1"
    )

    expect_equal(tbl$reference_call, c("T", "T"))
    expect_equal(tbl$alternative_call, c("F", "TRUE"))
    expect_equal(tbl$note, c("5' end", "#1"))
    expect_equal(nrow(tbl), 2)
})

test_that("summary helpers combine data across samples", {
    root <- local_tempdir()
    write_cvo(file.path(root, "S1_CombinedVariantOutput.tsv"), "S1")
    write_cvo(file.path(root, "S2_CombinedVariantOutput.tsv"), "S2")
    cvo_data <- read_cvo_data(root)

    small_variants <- read_small_variants(cvo_data)
    expect_equal(nrow(small_variants), 4)
    expect_setequal(small_variants$sample_id, c("S1", "S2"))
    expect_equal(nrow(read_gene_amplifications(cvo_data)), 2)
    expect_equal(nrow(read_fusions(cvo_data)), 0)
    expect_equal(nrow(read_splice_variants(cvo_data)), 0)

    metrics <- get_metrics_df(cvo_data)
    expect_equal(metrics$sample_id, c("S1", "S2"))
    expect_true(all(c("total_tmb", "percent_unstable_msi_sites") %in% names(metrics)))
    expect_type(metrics$total_tmb, "double")

    expect_equal(get_analysis_details_df(cvo_data)$dna_sample_id, c("S1-DNA", "S2-DNA"))
    expect_equal(get_sequencing_run_details_df(cvo_data)$dna_sequencing_run_name, c("RUN1", "RUN1"))

    counts <- get_count_df(cvo_data)
    expect_equal(counts$sample_id, c("S1", "S2"))
    expect_identical(counts$number_of_amplifications, c(1L, 1L))
    expect_identical(counts$number_of_small_variants, c(2L, 2L))
    expect_identical(counts$number_of_fusions, c(0L, 0L))
    expect_identical(counts$number_of_splice_variants, c(0L, 0L))
})

test_that("cvo parses files with Windows line endings", {
    root <- local_tempdir()
    lf_file <- write_cvo(file.path(root, "lf.tsv"), "S1")
    crlf_file <- write_lines_raw(readLines(lf_file), file.path(root, "crlf.tsv"), eol = "\r\n")

    expect_equal(unclass(cvo(crlf_file)), unclass(cvo(lf_file)))
})
