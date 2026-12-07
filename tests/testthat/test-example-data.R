example_run <- function() tso500r_example("dragen_run")

test_that("tso500r_example lists and locates the example data", {
    expect_setequal(tso500r_example(), c("ctdna_run", "dragen_run", "qc_runs"))
    expect_true(dir.exists(example_run()))
    expect_error(tso500r_example("does_not_exist"))
})

test_that("the example run can be read with all readers", {
    run_dir <- example_run()
    sample_ids <- sprintf("SAMPLE%02d", 1:6)

    cvo_data <- read_cvo_data(run_dir)
    expect_named(cvo_data, sample_ids)

    small_variants <- read_small_variants(cvo_data)
    expect_gt(nrow(small_variants), 100)
    expect_type(small_variants$reference_call, "character")
    expect_true(any(small_variants$gene == ""))
    expect_gt(nrow(read_gene_amplifications(cvo_data)), 0)
    expect_gt(nrow(read_fusions(cvo_data)), 0)
    expect_gt(nrow(read_splice_variants(cvo_data)), 0)

    metrics <- get_metrics_df(cvo_data)
    expect_true(any(metrics$total_tmb >= 10) && any(metrics$total_tmb < 10))
    expect_true(any(metrics$percent_unstable_msi_sites >= 20))

    qmo_data <- read_qmo_data(file.path(run_dir, "Results"))
    expect_length(qmo_data, 1)
    expect_equal(nrow(get_dna_qc_metrics(qmo_data[[1]])), 8)
    expect_true(all(sample_ids %in% get_dna_qc_metrics(qmo_data[[1]])$sample_id))
    expect_equal(nrow(get_rna_qc_metrics(qmo_data[[1]])), 8)
    expect_equal(nrow(get_run_qc_metrics(qmo_data[[1]])), 3)

    tmb_trace <- read_tmb_trace_data(run_dir)
    expect_setequal(unique(tmb_trace$sample_id), sample_ids)
    expect_type(tmb_trace$IncludedInTMBNumerator, "logical")

    cnv_data <- summarize_cnv_data(run_dir)
    expect_setequal(unique(cnv_data$sample_id), sample_ids)

    samplesheet <- parse_illumina_samplesheet(file.path(run_dir, "SampleSheet.csv"))
    expect_equal(nrow(samplesheet$data), 12)
})

test_that("the ctDNA example run is read with ctdna = TRUE and tracks variants over time", {
    ctdna_dir <- tso500r_example("ctdna_run")
    sample_ids <- sprintf("CTDNA%02d", 1:4)

    cvo_data <- read_cvo_data(ctdna_dir, ctdna = TRUE)
    expect_named(cvo_data, sample_ids)
    expect_equal(nrow(read_gene_amplifications(cvo_data)), 1)
    expect_true("sum_jsd" %in% names(get_metrics_df(cvo_data)))

    qmo_data <- read_qmo_data(file.path(ctdna_dir, "Results"), ctdna = TRUE)
    expect_setequal(setdiff(get_dna_qc_metrics(qmo_data[[1]])$sample_id, c("lsl_guideline", "usl_guideline")), sample_ids)
    expect_error(read_qmo_data(file.path(ctdna_dir, "Results")), "local_app")

    samplesheet <- parse_illumina_samplesheet(file.path(ctdna_dir, "SampleSheet.csv"))
    sample_info <- data.frame(
        sample_id = samplesheet$data$Sample_ID,
        patient = samplesheet$data$Pat_ID,
        timepoint = samplesheet$data$Timepoint
    )
    p <- plot_vaf_tracking(read_small_variants(cvo_data), sample_info)
    expect_equal(nrow(p$data), 20)
    expect_equal(sum(p$data$status == "Not detected"), 3)
})

test_that("the QC runs show a trend over twelve runs in date order", {
    qmo_data <- read_qmo_data(tso500r_example("qc_runs"), recursive = TRUE)
    expect_length(qmo_data, 12)

    p <- plot_qc_trend(qmo_data, c("MEDIAN_INSERT_SIZE", "MEDIAN_EXON_COVERAGE"))
    expect_equal(levels(p$data$run), sprintf("RUN%02d", 1:12))
    expect_setequal(unique(p$data$metric), c("MEDIAN_INSERT_SIZE (bp)", "MEDIAN_EXON_COVERAGE (Count)"))
    low_coverage <- p$data[p$data$metric == "MEDIAN_EXON_COVERAGE (Count)" & p$data$status == "Outside limits", ]
    expect_true(all(low_coverage$run == "RUN07"))
})

test_that("the example run works with the processing and plotting functions", {
    run_dir <- example_run()
    cvo_data <- read_cvo_data(run_dir)
    small_variants <- read_small_variants(cvo_data)
    amplifications <- read_gene_amplifications(cvo_data)
    metrics <- get_metrics_df(cvo_data)

    expect_gt(nrow(process_and_filter_small_variant_data(small_variants)), 0)

    with_tmb <- add_tmb_variant_data(small_variants, read_tmb_trace_data(run_dir))
    expect_equal(nrow(with_tmb), nrow(small_variants))
    expect_false(anyNA(with_tmb$IncludedInTMBNumerator))

    expect_s3_class(plot_af_per_sample(small_variants), "ggplot")
    expect_s3_class(plot_af_vs_depth(small_variants), "ggplot")
    expect_s3_class(plot_variant_classes(small_variants), "ggplot")
    spectrum <- plot_substitution_spectrum(small_variants, vaf_breaks = c(0, 0.05, 1))
    low_vaf_sample04 <- spectrum$data[spectrum$data$sample_id == "SAMPLE04" & spectrum$data$vaf_range == "VAF 0-5%", ]
    expect_true(all(low_vaf_sample04$substitution == "C>T"))
    expect_s3_class(plot_tmb_msi(metrics), "ggplot")
    expect_s3_class(plot_tmb_vs_msi(metrics), "ggplot")
    tmb_plot <- plot_tmb_variants(read_tmb_trace_data(run_dir))
    counted <- tapply(tmb_plot$data$status == "Counted for TMB", as.character(tmb_plot$data$sample), sum)
    expect_equal(
        as.vector(counted),
        as.numeric(metrics$number_of_passing_eligible_variants[order(metrics$sample_id)])
    )
    expect_s3_class(plot_cnv_fold_change(amplifications), "ggplot")

    qmo_data <- read_qmo_data(file.path(run_dir, "Results"))
    qc_plot <- plot_qc_overview(qmo_data)
    expect_s3_class(qc_plot, "ggplot")
    expect_false(qc_plot$facet$params$free$y)
    expect_setequal(as.character(qc_plot$data$sample_id), sprintf("SAMPLE%02d", 1:6))
    expect_false(any(grepl("RNA", qc_plot$data$section)))

    rna_plot <- plot_qc_overview(qmo_data, analyte = "RNA")
    expect_setequal(as.character(rna_plot$data$sample_id), sprintf("SAMPLE%02d_RNA", 1:6))
    expect_setequal(as.character(unique(rna_plot$data$section)), c("Run", "RNA library", "RNA expanded"))
    expect_s3_class(make_qc_table(get_dna_qc_metrics(qmo_data[[1]])), "gt_tbl")

    oncoprint_matrix <- add_amplification_data(small_variants, amplifications) |>
        prepare_dataframe_for_oncoprint(variant_type_column = "variant_type")
    expect_s4_class(plot_onco_print(oncoprint_matrix, tmb = metrics), "Heatmap")
})
