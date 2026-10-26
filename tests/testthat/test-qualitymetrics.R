test_that("qualitymetrics parses a DRAGEN MetricsOutput file", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    expect_s3_class(qmo_obj, "combined.quality.metrics.output")
    expect_named(qmo_obj, c(
        "header", "notes",
        "run_qc_metrics", "analysis_status", "dna_qc_metrics", "dna_qc_metrics_snvtmb",
        "dna_qc_metrics_msi", "dna_qc_metrics_cnv", "rna_qc_metrics", "dna_expanded_metrics",
        "rna_expanded_metrics"
    ))
    expect_equal(qmo_obj$header$output_date, "2024-01-01")
    expect_equal(qmo_obj$header$workflow_version, "2.5.2")
    expect_equal(qmo_obj$notes$metric_info, "Synthetic test data")
})

test_that("run qc metrics and analysis status are extracted", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    run_qc <- get_run_qc_metrics(qmo_obj)
    expect_named(run_qc, c("metric_uom", "lsl_guideline", "usl_guideline", "value"))
    expect_equal(run_qc$value, 95.5)

    status <- get_analysis_status(qmo_obj)
    expect_equal(status$sample_id, c("s1", "s2"))
    expect_equal(status$COMPLETED_ALL_STEPS, c("TRUE", "TRUE"))
})

test_that("dna qc metrics are pivoted to one row per sample and guideline", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    dna_qc <- get_dna_qc_metrics(qmo_obj)
    expect_equal(dna_qc$sample_id, c("lsl_guideline", "usl_guideline", "s1", "s2"))
    expect_equal(dna_qc[["MEDIAN_INSERT_SIZE (bp)"]], c(70, NA, 110, 120))

    expect_equal(nrow(get_dna_qc_metrics_snvtmb(qmo_obj)), 4)
    expect_equal(nrow(get_dna_qc_metrics_msi(qmo_obj)), 4)
    expect_equal(nrow(get_dna_qc_metrics_cnv(qmo_obj)), 4)
    expect_equal(nrow(get_dna_expanded_metrics(qmo_obj)), 4)
})

test_that("empty sections result in empty data frames", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    expect_true(is.na(qmo_obj$rna_qc_metrics))
    expect_equal(nrow(get_rna_qc_metrics(qmo_obj)), 0)
    expect_equal(nrow(get_rna_expanded_metrics(qmo_obj)), 0)
})

test_that("read_qmo_data and list helpers combine runs", {
    root <- local_tempdir()
    write_qmo(file.path(root, "runA", "MetricsOutput.tsv"))
    write_qmo(file.path(root, "runB", "MetricsOutput.tsv"))

    expect_length(read_qmo_data(root), 0)

    qmo_data <- read_qmo_data(root, recursive = TRUE)
    expect_named(qmo_data, c("runA/MetricsOutput", "runB/MetricsOutput"))

    expect_equal(nrow(read_run_qc_metrics(qmo_data)), 2)
    expect_equal(nrow(read_analysis_status(qmo_data)), 4)
    expect_equal(nrow(read_dna_qc_metrics(qmo_data)), 8)
    expect_equal(nrow(read_dna_qc_metrics_snvtmb(qmo_data)), 8)
    expect_equal(nrow(read_dna_qc_metrics_msi(qmo_data)), 8)
    expect_equal(nrow(read_dna_qc_metrics_cnv(qmo_data)), 8)
    expect_equal(nrow(read_dna_expanded_metrics(qmo_data)), 8)
    expect_equal(nrow(read_rna_qc_metrics(qmo_data)), 0)
    expect_equal(nrow(read_rna_expanded_metrics(qmo_data)), 0)
})

test_that("make_qc_table builds a gt table from dna qc metrics", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    expect_s3_class(make_qc_table(get_dna_qc_metrics(qmo_obj)), "gt_tbl")
})
