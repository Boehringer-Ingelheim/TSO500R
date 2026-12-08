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

test_that("qualitymetrics stops if local_app or ctdna do not match the file", {
    root <- local_tempdir()
    qmo_file <- write_qmo(file.path(root, "MetricsOutput.tsv"))

    expect_error(
        qualitymetrics(qmo_file, local_app = TRUE),
        "'RNA Library QC Metrics' parsed as 'dna_expanded_metrics'"
    )
    expect_error(qualitymetrics(qmo_file, ctdna = TRUE), "'DNA Expanded Metrics' parsed as 'notes'")
})

test_that("qualitymetrics accepts 'Run Metrics' as run qc metrics section title", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv"), run_title = "Run Metrics"))
    expect_equal(get_run_qc_metrics(qmo_obj)$value, 95.5)
})

test_that("QMO tables convert TRUE/FALSE and numbers, but keep T/F as text", {
    status <- handle_empty_qmo_table_values("\tS1\tS2\nCOMPLETED_ALL_STEPS\tTRUE\tFALSE")
    expect_named(status, c("x", "S1", "S2"))
    expect_equal(status$S1, TRUE)

    metrics <- handle_empty_qmo_table_values("Metric (UOM)\tLSL Guideline\tUSL Guideline\tS-1\t2_B\nA (Count)\t1\tNA\t1.5\tT")
    expect_named(metrics, c("metric_uom", "lsl_guideline", "usl_guideline", "S-1", "2_B"))
    expect_equal(metrics$metric_uom, "A (Count)")
    expect_equal(metrics[["S-1"]], 1.5)
    expect_equal(metrics[["2_B"]], "T")
})

test_that("run qc metrics and analysis status are extracted", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    run_qc <- get_run_qc_metrics(qmo_obj)
    expect_named(run_qc, c("metric_uom", "lsl_guideline", "usl_guideline", "value"))
    expect_equal(run_qc$value, 95.5)

    status <- get_analysis_status(qmo_obj)
    expect_equal(status$sample_id, c("S1", "S2"))
    expect_equal(status$COMPLETED_ALL_STEPS, c("TRUE", "TRUE"))
})

test_that("dna qc metrics are pivoted to one row per sample and guideline", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    dna_qc <- get_dna_qc_metrics(qmo_obj)
    expect_equal(dna_qc$sample_id, c("lsl_guideline", "usl_guideline", "S1", "S2"))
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

test_that("plot_qc_overview shows metrics with limits from all sections plus extra metrics", {
    root <- local_tempdir()
    qmo_obj <- qualitymetrics(write_qmo(file.path(root, "MetricsOutput.tsv")))

    expect_warning(p <- plot_qc_overview(qmo_obj), NA)
    expect_setequal(unique(as.character(p$data$metric)), c(
        "PCT_PF_READS (%)", "MEDIAN_INSERT_SIZE (bp)", "MEDIAN_EXON_COVERAGE (Count)", "PCT_EXON_50X (%)",
        "USABLE_MSI_SITES (Count)", "MEDIAN_BIN_COUNT_CNV_TARGET (Count)", "TOTAL_PF_READS (Count)"
    ))
    run_rows <- p$data[p$data$metric == "PCT_PF_READS (%)", ]
    expect_equal(as.character(run_rows$section), c("Run", "Run"))
    expect_equal(as.character(run_rows$sample_id), c("S1", "S2"))
    expect_equal(as.character(p$data$section[p$data$metric == "TOTAL_PF_READS (Count)"][1]), "DNA expanded")
    coverage <- p$data[p$data$metric == "MEDIAN_EXON_COVERAGE (Count)", ]
    expect_equal(as.character(coverage$status), c("Outside limits", "Within limits"))
    expect_length(unique(ggplot2::layer_data(p, 2)$PANEL), 7)
    expect_equal(p$facet$params$ncol, 4)
    expect_false(p$facet$params$free$y)
    expect_true(p$layers[[2]]$show.legend)
    x_labels <- p$scales$get_scales("x")$labels
    expect_equal(x_labels(c(4e7, 6e7)), c("40M", "60M"))
    expect_equal(x_labels(c(0.02, 0.05)), c("0.02", "0.05"))
    expect_equal(
        wrap_metric_name(c("PCT_EXON_50X (%)", "MEDIAN_EXON_COVERAGE (Count)")),
        c("PCT_EXON_50X (%)", "MEDIAN_EXON_\nCOVERAGE (Count)")
    )
})

test_that("plot_qc_trend orders runs by output date and draws control limits", {
    root <- local_tempdir()
    qmo_data <- list(
        late = qualitymetrics(write_qmo(file.path(root, "a", "MetricsOutput.tsv"))),
        early = qualitymetrics(write_qmo(file.path(root, "b", "MetricsOutput.tsv")))
    )
    qmo_data$early$header$output_date <- "2023-12-01"

    expect_warning(p <- plot_qc_trend(qmo_data, "MEDIAN_INSERT_SIZE"), NA)
    expect_equal(levels(p$data$run), c("early", "late"))
    expect_equal(nrow(p$data), 4)
    references <- ggplot2::layer_data(p, 1)
    expect_equal(sort(unique(references$linetype)), sort(c("dashed", "solid", "dotted")))
    expect_true(70 %in% references$yintercept)

    expect_error(plot_qc_trend(qmo_data, "NOT_A_METRIC"), "None of the selected")
    expect_error(plot_qc_trend(qmo_data, "MEDIAN_INSERT_SIZE", analyte = "RNA"), "no numeric RNA QC metrics")
})

test_that("plot_qc_overview selects metrics and combines runs", {
    root <- local_tempdir()
    qmo_data <- list(
        runA = qualitymetrics(write_qmo(file.path(root, "a", "MetricsOutput.tsv"))),
        runB = qualitymetrics(write_qmo(file.path(root, "b", "MetricsOutput.tsv")))
    )

    p <- plot_qc_overview(qmo_data, metrics = "MEDIAN_INSERT_SIZE")
    expect_equal(unique(as.character(p$data$metric)), "MEDIAN_INSERT_SIZE (bp)")
    expect_setequal(as.character(p$data$sample_id), c("runA: S1", "runA: S2", "runB: S1", "runB: S2"))

    p <- plot_qc_overview(qmo_data[["runA"]], extra_metrics = character(0))
    expect_false("TOTAL_PF_READS (Count)" %in% p$data$metric)

    expect_error(plot_qc_overview(list()), "combined.quality.metrics.output")
    expect_error(plot_qc_overview(qmo_data, analyte = "RNA"), "no numeric RNA QC metrics")
    expect_error(plot_qc_overview(qmo_data, metrics = "NOT_A_METRIC"), "None of the selected")
})

test_that("qualitymetrics parses files with Windows line endings", {
    root <- local_tempdir()
    lf_file <- write_qmo(file.path(root, "lf.tsv"))
    crlf_file <- write_lines_raw(readLines(lf_file), file.path(root, "crlf.tsv"), eol = "\r\n")

    expect_equal(unclass(qualitymetrics(crlf_file)), unclass(qualitymetrics(lf_file)))
})
