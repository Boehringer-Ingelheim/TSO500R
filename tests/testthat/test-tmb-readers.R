trace_paths <- c("runA/s1_TMB_Trace.tsv", "runB/s2_TMB_Trace.tsv")
trace_content <- c("Chromosome\tPosition", "chr1\t100")

test_that("read_tmb_trace_data recurses by default", {
    root <- local_file_tree(trace_paths, trace_content)

    tmb_data <- read_tmb_trace_data(root)
    expect_setequal(tmb_data$sample_id, c("s1", "s2"))
})

test_that("read_tmb_trace_data honours recursive = FALSE", {
    root <- local_file_tree(trace_paths, trace_content)

    expect_warning(tmb_data <- read_tmb_trace_data(root, recursive = FALSE), "No TMB trace files")
    expect_equal(nrow(tmb_data), 0)
})

test_that("read_tmb_trace_data honours pattern", {
    root <- local_file_tree(trace_paths, trace_content)

    tmb_data <- read_tmb_trace_data(root, pattern = "^runA/")
    expect_equal(unique(tmb_data$sample_id), "s1")
})

test_that("read_tmb_details_data_csv does not recurse by default", {
    root <- local_file_tree("runA/s1.tmb.metrics.csv")

    expect_warning(read_tmb_details_data_csv(root), "No TMB metrics CSV files")
})

test_that("tmb reads a single TMB trace file", {
    root <- local_file_tree("s1_TMB_Trace.tsv", trace_content)

    tmb_obj <- tmb(file.path(root, "s1_TMB_Trace.tsv"))
    expect_s3_class(tmb_obj, "tmb.variant.output")
    expect_equal(tmb_obj$Chromosome, "chr1")
    expect_s3_class(get_tmb_data(tmb_obj), "data.frame")
    expect_equal(get_tmb_data(tmb_obj)$Position, 100)
})

test_that("read_tmb_details_data parses tmb.json files", {
    root <- local_file_tree(
        c("S1.tmb.json", "S2.tmb.json"),
        '{"TmbPerMb": 5.5, "Settings": {"MinVaf": 0.05, "MinDepth": 50}}'
    )

    tmb_details <- read_tmb_details_data(root)
    expect_equal(tmb_details$sample_id, c("S1", "S2"))
    expect_equal(tmb_details$TmbPerMb, c(5.5, 5.5))
    expect_equal(tmb_details$MinVaf, c(0.05, 0.05))
    expect_equal(nrow(read_tmb_details_data(root, pattern = "^S2")), 1)
})

test_that("read_tmb_details_data_csv parses tmb.metrics.csv files", {
    root <- local_file_tree(
        "S1.tmb.metrics.csv",
        c("TMB SUMMARY,,Eligible variants,10", "TMB SUMMARY,,TMB,5.5")
    )

    tmb_metrics <- read_tmb_details_data_csv(root)
    expect_equal(tmb_metrics$sample_id, "S1")
    expect_equal(tmb_metrics$TMB, 5.5)
    expect_equal(tmb_metrics[["Eligible variants"]], 10)
})

test_that("read_tmb_trace_data tolerates header-only trace files (#41)", {
    root <- local_tempdir()
    writeLines(c("Chromosome\tPosition", "1\t123"), file.path(root, "sample1.tmb.trace.tsv"))
    writeLines("Chromosome\tPosition", file.path(root, "sample2.tmb.trace.tsv"))

    expect_no_error(tmb_data <- read_tmb_trace_data(root))
    expect_equal(tmb_data$sample_id, "sample1")
    expect_equal(tmb_data$Position, 123)
})

test_that("read_tmb_trace_data combines columns that are empty in single files", {
    root <- local_tempdir()
    writeLines(c("Chromosome\tPosition\tVAF", "chr1\t100\tNA"), file.path(root, "s1.tmb.trace.tsv"))
    writeLines(c("Chromosome\tPosition\tVAF", "chr2\t200\t0.4"), file.path(root, "s2.tmb.trace.tsv"))

    tmb_data <- read_tmb_trace_data(root)
    expect_equal(tmb_data$VAF, c(NA, 0.4))
    expect_type(tmb_data$Position, "double")
})
