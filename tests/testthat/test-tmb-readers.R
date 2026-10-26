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
