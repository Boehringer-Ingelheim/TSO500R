test_that("write_multiqc_data writes tab-separated files into a new folder", {
    root <- local_tempdir()
    out_dir <- file.path(root, "multiqc")
    df <- data.frame(sample_id = c("S1", "S2"), total_tmb = c(5.5, 7))

    paths <- write_multiqc_data(df, df, df, df, out_dir)

    expect_equal(basename(paths), c(
        "analysis_details.txt", "sequencing_run_details.txt", "variant_stats.txt", "tmb_msi_statistics.txt"
    ))
    expect_true(all(file.exists(paths)))
    expect_equal(readLines(paths[4]), c("sample_id\ttotal_tmb", "S1\t5.5", "S2\t7"))
})
