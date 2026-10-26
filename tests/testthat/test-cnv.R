test_that("cnv parses a CopyNumberVariants VCF", {
    root <- local_tempdir()
    cnv_obj <- cnv(write_cnv_vcf(file.path(root, "S1_CopyNumberVariants.vcf"), "S1"))

    expect_s3_class(cnv_obj, "combined.cnv.output")
    expect_equal(names(cnv_obj)[1], "sample_id")
    expect_equal(cnv_obj$sample_id, "S1")
    expect_equal(cnv_obj$POS, 127735434)
    expect_equal(cnv_obj$ALT, "<DUP>")
})

test_that("read_cnv_data and summarize_cnv_data honour recursive and pattern", {
    root <- local_tempdir()
    write_cnv_vcf(file.path(root, "runA", "S1_CopyNumberVariants.vcf"), "S1")
    write_cnv_vcf(file.path(root, "runB", "S2_CopyNumberVariants.vcf"), "S2")

    expect_named(read_cnv_data(root), c("S1_CopyNumberVariants", "S2_CopyNumberVariants"))
    expect_named(read_cnv_data(root, pattern = "^runA/"), "S1_CopyNumberVariants")
    expect_length(read_cnv_data(root, recursive = FALSE), 0)

    summary <- summarize_cnv_data(root)
    expect_equal(summary$sample_id, c("S1", "S2"))
    expect_equal(summarize_cnv_data(root, pattern = "^runB/")$sample_id, "S2")
})
