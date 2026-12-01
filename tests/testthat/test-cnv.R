test_that("cnv parses a CopyNumberVariants VCF", {
    root <- local_tempdir()
    cnv_obj <- cnv(write_cnv_vcf(file.path(root, "S1_CopyNumberVariants.vcf"), "S1"))

    expect_s3_class(cnv_obj, "combined.cnv.output")
    expect_s3_class(cnv_obj, "data.frame")
    expect_equal(names(cnv_obj)[1], "sample_id")
    expect_equal(cnv_obj$sample_id, "S1")
    expect_equal(cnv_obj$POS, 5000000)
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

test_that("sample_id is derived from DRAGEN-style *.cnv.vcf file names", {
    root <- local_tempdir()
    write_cnv_vcf(file.path(root, "S1.cnv.vcf"), "S1")
    write_cnv_vcf(file.path(root, "S2_CopyNumberVariants.vcf"), "S2")

    expect_equal(cnv(file.path(root, "S1.cnv.vcf"))$sample_id, "S1")
    expect_equal(summarize_cnv_data(root)$sample_id, c("S1", "S2"))
    expect_named(read_cnv_data(root), c("S1.cnv", "S2_CopyNumberVariants"))
})

test_that("local_app is deprecated for CNV readers", {
    root <- local_tempdir()
    path <- write_cnv_vcf(file.path(root, "S1_CopyNumberVariants.vcf"), "S1")

    expect_warning(cnv(path, local_app = TRUE), "deprecated")
    expect_warning(read_cnv_data(root, local_app = TRUE), "deprecated")
    expect_silent(read_cnv_data(root))
})
