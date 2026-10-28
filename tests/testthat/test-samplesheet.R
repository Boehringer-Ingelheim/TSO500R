test_that("parse_illumina_samplesheet reads header, settings and data sections", {
    root <- local_tempdir()
    parsed <- parse_illumina_samplesheet(write_samplesheet(file.path(root, "SampleSheet.csv")))

    expect_named(parsed, c("header", "settings", "data"))
    expect_equal(parsed$header$InvestigatorName, "tester")
    expect_equal(parsed$header$Chemistry, "Default")
    expect_equal(parsed$settings$AdapterBehavior, "trim")
    expect_equal(parsed$settings$OverrideCycles, "U7N1Y93")
    expect_equal(parsed$data$Sample_ID, c("S1", "S2"))
    expect_equal(parsed$data$Pat_ID, c("P1", "P2"))
})

test_that("parse_illumina_samplesheet handles LF line endings", {
    root <- local_tempdir()
    crlf <- parse_illumina_samplesheet(write_samplesheet(file.path(root, "crlf.csv")))
    lf <- parse_illumina_samplesheet(write_samplesheet(file.path(root, "lf.csv"), eol = "\n"))

    expect_equal(lf$header, crlf$header)
    expect_equal(lf$settings, crlf$settings)
    expect_equal(names(lf$data), names(crlf$data))
    expect_equal(lf$data$Sample_ID, crlf$data$Sample_ID)
})

test_that("generate_dragen_samplesheet writes all DRAGEN sections", {
    root <- local_tempdir()
    samplesheet <- write_samplesheet(file.path(root, "SampleSheet.csv"))
    outfile <- file.path(root, "dragen.csv")

    generate_dragen_samplesheet(
        samplesheet,
        run_name = "TestRun",
        adapter_read1 = "CTGTCTCTTATACACATCT",
        adapter_read2 = "CTGTCTCTTATACACATCT",
        outfile = outfile
    )
    out <- readLines(outfile)

    expect_true(all(c(
        "[Header],,,,,,,", "RunName,TestRun,,,,,,", "[Reads],,,,,,,",
        "[BCLConvert_Settings],,,,,,,", "[BCLConvert_Data],,,,,,,", "[TSO500S_Data],,,,,,,"
    ) %in% out))
    expect_true("AdapterRead1,CTGTCTCTTATACACATCT,,,,,," %in% out)
    expect_true(any(startsWith(out, "S1_UDP0001,ATGTTGTTGG,TCATAGATTG")))
    expect_true(any(startsWith(out, "Sample_ID,Index_ID,Sample_Plate,Sample_Well,Sample_Type,Pat_ID,Pair_ID")))
    expect_true(any(startsWith(out, "S2_UDP0002,UDP0002,")))
})
