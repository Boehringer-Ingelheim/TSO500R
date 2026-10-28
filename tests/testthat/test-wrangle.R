small_variants_fixture <- function() {
    data.frame(
        sample_id = "S1",
        gene = c("TP53", "KRAS", "EGFR", "BRCA2"),
        chromosome = c("chr17", "chr12", "chr7", "chr13"),
        genomic_position = c(7674220, 25245350, 55191822, 32340300),
        reference_call = c("C", "C", "G", "A"),
        alternative_call = c("T", "A", "A", "G"),
        depth = c(500, 0, 200, 100),
        consequence_s = c("missense_variant", "missense_variant", "synonymous_variant", ""),
        p_dot_notation = c("NP_000537.3:p.(Arg248Gln)", "NP_004976.2:p.(Gly12Val)", NA, NA),
        GermlineFilterDatabase = c(FALSE, TRUE, FALSE, FALSE),
        GermlineFilterProxi = c(FALSE, FALSE, TRUE, FALSE),
        CosmicIDs = c("COSV1", NA, "COSV3", NA),
        IncludedInTMBNumerator = c(TRUE, FALSE, TRUE, FALSE)
    )
}

test_that("consequence filters remove or keep the given consequences", {
    sv <- small_variants_fixture()

    expect_equal(filter_consequences(sv, "synonymous_variant")$gene, c("TP53", "KRAS"))
    expect_equal(keep_consequences(sv, "synonymous_variant")$gene, "EGFR")
    expect_equal(
        filter_consequences(sv, character(0), type_column = "gene")$gene,
        c("TP53", "KRAS", "EGFR", "BRCA2")
    )
})

test_that("depth, germline, COSMIC and TMB filters", {
    sv <- small_variants_fixture()

    expect_equal(filter_depth(sv)$gene, c("TP53", "EGFR", "BRCA2"))
    expect_equal(filter_depth(sv, depth_limit = 300)$gene, "TP53")
    expect_equal(filter_germline_db(sv)$gene, c("TP53", "EGFR", "BRCA2"))
    expect_equal(filter_germline_proxi(sv)$gene, c("TP53", "KRAS", "BRCA2"))
    expect_equal(filter_for_cosmic_id(sv)$gene, c("TP53", "EGFR"))
    expect_equal(filter_for_included_in_tmb(sv)$gene, c("TP53", "EGFR"))
})

test_that("parse_p_dot_notation splits NP ID and protein change", {
    parsed <- parse_p_dot_notation(small_variants_fixture())

    expect_equal(parsed$np_id, c("NP_000537.3", "NP_004976.2", NA, NA))
    expect_equal(parsed$protein, c("Arg248", "Gly12", NA, NA))
    expect_true("p_dot_notation" %in% names(parsed))
})

test_that("process_and_filter_small_variant_data builds annotation join keys", {
    processed <- process_and_filter_small_variant_data(small_variants_fixture())

    expect_equal(processed$gene, "TP53")
    expect_equal(processed$protein, "TP53_Arg248")
    expect_equal(processed$coord_id, "chr17_7674220")
})

test_that("add_amplification_data labels amplifications as DEL or DUP", {
    sv <- small_variants_fixture()[1, c("sample_id", "gene", "consequence_s")]
    amps <- data.frame(sample_id = "S1", gene = c("CDKN2A", "MYC"), fold_change = c(0.5, 3))

    joined <- add_amplification_data(sv, amps)
    expect_equal(joined$gene, c("TP53", "CDKN2A", "MYC"))
    expect_equal(joined$variant_type, c("missense_variant", "DEL", "DUP"))
    expect_false("fold_change" %in% names(joined))
    expect_false("consequence_s" %in% names(joined))
})

test_that("add_tmb_variant_data joins TMB trace information", {
    sv <- small_variants_fixture()
    tmb_trace <- data.frame(
        sample_id = "S1", Chromosome = "chr17", Position = 7674220,
        RefCall = "C", AltCall = "T", Germline = FALSE
    )

    joined <- add_tmb_variant_data(sv, tmb_trace)
    expect_equal(nrow(joined), nrow(sv))
    expect_equal(joined$Germline, c(FALSE, NA, NA, NA))
})

test_that("prepare_dataframe_for_oncoprint creates a gene x sample matrix", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S1", "S2"),
        gene = c("TP53", "TP53", "KRAS", "KRAS"),
        consequence_s = c("missense_variant", "stop_gained", "missense_variant", "missense_variant")
    )

    m <- prepare_dataframe_for_oncoprint(variants)
    expect_equal(dim(m), c(2, 2))
    expect_equal(rownames(m), c("TP53", "KRAS"))
    expect_equal(colnames(m), c("S1", "S2"))
    expect_equal(m["TP53", "S1"], "missense_variant;stop_gained")
    expect_equal(m["TP53", "S2"], "")
    expect_equal(m["KRAS", "S2"], "missense_variant")
})

test_that("prepare_dataframe_for_oncoprint skips variants without gene", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S2", "S2"),
        gene = c("TP53", "", NA, "KRAS"),
        consequence_s = c("missense_variant", "", "", "missense_variant")
    )

    m <- prepare_dataframe_for_oncoprint(variants)
    expect_equal(rownames(m), c("TP53", "KRAS"))
    expect_equal(colnames(m), c("S1", "S2"))
})

test_that("prepare_dataframe_for_oncoprint keeps a gene x sample matrix for one gene or sample", {
    one_gene <- prepare_dataframe_for_oncoprint(
        data.frame(sample_id = c("S1", "S2"), gene = "TP53", consequence_s = "missense_variant")
    )
    expect_equal(dimnames(one_gene), list("TP53", c("S1", "S2")))

    one_sample <- prepare_dataframe_for_oncoprint(
        data.frame(sample_id = "S1", gene = c("TP53", "KRAS"), consequence_s = "missense_variant")
    )
    expect_equal(dimnames(one_sample), list(c("TP53", "KRAS"), "S1"))
})

test_that("get_summarised_statistics_df counts rows per sample", {
    df <- data.frame(sample_id = c("S1", "S1", "S2"))

    counts <- get_summarised_statistics_df(df, "n_variants")
    expect_named(counts, c("sample_id", "n_variants"))
    expect_equal(counts$n_variants, c(2, 1))
})

test_that("extract_metrics binds one category across samples", {
    cvo_data <- list(
        S1 = structure(list(tmb = list(total_tmb = "1.5")), class = "combined.variant.output"),
        S2 = structure(list(tmb = list(total_tmb = "7.0")), class = "combined.variant.output")
    )

    expect_equal(extract_metrics(cvo_data, "tmb")$total_tmb, c("1.5", "7.0"))
})
