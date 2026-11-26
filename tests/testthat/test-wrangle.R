# all genes, positions and accessions are made up
small_variants_fixture <- function() {
    data.frame(
        sample_id = "S1",
        gene = c("GENEA", "GENEB", "GENEC", "GENED"),
        chromosome = c("chr1", "chr2", "chr3", "chr4"),
        genomic_position = c(1000100, 2000200, 3000300, 4000400),
        reference_call = c("C", "G", "G", "A"),
        alternative_call = c("T", "A", "A", "G"),
        depth = c(500, 0, 200, 100),
        consequence_s = c("missense_variant", "missense_variant", "synonymous_variant", ""),
        p_dot_notation = c("NP_FAKE01.1:p.(Ala10Gly)", "NP_FAKE02.1:p.(Leu20Pro)", NA, NA),
        GermlineFilterDatabase = c(FALSE, TRUE, FALSE, FALSE),
        GermlineFilterProxi = c(FALSE, FALSE, TRUE, FALSE),
        CosmicIDs = c("COSV1", NA, "COSV3", NA),
        IncludedInTMBNumerator = c(TRUE, FALSE, TRUE, FALSE)
    )
}

test_that("consequence filters remove or keep the given consequences", {
    sv <- small_variants_fixture()

    expect_equal(filter_consequences(sv, "synonymous_variant")$gene, c("GENEA", "GENEB"))
    expect_equal(keep_consequences(sv, "synonymous_variant")$gene, "GENEC")
    expect_equal(
        filter_consequences(sv, character(0), type_column = "gene")$gene,
        c("GENEA", "GENEB", "GENEC", "GENED")
    )
})

test_that("depth, germline, COSMIC and TMB filters", {
    sv <- small_variants_fixture()

    expect_equal(filter_depth(sv)$gene, c("GENEA", "GENEC", "GENED"))
    expect_equal(filter_depth(sv, depth_limit = 300)$gene, "GENEA")
    expect_equal(filter_germline_db(sv)$gene, c("GENEA", "GENEC", "GENED"))
    expect_equal(filter_germline_proxi(sv)$gene, c("GENEA", "GENEB", "GENED"))
    expect_equal(filter_for_cosmic_id(sv)$gene, c("GENEA", "GENEC"))
    expect_equal(filter_for_included_in_tmb(sv)$gene, c("GENEA", "GENEC"))
})

test_that("parse_p_dot_notation splits NP ID and protein change", {
    parsed <- parse_p_dot_notation(small_variants_fixture())

    expect_equal(parsed$np_id, c("NP_FAKE01.1", "NP_FAKE02.1", NA, NA))
    expect_equal(parsed$protein, c("Ala10", "Leu20", NA, NA))
    expect_true("p_dot_notation" %in% names(parsed))
})

test_that("process_and_filter_small_variant_data builds annotation join keys", {
    processed <- process_and_filter_small_variant_data(small_variants_fixture())

    expect_equal(processed$gene, "GENEA")
    expect_equal(processed$protein, "GENEA_Ala10")
    expect_equal(processed$coord_id, "chr1_1000100")
})

test_that("add_amplification_data labels amplifications as DEL or DUP", {
    sv <- small_variants_fixture()[1, c("sample_id", "gene", "consequence_s")]
    amps <- data.frame(sample_id = "S1", gene = c("GENEF", "GENEE"), fold_change = c(0.5, 3))

    joined <- add_amplification_data(sv, amps)
    expect_equal(joined$gene, c("GENEA", "GENEF", "GENEE"))
    expect_equal(joined$variant_type, c("missense_variant", "DEL", "DUP"))
    expect_false("fold_change" %in% names(joined))
    expect_false("consequence_s" %in% names(joined))
})

test_that("add_tmb_variant_data joins TMB trace information", {
    sv <- small_variants_fixture()
    tmb_trace <- data.frame(
        sample_id = "S1", Chromosome = "chr1", Position = 1000100,
        RefCall = "C", AltCall = "T", Germline = FALSE
    )

    joined <- add_tmb_variant_data(sv, tmb_trace)
    expect_equal(nrow(joined), nrow(sv))
    expect_equal(joined$Germline, c(FALSE, NA, NA, NA))
})

test_that("prepare_dataframe_for_oncoprint creates a gene x sample matrix", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S1", "S2"),
        gene = c("GENEA", "GENEA", "GENEB", "GENEB"),
        consequence_s = c("missense_variant", "stop_gained", "missense_variant", "missense_variant")
    )

    m <- prepare_dataframe_for_oncoprint(variants, classify = FALSE)
    expect_equal(dim(m), c(2, 2))
    expect_equal(rownames(m), c("GENEA", "GENEB"))
    expect_equal(colnames(m), c("S1", "S2"))
    expect_equal(m["GENEA", "S1"], "missense_variant;stop_gained")
    expect_equal(m["GENEA", "S2"], "")
    expect_equal(m["GENEB", "S2"], "missense_variant")
})

test_that("prepare_dataframe_for_oncoprint keeps missense, indels and copy number changes by default", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S1", "S1", "S2", "S2", "S2", "S2"),
        gene = c("GENEA", "GENEA", "GENEB", "GENEB", "GENEB", "GENEE", "GENEE", "GENEE"),
        consequence_s = c(
            "missense_variant", "stop_gained", "missense_variant", "missense_variant:splice_region_variant",
            "intron_variant", "DUP", "frameshift_variant", "inframe_deletion"
        )
    )

    m <- prepare_dataframe_for_oncoprint(variants)
    expect_equal(m["GENEA", "S1"], "Missense")
    expect_equal(m["GENEB", "S1"], "Missense")
    expect_equal(m["GENEB", "S2"], "")
    expect_equal(m["GENEE", "S2"], "Amplification;InDel")

    m <- prepare_dataframe_for_oncoprint(variants, classes = c("Missense", "Nonsense"))
    expect_equal(m["GENEA", "S1"], "Missense;Nonsense")
    expect_false("GENEE" %in% rownames(m))
})

test_that("prepare_dataframe_for_oncoprint keeps all classes with classes = NULL", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S1", "S1", "S2", "S2", "S2"),
        gene = c("GENEA", "GENEA", "GENEB", "GENEB", "GENEB", "GENEE", "GENEE"),
        consequence_s = c(
            "missense_variant", "stop_gained", "missense_variant", "missense_variant:splice_region_variant",
            "intron_variant", "DUP", "frameshift_variant"
        )
    )

    m <- prepare_dataframe_for_oncoprint(variants, classes = NULL)
    expect_equal(m["GENEA", "S1"], "Missense;Nonsense")
    expect_equal(m["GENEB", "S1"], "Missense")
    expect_equal(m["GENEB", "S2"], "Non-coding")
    expect_equal(m["GENEE", "S2"], "Amplification;Frameshift")
    expect_equal(m["GENEE", "S1"], "")
})

test_that("classify_variant_consequences uses the most severe consequence", {
    expect_equal(
        classify_variant_consequences(c(
            "missense_variant", "stop_gained:frameshift_variant", "splice_region_variant:intron_variant",
            "missense_variant:splice_region_variant", "inframe_deletion", "splice_acceptor_variant",
            "synonymous_variant", "3_prime_UTR_variant", "some_new_term", "", NA, "DUP", "DEL"
        )),
        c(
            "Missense", "Nonsense", "Splice region", "Missense", "In-frame indel", "Splice site",
            "Synonymous", "Non-coding", "Other", NA, NA, "Amplification", "Deletion"
        )
    )
})

test_that("variant_class_colors covers all variant classes", {
    classes <- unique(c(unname(consequence_classes), cnv_classes, "InDel"))
    expect_true(all(classes %in% names(variant_class_colors())))
})

test_that("prepare_dataframe_for_oncoprint skips variants without gene", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S2", "S2"),
        gene = c("GENEA", "", NA, "GENEB"),
        consequence_s = c("missense_variant", "", "", "missense_variant")
    )

    m <- prepare_dataframe_for_oncoprint(variants)
    expect_equal(rownames(m), c("GENEA", "GENEB"))
    expect_equal(colnames(m), c("S1", "S2"))
})

test_that("prepare_dataframe_for_oncoprint keeps a gene x sample matrix for one gene or sample", {
    one_gene <- prepare_dataframe_for_oncoprint(
        data.frame(sample_id = c("S1", "S2"), gene = "GENEA", consequence_s = "missense_variant")
    )
    expect_equal(dimnames(one_gene), list("GENEA", c("S1", "S2")))

    one_sample <- prepare_dataframe_for_oncoprint(
        data.frame(sample_id = "S1", gene = c("GENEA", "GENEB"), consequence_s = "missense_variant")
    )
    expect_equal(dimnames(one_sample), list(c("GENEA", "GENEB"), "S1"))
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
