plot_variants <- function() {
    data.frame(
        sample_id = rep(c("S1", "S2"), each = 10),
        allele_frequency = rep(seq(0.05, 0.95, length.out = 10), 2),
        depth = rep(c(0, 50, 100, 500, 1000), 4),
        consequence_s = rep(c("missense_variant", "stop_gained"), 10)
    )
}

oncoprint_matrix <- function(classify = FALSE) {
    prepare_dataframe_for_oncoprint(data.frame(
        sample_id = c("S1", "S1", "S2", "S2", "S3"),
        gene = c("GENEA", "GENEB", "GENEA", "GENEC", "GENEA"),
        consequence_s = c("missense_variant", "stop_gained", "missense_variant", "missense_variant", "stop_gained")
    ), classify = classify)
}

oncoprint_args <- function() {
    list(
        column_title = "Test",
        alter_list = list(
            background = function(x, y, w, h) grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = "#EEEEEE", col = NA)),
            missense_variant = function(x, y, w, h) grid::grid.rect(x, y, w * 0.9, h * 0.9, gp = grid::gpar(fill = "blue", col = NA)),
            stop_gained = function(x, y, w, h) grid::grid.rect(x, y, w * 0.9, h * 0.4, gp = grid::gpar(fill = "red", col = NA))
        ),
        variant_colors = c(missense_variant = "blue", stop_gained = "red"),
        heatmap_legend = list(title = "Alterations")
    )
}

test_that("AF plots are created and built without warnings", {
    sv <- plot_variants()

    plots <- list(
        function(x) plot_af_per_sample(x),
        function(x) plot_af_per_sample(x, facet_by_class = TRUE),
        function(x) plot_af_vs_depth(x),
        plot_variant_classes
    )
    for (plot_fun in plots) {
        expect_warning(p <- plot_fun(sv), NA)
        expect_s3_class(p, "ggplot")
        expect_warning(ggplot2::ggplot_build(p), NA)
    }
})

test_that("plot_af_per_sample keeps allele frequencies, is reproducible and colors by variant class", {
    sv <- plot_variants()
    p <- plot_af_per_sample(sv)
    points <- ggplot2::layer_data(p, 2)

    expect_equal(sort(points$y), sort(sv$allele_frequency))
    expect_equal(ggplot2::layer_data(p, 2)$x, points$x)
    expect_setequal(unique(points$colour), unname(variant_class_colors()[c("Missense", "Nonsense")]))
    expect_equal(ggplot2::layer_data(p, 1)$yintercept, c(0.5, 1))
})

test_that("plot_af_per_sample can show one panel per variant class", {
    p <- plot_af_per_sample(plot_variants(), facet_by_class = TRUE)

    expect_length(unique(ggplot2::layer_data(p, 2)$PANEL), 2)
    expect_equal(p$theme$legend.position, "none")
})

test_that("plot_af_vs_depth shows variants with depth per sample on a log scale", {
    sv <- plot_variants()

    expect_warning(p <- plot_af_vs_depth(sv, depth_threshold = 100), NA)
    expect_warning(points <- ggplot2::layer_data(p, 2), NA)
    expect_equal(nrow(points), sum(sv$depth > 0))
    expect_equal(sort(10^points$x), sort(sv$depth[sv$depth > 0]))
    expect_length(unique(points$PANEL), 2)
    expect_equal(unique(ggplot2::layer_data(p, 3)$xintercept), log10(100))
    expect_error(plot_af_vs_depth(sv[, c("sample_id", "allele_frequency", "consequence_s")]), "depth")
})

test_that("plot_tmb_msi highlights samples at or above cutoffs", {
    metrics <- data.frame(
        sample_id = c("S1", "S2"),
        total_tmb = c(5, 15),
        percent_unstable_msi_sites = c("25", "2")
    )

    expect_warning(p <- plot_tmb_msi(metrics), NA)
    expect_warning(points <- ggplot2::layer_data(p, 3), NA)
    expect_equal(points$colour == "#E31A1C", c(FALSE, TRUE, TRUE, FALSE))
    expect_equal(points$x, c(5, 15, 25, 2))
    expect_setequal(ggplot2::layer_data(p, 1)$xintercept, c(10, 20))
    expect_equal(levels(p$data$sample_id), c("S1", "S2"))
    expect_equal(levels(p$data$metric), c("TMB (mutations/Mb), cutoff 10", "MSI (% unstable sites), cutoff 20"))
})

test_that("plot_tmb_msi shows metrics without cutoff and validates input", {
    metrics <- data.frame(sample_id = c("S1", "S2"), total_tmb = c(15, 5), sum_jsd = c(0.8, 1.9))

    p <- plot_tmb_msi(metrics, thresholds = c(total_tmb = 10))
    points <- ggplot2::layer_data(p, 3)
    expect_equal(nrow(points), 4)
    expect_false(any(is.na(points$colour)))
    expect_equal(ggplot2::layer_data(p, 1)$xintercept, 10)
    expect_equal(levels(p$data$sample_id), c("S2", "S1"))

    expect_error(plot_tmb_msi(data.frame(sample_id = "S1")), "none of the metric columns")
    expect_error(plot_tmb_msi(data.frame(total_tmb = 1)), "sample_id")
})

layer_index <- function(p, geom_class) {
    which(vapply(p$layers, function(l) inherits(l$geom, geom_class), logical(1)))
}

test_that("plot_tmb_vs_msi colors samples by the cutoffs they reach", {
    metrics <- data.frame(
        sample_id = c("S1", "S2", "S3", "S4"),
        total_tmb = c(15, 15, 2, 2),
        percent_unstable_msi_sites = c(30, 5, 30, 5)
    )

    expect_warning(p <- plot_tmb_vs_msi(metrics), NA)
    expect_equal(
        as.character(p$data$status),
        c("TMB and MSI \u2265 cutoff", "TMB \u2265 cutoff", "MSI \u2265 cutoff", "Below cutoffs")
    )
    expect_equal(ggplot2::layer_data(p, layer_index(p, "GeomVline"))$xintercept, 10)
    expect_equal(ggplot2::layer_data(p, layer_index(p, "GeomHline"))$yintercept, 20)
    expect_setequal(ggplot2::layer_data(p, length(p$layers))$label, metrics$sample_id)
})

test_that("plot_tmb_vs_msi uses SUM_JSD for ctDNA and works without cutoffs or labels", {
    metrics <- data.frame(sample_id = c("S1", "S2"), total_tmb = c(15, 2), sum_jsd = c(0.8, 1.9))

    p <- plot_tmb_vs_msi(metrics, thresholds = c(total_tmb = 10), label_samples = FALSE)
    expect_equal(as.character(p$data$status), c("TMB \u2265 cutoff", "Below cutoffs"))
    expect_equal(p$labels$y, "MSI (SUM_JSD)")
    expect_length(layer_index(p, "GeomHline"), 0)
    expect_length(layer_index(p, "GeomText"), 0)

    p <- plot_tmb_vs_msi(metrics, thresholds = NULL)
    expect_equal(as.character(p$data$status), c("No cutoff", "No cutoff"))

    expect_error(plot_tmb_vs_msi(metrics[, c("sample_id", "total_tmb")]), "none of the MSI columns")
    expect_error(plot_tmb_vs_msi(metrics[, c("sample_id", "sum_jsd")]), "total_tmb")
})

test_that("plot_variant_classes stacks variant classes per sample, most variants on top", {
    sv <- data.frame(
        sample_id = c("S1", "S1", "S1", "S2"),
        consequence_s = c("missense_variant", "stop_gained", "", "missense_variant:splice_region_variant")
    )

    expect_warning(p <- plot_variant_classes(sv), NA)
    bars <- ggplot2::layer_data(p, 1)
    expect_equal(levels(p$data$sample_id), c("S2", "S1"))
    expect_equal(as.numeric(tapply(bars$xmax, bars$y, max)), c(1, 3))
    expect_setequal(bars$fill, unname(variant_class_colors()[c("Missense", "Nonsense", "Other")]))

    shares <- ggplot2::layer_data(plot_variant_classes(sv, proportion = TRUE), 1)
    expect_equal(max(shares$xmax), 1)
})

qc_metrics_df <- function() {
    data.frame(
        sample_id = c("lsl_guideline", "usl_guideline", "s1", "s2"),
        `MEDIAN_INSERT_SIZE (bp)` = c(70, NA, 110, 60),
        `PCT_EXON_50X (%)` = c(90, NA, 95, 96),
        `CONTAMINATION_SCORE (NA)` = c(NA, 3106, 5000, 5000),
        `CONTAMINATION_P_VALUE (NA)` = c(NA, 0.049, 0.01, 0.5),
        check.names = FALSE
    )
}

test_that("substitution_class collapses to pyrimidine reference and skips indels", {
    expect_equal(
        as.character(substitution_class(c("C", "G", "A", "T", "CA", NA, "C"), c("T", "A", "G", "G", "C", "T", "C"))),
        c("C>T", "C>T", "T>C", "T>G", NA, NA, NA)
    )
    expect_equal(levels(substitution_class("C", "A")), c("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"))
})

test_that("plot_substitution_spectrum stacks substitution classes per sample", {
    variants <- data.frame(
        sample_id = c("S1", "S1", "S1", "S2", "S2"),
        reference_call = c("C", "G", "CA", "A", "T"),
        alternative_call = c("T", "A", "C", "G", "G"),
        allele_frequency = c(0.02, 0.03, 0.2, 0.4, 0.05)
    )

    expect_warning(p <- plot_substitution_spectrum(variants), NA)
    bars <- ggplot2::layer_data(p, 1)
    expect_equal(max(bars$xmax), 1)
    expect_equal(levels(p$data$sample_id), c("S2", "S1"))
    expect_equal(sort(ggplot2::layer_data(p, 2)$label), c(2, 2))

    counts <- ggplot2::layer_data(plot_substitution_spectrum(variants, proportion = FALSE), 1)
    expect_equal(max(counts$xmax), 2)

    p <- plot_substitution_spectrum(variants, vaf_breaks = c(0, 0.05, 1))
    expect_equal(levels(p$data$vaf_range), c("VAF 0-5%", "VAF 5-100%"))
    expect_equal(as.character(p$data$vaf_range), c("VAF 0-5%", "VAF 0-5%", "VAF 5-100%", "VAF 5-100%"))

    expect_error(plot_substitution_spectrum(variants[3, ]), "No single base substitutions")
    expect_error(plot_substitution_spectrum(variants[, 1:3], vaf_breaks = c(0, 1)), "allele_frequency")
})

test_that("plot_tmb_variants colors TMB trace variants by filter status", {
    trace <- data.frame(
        sample_id = c("S1", "S1", "S1", "S1", "S2"),
        VAF = c(0.1, 0.5, 0.48, 0.03, 0.2),
        IncludedInTMBNumerator = c(TRUE, FALSE, FALSE, FALSE, TRUE),
        GermlineFilterDatabase = c(FALSE, TRUE, FALSE, FALSE, FALSE),
        GermlineFilterProxi = c(FALSE, FALSE, TRUE, FALSE, FALSE)
    )

    expect_warning(p <- plot_tmb_variants(trace), NA)
    expect_equal(
        as.character(p$data$status),
        c("Counted for TMB", "Germline (database)", "Germline (proxi)", "Not counted", "Counted for TMB")
    )
    expect_equal(levels(p$data$sample), c("S1\n1 of 4 counted", "S2\n1 of 1 counted"))
    expect_true(p$layers[[2]]$show.legend)
    expect_error(plot_tmb_variants(trace[, 1:3]), "GermlineFilterDatabase")
})

test_that("plot_vaf_tracking shows each variant at all timepoints of its patient", {
    variants <- data.frame(
        sample_id = c("S1", "S2", "S2", "S1", "S3"),
        gene = c("GENEA", "GENEA", "GENEB", "GENEC", "GENED"),
        chromosome = c("chr1", "chr1", "chr2", "chr3", "chr4"),
        genomic_position = c(100, 100, 200, 300, 400),
        reference_call = c("C", "C", "G", "A", "T"),
        alternative_call = c("T", "T", "A", "G", "C"),
        allele_frequency = c(0.08, 0.01, 0.02, 0.03, 0.05),
        p_dot_notation = c("NP_FAKE01.1:p.(Ala10Gly)", "NP_FAKE01.1:p.(Ala10Gly)", NA, NA, NA)
    )
    sample_info <- data.frame(sample_id = c("S1", "S2", "S3"), patient = c("P1", "P1", "P2"), timepoint = c("T1", "T2", "T1"))

    expect_warning(p <- plot_vaf_tracking(variants, sample_info), NA)
    expect_equal(nrow(p$data), 7)
    expect_equal(levels(p$data$timepoint), c("T1", "T2"))
    not_detected <- p$data[p$data$status == "Not detected", ]
    expect_setequal(paste(not_detected$gene, not_detected$timepoint), c("GENEB T1", "GENEC T2"))
    expect_true(all(not_detected$allele_frequency == 0))
    expect_setequal(unique(p$data$label), c("Ala10Gly", "chr2:200 G>A", "chr3:300 A>G", "chr4:400 T>C"))
    expect_equal(nrow(ggplot2::layer_data(p, 3)), 4)

    expect_length(plot_vaf_tracking(variants, sample_info, label_variants = FALSE)$layers, 2)
    expect_error(plot_vaf_tracking(variants, sample_info[, 1:2]), "timepoint")
    conflicting <- rbind(sample_info, data.frame(sample_id = "S1", patient = "P2", timepoint = "T1"))
    expect_error(plot_vaf_tracking(variants, conflicting), "exactly one")
})

test_that("qc_long_format flags samples outside limits like make_qc_table", {
    qc <- qc_long_format(qc_metrics_df())

    expect_equal(qc$sample_id, rep(c("s1", "s2"), 4))
    expect_equal(
        qc$status,
        c(
            "Within limits", "Outside limits", "Within limits", "Within limits",
            "Outside limits", "Within limits", "Within limits", "Within limits"
        )
    )
    expect_equal(qc$lsl[qc$metric == "MEDIAN_INSERT_SIZE (bp)"], c(70, 70))
    expect_equal(qc$usl[qc$metric == "CONTAMINATION_SCORE (NA)"], c(3106, 3106))
    expect_equal(nrow(qc_long_format(data.frame(sample_id = "s1", metric = "a"))), 0)
})

test_that("make_qc_table handles contamination metrics for several samples", {
    expect_no_error(tbl <- make_qc_table(qc_metrics_df()))
    expect_no_error(gt::as_raw_html(tbl))
    expect_equal(unname(tbl[["_data"]]$n_failed), c(NA, 0, 1, 1))
})

test_that("plot_cnv_fold_change shows a gene x sample heatmap on a log2 scale", {
    amplifications <- data.frame(
        sample_id = c("S1", "S2", "S2"),
        gene = c("GENEE", "GENEE", "GENEF"),
        fold_change = c(2.5, 1.5, 0.4)
    )

    expect_warning(p <- plot_cnv_fold_change(amplifications, samples = c("S1", "S2", "S3")), NA)
    tiles <- ggplot2::layer_data(p, 1)
    expect_equal(nrow(tiles), 6)
    expect_equal(sum(tiles$fill == "grey92"), 3)
    expect_equal(levels(p$data$gene), c("GENEF", "GENEE"))
    expect_equal(levels(p$data$sample_id), c("S1", "S2", "S3"))
    expect_setequal(ggplot2::layer_data(p, 2)$label, c("2.50", "1.50", "0.40"))

    limit <- max(abs(log2(amplifications$fold_change)))
    expect_equal(p$scales$get_scales("fill")$limits, c(-limit, limit))
})

test_that("plot_cnv_fold_change validates input", {
    expect_length(plot_cnv_fold_change(data.frame(sample_id = "S1", gene = "GENEE", fold_change = 2), label_values = FALSE)$layers, 1)
    expect_error(plot_cnv_fold_change(data.frame(sample_id = "S1", gene = "GENEE")), "fold_change")
    expect_error(plot_cnv_fold_change(data.frame(sample_id = "S1", gene = "GENEE", fold_change = NA)), "no copy number variants")
})

test_that("AF plots report missing columns", {
    sv <- plot_variants()

    expect_error(plot_af_per_sample(sv[, c("sample_id", "consequence_s")]), "allele_frequency")
    expect_error(plot_af_vs_depth(sv[, c("allele_frequency", "depth", "consequence_s")]), "sample_id")
    expect_error(plot_af_per_sample(sv[, c("sample_id", "allele_frequency")]), "consequence_s")
    expect_error(plot_variant_classes(list()), "data frame")
})

test_that("theme_tso500 has no strip backgrounds and is used by all plots", {
    theme <- theme_tso500(base_size = 8)

    expect_equal(theme$text$size, 8)
    expect_equal(theme$legend.position, "bottom")
    expect_true(inherits(theme$strip.background, c("element_blank", "ggplot2::element_blank")))
    expect_equal(plot_af_per_sample(plot_variants())$theme$panel.border, theme_tso500()$panel.border)
})

test_that("plot_onco_print selects the most frequently altered genes", {
    m <- oncoprint_matrix()

    ht <- do.call(plot_onco_print, c(list(m), oncoprint_args(), list(top = 1)))
    expect_s4_class(ht, "Heatmap")
    expect_equal(rownames(ht@matrix), "GENEA")
})

test_that("plot_onco_print handles top larger than the number of genes and a single sample", {
    m <- oncoprint_matrix()

    ht <- do.call(plot_onco_print, c(list(m), oncoprint_args(), list(top = 10)))
    expect_equal(nrow(ht@matrix), 3)

    ht <- do.call(plot_onco_print, c(list(m[, "S1", drop = FALSE]), oncoprint_args(), list(top = 2)))
    expect_equal(dim(ht@matrix), c(2, 1))
})

test_that("plot_onco_print validates its input", {
    m <- oncoprint_matrix()

    expect_error(do.call(plot_onco_print, c(list(m), oncoprint_args(), list(top = 0))), "`top`")
    expect_error(do.call(plot_onco_print, c(list(as.data.frame(m)), oncoprint_args())), "`variant_matrix`")
})

test_that("plot_onco_print works with default colors and alterations for variant classes", {
    ht <- plot_onco_print(oncoprint_matrix(classify = TRUE))

    expect_s4_class(ht, "Heatmap")
    expect_equal(rownames(ht@matrix), c("GENEA", "GENEC"))
    expect_equal(names(ht@top_annotation@anno_list), "cbar")
})

test_that("plot_onco_print adds TMB as top annotation", {
    m <- oncoprint_matrix(classify = TRUE)

    ht <- plot_onco_print(m, tmb = c(S2 = 12.5, S1 = 3))
    expect_equal(names(ht@top_annotation@anno_list), c("cbar", "TMB"))

    ht <- plot_onco_print(m, tmb = data.frame(sample_id = c("S1", "S2"), total_tmb = c(3, 12.5)))
    expect_equal(names(ht@top_annotation@anno_list), c("cbar", "TMB"))

    expect_error(plot_onco_print(m, tmb = c(3, 12.5)), "`tmb`")
    expect_error(plot_onco_print(m, tmb = data.frame(sample_id = "S1")), "total_tmb")
})

test_that("plot_onco_print assigns colors to unknown types", {
    m <- prepare_dataframe_for_oncoprint(
        data.frame(sample_id = "S1", gene = paste0("G", 1:50), consequence_s = "custom_type"),
        classify = FALSE
    )

    expect_s4_class(plot_onco_print(m, top = 50), "Heatmap")
    expect_s4_class(plot_onco_print(m, top = 50, row_fontsize = 7, column_fontsize = 7), "Heatmap")
})

test_that("oncoprint label font size shrinks with the number of labels", {
    expect_equal(oncoprint_label_fontsize(3, 250), 10)
    expect_equal(oncoprint_label_fontsize(50, 250), 5)
    expect_equal(oncoprint_label_fontsize(500, 250), 4)
})

test_that("default alterations draw copy number first and mutations as narrow bars", {
    colors <- variant_class_colors()

    alter_fun <- oncoprint_alter_fun(c("Missense", "Amplification"), colors)
    expect_named(alter_fun, c("background", "Amplification", "Missense"))
    expect_equal(environment(alter_fun$Missense)$height, 0.4)
    expect_equal(environment(alter_fun$Amplification)$height, 0.9)

    expect_equal(environment(oncoprint_alter_fun("Missense", colors)$Missense)$height, 0.9)

    alter_fun <- oncoprint_alter_fun(c("Missense", "InDel"), colors)
    expect_named(alter_fun, c("background", "InDel", "Missense"))
    expect_equal(environment(alter_fun$InDel)$height, 0.9)
    expect_equal(environment(alter_fun$Missense)$height, 0.45)
})
