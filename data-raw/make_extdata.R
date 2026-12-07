# Generates the synthetic example data in inst/extdata (dragen_run, ctdna_run, qc_runs).
# Run from the repository root: source("data-raw/make_extdata.R", local = new.env())
#
# Everything in the generated files is made up: sample, patient and run IDs, gene names
# (GENEA-GENEL), accessions (NM_FAKE/NP_FAKE), positions, bases, index and adapter
# sequences, QC values and QC guideline thresholds. Only the file layouts follow the
# TSO500 DRAGEN output formats. Do not add anything taken from real runs.
#
# Function names differ from the test helpers in tests/testthat/helper-fixtures.R, as
# objects left in the global environment by source() would otherwise mask them in tests.

set.seed(500)

if (!file.exists("DESCRIPTION") || read.dcf("DESCRIPTION", fields = "Package")[1, 1] != "tso500R") {
    stop("Run this script from the tso500R repository root", call. = FALSE)
}
out_dir <- file.path("inst", "extdata", "dragen_run")
unlink(out_dir, recursive = TRUE)
ctdna_dir <- file.path("inst", "extdata", "ctdna_run")
unlink(ctdna_dir, recursive = TRUE)
qc_runs_dir <- file.path("inst", "extdata", "qc_runs")
unlink(qc_runs_dir, recursive = TRUE)

# ---- helpers ------------------------------------------------------------------------

write_example_lines <- function(lines, path) {
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
    writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), path)
}

fmt <- function(x) {
    if (is.numeric(x)) format(x, scientific = FALSE, trim = TRUE, drop0trailing = TRUE) else as.character(x)
}

# tab-separated lines of a data frame, header included
tsv_lines <- function(df, header = names(df)) {
    rows <- if (nrow(df) == 0) character() else do.call(paste, c(lapply(unname(df), fmt), sep = "\t"))
    c(paste(header, collapse = "\t"), rows)
}

random_sequence <- function(n, length) {
    vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), length, replace = TRUE), collapse = ""), "")
}

# ---- samples and genes --------------------------------------------------------------

samples <- data.frame(
    id = sprintf("SAMPLE%02d", 1:6),
    patient = sprintf("PAT%02d", 1:6),
    n_variants = c(14, 20, 60, 16, 44, 10),
    ffpe_artefacts = c(0, 0, 0, 12, 0, 0),
    msi = c(2.1, 4.5, 3.3, 31.4, 1.2, 6.8)
)
samples$rna_id <- paste0(samples$id, "_RNA")

genes <- data.frame(
    gene = paste0("GENE", LETTERS[1:12]),
    chromosome = paste0("chr", c(1, 2, 3, 4, 5, 7, 8, 10, 12, 13, 17, 19)),
    start = round(runif(12, 1e6, 5e7)),
    protein_length = round(runif(12, 300, 1500)),
    exons = round(runif(12, 5, 30)),
    transcript = sprintf("NM_FAKE%02d.1", 1:12),
    protein = sprintf("NP_FAKE%02d.1", 1:12)
)
# a few frequently altered genes make the oncoprint informative
gene_weights <- c(5, 4, 3, 3, 2, 2, 2, 1, 1, 1, 1, 1)

consequence_weights <- c(
    missense_variant = 40, synonymous_variant = 15, frameshift_variant = 8, stop_gained = 6,
    inframe_deletion = 3, splice_acceptor_variant = 2, intron_variant = 10,
    `3_prime_UTR_variant` = 5, upstream_gene_variant = 3
)
coding_consequences <- c(
    "missense_variant", "synonymous_variant", "frameshift_variant", "stop_gained",
    "inframe_deletion", "splice_acceptor_variant"
)

amino_acids <- c(
    "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
    "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val"
)
bases <- c("A", "C", "G", "T")
complement <- c(A = "T", C = "G", G = "C", T = "A")

# ---- small variants -----------------------------------------------------------------

make_variants <- function(n, consequences, ffpe = FALSE) {
    g <- sample(seq_len(nrow(genes)), n, replace = TRUE, prob = gene_weights)
    ref <- sample(bases, n, replace = TRUE)
    alt <- vapply(ref, function(b) sample(setdiff(bases, b), 1), "", USE.NAMES = FALSE)
    if (ffpe) {
        # deamination artefacts: C>T (or G>A on the other strand) at low VAF
        ref <- sample(c("C", "G"), n, replace = TRUE)
        alt <- ifelse(ref == "C", "T", "A")
    }

    codon <- ceiling(runif(n) * genes$protein_length[g])
    cdna <- codon * 3 - sample(0:2, n, replace = TRUE)
    aa_ref <- sample(amino_acids, n, replace = TRUE)
    aa_alt <- vapply(aa_ref, function(a) sample(setdiff(amino_acids, a), 1), "", USE.NAMES = FALSE)

    is_del <- consequences == "inframe_deletion" | (consequences == "frameshift_variant" & runif(n) < 0.5)
    is_ins <- consequences == "frameshift_variant" & !is_del
    del_length <- ifelse(consequences == "inframe_deletion", 3, 1)
    deleted <- vapply(del_length, function(l) paste(sample(bases, l, replace = TRUE), collapse = ""), "")
    inserted <- sample(bases, n, replace = TRUE)
    alt[is_del] <- ref[is_del]
    ref[is_del] <- paste0(ref[is_del], deleted[is_del])
    alt[is_ins] <- paste0(ref[is_ins], inserted[is_ins])

    protein <- genes$protein[g]
    p_dot <- rep(NA_character_, n)
    p_dot[consequences == "missense_variant"] <- sprintf("%s%d%s", aa_ref, codon, aa_alt)[consequences == "missense_variant"]
    p_dot[consequences == "synonymous_variant"] <- sprintf("%s%d=", aa_ref, codon)[consequences == "synonymous_variant"]
    p_dot[consequences == "stop_gained"] <- sprintf("%s%dTer", aa_ref, codon)[consequences == "stop_gained"]
    p_dot[consequences == "frameshift_variant"] <- sprintf(
        "%s%d%sfsTer%d", aa_ref, codon, aa_alt, sample(2:40, n, replace = TRUE)
    )[consequences == "frameshift_variant"]
    p_dot[consequences == "inframe_deletion"] <- sprintf("%s%ddel", aa_ref, codon)[consequences == "inframe_deletion"]
    p_dot <- ifelse(is.na(p_dot), NA, sprintf("%s:p.(%s)", protein, p_dot))

    c_change <- sprintf("c.%d%s>%s", cdna, ref, alt)
    c_change[is_del] <- sprintf("c.%d_%ddel", cdna + 1, cdna + nchar(ref) - 1)[is_del]
    c_change[is_ins] <- sprintf("c.%d_%dins%s", cdna, cdna + 1, inserted)[is_ins]
    intronic <- consequences %in% c("intron_variant", "splice_acceptor_variant")
    c_change[intronic] <- sprintf("c.%d-%d%s>%s", cdna, sample(1:400, n, replace = TRUE), ref, alt)[intronic]
    utr <- consequences == "3_prime_UTR_variant"
    c_change[utr] <- sprintf("c.*%d%s>%s", sample(1:800, n, replace = TRUE), ref, alt)[utr]
    upstream <- consequences == "upstream_gene_variant"
    c_change[upstream] <- sprintf("c.-%d%s>%s", sample(100:900, n, replace = TRUE), ref, alt)[upstream]

    data.frame(
        gene = genes$gene[g],
        chromosome = genes$chromosome[g],
        position = genes$start[g] + sample(100:90000, n),
        ref = ref,
        alt = alt,
        consequence = consequences,
        p_dot = p_dot,
        c_dot = sprintf("%s:%s", genes$transcript[g], c_change),
        exon = ifelse(
            consequences %in% coding_consequences & consequences != "splice_acceptor_variant",
            sprintf("%d/%d", pmin(ceiling(codon / genes$protein_length[g] * genes$exons[g]), genes$exons[g]), genes$exons[g]),
            NA
        )
    )
}

make_small_variants <- function(sample_row) {
    n <- sample_row$n_variants
    variants <- make_variants(n, sample(names(consequence_weights), n, replace = TRUE, prob = consequence_weights))
    germline_like <- runif(n) < 0.15
    variants$vaf <- ifelse(
        germline_like,
        ifelse(runif(n) < 0.8, rnorm(n, 0.5, 0.04), rnorm(n, 0.99, 0.01)),
        pmax(rbeta(n, 2, 8), 0.05)
    )
    variants$germline_like <- germline_like

    if (sample_row$ffpe_artefacts > 0) {
        n_ffpe <- sample_row$ffpe_artefacts
        artefacts <- make_variants(
            n_ffpe, sample(c("missense_variant", "synonymous_variant"), n_ffpe, replace = TRUE),
            ffpe = TRUE
        )
        artefacts$vaf <- runif(n_ffpe, 0.02, 0.045)
        artefacts$germline_like <- FALSE
        variants <- rbind(variants, artefacts)
    }

    # one intergenic variant without gene per sample
    intergenic <- variants[1, ]
    intergenic$gene <- ""
    intergenic$chromosome <- sample(genes$chromosome, 1)
    intergenic$position <- round(runif(1, 1e6, 5e7))
    intergenic$ref <- sample(bases, 1)
    intergenic$alt <- sample(setdiff(bases, intergenic$ref), 1)
    intergenic$consequence <- "intergenic_variant"
    intergenic$p_dot <- NA
    intergenic$c_dot <- NA
    intergenic$exon <- NA
    intergenic$vaf <- runif(1, 0.05, 0.3)
    intergenic$germline_like <- FALSE
    variants <- rbind(variants, intergenic)

    variants$vaf <- round(pmin(pmax(variants$vaf, 0.02), 1), 3)
    variants$depth <- round(runif(nrow(variants), 150, 1500))
    variants <- variants[!duplicated(variants[c("chromosome", "position")]), ]
    chrom_order <- as.integer(sub("chr", "", variants$chromosome))
    variants[order(chrom_order, variants$position), ]
}

small_variants <- lapply(split(samples, samples$id), make_small_variants)

# ---- TMB --------------------------------------------------------------------------

make_tmb_trace <- function(variants) {
    coding <- variants$consequence %in% coding_consequences
    germline_db <- variants$germline_like & runif(nrow(variants)) < 0.8
    germline_proxi <- variants$germline_like & !germline_db
    data.frame(
        Chromosome = variants$chromosome,
        Position = variants$position,
        RefCall = variants$ref,
        AltCall = variants$alt,
        VAF = variants$vaf,
        Depth = variants$depth,
        GeneName = ifelse(variants$gene == "", NA, variants$gene),
        VariantType = variants$consequence,
        CodingVariant = coding,
        Nonsynonymous = coding & variants$consequence != "synonymous_variant",
        GermlineFilterDatabase = germline_db,
        GermlineFilterProxi = germline_proxi,
        IncludedInTMBNumerator = coding & !germline_db & !germline_proxi & variants$vaf >= 0.05
    )
}

tmb_traces <- lapply(small_variants, make_tmb_trace)
coding_region_size <- round(runif(nrow(samples), 1.1, 1.3), 2)
names(coding_region_size) <- samples$id
eligible_variants <- vapply(tmb_traces, function(t) sum(t$IncludedInTMBNumerator), 0)
total_tmb <- round(eligible_variants / coding_region_size, 1)

# ---- copy number, fusions, splice variants ------------------------------------------

cnv_events <- data.frame(
    sample = c("SAMPLE01", "SAMPLE03", "SAMPLE03", "SAMPLE05", "SAMPLE06"),
    gene = c("GENEE", "GENEE", "GENEJ", "GENEK", "GENEB"),
    fold_change = c(3.2, 2.4, 5.1, 0.4, 2.1)
)

fusions <- data.frame(
    sample = c("SAMPLE02", "SAMPLE05"),
    gene_pair = c("GENEC/GENEH", "GENEI/GENEB"),
    breakpoint_1 = c(
        sprintf("%s:%d", genes$chromosome[3], genes$start[3] + 5000),
        sprintf("%s:%d", genes$chromosome[9], genes$start[9] + 12000)
    ),
    breakpoint_2 = c(
        sprintf("%s:%d", genes$chromosome[8], genes$start[8] + 7000),
        sprintf("%s:%d", genes$chromosome[2], genes$start[2] + 3000)
    ),
    supporting_reads = c(48, 17),
    gene_1_reference_reads = c(210, 95),
    gene_2_reference_reads = c(180, 140)
)

splice_variants <- data.frame(
    sample = "SAMPLE03",
    gene = "GENEF",
    location = sprintf("%s:%d-%d", genes$chromosome[6], genes$start[6] + 2000, genes$start[6] + 9000),
    exons = "4-6",
    supporting_reads = 85,
    reference_reads = 120
)

# ---- CombinedVariantOutput.tsv --------------------------------------------------------

cvo_records <- function(title, keys, values) {
    c(paste0("[", title, "]\t\t"), paste0(keys, "\t", vapply(values, fmt, ""), "\t"), "\t\t")
}

cvo_table <- function(title, df, header) {
    lines <- if (nrow(df) == 0) c(paste(header, collapse = "\t"), "NA") else tsv_lines(df, header)
    c(paste0("[", title, "]\t\t"), lines, "\t\t")
}

write_example_cvo <- function(s) {
    variants <- small_variants[[s$id]]
    amps <- cnv_events[cnv_events$sample == s$id, c("gene", "fold_change")]
    sample_fusions <- fusions[fusions$sample == s$id, -1]
    sample_splice <- splice_variants[splice_variants$sample == s$id, -1]
    usable_msi_sites <- round(runif(1, 90, 120))

    lines <- c(
        cvo_records(
            "Analysis Details",
            c("Pair ID", "DNA Sample ID", "RNA Sample ID", "Output Date", "Output Time"),
            list(s$id, s$id, s$rna_id, "2024-01-01", "12:00:00")
        ),
        cvo_records(
            "Sequencing Run Details",
            c("DNA Sequencing Run Name", "DNA Sequencing Run Date", "RNA Sequencing Run Name", "RNA Sequencing Run Date"),
            list("RUN_EXAMPLE", "2024-01-01", "RUN_EXAMPLE", "2024-01-01")
        ),
        cvo_records(
            "TMB",
            c("Total TMB", "Coding Region Size in Megabases", "Number of Passing Eligible Variants"),
            list(total_tmb[[s$id]], coding_region_size[[s$id]], eligible_variants[[s$id]])
        ),
        cvo_records(
            "MSI",
            c("Usable MSI Sites", "Total MSI Sites Unstable", "Percent Unstable MSI Sites"),
            list(usable_msi_sites, round(usable_msi_sites * s$msi / 100), s$msi)
        ),
        cvo_table("Gene Amplifications", amps, c("Gene", "Fold Change")),
        cvo_table(
            "Splice Variants", sample_splice,
            c("Gene", "Genomic Location", "Affected Exon(s)", "Splice Supporting Reads", "Reference Reads")
        ),
        cvo_table(
            "Fusions", sample_fusions,
            c(
                "Gene Pair", "Breakpoint 1", "Breakpoint 2", "Fusion Supporting Reads",
                "Gene 1 Reference Reads", "Gene 2 Reference Reads"
            )
        ),
        cvo_table("Exon Level CNVs", data.frame(), c("Gene", "Exon Number", "Fold Change")),
        cvo_table(
            "Small Variants",
            variants[c("gene", "chromosome", "position", "ref", "alt", "vaf", "depth", "p_dot", "c_dot", "consequence", "exon")],
            c(
                "Gene", "Chromosome", "Genomic Position", "Reference Call", "Alternative Call",
                "Allele Frequency", "Depth", "P-Dot Notation", "C-Dot Notation", "Consequence(s)",
                "Affected Exon(s)"
            )
        )
    )
    write_example_lines(lines, file.path(out_dir, "Results", s$id, paste0(s$id, "_CombinedVariantOutput.tsv")))
}

# ---- CNV VCF ------------------------------------------------------------------------

write_example_cnv_vcf <- function(s) {
    events <- cnv_events[cnv_events$sample == s$id, ]
    g <- match(events$gene, genes$gene)
    # an additional unreported low-level event, so that every VCF has records
    extra <- sample(setdiff(seq_len(nrow(genes)), g), 1)
    chromosome <- c(genes$chromosome[g], genes$chromosome[extra])
    start <- c(genes$start[g], genes$start[extra]) - 2000
    end <- start + round(runif(length(start), 20000, 200000))
    fold_change <- c(events$fold_change, round(runif(1, 1.15, 1.3), 2))
    type <- ifelse(fold_change >= 1, "GAIN", "LOSS")
    records <- data.frame(chromosome, start, end, fold_change, type)
    records <- records[order(as.integer(sub("chr", "", records$chromosome)), records$start), ]

    contigs <- unique(genes$chromosome)
    lines <- c(
        "##fileformat=VCFv4.2",
        sprintf("##contig=<ID=%s,length=250000000>", contigs),
        "##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position of the event\">",
        "##ALT=<ID=DUP,Description=\"Copy number gain\">",
        "##ALT=<ID=DEL,Description=\"Copy number loss\">",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
        "##FORMAT=<ID=SM,Number=1,Type=Float,Description=\"Fold change\">",
        paste("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", s$id, sep = "\t"),
        sprintf(
            "%s\t%d\tEXAMPLE:%s:%s:%d-%d\tN\t%s\t.\tPASS\tEND=%d\tGT:SM\t./1:%s",
            records$chromosome, records$start, records$type, records$chromosome, records$start, records$end,
            ifelse(records$type == "GAIN", "<DUP>", "<DEL>"), records$end, fmt(records$fold_change)
        )
    )
    write_example_lines(lines, file.path(out_dir, "Results", s$id, paste0(s$id, ".cnv.vcf")))
}

# ---- MetricsOutput.tsv --------------------------------------------------------------

# metric list entries: c(name, lsl, usl), values: one per sample id
example_qmo_section <- function(title, ids, metrics, values) {
    rows <- vapply(seq_along(metrics), function(i) {
        paste(c(metrics[[i]], fmt(values[[i]])), collapse = "\t")
    }, "")
    c(
        paste0("[", title, "]\t\t\t"),
        paste(c("Metric (UOM)", "LSL Guideline", "USL Guideline", ids), collapse = "\t"),
        rows,
        "\t\t\t"
    )
}

write_example_qmo <- function() {
    dna <- samples$id
    rna <- samples$rna_id
    n <- length(dna)
    in_range <- function(low, high, digits = 1) round(runif(n, low, high), digits)

    coverage <- round(runif(n, 180, 600))
    coverage[dna == "SAMPLE04"] <- 85
    pct_50x <- in_range(90, 99)
    pct_50x[dna == "SAMPLE04"] <- 80.4
    pct_100x <- in_range(60, 95)
    pct_100x[dna == "SAMPLE04"] <- 45.2
    contamination <- round(runif(n, 100, 1500))
    contamination[dna == "SAMPLE06"] <- 4200
    contamination_p <- round(runif(n, 0.2, 0.9), 3)
    contamination_p[dna == "SAMPLE06"] <- 0.01

    all_ids <- c(dna, rna)
    status <- c(
        "Output Date\t2024-01-01\t",
        "Output Time\t12:00:00\t",
        "Workflow Version\t0.0.0-example\t"
    )

    lines <- c(
        "[Header]\t\t", status, "\t\t",
        "[Run QC Metrics]\t\t\t",
        "Metric (UOM)\tLSL Guideline\tUSL Guideline\tValue",
        "PCT_PF_READS (%)\t80\tNA\t91.2",
        "PCT_Q30_R1 (%)\t80\tNA\t93.4",
        "PCT_Q30_R2 (%)\t80\tNA\t90.8",
        "\t\t\t",
        "[Analysis Status]\t\t\t",
        paste(c("", all_ids), collapse = "\t"),
        paste(c("COMPLETED_ALL_STEPS", rep("TRUE", length(all_ids))), collapse = "\t"),
        paste(c("FAILED_STEPS", rep("NA", length(all_ids))), collapse = "\t"),
        paste(c("STEPS_NOT_EXECUTED", rep("NA", length(all_ids))), collapse = "\t"),
        "\t\t\t",
        example_qmo_section(
            "DNA Library QC Metrics", dna,
            list(
                c("CONTAMINATION_SCORE (NA)", "NA", "3000"),
                c("CONTAMINATION_P_VALUE (NA)", "NA", "0.05"),
                c("MEDIAN_INSERT_SIZE (bp)", "80", "NA"),
                c("MEDIAN_EXON_COVERAGE (Count)", "100", "NA"),
                c("PCT_EXON_50X (%)", "85", "NA")
            ),
            list(contamination, contamination_p, round(runif(n, 95, 160)), coverage, pct_50x)
        ),
        example_qmo_section(
            "DNA Library QC Metrics for Small Variant Calling and TMB", dna,
            list(c("PCT_EXON_100X (%)", "50", "NA")),
            list(pct_100x)
        ),
        example_qmo_section(
            "DNA Library QC Metrics for MSI", dna,
            list(c("USABLE_MSI_SITES (Count)", "40", "NA")),
            list(round(runif(n, 90, 120)))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for CNV", dna,
            list(
                c("COVERAGE_MAD (Count)", "NA", "0.25"),
                c("MEDIAN_BIN_COUNT_CNV_TARGET (Count)", "1", "NA")
            ),
            list(in_range(0.08, 0.18, 3), in_range(2, 8))
        ),
        example_qmo_section(
            "RNA Library QC Metrics", rna,
            list(
                c("MEDIAN_CV_GENE_500X (NA)", "NA", "1"),
                c("TOTAL_ON_TARGET_READS (Count)", "5000000", "NA")
            ),
            list(in_range(0.3, 0.7, 2), round(runif(n, 8e6, 2e7)))
        ),
        example_qmo_section(
            "DNA Expanded Metrics", dna,
            list(
                c("TOTAL_PF_READS (Count)", "NA", "NA"),
                c("MEAN_FAMILY_SIZE (Count)", "NA", "NA")
            ),
            list(round(runif(n, 4e7, 8e7)), in_range(3, 6))
        ),
        example_qmo_section(
            "RNA Expanded Metrics", rna,
            list(c("TOTAL_PF_READS (Count)", "NA", "NA")),
            list(round(runif(n, 2e7, 4e7)))
        ),
        "[Notes]\t\t",
        "Metric Info\tSynthetic example data generated by data-raw/make_extdata.R\t"
    )
    write_example_lines(lines, file.path(out_dir, "Results", "MetricsOutput.tsv"))
}

# ---- SampleSheet.csv ----------------------------------------------------------------

write_example_samplesheet <- function() {
    ids <- c(samples$id, samples$rna_id)
    n <- length(ids)
    indices <- random_sequence(2 * n, 10)
    data <- data.frame(
        Sample_ID = ids,
        Sample_Name = ids,
        Sample_Plate = "PLATE1",
        Sample_Well = sprintf("%s%02d", rep(c("A", "B"), each = nrow(samples)), rep(seq_len(nrow(samples)), 2)),
        Index_ID = sprintf("IDX%02d", seq_len(n)),
        index = indices[seq_len(n)],
        index2 = indices[n + seq_len(n)],
        Sample_Type = rep(c("DNA", "RNA"), each = nrow(samples)),
        Pat_ID = rep(samples$patient, 2)
    )
    empty <- paste(rep(",", ncol(data) - 1), collapse = "")
    key_value <- function(key, value) paste0(key, ",", value, paste(rep(",", ncol(data) - 2), collapse = ""))
    adapters <- random_sequence(2, 20)

    lines <- c(
        paste0("[Header]", empty),
        key_value("IEMFileVersion", "4"),
        key_value("InvestigatorName", "example"),
        key_value("ExperimentName", "RUN_EXAMPLE"),
        key_value("Date", "2024-01-01"),
        key_value("Chemistry", "Default"),
        empty,
        paste0("[Reads]", empty),
        paste0("101", empty),
        paste0("101", empty),
        empty,
        paste0("[Settings]", empty),
        key_value("AdapterRead1", adapters[1]),
        key_value("AdapterRead2", adapters[2]),
        key_value("AdapterBehavior", "trim"),
        key_value("OverrideCycles", "Y101;I10;I10;Y101"),
        empty,
        paste0("[Data]", empty),
        paste(names(data), collapse = ","),
        do.call(paste, c(unname(data), sep = ","))
    )
    write_example_lines(lines, file.path(out_dir, "SampleSheet.csv"))
}

# ---- write everything ---------------------------------------------------------------

for (i in seq_len(nrow(samples))) {
    s <- samples[i, ]
    write_example_cvo(s)
    write_example_cnv_vcf(s)
    trace <- tmb_traces[[s$id]]
    write_example_lines(tsv_lines(trace), file.path(out_dir, "Results", s$id, paste0(s$id, ".tmb.trace.tsv")))
}
write_example_qmo()
write_example_samplesheet()

# ---- ctDNA run: two patients with two timepoints each --------------------------------
# Generated after the DRAGEN run, so that the DRAGEN files do not change.

ctdna_samples <- data.frame(
    id = sprintf("CTDNA%02d", 1:4),
    patient = rep(c("PAT07", "PAT08"), each = 2),
    timepoint = rep(c("T1", "T2"), 2),
    run_date = rep(c("2024-02-01", "2024-05-01"), 2)
)

# VAF per variant at T1 and T2 (0: not detected); PAT07 responds with one new variant at
# T2, PAT08 progresses
ctdna_vafs <- list(
    PAT07 = cbind(T1 = c(0.081, 0.052, 0.021, 0.012, 0.009, 0), T2 = c(0.011, 0.006, 0, 0.003, 0.010, 0.014)),
    PAT08 = cbind(T1 = c(0.024, 0.013, 0.008, 0), T2 = c(0.092, 0.041, 0.017, 0.022))
)

ctdna_variants <- lapply(ctdna_vafs, function(vafs) {
    variants <- make_variants(
        nrow(vafs),
        sample(c("missense_variant", "frameshift_variant", "stop_gained"), nrow(vafs), replace = TRUE)
    )
    cbind(variants, vafs)
})

write_example_ctdna_sample <- function(s) {
    patient_variants <- ctdna_variants[[s$patient]]
    variants <- patient_variants[patient_variants[[s$timepoint]] > 0, ]
    variants$vaf <- variants[[s$timepoint]]
    variants$depth <- round(runif(nrow(variants), 2000, 8000))
    variants$germline_like <- FALSE
    trace <- make_tmb_trace(variants)
    n_counted <- sum(trace$IncludedInTMBNumerator)
    amps <- if (s$id == "CTDNA04") data.frame(gene = "GENEE", fold_change = 2.3) else data.frame()

    lines <- c(
        cvo_records(
            "Analysis Details", c("DNA Sample ID", "Output Date", "Output Time"),
            list(s$id, s$run_date, "12:00:00")
        ),
        cvo_records(
            "Sequencing Run Details", c("DNA Sequencing Run Name", "DNA Sequencing Run Date"),
            list(paste0("RUN_CTDNA_", s$timepoint), s$run_date)
        ),
        cvo_records(
            "TMB",
            c("Total TMB", "Coding Region Size in Megabases", "Number of Passing Eligible Variants"),
            list(round(n_counted / 1.9, 1), 1.9, n_counted)
        ),
        cvo_records(
            "MSI", c("Usable MSI Sites", "SUM_JSD"),
            list(round(runif(1, 1500, 2500)), round(runif(1, 0.3, 1.5), 2))
        ),
        cvo_table("Copy Number Variants", amps, c("Gene", "Fold Change")),
        cvo_table("DNA Fusions", data.frame(), c("Gene Pair", "Breakpoint 1", "Breakpoint 2", "Fusion Supporting Reads")),
        cvo_table(
            "Small Variants",
            variants[c("gene", "chromosome", "position", "ref", "alt", "vaf", "depth", "p_dot", "c_dot", "consequence", "exon")],
            c(
                "Gene", "Chromosome", "Genomic Position", "Reference Call", "Alternative Call",
                "Allele Frequency", "Depth", "P-Dot Notation", "C-Dot Notation", "Consequence(s)",
                "Affected Exon(s)"
            )
        )
    )
    sample_dir <- file.path(ctdna_dir, "Results", s$id)
    write_example_lines(lines, file.path(sample_dir, paste0(s$id, "_CombinedVariantOutput.tsv")))
    write_example_lines(tsv_lines(trace), file.path(sample_dir, paste0(s$id, ".tmb.trace.tsv")))
}

write_example_ctdna_qmo <- function() {
    ids <- ctdna_samples$id
    n <- length(ids)
    in_range <- function(low, high, digits = 1) round(runif(n, low, high), digits)
    lines <- c(
        "[Header]\t\t",
        "Output Date\t2024-05-01\t",
        "Workflow Version\t0.0.0-example\t",
        "\t\t",
        "[Run QC Metrics]\t\t\t",
        "Metric (UOM)\tLSL Guideline\tUSL Guideline\tValue",
        "PCT_PF_READS (%)\t80\tNA\t92.6",
        "PCT_Q30_R1 (%)\t80\tNA\t94.1",
        "PCT_Q30_R2 (%)\t80\tNA\t91.7",
        "\t\t\t",
        "[Analysis Status]\t\t\t",
        paste(c("", ids), collapse = "\t"),
        paste(c("COMPLETED_ALL_STEPS", rep("TRUE", n)), collapse = "\t"),
        "\t\t\t",
        example_qmo_section(
            "DNA Library QC Metrics", ids,
            list(c("MEDIAN_INSERT_SIZE (bp)", "80", "NA"), c("MEDIAN_EXON_COVERAGE (Count)", "1000", "NA")),
            list(round(runif(n, 140, 180)), round(runif(n, 1500, 4000)))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for Small Variant Calling and TMB", ids,
            list(c("PCT_EXON_1000X (%)", "50", "NA")),
            list(in_range(60, 90))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for MSI", ids,
            list(c("USABLE_MSI_SITES (Count)", "1000", "NA")),
            list(round(runif(n, 1500, 2500)))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for CNV", ids,
            list(c("COVERAGE_MAD (Count)", "NA", "0.25")),
            list(in_range(0.05, 0.15, 3))
        ),
        example_qmo_section(
            "DNA Expanded Metrics", ids,
            list(c("TOTAL_PF_READS (Count)", "NA", "NA")),
            list(round(runif(n, 8e7, 1.5e8)))
        ),
        "[Notes]\t\t",
        "Metric Info\tSynthetic example data generated by data-raw/make_extdata.R\t"
    )
    write_example_lines(lines, file.path(ctdna_dir, "Results", "MetricsOutput.tsv"))
}

write_example_ctdna_samplesheet <- function() {
    n <- nrow(ctdna_samples)
    indices <- random_sequence(2 * n, 10)
    data <- data.frame(
        Sample_ID = ctdna_samples$id,
        Sample_Name = ctdna_samples$id,
        Sample_Plate = "PLATE2",
        Sample_Well = sprintf("A%02d", seq_len(n)),
        Index_ID = sprintf("IDX%02d", seq_len(n)),
        index = indices[seq_len(n)],
        index2 = indices[n + seq_len(n)],
        Sample_Type = "DNA",
        Pat_ID = ctdna_samples$patient,
        Timepoint = ctdna_samples$timepoint
    )
    empty <- paste(rep(",", ncol(data) - 1), collapse = "")
    key_value <- function(key, value) paste0(key, ",", value, paste(rep(",", ncol(data) - 2), collapse = ""))
    adapters <- random_sequence(2, 20)

    lines <- c(
        paste0("[Header]", empty),
        key_value("IEMFileVersion", "4"),
        key_value("InvestigatorName", "example"),
        key_value("ExperimentName", "RUN_CTDNA_EXAMPLE"),
        key_value("Date", "2024-02-01"),
        key_value("Chemistry", "Default"),
        empty,
        paste0("[Reads]", empty),
        paste0("101", empty),
        paste0("101", empty),
        empty,
        paste0("[Settings]", empty),
        key_value("AdapterRead1", adapters[1]),
        key_value("AdapterRead2", adapters[2]),
        key_value("AdapterBehavior", "trim"),
        key_value("OverrideCycles", "Y101;I10;I10;Y101"),
        empty,
        paste0("[Data]", empty),
        paste(names(data), collapse = ","),
        do.call(paste, c(unname(data), sep = ","))
    )
    write_example_lines(lines, file.path(ctdna_dir, "SampleSheet.csv"))
}

for (i in seq_len(nrow(ctdna_samples))) {
    write_example_ctdna_sample(ctdna_samples[i, ])
}
write_example_ctdna_qmo()
write_example_ctdna_samplesheet()

# ---- QC runs: MetricsOutput.tsv of twelve weekly runs, for QC trends -----------------
# Generated last, so that the other example runs do not change.

write_example_trend_qmo <- function(run, date, insert_shift, coverage_factor) {
    ids <- sprintf("%s_S%d", run, 1:4)
    n <- length(ids)
    in_range <- function(low, high, digits = 1) round(runif(n, low, high), digits)
    empty_section <- function(title) {
        c(paste0("[", title, "]\t\t\t"), "Metric (UOM)\tLSL Guideline\tUSL Guideline", "NA\t\t", "\t\t\t")
    }
    lines <- c(
        "[Header]\t\t",
        paste0("Output Date\t", date, "\t"),
        "Workflow Version\t0.0.0-example\t",
        "\t\t",
        "[Run QC Metrics]\t\t\t",
        "Metric (UOM)\tLSL Guideline\tUSL Guideline\tValue",
        paste0("PCT_Q30_R1 (%)\t80\tNA\t", round(runif(1, 88, 95), 1)),
        "\t\t\t",
        "[Analysis Status]\t\t\t",
        paste(c("", ids), collapse = "\t"),
        paste(c("COMPLETED_ALL_STEPS", rep("TRUE", n)), collapse = "\t"),
        "\t\t\t",
        example_qmo_section(
            "DNA Library QC Metrics", ids,
            list(
                c("MEDIAN_INSERT_SIZE (bp)", "80", "NA"),
                c("MEDIAN_EXON_COVERAGE (Count)", "100", "NA"),
                c("PCT_EXON_50X (%)", "85", "NA")
            ),
            list(
                round(rnorm(n, 140 + insert_shift, 6)),
                round(rnorm(n, 400, 40) * coverage_factor),
                round(pmin(rnorm(n, 96, 1), 100), 1)
            )
        ),
        example_qmo_section(
            "DNA Library QC Metrics for Small Variant Calling and TMB", ids,
            list(c("PCT_EXON_100X (%)", "50", "NA")), list(in_range(70, 90))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for MSI", ids,
            list(c("USABLE_MSI_SITES (Count)", "40", "NA")), list(round(runif(n, 90, 120)))
        ),
        example_qmo_section(
            "DNA Library QC Metrics for CNV", ids,
            list(c("COVERAGE_MAD (Count)", "NA", "0.25")), list(in_range(0.08, 0.18, 3))
        ),
        empty_section("RNA Library QC Metrics"),
        example_qmo_section(
            "DNA Expanded Metrics", ids,
            list(c("TOTAL_PF_READS (Count)", "NA", "NA")), list(round(runif(n, 4e7, 8e7)))
        ),
        empty_section("RNA Expanded Metrics"),
        "[Notes]\t\t",
        "Metric Info\tSynthetic example data generated by data-raw/make_extdata.R\t"
    )
    write_example_lines(lines, file.path(qc_runs_dir, run, "MetricsOutput.tsv"))
}

qc_runs <- data.frame(
    run = sprintf("RUN%02d", 1:12),
    date = format(as.Date("2024-01-08") + 7 * (0:11)),
    # insert sizes drift down in the last runs; run 7 has low coverage
    insert_shift = c(rep(0, 9), -15, -25, -35),
    coverage_factor = c(rep(1, 6), 0.25, rep(1, 5))
)
for (i in seq_len(nrow(qc_runs))) {
    write_example_trend_qmo(qc_runs$run[i], qc_runs$date[i], qc_runs$insert_shift[i], qc_runs$coverage_factor[i])
}

message("Example data written to ", dirname(out_dir), ":")
message(paste(" ", list.files(dirname(out_dir), recursive = TRUE), collapse = "\n"))
