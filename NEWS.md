# TSO500R 0.3.0

## Breaking changes
- TMB and MSI values parsed from `CombinedVariantOutput.tsv` (e.g. `total_tmb`,
  `percent_unstable_msi_sites`, `sum_jsd`) are now numeric instead of character,
  also in `get_metrics_df()`.
- `sample_id` of CNV data (`cnv()`, `read_cnv_data()`, `summarize_cnv_data()`) no longer
  contains the file suffix for DRAGEN-style `*.cnv.vcf` files (e.g. `S1` instead of `S1.cnv.vcf`).
- `prepare_dataframe_for_oncoprint()` converts consequences to variant classes by default
  and keeps only `Missense`, `InDel` (frameshift and in-frame indels), `Amplification` and
  `Deletion` (argument `classes`); use `classes = NULL` for all classes or
  `classify = FALSE` for the previous behaviour.
- `plot_onco_print()`: `alter_list`, `variant_colors` and `heatmap_legend` are optional,
  `top` defaults to 30 genes, and the `*_annotation` arguments were replaced by `...`
  (passed to `ComplexHeatmap::oncoPrint()`).
- Plotting functions were reworked:
  - `plot_af_per_variant_consequence()`, `plot_af_histogram()` and `plot_af_density()` were
    removed; use `plot_af_per_sample()` (optionally `facet_by_class = TRUE`) instead.
  - `add_common_theme_elements()` was removed; all plots use the new `theme_tso500()`.
- Requires ggplot2 >= 3.4.0.
- `cvo()`, `qualitymetrics()`, `read_cvo_data()` and `read_qmo_data()` check the section
  titles of each file and stop with an error if `local_app` or `ctdna` do not match the
  file. Previously, sections could silently end up under the wrong name (e.g. the
  `Exon Level CNVs` table as `small_variants` when using `local_app = TRUE` on DRAGEN output).
- `write_multiqc_data()` writes tab-separated files without quotes and treats
  `folder_path` as a folder (created if needed); previously file names were appended to
  `folder_path` as is, which required a trailing `/`. It returns the written paths invisibly.
- The `local_app` argument of `cnv()` and `read_cnv_data()` is deprecated; it never had
  an effect and now gives a warning.

## New features
- All directory readers (`read_cvo_data()`, `read_qmo_data()`, `read_cnv_data()`,
  `summarize_cnv_data()`, `read_tmb_trace_data()`, `read_tmb_details_data()`,
  `read_tmb_details_data_csv()`) gain `recursive` and `pattern` arguments.
  `recursive` controls whether subdirectories are searched (defaults unchanged).
  `pattern` is a regular expression matched against the file path relative to the
  input directory and further restricts the built-in file name pattern;
  use `utils::glob2rx()` for glob patterns.
- `read_qmo_data()` and `read_cnv_data()` name list elements by relative file path
  if file names are not unique (e.g. when reading recursively).
- New `theme_tso500()`: minimal theme without strip backgrounds, used by all plots.
- New `plot_af_per_sample()`: allele frequencies per sample colored by variant class,
  optionally one panel per class, with reference lines at VAF 0.5 and 1.0.
- New `plot_af_vs_depth()`: allele frequency vs. depth per sample, colored by variant class.
- New `plot_tmb_msi()`: TMB and MSI per sample, highlighting samples at or above
  configurable thresholds.
- New `plot_tmb_vs_msi()`: TMB vs. MSI scatter plot with cutoff lines and sample labels
  (placed with ggrepel if installed).
- New `plot_variant_classes()`: number or share of variants per sample and variant class.
- New `plot_qc_overview()`: key QC metrics (all metrics with guidelines plus selected
  extra metrics) of all QC sections and runs in one figure, flagging samples outside
  the limits with the same rules as `make_qc_table()`.
- New `plot_cnv_fold_change()`: gene x sample heatmap of copy number fold changes.
- New `classify_variant_consequences()` and `variant_class_colors()`: consequences are
  mapped to variant classes by their most severe term, with fixed colors.
- `plot_onco_print()` uses these colors by default and follows the cBioPortal style:
  copy number alterations as full cells with mutations as narrower bars on top,
  gene names in italics and label font sizes adapted to the number of genes and samples.
  The new argument `tmb` adds the TMB per sample as bar chart on top.
- Plot functions check for required columns and report missing ones.

## Bug fixes
- Requires R >= 4.1.0; the package uses the native pipe `|>` and `\(x)` lambdas.
- Tables in `CombinedVariantOutput.tsv` and `MetricsOutput.tsv` keep columns containing
  only `T`/`F` (e.g. reference or alternative calls) as text instead of converting them to
  logical, and quotes or `#` in fields no longer break parsing.
- `make_qc_table()` no longer fails on R >= 4.3 if contamination metrics are present for
  more than one sample; contamination scores below the lower limit are now highlighted
  like other metrics.
- `get_small_variants()`, `get_gene_amplifications()`, `get_splice_variants()`,
  `get_fusions()`, `get_metrics_df()`, `get_analysis_details_df()`,
  `get_sequencing_run_details_df()` and `get_count_df()` use the same `sample_id` as the
  names of `read_cvo_data()`: the Pair ID, or the DNA Sample ID for ctDNA data or if the
  Pair ID is `NA` (previously `NA`).
- `read_tmb_trace_data()` no longer fails if a trace file contains only a header or a
  column is empty in some files; column types are determined on the combined data ([#41](https://github.com/Boehringer-Ingelheim/TSO500R/issues/41)).
- `tmb.variant.output` and `combined.cnv.output` objects keep their data frame
  class, so `get_tmb_data()` and other data frame operations work.
- `parse_illumina_samplesheet()` supports sample sheets with LF line endings.
- Empty tables in `CombinedVariantOutput.tsv` get cleaned column names like non-empty tables.
- `read_cvo_data()` names samples by DNA Sample ID if the Pair ID is missing.
- `prepare_dataframe_for_oncoprint()` skips variants without gene (e.g. intergenic
  variants), which previously caused an error, and returns a gene x sample matrix
  also for a single gene or sample.
- `plot_onco_print()` handles `top` larger than the number of genes, `top = 1` and
  single-sample matrices.
- `sample_id` in `get_metrics_df()`, `get_analysis_details_df()`,
  `get_sequencing_run_details_df()` and `get_count_df()` is no longer a named vector.
- `generate_dragen_samplesheet()` ends the written file with a newline.
- Deprecation warnings from tidyselect (`.data$` in selections, predicates without
  `where()`) and ggplot2 (`size` instead of `linewidth`) no longer occur.

## Internal changes
- New test suite based on testthat with synthetic TSO500 output files.
- New dependencies: `tidyselect`, `grid`, `grDevices` and `stats` (Imports),
  `ggrepel` and `withr` (Suggests).
- Plotting code is split into topic files (`R/plot-*.R`).
- CNV VCF files are parsed about twice as fast and without progress output from vcfR.
- Removed `LazyData` from `DESCRIPTION`, as the package contains no data sets.


# TSO500R 0.2.0 "Bubo Scandiacus"

*Initial public release - December 2025*

## Features

### 📥 Data Import
- Parse `MetricsOutput.tsv` quality control files
- Process `CombinedVariantOutput.tsv` variant analysis outputs
- Support for DRAGEN pipeline, LocalApp, and ctDNA workflows
- Extract small variants, CNVs, fusions, and splice variants

### 🔧 Data Processing
- Automated filtering and processing pipeline
- Filter by variant consequence, depth, germline databases, COSMIC IDs
- Parse P Dot notation for protein information
- Integrate TMB and amplification data

### 📊 Visualization
- Allele frequency plots (distributions, KDE, histograms)
- OncoPrint data preparation
- QC summary tables
- Consistent plotting themes

### 💾 Export
- DRAGEN-compatible sample sheets
- RData objects
- Excel workbooks

### ✅ Quality Control
- DNA and RNA QC metrics extraction
- CNV, TMB, and MSI metrics
- Data validation functions

## Documentation
- Comprehensive README and function documentation
- GitHub Pages site: https://boehringer-ingelheim.github.io/TSO500R/
- Example workflows

## Installation

```r
# Install from GitHub
pak::pak("Boehringer-Ingelheim/TSO500R")
```

## Getting Help
- Report bugs: https://github.com/Boehringer-Ingelheim/TSO500R/issues
- Contact: @christopher-mohr