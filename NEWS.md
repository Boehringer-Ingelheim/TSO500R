# TSO500R (development version)

## Breaking changes
- TMB and MSI values parsed from `CombinedVariantOutput.tsv` (e.g. `total_tmb`,
  `percent_unstable_msi_sites`, `sum_jsd`) are now numeric instead of character,
  also in `get_metrics_df()`.
- `sample_id` of CNV data (`cnv()`, `read_cnv_data()`, `summarize_cnv_data()`) no longer
  contains the file suffix for DRAGEN-style `*.cnv.vcf` files (e.g. `S1` instead of `S1.cnv.vcf`).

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

## Bug fixes
- `tmb.variant.output` and `combined.cnv.output` objects keep their data frame
  class, so `get_tmb_data()` and other data frame operations work.
- `parse_illumina_samplesheet()` supports sample sheets with LF line endings.
- Empty tables in `CombinedVariantOutput.tsv` get cleaned column names like non-empty tables.
- `read_cvo_data()` names samples by DNA Sample ID if the Pair ID is missing.
- `prepare_dataframe_for_oncoprint()` skips variants without gene (e.g. intergenic
  variants), which previously caused an error, and returns a gene x sample matrix
  also for a single gene or sample.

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