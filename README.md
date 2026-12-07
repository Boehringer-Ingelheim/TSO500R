# TSO500R <img src='man/figures/tso500R_logo.png' align="right" height="138" /></a>

<!-- badges: start -->
[![R-CMD-check](https://github.com/Boehringer-Ingelheim/TSO500R/actions/workflows/test.yml/badge.svg)](https://github.com/Boehringer-Ingelheim/TSO500R/actions/workflows/test.yml)
[![license](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/Boehringer-Ingelheim/TSO500R/blob/master/LICENSE)
<!-- badges: end -->

> **TSO500R(eader)** - Handle TSO500 data using R

## Overview

*TSO500R(eader)* is an R package developed for handling Illumina [TruSight Oncology 500](https://emea.illumina.com/products/by-type/clinical-research-products/trusight-oncology-500.html) data. It can be used for importing and processing of files produced by the Illumina [TSO500 DRAGEN analysis pipeline](https://support-docs.illumina.com/SW/DRAGEN_TSO500_v2.1/Content/SW/FrontPages/DRAGENTSO500_v2.1.htm), [TSO500 DRAGEN ctDNA analysis pipeline](https://support-docs.illumina.com/SW/DRAGEN_TSO500_ctDNA_v2.1/Content/SW/FrontPages/DRAGENTSO500_ctDNA_v2.1.htm) and the [LocalApp](https://emea.support.illumina.com/content/dam/illumina-support/documents/documentation/software_documentation/trusight/trusight-oncology-500/1000000137777_02_tso-500-local-app-v2_2_1-user-guide.pdf).

TSO500R offers functionality to:

* Parse quality control files (`MetricsOutput.tsv`)
* Process variant analysis outputs (`CombinedVariantOutput.tsv`)
* Integrate different result types (small variants, amplifications, fusions)
* Visualize variants, TMB/MSI, copy number changes and QC metrics, including OncoPrints
* Export data to `RData` objects or DRAGEN samplesheets

## Installation

TSO500R requires R >= 4.1. You can install the development version of TSO500R from GitHub:

```r
# install.packages("pak")
pak::pak("Boehringer-Ingelheim/TSO500R")
```

Or using devtools:

```r
# install.packages("devtools")
devtools::install_github("Boehringer-Ingelheim/TSO500R")
```

Alternatively, clone the repository and install locally:

```bash
git clone https://github.com/Boehringer-Ingelheim/TSO500R.git
```

```r
# Install from local clone
install.packages("/path/to/TSO500R", repos = NULL, type = "source")
```

## Usage

TSO500R provides an API for interaction with most of the output files produced by the TSO500 analysis pipeline. In addition the data in each section of the quality control file (`MetricsOutput`) and the main output file of the TSO500 analysis, the `CombinedVariantOutput.tsv` file, can be read in separately.

Once installed, you can load the TSO500R package. 

```r
library(tso500R)

# Load quality metrics
qmo_data <- read_qmo_data("/path/to/TSO500/output/")

# Load variant data
cvo_data <- read_cvo_data("/path/to/TSO500/output/")

# Extract small variants
small_variants <- read_small_variants(cvo_data)

# Get TMB and MSI metrics
metrics <- get_metrics_df(cvo_data)
```

For detailed instructions and examples, see the [documentation](#documentation) below.

### Example data

The package includes synthetic example data, so all functions can be tried without own data: a DRAGEN run (`dragen_run`), a ctDNA run with two patients and two timepoints each (`ctdna_run`), and the QC metrics of twelve runs (`qc_runs`). All IDs, genes, variants and values in them are made up.

```r
run_dir <- tso500r_example("dragen_run")
cvo_data <- read_cvo_data(run_dir)
qmo_data <- read_qmo_data(file.path(run_dir, "Results"))
```

The vignettes "Getting Started" and "Visualising TSO500 results" walk through the package with this data.

## Documentation

### Table of Contents
- [Loading MetricsOutput Data](#loading-metricsoutput-data)
- [Loading CombinedVariantOutput Data](#loading-combinedvariantoutput-data)
  - [Accessing Analysis Details](#accessing-analysis-details)
  - [Accessing TMB and MSI Metrics](#accessing-tmb-and-msi-metrics)
  - [Accessing Small Variants](#accessing-small-variants)
- [Integration of Data](#integration-of-data)
- [Filtering and Processing Variants](#filtering-and-processing-variants)
- [Plotting](#plotting)
- [Other Convenience Functions](#other-convenience-functions)

---

### Loading MetricsOutput Data

In order to load the `MetricsOutput.tsv` file or multiple such output files of a DRAGEN analysis run, that contains all quality control metrics of a run and all included samples, use the following code:

```r
# load the MetricsOutput.tsv file in a specific folder
tso500_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
qmo_data <- read_qmo_data(tso500_data_dir)
```

In case you want to read in data that resulted from a `LocalApp` run, you need to set `local_app=TRUE` due to the (slight) differences between the file formats:

```r
# load the MetricsOutput.tsv file of a LocalApp run in a specific folder
tso500_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
qmo_data <- read_qmo_data(tso500_data_dir, local_app=TRUE)
```

In case you want to read in data that resulted from a `ctDNA analysis` run, you need to set `ctdna=TRUE` due to the (slight) differences between the file formats:

```r
# load the MetricsOutput.tsv file of a ctDNA run in a specific folder
tso500_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
qmo_data <- read_qmo_data(tso500_data_dir, ctdna=TRUE)
```

This will produce a list of `combined.quality.metrics.output` objects, which can be further processed and contain all the information as given in the parsed files. Each section in the `MetricsOutput` file can be accessed with standard list indexing. The `combined.quality.metrics.output` objects in the list can be accessed via the corresponding file name (without extension). This will therefore probably be `MetricsOutput` in case you read in a metrics file of all samples of a run and will include sample identifiers (`sample1_MetricsOutput`) if you want to read in individual metrics files. If files with the same name are read from several subdirectories, the relative file path is used instead (e.g. `run1/MetricsOutput`).

```r
# access the header information of a specific MetricsOutput file
qmo_data$filename$header

# access the qc metrics on DNA of a specific MetricsOutput file
qmo_data$filename$dna_qc_metrics

# access the qc metrics on DNA MSI of a specific MetricsOutput file
qmo_data$filename$dna_qc_metrics_msi
```

The available sections that can be accessed are the following: `header`, `notes`, `run_qc_metrics`, `analysis_status`, `dna_qc_metrics`, `dna_qc_metrics_snvtmb`, `dna_qc_metrics_msi`, `dna_qc_metrics_cnv`, `rna_qc_metrics`, `dna_expanded_metrics`, and `rna_expanded_metrics` 

*TSO500R(eader)* also provides convenience functions to access the data from all individual tables given in a `MetricsOutput` file:

```r
# get a data frame with all qc metrics on CNVs for all samples and the given recommended thresholds
read_dna_qc_metrics_cnv(qmo_data)

# get a data frame with the expanded dna qc metrics for all samples and the given recommended thresholds
read_dna_expanded_metrics(qmo_data)
```
These data frames provide the metrics for one sample per row.

Please refer to the [manual](https://github.com/Boehringer-Ingelheim/TSO500R/tree/main/man) for a complete list of functions.

### Loading CombinedVariantOutput Data

To load all `CombinedVariantOutput.tsv` files of a DRAGEN analysis run in a specified folder, run the following command on the directory containing the files:

```r
# load all CombinedVariantOutput.tsv files in a specific folder
cvo_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
cvo_data <- read_cvo_data(cvo_data_dir)
```

In case you want to read in data that resulted from a `LocalApp` run, you need to set `local_app=TRUE` due to the (slight) differences between the file formats:

```r
# load all CombinedVariantOutput.tsv files of a LocalApp run in a specific folder
cvo_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
cvo_data <- read_cvo_data(cvo_data_dir, local_app=TRUE)
```

In case you want to read in data that resulted from a `ctdna` pipeline run, you need to set `ctdna=TRUE` due to the (slight) differences between the file formats:

```r
# load all CombinedVariantOutput.tsv files in a specific folder
cvo_data_dir <- "/path/to/your/TSO500/analysis/output/data/"
cvo_data <- read_cvo_data(cvo_data_dir, ctdna=TRUE)
```

All functions reading a directory accept `recursive` (search subdirectories) and `pattern` arguments. `pattern` is a regular expression matched against the file path relative to the given directory and is applied in addition to the built-in file name pattern, e.g. to select specific runs or cohorts in a nested folder structure:

```r
# only read files located below folders starting with "Run_2024"
cvo_data <- read_cvo_data(cvo_data_dir, recursive=TRUE, pattern="^Run_2024")

# read MetricsOutput.tsv files from all subdirectories, using a glob pattern
qmo_data <- read_qmo_data(cvo_data_dir, recursive=TRUE, pattern=glob2rx("*cohortA/*"))
```

This will produce a list of `combined.variant.output` objects, which can be further processed and contain all the information as given in the parsed files. Each section in the `CombinedVariantOutput` file can be accessed with standard list indexing. The individual `combined.variant.output` objects in the list can be accessed via the `PairID` as given in the `CombinedVariantOutput.tsv` file (for ctDNA data or if the `PairID` is missing via the `DNA Sample ID`).

```r
# access analysis detail of sample1
cvo_data$sample1$sequencing_run_details

# access small variants of sample2
cvo_data$sample2$small_variants
```

The available sections are the following: `analysis_details`, `sequencing_run_details`, `tmb`, `msi`, `gene_amplifications`, `splice_variants`, `fusions`, `exon_level_cnvs` (DRAGEN only), and `small_variants`. For ctDNA data, the copy number and fusion sections are called `copy_number_variants` and `dna_fusions`.

#### Accessing Analysis Details

You can also use a convenience function to retrieve the analysis details for every samples the `CombinedVariantOutput.tsv` file has been parsed for:

```r 
# get data frame with analysis details for every sample in list of CVO objects 
get_analysis_details_df(cvo_data)
```

The same can be done for the sequencing run details using the corresponding function `get_sequencing_run_details_df`.

#### Accessing TMB and MSI Metrics

You can use the following function to extract TMB/MSI data from the list of `combined.variant.output` objects:

```r
# get TMB and MSI metrics from the CombinedVariantOutput.tsv files of all samples
tmb_msi_df <- get_metrics_df(cvo_data)
```

This will produce a dataframe with numeric TMB/MSI metrics given in `CombinedVariantOutput.tsv` files and the corresponding sample identifiers. The metrics given as columns are the following: `total_tmb`, `coding_region_size_in_megabases`, `number_of_passing_eligible_variants`, `usable_msi_sites`, `total_msi_sites_unstable`, and `percent_unstable_msi_sites` (for ctDNA data `sum_jsd` instead of the MSI site metrics).

The TSO500 analysis using `LocalApp` or the DRAGEN pipeline also provides additional files with details on the TMB. We also provide parser functions for them.

```r
tmb_directory <- "/path/to/your/TSO500/analysis/output/data/"

# read in a batch of TMB_trace.tsv files into a data frame
tmb_trace_data <- read_tmb_trace_data(tmb_directory)

# read in a batch of *tmb.json files into a data frame
tmb_details <- read_tmb_details_data(tmb_directory)
```

#### Accessing Small Variants 

You can also extract all reported small variants across all of the `combined.variant.output` objects:

```r
# get small variants from the CombinedVariantOutput.tsv files of all samples
small_variant_df <- read_small_variants(cvo_data)
```

This will produce a dataframe with small variants given in `CombinedVariantOutput.tsv` files and the corresponding sample identifiers.

The same is possible for genetic rearrangements:

```r
# get data frame with amplifications from the CombinedVariantOutput.tsv files of all samples
read_gene_amplifications(cvo_data)

# get data frame with fusions from the CombinedVariantOutput.tsv files of all samples
read_fusions(cvo_data)

# get data frame with splice variants from the CombinedVariantOutput.tsv files of all samples
read_splice_variants(cvo_data)
```

### Integration of Data

We provide different functions to enrich the data frame containing small variant data information with other types of data.

```r 
# add information given in Illumina TMB trace table to small variant data frame
small_variants_with_tmb_info <- small_variant_df |>
  add_tmb_variant_data(tmb_trace_data)

# adds amplifications to small variant data frame
small_variants_with_amps <- small_variant_df |>
  add_amplification_data(read_gene_amplifications(cvo_data))
```

### Filtering and Processing Variants

We also provide processing/filtering functions. If you want to do the following filtering steps, please use the function `process_and_filter_small_variant_data` on your data frame with small variants.

- filters out variants that
  - have a consequence in a pre-defined list (see below) or no consequence
  - have a depth of 0
- extracts NP ID and protein information from the P Dot-notation column
- adds columns to faciliate addition of reference data

The following variant consequences are removed:

- 3_prime_UTR_variant
- 5_prime_UTR_variant
- downstream_gene_variant
- intron_variant
- splice_region_variant:intron_variant
- splice_region_variant:synonymous_variant
- synonymous_variant
- upstream_gene_variant

```r
# filter small variant data frame as described above
small_variants_with_filtered <- small_variant_df |>
  process_and_filter_small_variant_data()
```

The package also provides filtering functions for filterting out or keeping variants with specified consequences:

```r
# filter out (remove) variants from data frame that have any of the specified consequences
# in this case remove all intronic variants
consequences <- c("intron_variant")
filter_consequences(small_variant_df, consequences, "consequence_s")

# keep variants from data frame that have any of the specified consequences
# in this case keep all missense variants
consequences <- c("missense_variant")
keep_consequences(small_variant_df, consequences, "consequence_s")
```

If your consequences are in a different column (other than `consequence_s`) please specify the name as a third argument.

You can also apply filters based on other properties such as the read depth of the determined variant:

```r
# keep all small variants that have a depth HIGHER than 100
small_variants_with_filtered <- small_variant_df |>
  filter_depth(100)
```

The other filterting functions that can be applied on your small variant data frame if it has the corresponding columns are the following:

- filter_germline_db 
- filter_germline_proxi
- filter_for_cosmic_id
- filter_for_included_in_tmb

### Plotting

*TSO500R(eader)* also provides plotting functions. The following functions exist in the current version:

- plot allele frequencies per sample, colored by variant class (optionally one panel per variant class)
- plot allele frequency against depth per sample
- plot number of variants per sample and variant class
- plot the single base substitution spectrum per sample, optionally per VAF range (e.g. to spot FFPE artefacts)
- plot TMB and MSI per sample with thresholds
- plot the allele frequencies of the TMB trace variants, colored by germline filter and TMB inclusion
- plot the allele frequency of variants across the timepoints of a patient (e.g. ctDNA monitoring)
- plot an overview of the key QC metrics of the DNA or RNA libraries against their limits
- plot QC metrics over several runs as control chart
- plot copy number fold changes as gene x sample heatmap
- OncoPrint of the most frequently altered genes

The allele frequency plots mark VAF 0.5 and 1.0, where germline variants cluster. The basic usage is as follows:

```r
plot_af_per_sample(small_variant_df)
plot_af_per_sample(small_variant_df, facet_by_class = TRUE)
plot_af_vs_depth(small_variant_df, depth_threshold = 100)
plot_variant_classes(small_variant_df)

# substitution spectrum of variants below and above 5% VAF
plot_substitution_spectrum(small_variant_df, vaf_breaks = c(0, 0.05, 1))

# overview of the key QC metrics of the DNA and RNA libraries
plot_qc_overview(qmo_data)
plot_qc_overview(qmo_data, analyte = "RNA")

# QC metrics over several runs, e.g. read with read_qmo_data(dir, recursive = TRUE)
plot_qc_trend(qmo_data, c("MEDIAN_INSERT_SIZE", "MEDIAN_EXON_COVERAGE"))

# copy number fold changes, including samples without copy number variants
plot_cnv_fold_change(read_gene_amplifications(cvo_data), samples = names(cvo_data))

# TMB >= 10 mutations/Mb and MSI >= 20% unstable sites are highlighted by default
plot_tmb_msi(get_metrics_df(cvo_data))

# alternative for few samples: TMB vs. MSI scatter plot with labelled samples
plot_tmb_vs_msi(get_metrics_df(cvo_data))

# variants counted for TMB and removed by the germline filters
plot_tmb_variants(tmb_trace_data)

# VAF per variant across timepoints; sample_info has the columns sample_id, patient, timepoint
plot_vaf_tracking(small_variant_df, sample_info)
```

All plots share the theme `theme_tso500()`, which you can also add to your own ggplots:

```r
ggplot2::ggplot(small_variant_df, ggplot2::aes(depth)) +
  ggplot2::geom_histogram() +
  theme_tso500()
```

We also provide functionality for generating OncoPrint plots in the style of cBioPortal. By default, missense variants, indels (frameshift and in-frame), amplifications and deletions are shown with fixed colors: copy number changes fill the cell, mutations are drawn as narrower bars on top. The TMB per sample can be added as bar chart on top. If you need more complex annotations, you can pass further arguments to `ComplexHeatmap::oncoPrint()` or use the OncoPrint functionality directly.

```r
# filter small variants and combine them with gene amplifications/deletions
small_variant_df_filtered <- process_and_filter_small_variant_data(small_variant_df)
oncoprint_df <- add_amplification_data(small_variant_df_filtered, read_gene_amplifications(cvo_data))
variant_matrix <- prepare_dataframe_for_oncoprint(oncoprint_df, variant_type_column = "variant_type")

# plot the 30 most frequently altered genes with TMB on top
ht <- plot_onco_print(variant_matrix, "your favorite column title", top = 30, tmb = get_metrics_df(cvo_data))
ComplexHeatmap::draw(ht, heatmap_legend_side = "bottom")
```

Please refer to the [OncoPrint documentation](https://jokergoo.github.io/ComplexHeatmap-reference/book/oncoprint.html) for details.

### Other Convenience Functions

If we need to extract the counts of the different variant types from a list of `combined.variant.output` objects, you can use the following function which will return a data frame of counts per sample.

```r
# get count data frame on variant type for list of `combined.variant.output` objects
df_count_data <- get_count_df(cvo_data)
```

## Getting Help

If you encounter a bug, please file an issue with a minimal reproducible example on [GitHub](https://github.com/Boehringer-Ingelheim/TSO500R/issues).

For questions and discussions, feel free to contact [@christopher-mohr](https://github.com/christopher-mohr).

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request. For major changes, please open an issue first to discuss what you would like to change.

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.
