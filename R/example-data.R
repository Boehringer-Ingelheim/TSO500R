#' Get paths to the example data
#'
#' @description tso500R includes three synthetic example data sets:
#'
#' * `dragen_run`, laid out like the output of the TSO500 DRAGEN analysis pipeline: six
#'   samples (`SAMPLE01` to `SAMPLE06`) with `CombinedVariantOutput.tsv`, TMB trace and
#'   CNV VCF files in `Results/<sample>/`, `Results/MetricsOutput.tsv` and a `SampleSheet.csv`.
#' * `ctdna_run`, laid out like the output of the DRAGEN ctDNA pipeline: two patients
#'   (`PAT07`, `PAT08`) with two timepoints each (`CTDNA01` to `CTDNA04`); the sample sheet
#'   has the columns `Pat_ID` and `Timepoint`. Read it with `ctdna = TRUE`.
#' * `qc_runs`, the `MetricsOutput.tsv` of twelve weekly runs (`RUN01` to `RUN12`) with four
#'   samples each, for QC trends: insert sizes drift down in the last runs and `RUN07` has
#'   low coverage. Read it with `recursive = TRUE`.
#'
#' All values, IDs, gene names (`GENEA` to `GENEL`), positions and sequences are made up.
#'
#' @param path file or folder within the example data. If `NULL`, the available
#' example data sets are listed.
#'
#' @return a character vector of example data set names, or the full path to `path`
#'
#' @export
#'
#' @examples
#' tso500r_example()
#' run_dir <- tso500r_example("dragen_run")
#' list.files(run_dir, recursive = TRUE)
tso500r_example <- function(path = NULL) {
  if (is.null(path)) {
    return(dir(system.file("extdata", package = "tso500R")))
  }
  system.file("extdata", path, package = "tso500R", mustWork = TRUE)
}
