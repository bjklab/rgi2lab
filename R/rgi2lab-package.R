#' rgi2lab: aggregate and visualize RGI antimicrobial resistance gene results
#'
#' rgi2lab picks up where the RGI functions of
#' [sra2lab](https://github.com/bjklab/sra2lab) (`rgi_runs()`, `rgi_local()`)
#' leave off. Its four core functions are:
#' \describe{
#'   \item{[rgi_aggregate()]}{read and combine the per-sample
#'     `gene_mapping_data.txt` files of `rgi bwt`, filter them by gene
#'     coverage, normalise read counts to RPKM, and join sample metadata
#'     (such as the run table from `sra2lab::get_bioproject_runs()`).}
#'   \item{[rgi_timeline()]}{plot the cohort's sampling timeline: one row per
#'     subject, one point per sample.}
#'   \item{[rgi_heatmap()]}{plot a samples x resistance genes heatmap, of
#'     genes or of CARD's AMR gene families, drug classes or resistance
#'     mechanisms.}
#'   \item{[rgi_feature_plot()]}{plot the abundance of one gene, gene family
#'     or drug class across samples, subjects and groups, optionally
#'     CLR-transformed. The values behind it come from
#'     [rgi_feature_abundance()].}
#' }
#'
#' [rgi_mapping_stats()] reads each sample's mapping statistics (reads
#' sequenced and mapped to CARD).
#'
#' Example `rgi bwt` results from 18 SRA runs of BioProject PRJNA1556220 and
#' the BioProject's run table are installed with the package; see
#' [rgi_example()].
#'
#' @keywords internal
"_PACKAGE"

#' @importFrom rlang .data %||%
NULL

#' Paths to the example data installed with rgi2lab
#'
#' rgi2lab ships the `rgi bwt` results of 18 SRA runs from BioProject
#' [PRJNA1556220](https://www.ncbi.nlm.nih.gov/sra/PRJNA1556220) (skin,
#' stool and perirectal swabs from 7 subjects, five of them sampled 2 to 6
#' times), made with `sra2lab::rgi_runs()` (KMA aligner, CARD 4.0.2): for
#' each run, its `gene_mapping_data.txt` and `overall_mapping_stats.txt`.
#' It also ships the run table for all 67 runs of the BioProject, as made by
#' `sra2lab::get_bioproject_runs()`. They are the same runs as the example
#' data of the sylph2lab and funprofiler2lab packages.
#'
#' @param which `"results"` for the directory of `rgi bwt` results, or
#'   `"runs"` for the run table (CSV).
#' @return A file path.
#' @export
#' @examples
#' rgi_example("results")
#' list.files(rgi_example("results"))
#' rgi_example("runs")
rgi_example <- function(which = c("results", "runs")) {
  which <- match.arg(which)
  switch(which,
    results = system.file("extdata", "rgi", package = "rgi2lab",
                          mustWork = TRUE),
    runs = system.file("extdata", "PRJNA1556220_runs.csv",
                       package = "rgi2lab", mustWork = TRUE)
  )
}
