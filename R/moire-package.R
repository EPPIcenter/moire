#' moire: complexity of infection and allele frequencies from polyallelic data
#'
#' Bayesian MCMC for complexity of infection (COI), within-host relatedness,
#' effective COI, allele frequencies, and false-positive and false-negative
#' rates from polyallelic genotyping data. Opt-in layers: population
#' structure (`num_populations` or known sites via `population_labels`, with
#' F-model or spatial Gaussian-process `site_field` allele frequencies), shared
#' clones and related groups (`clone_sharing`, `clone_families`), a
#' per-population COI rate (`population_coi`), and experimental co-transmission
#' (`co_transmission`). The
#' read-count observation model is on by default when the data carry read
#' counts.
#'
#' Fit with [run_mcmc()], report with [summarize_fit()], and run
#' [check_fit()] before quoting a number.
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @useDynLib moire, .registration = TRUE
## usethis namespace: end
NULL

## usethis namespace: start
#' @importFrom Rcpp sourceCpp
## usethis namespace: end
NULL

## usethis namespace: start
#' @import RcppProgress
## usethis namepace: end
NULL

## usethis namespace: start
#' @importFrom RcppParallel RcppParallelLibs
## usethis namespace: end
NULL
