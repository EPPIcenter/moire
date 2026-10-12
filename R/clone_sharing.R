#' Summarize shared clones
#'
#' @details Shared-clone ids are arbitrary and change between recorded
#'  steps, like population labels, so the summaries here never report
#'  them. Two samples share a clone at a step when they carry the same
#'  shared clone there; their co-carriage probability is the share of
#'  recorded steps at which they do.
#'
#' @export
#'
#' @param mcmc_results Result of calling [run_mcmc()] with
#'  `clone_sharing = TRUE`.
#' @param merge_chains Logical. Pool the chains (default) or summarise each
#'  one, with a `chain` column.
#'
#' @return List with `pairs`, a data frame with one row per pair of samples
#'  (per chain if `merge_chains` is `FALSE`): `sample_1`, `sample_2`, and
#'  `post_co_carriage`, the posterior probability that they share a clone.
#'
#' @examples
#' \dontrun{
#' res <- run_mcmc(sim, clone_sharing = TRUE,
#'                 burnin = 500, samples_per_chain = 500)
#' pairs <- summarize_shared_clones(res)$pairs
#' pairs[pairs$post_co_carriage > 0.5, ]
#' }
summarize_shared_clones <- function(mcmc_results, merge_chains = TRUE) {
  if (!fit_model(mcmc_results)$clone_sharing) {
    stop("these results were not fit with `clone_sharing = TRUE`")
  }
  ids <- mcmc_results$args$data$sample_ids
  n <- length(ids)
  upper <- which(upper.tri(diag(n)), arr.ind = TRUE)
  upper <- upper[order(upper[, 1], upper[, 2]), , drop = FALSE]
  pairs <- per_chain(mcmc_results, function(chains) {
    shared <- matrix(0, n, n)
    steps <- 0
    for (chain in chains) {
      for (t in seq_along(chain$carried_clones[[1]])) {
        carried <- lapply(chain$carried_clones, `[[`, t)
        clones <- max(c(0L, unlist(carried)))
        incidence <- matrix(0, n, clones)
        incidence[cbind(rep(seq_len(n), lengths(carried)), unlist(carried))] <- 1
        shared <- shared + (tcrossprod(incidence) > 0)
        steps <- steps + 1
      }
    }
    data.frame(
      sample_1 = ids[upper[, 1]],
      sample_2 = ids[upper[, 2]],
      post_co_carriage = shared[upper] / steps,
      stringsAsFactors = FALSE
    )
  }, merge_chains)
  list(pairs = pairs)
}
