#' Summarize shared clones
#'
#' @details Shared-clone ids are arbitrary and change between recorded
#'  steps, like population labels, so the summaries here never report
#'  them. Two samples share a clone at a step when they carry the same
#'  shared clone there; their co-carriage probability is the share of
#'  recorded steps at which they do.
#'
#'  With clone families, two samples are co-family at a step when a clone
#'  one carries and a clone the other carries are in one family there, or
#'  are one clone. Family numbers are as arbitrary as clone ids.
#'
#'  A shared clone has two or more carriers. The sampler can seat a clone in
#'  one sample only; such a clone is not counted here.
#'
#'  Posterior clones come from the co-carriage matrix. Two samples are
#'  linked when their co-carriage exceeds `threshold`, and each largest set
#'  of samples all linked to one another is the core of a posterior clone.
#'  A sample that carries two shared clones is linked to both sets and is in
#'  both cores. At each step, a posterior clone is the shared clone that
#'  more than half of its core carry, or is absent. Two cores that are the
#'  same shared clone in more than `threshold` of the steps are one
#'  posterior clone. A sample carries a posterior clone when it carries
#'  that shared clone in more than `threshold` of the steps. The clone's
#'  founder at a locus is the most frequent founder over the steps at which
#'  the clone is present. Posterior clones are numbered by their number of
#'  carriers, largest first.
#'
#' @export
#'
#' @param mcmc_results Result of calling [run_mcmc()] with
#'  `clone_sharing = TRUE`, and optionally `clone_families = TRUE`.
#' @param merge_chains Logical. Pool the chains (default) or summarise each
#'  one, with a `chain` column. Unpooled, each chain has its own posterior
#'  clones, numbered within it.
#' @param threshold Posterior probability above which two samples are
#'  linked, and above which a sample carries a posterior clone.
#'
#' @return A list of data frames:
#'  \describe{
#'    \item{`pairs`}{One row per pair of samples: `sample_1`, `sample_2`,
#'      and `post_co_carriage`, the posterior probability that they share
#'      a clone. With `clone_families = TRUE`, also `post_co_family`, the
#'      posterior probability that they carry clones of one clone family
#'      (one clone counts), at least `post_co_carriage`.}
#'    \item{`steps`}{One row per recorded step of each chain: `chain`,
#'      `step`, `shared_clones` (the number of shared clones) and
#'      `carriers` (the number of samples carrying one). Always per chain.}
#'    \item{`clones`}{One row per posterior clone: `clone`, `carriers` (the
#'      number of carriers) and `post_present`, the share of steps at which
#'      the clone is present.}
#'    \item{`carriers`}{One row per posterior clone and carrier: `clone`,
#'      `sample_id` and `post_carriage`, the posterior probability that the
#'      sample carries the clone.}
#'    \item{`founders`}{One row per posterior clone and locus: `clone`,
#'      `locus`, `founder` (the allele index) and `post_founder`, the share
#'      of the steps at which the clone is present that give it this
#'      founder.}
#'  }
#'  With `merge_chains = FALSE`, every table but `steps` gains a `chain`
#'  column.
#'
#' @examples
#' \dontrun{
#' res <- run_mcmc(sim, clone_sharing = TRUE,
#'                 burnin = 500, samples_per_chain = 500)
#' clones <- summarize_shared_clones(res)
#' clones$pairs[clones$pairs$post_co_carriage > 0.5, ]
#' clones$carriers
#' quantile(clones$steps$shared_clones, c(0.025, 0.5, 0.975))
#' }
summarize_shared_clones <- function(mcmc_results, merge_chains = TRUE,
                                    threshold = 0.5) {
  if (!fit_model(mcmc_results)$clone_sharing) {
    stop("these results were not fit with `clone_sharing = TRUE`")
  }
  ids <- mcmc_results$args$data$sample_ids
  n <- length(ids)
  upper <- which(upper.tri(diag(n)), arr.ind = TRUE)
  upper <- upper[order(upper[, 1], upper[, 2]), , drop = FALSE]
  families <- fit_model(mcmc_results)$clone_families
  pairs <- per_chain(mcmc_results, function(chains) {
    out <- data.frame(
      sample_1 = ids[upper[, 1]],
      sample_2 = ids[upper[, 2]],
      post_co_carriage = co_carriage_matrix(chains, n)[upper],
      stringsAsFactors = FALSE
    )
    if (families) {
      out$post_co_family <- co_carriage_matrix(chains, n, by_family = TRUE)[upper]
    }
    out
  }, merge_chains)
  groups <- if (merge_chains) {
    list(mcmc_results$chains)
  } else {
    lapply(seq_along(mcmc_results$chains), function(r) mcmc_results$chains[r])
  }
  posterior <- lapply(seq_along(groups), function(g) {
    out <- posterior_clones(groups[[g]], ids, mcmc_results$args$data$loci, threshold)
    if (!merge_chains) {
      out <- lapply(out, function(df) {
        df$chain <- rep(g, nrow(df))
        df
      })
    }
    out
  })
  bind <- function(name) do.call(rbind, lapply(posterior, `[[`, name))
  list(pairs = pairs, steps = clone_steps_table(mcmc_results$chains),
       clones = bind("clones"), carriers = bind("carriers"),
       founders = bind("founders"))
}

# Steps of all `chains` in order, as (chain, step) pairs.
chain_steps <- function(chains) {
  do.call(rbind, lapply(seq_along(chains), function(r) {
    n_steps <- length(chains[[r]]$carried_clones[[1]])
    cbind(rep(r, n_steps), seq_len(n_steps))
  }))
}

# The share of steps at which each pair of samples carries one clone, or with
# `by_family`, clones of one clone family.
co_carriage_matrix <- function(chains, n, by_family = FALSE) {
  steps <- chain_steps(chains)
  shared <- matrix(0, n, n)
  for (s in seq_len(nrow(steps))) {
    chain <- chains[[steps[s, 1]]]
    carried <- lapply(chain$carried_clones, `[[`, steps[s, 2])
    if (by_family) {
      family <- chain$clone_family[[steps[s, 2]]]
      carried <- lapply(carried, function(clones) family[clones])
    }
    incidence <- matrix(0, n, max(c(0L, unlist(carried))))
    incidence[cbind(rep(seq_len(n), lengths(carried)), unlist(carried))] <- 1
    shared <- shared + (tcrossprod(incidence) > 0)
  }
  shared <- shared / nrow(steps)
  shared
}

# Posterior clones from the co-carriage matrix. Samples whose co-carriage
# exceeds `threshold` are linked, and each maximal group of samples linked to
# one another is the core of a clone, so a sample that carries two clones is
# in two cores. At each step a core is matched to the clone that more than
# half of its samples carry (so at most one clone matches); cores matched to
# the same clone in more than `threshold` of the steps are one clone. A sample carries a posterior clone at the share of steps at
# which it carries the clone matched to it.
posterior_clones <- function(chains, ids, locus_names, threshold) {
  linked <- co_carriage_matrix(chains, length(ids)) > threshold
  diag(linked) <- FALSE
  steps <- chain_steps(chains)
  carriers <- lapply(seq_len(nrow(steps)), function(s) {
    step_carriers(chains[[steps[s, 1]]], steps[s, 2])
  })
  match_cores <- function(cores) {
    matrix(unlist(lapply(carriers, function(step) {
      vapply(cores, function(core) {
        overlap <- vapply(step, function(c) sum(core %in% c), integer(1))
        hit <- which(overlap > length(core) / 2)
        if (length(hit)) hit[[1]] else NA_integer_
      }, integer(1))
    })), nrow = nrow(steps), byrow = TRUE)
  }

  cores <- maximal_cliques(linked)
  repeat {
    matched <- match_cores(cores)
    same <- outer(seq_along(cores), seq_along(cores), Vectorize(function(a, b) {
      a < b && sum(matched[, a] == matched[, b], na.rm = TRUE) > threshold * nrow(steps)
    }))
    if (!any(same)) break
    pair <- which(same, arr.ind = TRUE)[1, ]
    cores[[pair[1]]] <- sort(union(cores[[pair[1]]], cores[[pair[2]]]))
    cores <- cores[-pair[2]]
  }

  carriage <- vapply(seq_along(cores), function(k) {
    held <- vapply(seq_along(carriers), function(s) {
      clone <- matched[s, k]
      if (is.na(clone)) logical(length(ids)) else seq_along(ids) %in% carriers[[s]][[clone]]
    }, logical(length(ids)))
    rowMeans(matrix(held, nrow = length(ids)))
  }, numeric(length(ids)))
  carriage <- matrix(carriage, nrow = length(ids))
  carrying <- carriage > threshold
  keep <- which(colSums(carrying) >= 2L)
  first <- vapply(keep, function(k) which(carrying[, k])[1], integer(1))
  keep <- keep[order(-colSums(carrying)[keep], first)]

  clones <- data.frame(
    clone = seq_along(keep),
    carriers = as.integer(colSums(carrying)[keep]),
    post_present = colMeans(!is.na(matched[, keep, drop = FALSE]))
  )
  carrier_rows <- lapply(seq_along(keep), function(c) {
    who <- which(carrying[, keep[c]])
    data.frame(clone = rep(c, length(who)), sample_id = ids[who],
               post_carriage = carriage[who, keep[c]], stringsAsFactors = FALSE)
  })
  loci <- seq_along(chains[[1]]$clone_founders[[1]][, 1])
  founder_rows <- lapply(seq_along(keep), function(c) {
    at <- which(!is.na(matched[, keep[c]]))
    drawn <- vapply(at, function(s) {
      chains[[steps[s, 1]]]$clone_founders[[steps[s, 2]]][, matched[s, keep[c]]]
    }, integer(length(loci)))
    drawn <- matrix(drawn, nrow = length(loci))
    counts <- lapply(loci, function(l) tabulate(drawn[l, ]))
    data.frame(
      clone = rep(c, length(loci)),
      locus = locus_names[loci],
      founder = vapply(counts, which.max, integer(1)),
      post_founder = vapply(counts, max, integer(1)) / length(at),
      stringsAsFactors = FALSE
    )
  })
  list(
    clones = clones,
    carriers = do.call(rbind, c(list(empty_carriers()), carrier_rows)),
    founders = do.call(rbind, c(list(empty_founders()), founder_rows))
  )
}

empty_carriers <- function() {
  data.frame(clone = integer(0), sample_id = character(0),
             post_carriage = numeric(0), stringsAsFactors = FALSE)
}

empty_founders <- function() {
  data.frame(clone = integer(0), locus = character(0), founder = integer(0),
             post_founder = numeric(0), stringsAsFactors = FALSE)
}

# Every maximal set of vertices all linked to one another in the symmetric
# logical matrix `linked`, with at least two vertices (Bron-Kerbosch with a
# pivot).
maximal_cliques <- function(linked) {
  out <- list()
  extend <- function(r, p, x) {
    if (!length(p) && !length(x)) {
      if (length(r) >= 2L) out[[length(out) + 1L]] <<- sort(r)
      return(invisible())
    }
    pivot <- c(p, x)[which.max(vapply(c(p, x), function(u) sum(linked[u, p]), numeric(1)))]
    for (v in setdiff(p, which(linked[pivot, ]))) {
      neighbours <- which(linked[v, ])
      extend(c(r, v), intersect(p, neighbours), intersect(x, neighbours))
      p <- setdiff(p, v)
      x <- c(x, v)
    }
  }
  extend(integer(0), seq_len(nrow(linked)), integer(0))
  out
}

# The samples carrying each clone at step `t` of `chain`, by clone id.
step_carriers <- function(chain, t) {
  carried <- lapply(chain$carried_clones, `[[`, t)
  ids <- unlist(carried)
  split(rep(seq_along(carried), lengths(carried)), factor(ids, seq_len(max(c(0L, ids)))))
}

# The clones of one step with two or more carriers, as carrier sets.
shared_at_step <- function(chain, t) {
  carriers <- lapply(step_carriers(chain, t), unique)
  carriers[lengths(carriers) >= 2L]
}

clone_steps_table <- function(chains) {
  do.call(rbind, lapply(seq_along(chains), function(r) {
    chain <- chains[[r]]
    n_steps <- length(chain$carried_clones[[1]])
    shared <- lapply(seq_len(n_steps), function(t) shared_at_step(chain, t))
    data.frame(
      chain = rep(r, n_steps),
      step = seq_len(n_steps),
      shared_clones = lengths(shared),
      carriers = vapply(shared, function(s) length(unique(unlist(s))), integer(1))
    )
  }))
}
