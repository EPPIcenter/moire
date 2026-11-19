#' Summarize shared clones
#'
#' @details Shared-clone ids are arbitrary and change between recorded
#'  steps, like population labels, so the summaries here never report
#'  them. Two samples share a clone at a step when they carry the same
#'  shared clone there; their co-carriage probability is the share of
#'  recorded steps at which they do.
#'
#'  With clone families, two samples are co-family at a step when a clone
#'  one carries and a clone the other carries are in one related group
#'  there, or are one clone. Group numbers are as arbitrary as clone ids.
#'
#'  A shared clone has two or more carriers. The sampler can seat a clone in
#'  one sample only; such a clone is not counted here.
#'
#'  Two samples are related at a step when they share recent ancestry by any
#'  route: they carry one shared clone, carry clones of one group, or, with
#'  `num_populations > 1`, share a population other than the main one. The
#'  main population is the occupied population with the most samples at that
#'  step; populations tied for the most are all main. Their probability of
#'  being related is the share of recorded steps at which they are.
#'
#'  Only that total is identified. A small population and a related group
#'  at the same drift predict the same allele sharing between two samples,
#'  so a related set of samples can sit in either layer, and chains that agree it is related can disagree on
#'  which (ADR-0016). Read `post_related` across chains and fits; read
#'  `post_co_family` and `post_co_population` as how one chain split it.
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
#'  Posterior families group the posterior clones. Two posterior clones are
#'  linked when, in more than `threshold` of the steps, both are present
#'  and are clones of one family (or one clone). A posterior family is a set
#'  of posterior clones linked to one another directly or through others,
#'  so every posterior clone is in exactly one; a clone linked to no other
#'  is a family of its own. Posterior families are numbered by their number
#'  of carriers, largest first.
#'
#'  Posterior groups are built as posterior clones are, from the co-family
#'  matrix in place of co-carriage and from each family's carriers in place
#'  of each clone's. A clone carried once can be in a group, so a posterior
#'  group can hold samples that share no clone with the others, which no
#'  posterior family does. A group's share at a step is
#'  the share of each carrier's strains (COI, or inoculations plus
#'  co-transmitting ones) in the group's clone slots, averaged over its
#'  carriers. Near 1 with monoclonal carriers reads as a small population;
#'  well below 1 as relatives inside polyclonal hosts. Strains outside clone
#'  slots are never in a group, so with `max_shared_clones` below a carrier's
#'  COI the share is at most their ratio.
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
#' @param min_shared_descent Number in \eqn{(0, 1]}. The shared descent at
#'  or above which two samples count as related (`post_related`). The
#'  default, 0.3, keeps two members of a related group of two parents
#'  (0.48 or more) and drops a member with a half relative of a sibship
#'  of unrelated parents (0.25); see `post_shared_descent` below.
#'
#' @return A list of data frames:
#'  \describe{
#'    \item{`pairs`}{One row per pair of samples: `sample_1`, `sample_2`,
#'      and `post_co_carriage`, the posterior probability that they share
#'      a clone. With `clone_families = TRUE`, also `post_co_family`, the
#'      posterior probability that they carry clones of one clone family
#'      (one clone counts), at least `post_co_carriage`. With
#'      `num_populations > 1`, also `post_co_population`, the posterior
#'      probability that they share a population other than the main one.
#'      Always `post_shared_descent`, the posterior mean of their shared
#'      descent: at a step, 1 if they share a clone, and otherwise the
#'      chance that their clones of one related group carry one allele by
#'      descent at a locus, the largest over their groups in common. With
#'      `group_parents` that is the product of the two clones' descent
#'      shares times the chance that the parents' alleles they take are
#'      one: with two parents a half that they take the same parent's,
#'      and otherwise the group's parent likeness, the share of loci at
#'      which its two parents are one genome, read from its clones'
#'      founders over the loci (the fit itself takes a group's parents as
#'      unrelated). So two members of a sibship of unrelated parents are at
#'      about a half, two of a lineage inbred among itself nearer 1, and a
#'      member with the offspring of a member and an outsider at half of
#'      either. With `outcross`, two clones of one outcross (offspring of
#'      one outsider and one side of the group's parents) are at a half.
#'      With group tables it is the group drift. And `post_related`, the posterior
#'      probability that they are related: that their shared descent is
#'      `min_shared_descent` or more, or that they share a population other
#'      than the main one. It is at least `post_co_carriage` and at most
#'      `post_co_family` (or `post_co_carriage`) plus `post_co_population`;
#'      without descent shares, and with the group drift at
#'      `min_shared_descent` or more, it counts every pair of one group, as
#'      `post_co_family` does.}
#'    \item{`steps`}{One row per recorded step of each chain: `chain`,
#'      `step`, `shared_clones` (the number of shared clones) and
#'      `carriers` (the number of samples carrying one). With
#'      `clone_families = TRUE`, also `families`, the number of related
#'      groups holding two or more clones, carried once or more. Always per
#'      chain.}
#'    \item{`clones`}{One row per posterior clone: `clone`, `carriers` (the
#'      number of carriers) and `post_present`, the share of steps at which
#'      the clone is present. With `clone_families = TRUE`, also `family`,
#'      its posterior family.}
#'    \item{`carriers`}{One row per posterior clone and carrier: `clone`,
#'      `sample_id` and `post_carriage`, the posterior probability that the
#'      sample carries the clone.}
#'    \item{`founders`}{One row per posterior clone and locus: `clone`,
#'      `locus`, `founder` (the allele index) and `post_founder`, the share
#'      of the steps at which the clone is present that give it this
#'      founder.}
#'    \item{`families`}{With `clone_families = TRUE` only. One row per
#'      posterior family: `family`, `clones` (the number of posterior
#'      clones in it), `carriers` (the number of samples carrying one of
#'      them) and `post_co_family`, the smallest share of steps at which two
#'      of its clones are in one family (`NA` for a family of one clone).
#'      A family's carriers are its clones' rows of `carriers`. With
#'      `num_populations > 1`, also `population`, the population its
#'      carriers' membership probabilities (as
#'      [summarize_population_membership()] gives them), averaged over the
#'      carriers, favour, and `post_population`, that average.}
#'    \item{`groups`}{With `clone_families = TRUE` only. One row per
#'      posterior group: `group`, `carriers` (the number of samples in it),
#'      `post_present` (the share of steps at which it is present) and
#'      `group_share`, the posterior mean, over the steps at which it is
#'      present, of the share of its carriers' strains it holds.}
#'    \item{`group_carriers`}{With `clone_families = TRUE` only. One row per
#'      posterior group and carrier: `group`, `sample_id` and
#'      `post_carriage`, the posterior probability that the sample carries a
#'      clone of the group.}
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
#'
#' # Clone families: each family's clones and their carriers.
#' res <- run_mcmc(sim, clone_sharing = TRUE, clone_families = TRUE,
#'                 burnin = 500, samples_per_chain = 500)
#' check_fit(res)
#' clones <- summarize_shared_clones(res)
#' clones$families[clones$families$clones >= 2, ]
#' merge(clones$carriers, clones$clones[c("clone", "family")])
#' table(clones$steps$families)
#' }
summarize_shared_clones <- function(mcmc_results, merge_chains = TRUE,
                                    threshold = 0.5, min_shared_descent = 0.3) {
  if (!fit_model(mcmc_results)$clone_sharing) {
    stop("these results were not fit with `clone_sharing = TRUE`")
  }
  require_shared_descent(min_shared_descent)
  ids <- mcmc_results$args$data$sample_ids
  families <- fit_model(mcmc_results)$clone_families
  pairs <- shared_clone_pairs(mcmc_results, merge_chains, min_shared_descent)
  groups <- if (merge_chains) {
    list(mcmc_results$chains)
  } else {
    lapply(seq_along(mcmc_results$chains), function(r) mcmc_results$chains[r])
  }
  posterior <- lapply(seq_along(groups), function(g) {
    out <- posterior_clones(groups[[g]], ids, mcmc_results$args$data$loci,
                            threshold, families, fit_model(mcmc_results))
    if (!merge_chains) {
      out <- lapply(out, function(df) {
        df$chain <- rep(g, nrow(df))
        df
      })
    }
    out
  })
  bind <- function(name) do.call(rbind, lapply(posterior, `[[`, name))
  out <- list(pairs = pairs, steps = clone_steps_table(mcmc_results$chains, families),
              clones = bind("clones"), carriers = bind("carriers"),
              founders = bind("founders"))
  if (families) {
    out$families <- bind("families")
    out$groups <- bind("groups")
    out$group_carriers <- bind("group_carriers")
    if (population_count(mcmc_results) > 1) {
      out$families <- family_populations(
        out, summarize_population_membership(mcmc_results, merge_chains)
      )
    }
  }
  out
}

# summarize_shared_clones()'s `pairs` table: one row per pair of samples,
# with the share of steps at which they carry one clone, clones of one
# related group and (through populations) are in one population, their mean
# shared descent, and the share of steps at which they are related.
shared_clone_pairs <- function(mcmc_results, merge_chains = TRUE, min_shared_descent = 0.3) {
  law <- kin_law(mcmc_results)
  ids <- mcmc_results$args$data$sample_ids
  n <- length(ids)
  upper <- sample_pairs(n)
  families <- fit_model(mcmc_results)$clone_families
  populations <- population_route(mcmc_results)
  per_chain(mcmc_results, function(chains) {
    out <- data.frame(
      sample_1 = ids[upper[, 1]],
      sample_2 = ids[upper[, 2]],
      post_co_carriage = co_carriage_matrix(chains, n)[upper],
      stringsAsFactors = FALSE
    )
    if (families) {
      out$post_co_family <- co_carriage_matrix(chains, n, by_family = TRUE)[upper]
    }
    if (populations) {
      out$post_co_population <- co_population_matrix(chains)[upper]
    }
    descent <- descent_matrices(chains, n, populations, law, min_shared_descent)
    out$post_shared_descent <- descent$shared[upper]
    out$post_related <- descent$related[upper]
    out
  }, merge_chains)
}

# Each posterior family's population: the one its carriers' membership
# probabilities, averaged over the carriers, favour (`population`), and
# that average (`post_population`). A family's carriers share one
# population at every step, so the average is the posterior probability
# that the family is in it, up to the carriers' disagreement.
family_populations <- function(summary, membership) {
  families <- summary$families
  chain_of <- function(df, r) if (is.null(df$chain)) TRUE else df$chain == families$chain[r]
  probs <- lapply(seq_len(nrow(families)), function(r) {
    clones <- summary$clones
    in_family <- clones$clone[chain_of(clones, r) & clones$family == families$family[r]]
    carriers <- summary$carriers
    who <- unique(carriers$sample_id[chain_of(carriers, r) & carriers$clone %in% in_family])
    held <- membership[chain_of(membership, r) & membership$sample_id %in% who, ]
    tapply(held$post_prob, held$population, mean)
  })
  families$population <- vapply(probs, function(p) as.integer(names(which.max(p))), integer(1))
  families$post_population <- vapply(probs, max, numeric(1))
  families
}

# Whether sharing a population other than the main one relates two samples:
# at K > 1, unless the populations are known sites (`population_labels`),
# since two samples of one site are not related by that.
population_route <- function(mcmc_results) {
  population_count(mcmc_results) > 1 && !isTRUE(fit_model(mcmc_results)$fixed_labels)
}

# Every pair of `n` samples once, as a two-column matrix of sample indices,
# the first smaller, ordered by the first and then the second.
sample_pairs <- function(n) {
  upper <- which(upper.tri(diag(n)), arr.ind = TRUE)
  upper[order(upper[, 1], upper[, 2]), , drop = FALSE]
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
  share_of_steps(chains, function(chain, t, r) step_co_carriage(chain, t, n, by_family))
}

# The share of steps at which each pair of samples is related by any route:
# a shared descent of `min_shared_descent` or more under the fit's founder
# law (`law`, kin_law()), or, with `populations`, sharing a population other
# than the main one. Without `law`: carrying clones of one family
# (`by_family`) or one clone, whatever their shared descent.
related_matrix <- function(chains, n, by_family, populations, law = NULL,
                           min_shared_descent = 0.3) {
  share_of_steps(chains, related_at_step(chains, n, by_family, populations, law,
                                         min_shared_descent))
}

# A function(chain, t, r) giving the logical [sample x sample] matrix of
# pairs related by any route at step t of chain r of `chains`: the per-step
# indicator that related_matrix() averages and summarize_kin_rates() bins.
related_at_step <- function(chains, n, by_family, populations, law = NULL,
                            min_shared_descent = 0.3) {
  labels <- if (populations) lapply(chains, label_matrix)
  function(chain, t, r) {
    related <- if (is.null(law)) {
      step_co_carriage(chain, t, n, by_family)
    } else {
      step_shared_descent(chain, t, n, law) >= min_shared_descent
    }
    if (populations) related <- related | step_co_population(labels[[r]][t, ])
    related
  }
}

# The mean over the steps of `chains` of each pair's shared descent
# (`shared`) and of whether it is related (`related`: related_at_step's
# indicator), each step's shared descent taken once for both.
descent_matrices <- function(chains, n, populations, law, min_shared_descent) {
  labels <- if (populations) lapply(chains, label_matrix)
  steps <- chain_steps(chains)
  shared <- 0
  related <- 0
  for (s in seq_len(nrow(steps))) {
    r <- steps[s, 1]
    t <- steps[s, 2]
    at_step <- step_shared_descent(chains[[r]], t, n, law)
    shared <- shared + at_step
    hit <- at_step >= min_shared_descent
    if (populations) hit <- hit | step_co_population(labels[[r]][t, ])
    related <- related + hit
  }
  list(shared = shared / nrow(steps), related = related / nrow(steps))
}

require_shared_descent <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value <= 0 || value > 1) {
    stop("`min_shared_descent` must be a single number in (0, 1]", call. = FALSE)
  }
}

# What two clones of one related group share under a fit's founder law:
# whether it has related groups, their number of parents (0 for group
# tables), a member's descent share, and whether groups have free origins
# (a partial member's other alleles are then the mean of the sites').
kin_law <- function(mcmc_results) {
  model <- fit_model(mcmc_results)
  mismatch <- mcmc_results$args$parent_mismatch_rate
  parents <- model$group_parents
  list(families = isTRUE(model$clone_families),
       parents = if (is.null(parents)) 0L else as.integer(parents),
       member_share = 1 - if (is.null(mismatch)) 0.02 else mismatch,
       free_origin = isTRUE(model$free_origin))
}

# Each pair of samples' shared descent at step t, [sample x sample]: 1 if
# they share a clone; otherwise, for their clones of one related group, the
# chance that both carry one allele by descent at a locus, the largest
# over their groups in common. Under the parent law that is the product of
# the two clones' descent shares (a member's for every clone without
# descent shares) times the chance that the parents' alleles they take are
# one: 1 / M that they take one parent's, and otherwise the group's parent
# likeness (parent_likeness()). Two clones of one outcross (ADR-0017, step
# 8) share the group's side or their outsider, each with a half of a
# member's share: the member's share squared over two, whatever the group's
# parents. Under group tables it is the group drift (1 if the chain records
# none).
step_shared_descent <- function(chain, t, n, law) {
  out <- step_co_carriage(chain, t, n, FALSE) * 1
  if (!law$families) {
    return(out)
  }
  if (law$parents == 0L) {
    drift <- if (is.null(chain$group_drift)) 1 else chain$group_drift[t]
    return(pmax(out, step_co_carriage(chain, t, n, TRUE) * drift))
  }
  family <- chain$clone_family[[t]]
  share <- if (is.null(chain$clone_descent_share)) {
    rep(law$member_share, length(family))
  } else {
    chain$clone_descent_share[[t]]
  }
  outcross <- if (is.null(chain$clone_outcross)) {
    integer(length(family))
  } else {
    chain$clone_outcross[[t]]
  }
  carried <- lapply(chain$carried_clones, `[[`, t)
  host <- rep(seq_len(n), lengths(carried))
  clone <- unlist(carried)
  tables <- step_tables(chain, t)
  for (members in split(seq_along(clone), family[clone])) {
    hosts <- host[members]
    if (length(unique(hosts)) < 2L) {
      next
    }
    # They take one parent's allele, or two parents' that are one genome's.
    alike <- parent_likeness(chain, t, unique(clone[members]), share, hosts[1], law, tables,
                             outcross)
    one_allele <- (1 + (law$parents - 1) * alike) / law$parents
    # Each sample by its largest share in the group: two samples whose
    # largest are one clone share it, and are at 1 already.
    top <- tapply(share[clone[members]], hosts, max)
    who <- as.integer(names(top))
    out[who, who] <- pmax(out[who, who],
                          outer(as.vector(top), as.vector(top)) * one_allele)
    # The samples of one outcross, through its side and its outsider.
    crossed <- outcross[clone[members]]
    for (carriers in split(hosts[crossed > 0L], crossed[crossed > 0L])) {
      who <- unique(carriers)
      out[who, who] <- pmax(out[who, who], law$member_share^2 / 2)
    }
  }
  out
}

# A related group's parent likeness at step t: the share of loci at which
# its two parents are one genome (identical by descent), 0 for a sibship of
# unrelated parents and towards 1 for a lineage inbred among itself, whose
# members are then alike at most loci. The fit takes a group's parents as
# separate draws at every locus and sums them out, so this is read
# afterwards from the group's clones: at each locus their founders' mass
# with the parents one genome and with them apart (group_parent_terms(),
# the fit's own law), and the share h that best mixes the two over the
# loci, max over h of prod_l (h alike_l + (1 - h) apart_l). 0 for a group
# of one clone, with other than two parents, and where the chain records
# no tables. `outcross` holds each clone's outcross (0 for none), which the
# law sums as the fit did.
parent_likeness <- function(chain, t, clones, share, a_carrier, law, tables,
                            outcross = integer(length(share))) {
  founders <- chain$clone_founders[[t]]
  if (length(clones) < 2L || law$parents != 2L || is.null(tables) || !is.matrix(founders)) {
    return(0)
  }
  origin <- if (!is.null(chain$clone_origin)) {
    chain$clone_origin[[t]][clones[1]]
  } else if (!is.null(chain$population_labels)) {
    chain$population_labels[[a_carrier]][t]
  } else {
    1L
  }
  table <- tables$of(origin)
  founders <- founders[, clones, drop = FALSE]
  # Which clones are partial members, as the chain recorded it: a share
  # does not say, since a member's 1 - parent_mismatch_rate is recorded
  # from a single-precision rate (model review, H1) and can equal a grid
  # level (0.9 at a rate of 0.1 with nine levels).
  partial <- if (!is.null(chain$clone_partial)) {
    chain$clone_partial[[t]][clones] == 1L
  } else {
    share[clones] < law$member_share - 1e-6
  }
  fresh <- vapply(seq_along(clones), function(c) {
    from <- if (partial[c] && law$free_origin) tables$mean() else table
    vapply(seq_along(from), function(l) from[[l]][founders[l, c]] / sum(from[[l]]), numeric(1))
  }, numeric(nrow(founders)))
  fresh <- matrix(fresh, nrow = nrow(founders))
  terms <- group_parent_terms(table, founders, share[clones], fresh, 1 - law$member_share,
                              outcross[clones])
  peak <- pmax(terms$alike, terms$apart)
  alike <- exp(terms$alike - peak)
  apart <- exp(terms$apart - peak)
  mixed <- function(h) sum(log(h * alike + (1 - h) * apart))
  # The mixture's log is concave in h: at an end if it rises or falls
  # all the way there.
  slope <- function(h) sum((alike - apart) / (h * alike + (1 - h) * apart))
  if (slope(0) <= 0) {
    return(0)
  }
  if (slope(1) >= 0) {
    return(1)
  }
  stats::optimize(mixed, c(0, 1), maximum = TRUE, tol = 1e-6)$maximum
}

# A chain's allele tables at step t: `of(population)`, one frequency
# vector a locus, and `mean()`, their mean over the populations; each
# taken when first asked for. NULL if the chain records none.
step_tables <- function(chain, t) {
  if (is.null(chain$allele_freqs)) {
    return(NULL)
  }
  kept <- list()
  averaged <- NULL
  at <- function(population) lapply(chain$allele_freqs[[population]], `[[`, t)
  list(
    of = function(population) {
      key <- as.character(population)
      if (is.null(kept[[key]])) kept[[key]] <<- at(population)
      kept[[key]]
    },
    mean = function() {
      if (is.null(averaged)) {
        every <- lapply(seq_along(chain$allele_freqs), at)
        averaged <<- lapply(seq_along(every[[1]]), function(l) {
          Reduce(`+`, lapply(every, `[[`, l)) / length(every)
        })
      }
      averaged
    }
  )
}

# The share of steps at which each pair of samples shares a population other
# than the main one.
co_population_matrix <- function(chains) {
  labels <- lapply(chains, label_matrix)
  share_of_steps(chains, function(chain, t, r) step_co_population(labels[[r]][t, ]))
}

# The mean over the steps of `chains` of `pair_matrix(chain, t, r)`, a
# logical [sample x sample] matrix at step t of chain r.
share_of_steps <- function(chains, pair_matrix) {
  steps <- chain_steps(chains)
  total <- 0
  for (s in seq_len(nrow(steps))) {
    r <- steps[s, 1]
    total <- total + pair_matrix(chains[[r]], steps[s, 2], r)
  }
  total / nrow(steps)
}

step_co_carriage <- function(chain, t, n, by_family) {
  carried <- lapply(chain$carried_clones, `[[`, t)
  if (by_family) {
    family <- chain$clone_family[[t]]
    carried <- lapply(carried, function(clones) family[clones])
  }
  incidence <- matrix(0, n, max(c(0L, unlist(carried))))
  incidence[cbind(rep(seq_len(n), lengths(carried)), unlist(carried))] <- 1
  tcrossprod(incidence) > 0
}

# Pairs sharing a population other than the main one, the occupied
# population with the most samples. Populations tied for the most are all
# main, so no label decides which of them is background.
step_co_population <- function(labels) {
  sizes <- tabulate(labels)
  minor <- sizes[labels] < max(sizes)
  outer(labels, labels, "==") & outer(minor, minor)
}

# Posterior clones from the co-carriage matrix. Samples whose co-carriage
# exceeds `threshold` are linked, and each maximal group of samples linked to
# one another is the core of a clone, so a sample that carries two clones is
# in two cores. At each step a core is matched to the clone that more than
# half of its samples carry (so at most one clone matches); cores matched to
# the same clone in more than `threshold` of the steps are one clone. A sample carries a posterior clone at the share of steps at
# which it carries the clone matched to it.
posterior_clones <- function(chains, ids, locus_names, threshold,
                             families = FALSE, model = NULL) {
  steps <- chain_steps(chains)
  carriers <- lapply(seq_len(nrow(steps)), function(s) {
    step_carriers(chains[[steps[s, 1]]], steps[s, 2])
  })
  sets <- posterior_sets(co_carriage_matrix(chains, length(ids)), carriers,
                         length(ids), threshold)
  keep <- sets$keep
  matched <- sets$matched
  carriage <- sets$carriage
  carrying <- carriage > threshold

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
  # From the locus names: a step's founder matrix has no column to read the
  # loci from when that step holds no clone.
  loci <- seq_along(locus_names)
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
  out <- list(
    clones = clones,
    carriers = do.call(rbind, c(list(empty_carriers()), carrier_rows)),
    founders = do.call(rbind, c(list(empty_founders()), founder_rows))
  )
  if (families) {
    family <- posterior_families(
      chains, steps, matched[, keep, drop = FALSE],
      lapply(keep, function(k) which(carrying[, k])), threshold
    )
    out$clones$family <- family$family
    out$families <- family$families
    groups <- posterior_groups(chains, steps, ids, threshold, model)
    out$groups <- groups$groups
    out$group_carriers <- groups$group_carriers
  }
  out
}

# Posterior sets of samples from `pair_share`, the share of steps at which
# each pair is in one set, and `carriers`, the sets at each step (a list over
# steps of lists of sample indices). Pairs above `threshold` are linked, each
# maximal clique of linked samples is a core, a core is matched at each step
# to the set holding more than half of it, and cores matched to one set in
# more than `threshold` of the steps are merged. Returns `matched` (steps x
# cores, the matched set or NA), `carriage` (samples x cores, the share of
# steps at which the sample is in the matched set) and `keep`, the cores with
# two or more members above `threshold`, largest first.
posterior_sets <- function(pair_share, carriers, n, threshold) {
  linked <- pair_share > threshold
  diag(linked) <- FALSE
  n_steps <- length(carriers)
  index <- set_index(carriers, n)

  cores <- maximal_cliques(linked)
  matched <- match_cores(cores, index)
  # `same[a, b]`, a before b: the two are matched to one set in more than
  # `threshold` of the steps. A merge changes one core, so only its matches
  # and its row and column are taken again; the core merged away stays in
  # place, matched to nothing, so that the others keep their order.
  same <- matched_together(matched) > threshold * n_steps
  merged_away <- logical(length(cores))
  repeat {
    first <- match(TRUE, same)
    if (is.na(first)) break
    a <- (first - 1L) %% length(cores) + 1L
    b <- (first - 1L) %/% length(cores) + 1L
    cores[[a]] <- sort(union(cores[[a]], cores[[b]]))
    merged_away[b] <- TRUE
    matched[, b] <- NA_integer_
    same[b, ] <- FALSE
    same[, b] <- FALSE
    matched[, a] <- match_cores(cores[a], index)
    with_a <- colSums(matched == matched[, a], na.rm = TRUE) > threshold * n_steps
    same[a, ] <- with_a & seq_along(cores) > a
    same[, a] <- with_a & seq_along(cores) < a
  }
  cores <- cores[!merged_away]
  matched <- matched[, !merged_away, drop = FALSE]

  carriage <- vapply(seq_along(cores), function(k) {
    at <- which(!is.na(matched[, k]))
    code <- (at - 1) * index$width + matched[at, k]
    from <- index$code_start[code]
    held <- index$members[sequence(index$code_start[code + 1] - from, from + 1)]
    tabulate(held, n) / n_steps
  }, numeric(n))
  carriage <- matrix(carriage, nrow = n)
  carrying <- carriage > threshold
  keep <- which(colSums(carrying) >= 2L)
  first <- vapply(keep, function(k) which(carrying[, k])[1], integer(1))
  keep <- keep[order(-colSums(carrying)[keep], first)]
  list(matched = matched, carriage = carriage, keep = keep)
}

# `carriers` (a list over steps of sets of sample indices) laid out to be
# read from either side, so that matching a core costs its samples' sets and
# not every set of every step. A step's sets take one code each,
# `(step - 1) * width + set`. `codes` holds the codes of the sets each
# sample is in, sample by sample from `sample_start` and increasing within a
# sample; `members` holds each set's samples, code by code from
# `code_start`. A sample counts once in a set.
set_index <- function(carriers, n) {
  width <- max(1L, lengths(carriers))
  by_step <- lapply(seq_along(carriers), function(s) {
    sample <- as.integer(unlist(carriers[[s]], use.names = FALSE))
    set <- rep(seq_along(carriers[[s]]), lengths(carriers[[s]]))
    once <- !duplicated(set * (n + 1) + sample)
    list(sample = sample[once], code = (s - 1) * width + set[once])
  })
  sample <- as.integer(unlist(lapply(by_step, `[[`, "sample")))
  code <- as.numeric(unlist(lapply(by_step, `[[`, "code")))
  list(
    width = width, n_steps = length(carriers),
    codes = code[order(sample)], sample_start = c(0, cumsum(tabulate(sample, n))),
    members = sample, code_start = c(0, cumsum(tabulate(code, length(carriers) * width)))
  )
}

# Each core's set at each step, [step x core]: the first set holding more
# than half of the core's samples, NA where none does.
match_cores <- function(cores, index) {
  vapply(cores, function(core) {
    from <- index$sample_start[core]
    held <- rle(sort(index$codes[sequence(index$sample_start[core + 1L] - from, from + 1)]))
    most <- held$values[held$lengths > length(core) / 2]
    step <- (most - 1) %/% index$width + 1
    first <- !duplicated(step)
    out <- rep(NA_integer_, index$n_steps)
    out[step[first]] <- as.integer((most[first] - 1) %% index$width + 1)
    out
  }, integer(index$n_steps))
}

# The number of steps at which each pair of cores is matched to one set,
# [core x core], held at the earlier core's row and the later one's column.
# The matches are sorted by step and set, so two cores matched to one set
# at a step are `apart` places from each other for some `apart` below the
# most cores any set holds.
matched_together <- function(matched) {
  n_steps <- nrow(matched)
  n_cores <- ncol(matched)
  counts <- matrix(0L, n_cores, n_cores)
  at <- which(!is.na(matched))
  if (!length(at)) {
    return(counts)
  }
  core <- (at - 1L) %/% n_steps + 1L
  code <- ((at - 1L) %% n_steps) * as.numeric(max(matched[at])) + matched[at]
  sorted <- order(code, core)
  code <- code[sorted]
  core <- core[sorted]
  apart <- 1L
  while (apart < length(code)) {
    earlier <- seq_len(length(code) - apart)
    together <- code[earlier] == code[earlier + apart]
    if (!any(together)) break
    counts <- counts + tabulate(
      (core[earlier + apart][together] - 1L) * n_cores + core[earlier][together], n_cores^2
    )
    apart <- apart + 1L
  }
  counts
}

# Posterior groups: posterior_sets() over the co-family matrix, with each
# family's carriers at each step as the sets. A group's share at a step is
# the mean over the matched family's carriers of the share of their strains
# (strain_count()) in its slots; `group_share` is its mean over the steps at
# which the group is present.
posterior_groups <- function(chains, steps, ids, threshold, model) {
  n <- length(ids)
  strains <- lapply(chains, function(chain) {
    vapply(seq_len(n), function(i) as.numeric(strain_count(chain, i, model)),
           numeric(length(chain$carried_clones[[1]])))
  })
  slots <- vector("list", nrow(steps))
  carriers <- vector("list", nrow(steps))
  for (s in seq_len(nrow(steps))) {
    chain <- chains[[steps[s, 1]]]
    family <- chain$clone_family[[steps[s, 2]]]
    held <- lapply(chain$carried_clones, function(clones) family[clones[[steps[s, 2]]]])
    slots[[s]] <- held
    by_family <- unlist(held)
    carriers[[s]] <- lapply(split(rep(seq_len(n), lengths(held)),
                                  factor(by_family, seq_len(max(c(0L, by_family))))),
                            unique)
  }
  sets <- posterior_sets(co_carriage_matrix(chains, n, by_family = TRUE),
                         carriers, n, threshold)
  keep <- sets$keep
  carrying <- sets$carriage > threshold
  share <- vapply(keep, function(k) {
    at <- which(!is.na(sets$matched[, k]))
    mean(vapply(at, function(s) {
      f <- sets$matched[s, k]
      who <- carriers[[s]][[f]]
      in_group <- vapply(slots[[s]][who], function(held) sum(held == f), integer(1))
      mean(in_group / strains[[steps[s, 1]]][steps[s, 2], who])
    }, numeric(1)))
  }, numeric(1))
  rows <- lapply(seq_along(keep), function(g) {
    who <- which(carrying[, keep[g]])
    data.frame(group = rep(g, length(who)), sample_id = ids[who],
               post_carriage = sets$carriage[who, keep[g]], stringsAsFactors = FALSE)
  })
  list(
    groups = data.frame(
      group = seq_along(keep),
      carriers = as.integer(colSums(carrying)[keep]),
      post_present = colMeans(!is.na(sets$matched[, keep, drop = FALSE])),
      group_share = share
    ),
    group_carriers = do.call(rbind, c(list(data.frame(
      group = integer(0), sample_id = character(0), post_carriage = numeric(0),
      stringsAsFactors = FALSE
    )), rows))
  )
}

# Posterior families from the posterior clones, given `matched`, the clone
# id each posterior clone is at each step (NA when absent), and each one's
# carriers. Two posterior clones are linked when they are clones of one
# family (or one clone) in more than `threshold` of the steps, and a
# posterior family is a set of posterior clones linked directly or through
# others. Families are numbered by their number of carriers, largest first,
# then by their first clone.
posterior_families <- function(chains, steps, matched, carriers, threshold) {
  k <- ncol(matched)
  co_family <- matrix(0, k, k)
  for (s in seq_len(nrow(steps))) {
    family <- chains[[steps[s, 1]]]$clone_family[[steps[s, 2]]][matched[s, ]]
    co_family <- co_family + (outer(family, family, "==") %in% TRUE)
  }
  co_family <- co_family / nrow(steps)
  linked <- co_family > threshold
  diag(linked) <- TRUE
  group <- seq_len(k)
  repeat {
    joined <- vapply(seq_len(k), function(i) min(group[linked[i, ]]), integer(1))
    if (identical(joined, group)) break
    group <- joined
  }
  members <- unname(split(seq_len(k), factor(group, unique(group))))
  sizes <- vapply(members, function(m) length(unique(unlist(carriers[m]))), integer(1))
  order_by <- order(-sizes, vapply(members, min, integer(1)))
  members <- members[order_by]
  family <- integer(k)
  for (f in seq_along(members)) family[members[[f]]] <- f
  list(
    family = family,
    families = data.frame(
      family = seq_along(members),
      clones = lengths(members),
      carriers = sizes[order_by],
      post_co_family = vapply(members, function(m) {
        if (length(m) < 2L) NA_real_ else min(co_family[m, m])
      }, numeric(1))
    )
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

# The number of families at step `t` of `chain` holding two or more clones.
families_at_step <- function(chain, t) {
  carriers <- step_carriers(chain, t)
  family <- chain$clone_family[[t]][lengths(carriers) >= 1L]
  sum(tabulate(family) >= 2L)
}

clone_steps_table <- function(chains, families = FALSE) {
  do.call(rbind, lapply(seq_along(chains), function(r) {
    chain <- chains[[r]]
    n_steps <- length(chain$carried_clones[[1]])
    shared <- lapply(seq_len(n_steps), function(t) shared_at_step(chain, t))
    out <- data.frame(
      chain = rep(r, n_steps),
      step = seq_len(n_steps),
      shared_clones = lengths(shared),
      carriers = vapply(shared, function(s) length(unique(unlist(s))), integer(1))
    )
    if (families) {
      out$families <- vapply(seq_len(n_steps), function(t) {
        families_at_step(chain, t)
      }, integer(1))
    }
    out
  }))
}
