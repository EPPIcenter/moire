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
#'      one, the largest over their pairs of clones in the group: with two
#'      parents 1 if both clones are at one parent's side
#'      (`parent_sides`), the group's parent likeness if they are at
#'      opposite sides, and if either is at `*` a half that they take the
#'      same parent's plus a half times the parent likeness, the chance
#'      that the group's two parents are one genome at a locus, which the
#'      fit samples with the group (`parent_likeness_alpha`). So two
#'      members of a sibship of unrelated parents are at about a half, two
#'      of a selfed sibship or a lineage inbred among itself nearer 1, a
#'      sampled parent with its offspring at a half, two half siblings
#'      through one parent at a quarter and through opposite parents near
#'      0, and a member with the offspring of a member and an outsider at
#'      half of either. With `outcross`, two clones of one outcross (offspring of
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
  model <- fit_model(mcmc_results)
  if (!model$clone_sharing) {
    stop("these results were not fit with `clone_sharing = TRUE`")
  }
  require_shared_descent(min_shared_descent)
  mcmc_results <- resolve_store_draw_chains(mcmc_results)
  families <- isTRUE(model$clone_families)
  if (families && model$num_populations > 1L) {
    mcmc_results <- ensure_relabeled(mcmc_results)
  }

  ids <- fit_sample_ids(mcmc_results)
  locus_names <- fit_loci(mcmc_results)
  n <- length(ids)
  populations <- population_route(mcmc_results)
  law <- kin_law(mcmc_results)

  # Pass 1: accumulate pair matrices and per-chain steps over draw blocks,
  # holding at most one Window in memory at a time.
  p1_groups <- draw_blocks(mcmc_results, shared_descent_fields(model), merge_chains)
  chain_ids <- block_group_chain_ids(p1_groups)
  n_groups <- length(p1_groups)
  pair_parts <- vector("list", n_groups)
  step_parts <- list()
  clone_cores_by_group <- vector("list", n_groups)
  group_cores_by_group <- vector("list", n_groups)
  n_steps_by_group <- integer(n_groups)
  is_store <- inherits(mcmc_results, "moire_store")

  for (g in seq_len(n_groups)) {
    p1 <- accumulate_pass1_group(
      p1_groups[[g]], n, families, populations, law, min_shared_descent
    )
    n_steps_by_group[[g]] <- p1$n_steps
    step_parts[[length(step_parts) + 1L]] <- p1$steps

    # Extract maximal-clique cores before allocating the pairs data frame so
    # the logical adjacency matrix and the pairs table do not coexist in RAM.
    linked_cl <- p1$co_carriage > threshold
    diag(linked_cl) <- FALSE
    clone_cores_by_group[[g]] <- maximal_cliques(linked_cl)
    rm(linked_cl)
    if (families) {
      linked_gr <- p1$co_family > threshold
      diag(linked_gr) <- FALSE
      group_cores_by_group[[g]] <- maximal_cliques(linked_gr)
      rm(linked_gr)
    }

    upper <- sample_pairs(n)
    pdf <- build_pairs_df(
      ids, upper, p1$co_carriage, p1$co_family, p1$co_population,
      p1$shared_descent, p1$related, families, populations
    )
    rm(upper, p1)
    if (!merge_chains) {
      pdf$chain <- rep(chain_ids[[g]], nrow(pdf))
    }
    pair_parts[[g]] <- pdf
    if (is_store) gc(FALSE)
  }
  rm(p1_groups)

  pairs <- if (n_groups == 1L) pair_parts[[1L]] else do.call(rbind, pair_parts)
  steps_df <- do.call(rbind, step_parts)
  if (!is.null(steps_df) && nrow(steps_df) > 0L) {
    rownames(steps_df) <- NULL
  }

  # Pass 2 (and rare targeted Pass 3 if maximal-clique cores merge): match
  # cores and accumulate carriage, founders, posterior families and groups.
  posterior <- lapply(seq_len(n_groups), function(g) {
    block_loader <- function(fields) {
      draw_blocks(mcmc_results, fields, merge_chains)[[g]]
    }
    out <- posterior_clones_from_cores(
      clone_cores = clone_cores_by_group[[g]],
      group_cores = if (families) group_cores_by_group[[g]] else list(),
      n_steps = n_steps_by_group[[g]],
      block_loader = block_loader,
      ids = ids,
      locus_names = locus_names,
      threshold = threshold,
      families = families,
      model = model
    )
    if (!merge_chains) {
      out <- lapply(out, function(df) {
        df$chain <- rep(chain_ids[[g]], nrow(df))
        df
      })
    }
    out
  })

  bind <- function(name) do.call(rbind, lapply(posterior, `[[`, name))
  out <- list(
    pairs = pairs,
    steps = steps_df,
    clones = bind("clones"),
    carriers = bind("carriers"),
    founders = bind("founders")
  )
  if (families) {
    out$families <- bind("families")
    out$groups <- bind("groups")
    out$group_carriers <- bind("group_carriers")
    if (population_count(mcmc_results) > 1L) {
      if (nrow(out$families) > 0L) {
        out$families <- family_populations(
          out,
          stream_population_membership(mcmc_results, ids, merge_chains)
        )
      } else {
        out$families$population <- integer(0)
        out$families$post_population <- numeric(0)
      }
    }
  }
  out
}

# Chain fields read by shared-descent and related-pair summaries.
shared_descent_fields <- function(model) {
  families <- isTRUE(model$clone_families)
  parents <- if (is.null(model$group_parents)) 0L else as.integer(model$group_parents)
  c(
    "carried_clones",
    if (model$num_populations > 1L && !isTRUE(model$fixed_labels)) "population_labels",
    if (families) "clone_family",
    if (families && parents == 0L) "group_drift",
    if (families && parents == 2L) "clone_parent_likeness",
    if (isTRUE(model$descent_share)) "clone_descent_share",
    if (isTRUE(model$outcross)) "clone_outcross",
    if (isTRUE(model$parent_sides)) "clone_side"
  )
}

# Chain fields read by summarize_shared_clones().
shared_clone_fields <- function(model) {
  families <- isTRUE(model$clone_families)
  c(
    shared_descent_fields(model),
    "clone_founders",
    if (families) "coi",
    if (families && identical(model$within_host, "co_transmission")) "co_transmitting",
    if (families && model$num_populations > 1L) "population_membership"
  )
}

# Number of steps in one draw block (either from draw_blocks() or a plain chain).
block_n_steps <- function(blk) {
  n <- attr(blk, "n_steps")
  if (!is.null(n)) {
    return(as.integer(n))
  }
  length(blk$carried_clones[[1]])
}

# Normalize either a list of draw-block thunks (from draw_blocks()) or a plain
# list of chains (from legacy internal callers) into a list of thunks.
as_block_stream <- function(blocks) {
  if (!length(blocks)) {
    return(list())
  }
  if (is.function(blocks[[1L]])) {
    return(blocks)
  }
  lapply(seq_along(blocks), function(r) {
    ch <- blocks[[r]]
    force(ch)
    force(r)
    function() {
      if (is.null(attr(ch, "chain"))) {
        attr(ch, "chain") <- as.integer(r)
      }
      if (is.null(attr(ch, "n_steps"))) {
        attr(ch, "n_steps") <- as.integer(length(ch$carried_clones[[1]]))
      }
      ch
    }
  })
}

build_pairs_df <- function(ids, upper, co_carriage, co_family, co_population,
                           shared_descent, related, families, populations) {
  co_car_vec <- co_carriage[upper]
  out <- data.frame(
    sample_1 = ids[upper[, 1]],
    sample_2 = ids[upper[, 2]],
    post_co_carriage = co_car_vec,
    stringsAsFactors = FALSE
  )
  if (families) {
    out$post_co_family <- co_family[upper]
  }
  if (populations) {
    out$post_co_population <- co_population[upper]
  }
  out$post_shared_descent <- if (is.null(shared_descent)) co_car_vec else shared_descent[upper]
  out$post_related <- if (is.null(related)) co_car_vec else related[upper]
  out
}

# Largest square matrix dimension whose 1-based linear indices fit in a 32-bit
# signed integer (`floor(sqrt(.Machine$integer.max))`).
MAX_INT_MATRIX_DIM <- 46340L

# Linear column-major indices into an [n x n] matrix for all ordered pairs
# (u, v) sharing at least one group in `groups` (a list of sample-index
# vectors). Stays sparse so large-cohort accumulation avoids allocating dense
# active-carrier matrices on every step.
group_pair_indices <- function(groups, n) {
  if (!length(groups)) {
    return(integer(0))
  }
  use_dbl <- n > MAX_INT_MATRIX_DIM
  parts <- lapply(groups, function(w) {
    k <- length(w)
    if (k == 0L) {
      return(integer(0))
    }
    if (k == 1L) {
      if (use_dbl) (as.numeric(w) - 1) * n + w else (w - 1L) * n + w
    } else if (use_dbl) {
      rep.int(w, k) + (rep(as.numeric(w), each = k) - 1) * n
    } else {
      rep.int(w, k) + (rep(w, each = k) - 1L) * n
    }
  })
  unique(unlist(parts, use.names = FALSE))
}

# Sparse nonzero (linear index, shared descent) pairs at step `t` for an
# [n x n] matrix, mathematically identical to step_shared_descent().
step_sparse_descent <- function(chain, t, n, active, carried, idx_car, idx_fam,
                                law) {
  if (!law$families) {
    return(list(idx = idx_car, val = rep(1, length(idx_car))))
  }
  if (law$parents == 0L) {
    drift <- chain$group_drift[t]
    only_fam <- idx_fam[!(idx_fam %in% idx_car)]
    return(list(
      idx = c(idx_car, only_fam),
      val = c(rep(max(1, drift), length(idx_car)), rep(drift, length(only_fam)))
    ))
  }

  family <- chain$clone_family[[t]]
  share <- if (isTRUE(law$descent_share)) {
    chain$clone_descent_share[[t]]
  } else {
    rep(law$member_share, length(family))
  }
  outcross <- if (isTRUE(law$outcross)) {
    chain$clone_outcross[[t]]
  } else {
    integer(length(family))
  }
  likeness <- if (law$parents == 2L) {
    chain$clone_parent_likeness[[t]]
  } else {
    numeric(length(family))
  }
  side <- if (isTRUE(law$parent_sides)) {
    chain$clone_side[[t]]
  } else {
    integer(length(family))
  }

  sub <- carried[active]
  clone_ids <- unlist(sub, use.names = FALSE)
  host_ids <- rep(active, lengths(sub))
  use_dbl <- n > MAX_INT_MATRIX_DIM

  idx_parts <- list(idx_car)
  val_parts <- list(rep(1, length(idx_car)))

  for (members in split(seq_along(clone_ids), family[clone_ids])) {
    hosts <- host_ids[members]
    if (length(unique(hosts)) < 2L) {
      next
    }
    cl <- clone_ids[members]
    h <- likeness[cl[1L]]
    s <- side[cl]
    at_side <- outer(s != 0L, s != 0L, "&")
    one_allele <- matrix((1 + (law$parents - 1) * h) / law$parents, length(cl), length(cl))
    one_allele[at_side & outer(s, s, "==")] <- 1
    one_allele[at_side & outer(s, s, "!=")] <- h
    phi <- outer(share[cl], share[cl]) * one_allele
    crossed <- outcross[cl]
    same_block <- outer(crossed, crossed, "==") & outer(crossed > 0L, crossed > 0L, "&")
    phi[same_block] <- pmax(phi[same_block], law$member_share^2 / 2)

    r_h <- hosts[row(phi)]
    c_h <- hosts[col(phi)]
    at_idx <- if (use_dbl) (as.numeric(c_h) - 1) * n + r_h else (c_h - 1L) * n + r_h
    idx_parts[[length(idx_parts) + 1L]] <- at_idx
    val_parts[[length(val_parts) + 1L]] <- as.vector(phi)
  }

  all_idx <- unlist(idx_parts, use.names = FALSE)
  all_val <- unlist(val_parts, use.names = FALSE)
  ord <- order(all_val)
  all_idx <- all_idx[ord]
  all_val <- all_val[ord]
  keep <- !duplicated(all_idx, fromLast = TRUE)
  list(idx = all_idx[keep], val = all_val[keep])
}

# Single streaming pass over one group's draw blocks, accumulating all pair
# matrices (co-carriage, co-family, co-population, shared descent, related) and
# per-chain step counts while keeping at most one Window in memory.
accumulate_pass1_group <- function(blocks, n, families, populations, law,
                                   min_shared_descent) {
  blocks <- as_block_stream(blocks)
  need_separate_descent <- isTRUE(law$families)
  need_separate_related <- need_separate_descent || isTRUE(populations)

  co_car_sum <- matrix(0, n, n)
  co_fam_sum <- if (families) matrix(0, n, n) else NULL
  co_pop_sum <- if (populations) matrix(0, n, n) else NULL
  shared_sum <- if (need_separate_descent) matrix(0, n, n) else NULL
  related_sum <- if (need_separate_related) matrix(0, n, n) else NULL

  n_steps <- 0L
  chain_step_offsets <- integer(0)
  step_parts <- list()

  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    if (n_b == 0L) {
      next
    }
    c_idx <- attr(blk, "chain")
    if (is.null(c_idx)) c_idx <- 1L
    c_key <- as.character(c_idx)
    prev_off <- if (c_key %in% names(chain_step_offsets)) chain_step_offsets[[c_key]] else 0L
    chain_step_offsets[[c_key]] <- prev_off + n_b

    sc_counts <- integer(n_b)
    carrier_counts <- integer(n_b)
    fam_counts <- if (families) integer(n_b) else NULL
    labels <- if (populations) label_matrix(blk) else NULL

    for (t in seq_len(n_b)) {
      carried <- lapply(blk$carried_clones, `[[`, t)
      lens <- lengths(carried)
      active <- which(lens > 0L)

      if (length(active) > 0L) {
        # Per-step shared clone / carrier / family counts
        ids_t <- unlist(carried[active], use.names = FALSE)
        hosts_t <- rep(active, lens[active])
        by_clone <- split(hosts_t, factor(ids_t, seq_len(max(ids_t))))
        uniq_carriers <- lapply(by_clone, unique)
        shared_cl <- uniq_carriers[lengths(uniq_carriers) >= 2L]
        sc_counts[[t]] <- length(shared_cl)
        carrier_counts[[t]] <- if (length(shared_cl)) {
          length(unique(unlist(shared_cl, use.names = FALSE)))
        } else {
          0L
        }

        idx_car <- group_pair_indices(uniq_carriers, n)
        co_car_sum[idx_car] <- co_car_sum[idx_car] + 1

        idx_fam <- NULL
        if (families) {
          fam_t <- blk$clone_family[[t]]
          fam_counts[[t]] <- sum(tabulate(fam_t[lengths(by_clone) >= 1L]) >= 2L)
          by_fam <- lapply(split(hosts_t, fam_t[ids_t]), unique)
          idx_fam <- group_pair_indices(by_fam, n)
          co_fam_sum[idx_fam] <- co_fam_sum[idx_fam] + 1
        }

        if (need_separate_descent || populations) {
          desc <- step_sparse_descent(
            blk, t, n, active, carried, idx_car, idx_fam, law
          )
          if (need_separate_descent) {
            shared_sum[desc$idx] <- shared_sum[desc$idx] + desc$val
          }
          hit_idx <- desc$idx[desc$val >= min_shared_descent]
          if (populations) {
            co_pop <- step_co_population(labels[t, ])
            co_pop_sum <- co_pop_sum + co_pop
            co_pop[hit_idx] <- TRUE
            related_sum <- related_sum + co_pop
          } else if (need_separate_related && length(hit_idx)) {
            related_sum[hit_idx] <- related_sum[hit_idx] + 1
          }
        }
      } else if (populations) {
        co_pop <- step_co_population(labels[t, ])
        co_pop_sum <- co_pop_sum + co_pop
        related_sum <- related_sum + co_pop
      }
    }

    st_df <- data.frame(
      chain = rep(as.integer(c_idx), n_b),
      step = seq.int(prev_off + 1L, prev_off + n_b),
      shared_clones = sc_counts,
      carriers = carrier_counts
    )
    if (families) {
      st_df$families <- fam_counts
    }
    step_parts[[length(step_parts) + 1L]] <- st_df
    n_steps <- n_steps + n_b
    is_win <- !is.na(attr(blk, "window"))
    blk <- NULL
    if (is_win && length(blocks) > 1L) gc(FALSE)
  }
  blk <- NULL

  steps_df <- if (length(step_parts)) {
    do.call(rbind, step_parts)
  } else {
    empty_steps <- data.frame(
      chain = integer(0), step = integer(0),
      shared_clones = integer(0), carriers = integer(0)
    )
    if (families) empty_steps$families <- integer(0)
    empty_steps
  }

  denom <- if (n_steps > 0L) n_steps else 0
  list(
    n_steps = n_steps,
    co_carriage = co_car_sum / denom,
    co_family = if (families) co_fam_sum / denom else NULL,
    co_population = if (populations) co_pop_sum / denom else NULL,
    shared_descent = if (need_separate_descent) shared_sum / denom else NULL,
    related = if (need_separate_related) related_sum / denom else NULL,
    steps = steps_df
  )
}

# Stream sample population membership means over draw blocks (matching
# summarize_population_membership() without loading all steps at once).
stream_population_membership <- function(mcmc_results, ids, merge_chains) {
  n <- length(ids)
  k_pop <- as.integer(population_count(mcmc_results))
  groups <- draw_blocks(mcmc_results, "population_membership", merge_chains)
  chain_ids <- block_group_chain_ids(groups)
  parts <- lapply(seq_along(groups), function(g) {
    chain_sums <- list()
    chain_counts <- integer(0)
    for (load_block in groups[[g]]) {
      blk <- NULL
      blk <- load_block()
      n_b <- block_n_steps(blk)
      if (n_b == 0L) next
      c_key <- as.character(attr(blk, "chain"))
      if (!c_key %in% names(chain_sums)) {
        chain_sums[[c_key]] <- matrix(0, nrow = n, ncol = k_pop)
        chain_counts[[c_key]] <- 0L
      }
      blk_sum <- t(vapply(blk$population_membership, function(per_sample) {
        Reduce(`+`, per_sample)
      }, numeric(k_pop)))
      chain_sums[[c_key]] <- chain_sums[[c_key]] + blk_sum
      chain_counts[[c_key]] <- chain_counts[[c_key]] + n_b
    }
    blk <- NULL
    if (!length(chain_sums)) {
      df <- data.frame(
        sample_id = rep(ids, times = k_pop),
        population = rep(seq_len(k_pop), each = n),
        post_prob = rep(NA_real_, n * k_pop),
        modal = rep(NA, n * k_pop),
        stringsAsFactors = FALSE
      )
      if (!merge_chains) {
        df$chain <- rep(chain_ids[[g]], nrow(df))
      }
      return(df)
    }
    probs <- Reduce(`+`, lapply(names(chain_sums), function(c_key) {
      chain_sums[[c_key]] / chain_counts[[c_key]]
    })) / length(chain_sums)
    modal <- apply(probs, 1L, which.max)
    df <- data.frame(
      sample_id = rep(ids, times = k_pop),
      population = rep(seq_len(k_pop), each = n),
      post_prob = as.vector(probs),
      modal = as.vector(probs == probs[cbind(seq_along(modal), modal)]),
      stringsAsFactors = FALSE
    )
    if (!merge_chains) {
      df$chain <- rep(chain_ids[[g]], nrow(df))
    }
    df
  })
  if (length(parts) == 1L) parts[[1L]] else do.call(rbind, parts)
}

# summarize_shared_clones()'s `pairs` table: one row per pair of samples,
# with the share of steps at which they carry one clone, clones of one
# related group and (through populations) are in one population, their mean
# shared descent, and the share of steps at which they are related.
shared_clone_pairs <- function(mcmc_results, merge_chains = TRUE, min_shared_descent = 0.3) {
  model <- fit_model(mcmc_results)
  law <- kin_law(mcmc_results)
  ids <- fit_sample_ids(mcmc_results)
  n <- length(ids)
  upper <- sample_pairs(n)
  families <- isTRUE(model$clone_families)
  populations <- population_route(mcmc_results)
  groups <- draw_blocks(mcmc_results, shared_descent_fields(model), merge_chains)
  chain_ids <- block_group_chain_ids(groups)
  parts <- lapply(seq_along(groups), function(g) {
    p1 <- accumulate_pass1_group(
      groups[[g]], n, families, populations, law, min_shared_descent
    )
    out <- build_pairs_df(
      ids, upper, p1$co_carriage, p1$co_family, p1$co_population,
      p1$shared_descent, p1$related, families, populations
    )
    if (!merge_chains) {
      out$chain <- rep(chain_ids[[g]], nrow(out))
    }
    out
  })
  if (length(parts) == 1L) parts[[1L]] else do.call(rbind, parts)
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
  if (n < 2L) {
    return(matrix(integer(0), nrow = 0L, ncol = 2L))
  }
  counts <- seq.int(n - 1L, 1L, by = -1L)
  cbind(
    row = rep.int(seq_len(n - 1L), counts),
    col = sequence(counts, from = seq.int(2L, n))
  )
}

# Steps of all `chains` in order, as (chain, step) pairs.
chain_steps <- function(chains) {
  do.call(rbind, lapply(seq_along(chains), function(r) {
    n_steps <- length(chains[[r]]$carried_clones[[1]])
    cbind(rep(r, n_steps), seq_len(n_steps))
  }))
}

# The share of steps at which each pair of samples carries one clone, or with
# `by_family`, clones of one clone family. Accumulates over draw blocks or a
# list of chains.
co_carriage_matrix <- function(chains, n, by_family = FALSE) {
  blocks <- as_block_stream(chains)
  total <- matrix(0, n, n)
  n_steps <- 0L
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    for (t in seq_len(n_b)) {
      carried <- lapply(blk$carried_clones, `[[`, t)
      lens <- lengths(carried)
      active <- which(lens > 0L)
      if (!length(active)) next
      ids_t <- unlist(carried[active], use.names = FALSE)
      hosts_t <- rep(active, lens[active])
      keys <- if (by_family) blk$clone_family[[t]][ids_t] else ids_t
      groups <- lapply(split(hosts_t, keys), unique)
      idx <- group_pair_indices(groups, n)
      if (length(idx)) {
        total[idx] <- total[idx] + 1
      }
    }
    n_steps <- n_steps + n_b
  }
  blk <- NULL
  total / n_steps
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

# Logical [sample x sample] matrix of pairs related by any route at step `t`
# of one draw block (or chain): the single definition shared by
# related_at_step() / related_matrix() and streamed summarize_kin_rates().
step_related <- function(block, t, n, by_family, labels = NULL, law = NULL,
                         min_shared_descent = 0.3) {
  related <- if (is.null(law)) {
    step_co_carriage(block, t, n, by_family)
  } else {
    step_shared_descent(block, t, n, law) >= min_shared_descent
  }
  if (!is.null(labels)) {
    related <- related | step_co_population(labels[t, ])
  }
  related
}

# A function(chain, t, r) giving the logical [sample x sample] matrix of
# pairs related by any route at step t of chain r of `chains`: the per-step
# indicator that related_matrix() averages.
related_at_step <- function(chains, n, by_family, populations, law = NULL,
                            min_shared_descent = 0.3) {
  labels <- if (populations) lapply(chains, label_matrix)
  function(chain, t, r) {
    step_related(
      chain, t, n, by_family,
      labels = if (populations) labels[[r]] else NULL,
      law = law,
      min_shared_descent = min_shared_descent
    )
  }
}

# The mean over the steps of `chains` (or draw blocks) of each pair's shared
# descent (`shared`) and of whether it is related (`related`: related_at_step's
# indicator), each step's shared descent taken once for both.
descent_matrices <- function(chains, n, populations, law, min_shared_descent) {
  blocks <- as_block_stream(chains)
  shared <- matrix(0, n, n)
  related <- matrix(0, n, n)
  n_steps <- 0L
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    labels <- if (populations) label_matrix(blk) else NULL
    for (t in seq_len(n_b)) {
      carried <- lapply(blk$carried_clones, `[[`, t)
      lens <- lengths(carried)
      active <- which(lens > 0L)
      if (length(active) > 0L) {
        ids_t <- unlist(carried[active], use.names = FALSE)
        hosts_t <- rep(active, lens[active])
        idx_car <- group_pair_indices(lapply(split(hosts_t, ids_t), unique), n)
        idx_fam <- if (isTRUE(law$families) && law$parents == 0L) {
          group_pair_indices(lapply(split(hosts_t, blk$clone_family[[t]][ids_t]), unique), n)
        } else {
          NULL
        }
        desc <- step_sparse_descent(blk, t, n, active, carried, idx_car, idx_fam, law)
        shared[desc$idx] <- shared[desc$idx] + desc$val
        hit_idx <- desc$idx[desc$val >= min_shared_descent]
        if (populations) {
          co_pop <- step_co_population(labels[t, ])
          co_pop[hit_idx] <- TRUE
          related <- related + co_pop
        } else if (length(hit_idx)) {
          related[hit_idx] <- related[hit_idx] + 1
        }
      } else if (populations) {
        related <- related + step_co_population(labels[t, ])
      }
    }
    n_steps <- n_steps + n_b
  }
  blk <- NULL
  list(shared = shared / n_steps, related = related / n_steps)
}

require_shared_descent <- function(value) {
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value <= 0 || value > 1) {
    stop("`min_shared_descent` must be a single number in (0, 1]", call. = FALSE)
  }
}

# What two clones of one related group share under a fit's founder law:
# whether it has related groups, their number of parents (0 for group
# tables), which optional founder-law layers ran, and a member's descent share.
kin_law <- function(mcmc_results) {
  model <- fit_model(mcmc_results)
  list(
    families = isTRUE(model$clone_families),
    parents = as.integer(model$group_parents),
    descent_share = isTRUE(model$descent_share),
    outcross = isTRUE(model$outcross),
    parent_sides = isTRUE(model$parent_sides),
    member_share = 1 - mcmc_results$sampler_args$parent_mismatch_rate
  )
}

# Each pair of samples' shared descent at step t, [sample x sample]: 1 if
# they share a clone; otherwise, for their clones of one related group, the
# chance that both carry one allele by descent at a locus, the largest
# over their pairs of clones in their groups in common. Under the parent
# law that is the product of the two clones' descent shares (a member's
# for every clone without descent shares; an outcross clone's is half a
# member's, as the chain records it) times the chance that the parents'
# alleles they take are one (model.tex, eq:shared-descent): with two
# parents and sides (`clone_side`), 1 for one side, the group's parent
# likeness h (`clone_parent_likeness`) for opposite sides, and (1 + h) / 2
# if either is at *; with three parents 1 / 3. Two clones of one outcross
# (ADR-0017, step 8) share the group's side or their outsider, each with a
# half of a member's share: the member's share squared over two, whatever
# the group's parents. Under group tables it is the group drift.
step_shared_descent <- function(chain, t, n, law) {
  out <- matrix(0, n, n)
  carried <- lapply(chain$carried_clones, `[[`, t)
  lens <- lengths(carried)
  active <- which(lens > 0L)
  if (!length(active)) {
    return(out)
  }
  ids_t <- unlist(carried[active], use.names = FALSE)
  hosts_t <- rep(active, lens[active])
  idx_car <- group_pair_indices(lapply(split(hosts_t, ids_t), unique), n)
  idx_fam <- if (isTRUE(law$families) && law$parents == 0L) {
    group_pair_indices(lapply(split(hosts_t, chain$clone_family[[t]][ids_t]), unique), n)
  } else {
    NULL
  }
  desc <- step_sparse_descent(chain, t, n, active, carried, idx_car, idx_fam, law)
  out[desc$idx] <- desc$val
  out
}

# The share of steps at which each pair of samples shares a population other
# than the main one. Accumulates over draw blocks or a list of chains.
co_population_matrix <- function(chains) {
  blocks <- as_block_stream(chains)
  total <- 0
  n_steps <- 0L
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    if (n_b == 0L) next
    labels <- label_matrix(blk)
    for (t in seq_len(n_b)) {
      total <- total + step_co_population(labels[t, ])
    }
    n_steps <- n_steps + n_b
  }
  blk <- NULL
  total / n_steps
}

# The mean over the steps of `chains` (or draw blocks) of
# `pair_matrix(chain, t, r)`, a logical [sample x sample] matrix at step t of
# block r.
share_of_steps <- function(chains, pair_matrix) {
  blocks <- as_block_stream(chains)
  total <- 0
  n_steps <- 0L
  for (r in seq_along(blocks)) {
    blk <- NULL
    blk <- blocks[[r]]()
    n_b <- block_n_steps(blk)
    for (t in seq_len(n_b)) {
      total <- total + pair_matrix(blk, t, r)
    }
    n_steps <- n_steps + n_b
  }
  blk <- NULL
  total / n_steps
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

# Posterior clones from draw blocks (or a list of chains). Computes co-carriage
# (and co-family when `families`) if not already supplied from Pass 1, then
# delegates to posterior_clones_from_cores() for Pass 2 (+ rare Pass 3 on core
# merges).
posterior_clones <- function(chains, ids, locus_names, threshold,
                             families = FALSE, model = NULL) {
  blocks <- as_block_stream(chains)
  n <- length(ids)
  co_car <- co_carriage_matrix(blocks, n)
  linked_cl <- co_car > threshold
  diag(linked_cl) <- FALSE
  clone_cores <- maximal_cliques(linked_cl)

  group_cores <- list()
  if (families) {
    co_fam <- co_carriage_matrix(blocks, n, by_family = TRUE)
    linked_gr <- co_fam > threshold
    diag(linked_gr) <- FALSE
    group_cores <- maximal_cliques(linked_gr)
  }

  n_steps <- 0L
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_steps <- n_steps + block_n_steps(blk)
  }
  blk <- NULL

  posterior_clones_from_cores(
    clone_cores = clone_cores,
    group_cores = group_cores,
    n_steps = n_steps,
    block_loader = function(fields) blocks,
    ids = ids,
    locus_names = locus_names,
    threshold = threshold,
    families = families,
    model = model
  )
}

# Select a maximal set of vertex-disjoint pairs (a < b) from the strict
# upper-triangular logical matrix `same`, starting from `match(TRUE, same)`
# (column-major order) so disjoint merges resolve in one targeted pass while
# preserving exact sequential merge order.
select_disjoint_merge_pairs <- function(same) {
  m <- nrow(same)
  hits <- which(same)
  if (!length(hits)) {
    return(list())
  }
  used <- logical(m)
  pairs <- list()
  for (idx in hits) {
    a <- (idx - 1L) %% m + 1L
    b <- (idx - 1L) %/% m + 1L
    if (!used[[a]] && !used[[b]]) {
      pairs[[length(pairs) + 1L]] <- c(a, b)
      used[[a]] <- TRUE
      used[[b]] <- TRUE
    }
  }
  pairs
}

# Stream one pass over `blocks` matching `clone_cores` and/or `group_cores`,
# accumulating carriage counts, founder allele counts, per-step clone family
# IDs, and group shares while holding at most one Window in memory.
run_core_pass <- function(blocks, clone_cores, group_cores, n, n_steps, n_loci,
                          families, model) {
  n_cl <- length(clone_cores)
  n_gr <- length(group_cores)
  has_cl <- n_cl > 0L
  has_gr <- families && n_gr > 0L
  is_co_tx <- !is.null(model) && identical(model$within_host, "co_transmission")

  cl_matched <- if (has_cl) matrix(NA_integer_, nrow = n_steps, ncol = n_cl) else NULL
  cl_carriage <- if (has_cl) matrix(0L, nrow = n, ncol = n_cl) else NULL
  cl_founders <- if (has_cl) {
    lapply(seq_len(n_cl), function(...) lapply(seq_len(n_loci), function(...) integer(0)))
  } else {
    NULL
  }
  cl_fam_id <- if (has_cl && families) {
    matrix(NA_integer_, nrow = n_steps, ncol = n_cl)
  } else {
    NULL
  }

  gr_matched <- if (has_gr) matrix(NA_integer_, nrow = n_steps, ncol = n_gr) else NULL
  gr_carriage <- if (has_gr) matrix(0L, nrow = n, ncol = n_gr) else NULL
  gr_share_sum <- if (has_gr) numeric(n_gr) else NULL
  gr_present <- if (has_gr) integer(n_gr) else NULL

  offset <- 0L
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    if (n_b == 0L) {
      next
    }
    step_idx <- seq.int(offset + 1L, offset + n_b)

    if (has_cl) {
      blk_carriers <- lapply(seq_len(n_b), function(t) step_carriers(blk, t))
      blk_index <- set_index(blk_carriers, n)
      blk_matched <- match_cores(clone_cores, blk_index)
      cl_matched[step_idx, ] <- blk_matched
      for (k in seq_len(n_cl)) {
        at <- which(!is.na(blk_matched[, k]))
        if (!length(at)) next
        code <- (at - 1) * blk_index$width + blk_matched[at, k]
        from <- blk_index$code_start[code]
        held <- blk_index$members[sequence(blk_index$code_start[code + 1L] - from, from + 1L)]
        cl_carriage[, k] <- cl_carriage[, k] + tabulate(held, n)

        drawn <- vapply(at, function(t) {
          blk$clone_founders[[t]][, blk_matched[t, k]]
        }, integer(n_loci))
        drawn <- matrix(drawn, nrow = n_loci)
        for (l in seq_len(n_loci)) {
          vals <- drawn[l, ]
          mx <- max(vals)
          cur <- cl_founders[[k]][[l]]
          if (mx > length(cur)) {
            length(cur) <- mx
            cur[is.na(cur)] <- 0L
          }
          cl_founders[[k]][[l]] <- cur + tabulate(vals, length(cur))
        }
      }
      if (families) {
        for (t in seq_len(n_b)) {
          m_t <- blk_matched[t, ]
          if (any(!is.na(m_t))) {
            cl_fam_id[offset + t, ] <- blk$clone_family[[t]][m_t]
          }
        }
      }
    }

    if (has_gr) {
      blk_slots <- vector("list", n_b)
      blk_fam_carriers <- vector("list", n_b)
      for (t in seq_len(n_b)) {
        fam_t <- blk$clone_family[[t]]
        held_t <- lapply(blk$carried_clones, function(clones) fam_t[clones[[t]]])
        blk_slots[[t]] <- held_t
        by_fam <- unlist(held_t, use.names = FALSE)
        blk_fam_carriers[[t]] <- lapply(
          split(rep(seq_len(n), lengths(held_t)),
                factor(by_fam, seq_len(max(c(0L, by_fam))))),
          unique
        )
      }
      gr_index <- set_index(blk_fam_carriers, n)
      blk_gr_matched <- match_cores(group_cores, gr_index)
      gr_matched[step_idx, ] <- blk_gr_matched
      for (k in seq_len(n_gr)) {
        at <- which(!is.na(blk_gr_matched[, k]))
        if (!length(at)) next
        code <- (at - 1) * gr_index$width + blk_gr_matched[at, k]
        from <- gr_index$code_start[code]
        held <- gr_index$members[sequence(gr_index$code_start[code + 1L] - from, from + 1L)]
        gr_carriage[, k] <- gr_carriage[, k] + tabulate(held, n)
        for (t in at) {
          f <- blk_gr_matched[t, k]
          who <- blk_fam_carriers[[t]][[f]]
          in_group <- vapply(blk_slots[[t]][who], function(h) sum(h == f), integer(1))
          strains_who <- vapply(who, function(i) {
            as.numeric(blk$coi[[i]][[t]] + if (is_co_tx) blk$co_transmitting[[i]][[t]] else 0L)
          }, numeric(1))
          gr_share_sum[k] <- gr_share_sum[k] + mean(in_group / strains_who)
          gr_present[k] <- gr_present[k] + 1L
        }
      }
    }

    offset <- offset + n_b
    is_win <- !is.na(attr(blk, "window"))
    blk <- NULL
    if (is_win && length(blocks) > 1L) gc(FALSE)
  }
  blk <- NULL

  list(
    cl_matched = cl_matched,
    cl_carriage = cl_carriage,
    cl_founders = cl_founders,
    cl_fam_id = cl_fam_id,
    gr_matched = gr_matched,
    gr_carriage = gr_carriage,
    gr_share_sum = gr_share_sum,
    gr_present = gr_present
  )
}

# Build posterior clones, carriers, founders, and (when `families`) posterior
# families, groups and group_carriers from Pass 1's maximal-clique cores.
# Makes one streaming pass (Pass 2) when no cores merge, plus a targeted 3rd
# pass only when cores merge and must be re-matched.
posterior_clones_from_cores <- function(clone_cores, group_cores, n_steps,
                                        block_loader, ids, locus_names,
                                        threshold, families = FALSE,
                                        model = NULL) {
  n <- length(ids)
  n_loci <- length(locus_names)
  has_cl <- length(clone_cores) > 0L
  has_gr <- families && length(group_cores) > 0L

  if (!has_cl && !has_gr) {
    out <- list(
      clones = data.frame(
        clone = integer(0), carriers = integer(0), post_present = numeric(0)
      ),
      carriers = empty_carriers(),
      founders = empty_founders()
    )
    if (families) {
      out$clones$family <- integer(0)
      out$families <- data.frame(
        family = integer(0), clones = integer(0),
        carriers = integer(0), post_co_family = numeric(0)
      )
      out$groups <- data.frame(
        group = integer(0), carriers = integer(0),
        post_present = numeric(0), group_share = numeric(0)
      )
      out$group_carriers <- empty_group_carriers()
    }
    return(out)
  }

  is_co_tx <- !is.null(model) && identical(model$within_host, "co_transmission")
  pass_fields <- function(need_cl, need_gr) {
    c(
      "carried_clones",
      if (need_cl) "clone_founders",
      if (families && (need_cl || need_gr)) "clone_family",
      if (need_gr) "coi",
      if (need_gr && is_co_tx) "co_transmitting"
    )
  }

  # Pass 2: match all initial cores and optimistically accumulate statistics.
  p2 <- run_core_pass(
    blocks = block_loader(pass_fields(has_cl, has_gr)),
    clone_cores = clone_cores,
    group_cores = group_cores,
    n = n,
    n_steps = n_steps,
    n_loci = n_loci,
    families = families,
    model = model
  )

  cl_matched <- p2$cl_matched
  cl_carriage <- p2$cl_carriage
  cl_founders <- p2$cl_founders
  cl_fam_id <- p2$cl_fam_id
  gr_matched <- p2$gr_matched
  gr_carriage <- p2$gr_carriage
  gr_share_sum <- p2$gr_share_sum
  gr_present <- p2$gr_present

  same_cl <- if (has_cl) {
    matched_together(cl_matched) > threshold * n_steps
  } else {
    matrix(FALSE, 0L, 0L)
  }
  merged_cl <- logical(length(clone_cores))

  same_gr <- if (has_gr) {
    matched_together(gr_matched) > threshold * n_steps
  } else {
    matrix(FALSE, 0L, 0L)
  }
  merged_gr <- logical(length(group_cores))

  # Rare targeted Pass 3 (and further rounds only on multi-step cascades):
  # re-match merged cores in column-major sequential order.
  while (any(same_cl) || any(same_gr)) {
    cl_pairs <- select_disjoint_merge_pairs(same_cl)
    gr_pairs <- select_disjoint_merge_pairs(same_gr)
    cand_cl <- lapply(cl_pairs, function(p) sort(union(clone_cores[[p[1L]]], clone_cores[[p[2L]]])))
    cand_gr <- lapply(gr_pairs, function(p) sort(union(group_cores[[p[1L]]], group_cores[[p[2L]]])))

    p3 <- run_core_pass(
      blocks = block_loader(pass_fields(length(cand_cl) > 0L, length(cand_gr) > 0L)),
      clone_cores = cand_cl,
      group_cores = cand_gr,
      n = n,
      n_steps = n_steps,
      n_loci = n_loci,
      families = families,
      model = model
    )

    n_cl_total <- length(clone_cores)
    for (j in seq_along(cl_pairs)) {
      a <- cl_pairs[[j]][1L]
      b <- cl_pairs[[j]][2L]
      expected_idx <- (b - 1L) * n_cl_total + a
      if (j > 1L && !identical(match(TRUE, same_cl), expected_idx)) {
        break
      }
      clone_cores[[a]] <- cand_cl[[j]]
      merged_cl[b] <- TRUE
      cl_matched[, b] <- NA_integer_
      cl_matched[, a] <- p3$cl_matched[, j]
      cl_carriage[, a] <- p3$cl_carriage[, j]
      cl_founders[[a]] <- p3$cl_founders[[j]]
      if (families) {
        cl_fam_id[, b] <- NA_integer_
        cl_fam_id[, a] <- p3$cl_fam_id[, j]
      }
      same_cl[b, ] <- FALSE
      same_cl[, b] <- FALSE
      with_a <- colSums(cl_matched == cl_matched[, a], na.rm = TRUE) > threshold * n_steps
      same_cl[a, ] <- with_a & seq_len(n_cl_total) > a
      same_cl[, a] <- with_a & seq_len(n_cl_total) < a
    }

    n_gr_total <- length(group_cores)
    for (j in seq_along(gr_pairs)) {
      a <- gr_pairs[[j]][1L]
      b <- gr_pairs[[j]][2L]
      expected_idx <- (b - 1L) * n_gr_total + a
      if (j > 1L && !identical(match(TRUE, same_gr), expected_idx)) {
        break
      }
      group_cores[[a]] <- cand_gr[[j]]
      merged_gr[b] <- TRUE
      gr_matched[, b] <- NA_integer_
      gr_matched[, a] <- p3$gr_matched[, j]
      gr_carriage[, a] <- p3$gr_carriage[, j]
      gr_share_sum[a] <- p3$gr_share_sum[j]
      gr_present[a] <- p3$gr_present[j]
      same_gr[b, ] <- FALSE
      same_gr[, b] <- FALSE
      with_a <- colSums(gr_matched == gr_matched[, a], na.rm = TRUE) > threshold * n_steps
      same_gr[a, ] <- with_a & seq_len(n_gr_total) > a
      same_gr[, a] <- with_a & seq_len(n_gr_total) < a
    }
  }

  # Assemble clone tables
  if (has_cl) {
    surv_cl <- which(!merged_cl)
    cl_matched <- cl_matched[, surv_cl, drop = FALSE]
    carriage <- matrix(cl_carriage[, surv_cl, drop = FALSE] / n_steps, nrow = n)
    cl_founders <- cl_founders[surv_cl]
    if (families) {
      cl_fam_id <- cl_fam_id[, surv_cl, drop = FALSE]
    }
    carrying <- carriage > threshold
    keep <- which(colSums(carrying) >= 2L)
    first <- vapply(keep, function(k) which(carrying[, k])[1L], integer(1))
    keep <- keep[order(-colSums(carrying)[keep], first)]

    clones <- data.frame(
      clone = seq_along(keep),
      carriers = as.integer(colSums(carrying)[keep]),
      post_present = colMeans(!is.na(cl_matched[, keep, drop = FALSE]))
    )
    carrier_rows <- lapply(seq_along(keep), function(c) {
      who <- which(carrying[, keep[c]])
      data.frame(
        clone = rep(c, length(who)),
        sample_id = ids[who],
        post_carriage = carriage[who, keep[c]],
        stringsAsFactors = FALSE
      )
    })
    loci <- seq_len(n_loci)
    founder_rows <- lapply(seq_along(keep), function(c) {
      k <- keep[c]
      n_pres <- sum(!is.na(cl_matched[, k]))
      counts <- cl_founders[[k]]
      data.frame(
        clone = rep(c, n_loci),
        locus = locus_names[loci],
        founder = vapply(counts, which.max, integer(1)),
        post_founder = vapply(counts, max, integer(1)) / n_pres,
        stringsAsFactors = FALSE
      )
    })
    out <- list(
      clones = clones,
      carriers = do.call(rbind, c(list(empty_carriers()), carrier_rows)),
      founders = do.call(rbind, c(list(empty_founders()), founder_rows))
    )
  } else {
    keep <- integer(0)
    carrying <- matrix(FALSE, nrow = n, ncol = 0L)
    out <- list(
      clones = data.frame(
        clone = integer(0), carriers = integer(0), post_present = numeric(0)
      ),
      carriers = empty_carriers(),
      founders = empty_founders()
    )
  }

  if (families) {
    fam_mat <- if (has_cl) {
      cl_fam_id[, keep, drop = FALSE]
    } else {
      matrix(NA_integer_, nrow = n_steps, ncol = 0L)
    }
    family <- posterior_families_from_ids(
      fam_mat,
      lapply(keep, function(k) which(carrying[, k])),
      threshold
    )
    out$clones$family <- family$family
    out$families <- family$families

    if (has_gr) {
      surv_gr <- which(!merged_gr)
      gr_matched <- gr_matched[, surv_gr, drop = FALSE]
      g_carriage <- matrix(gr_carriage[, surv_gr, drop = FALSE] / n_steps, nrow = n)
      gr_share_sum <- gr_share_sum[surv_gr]
      gr_present <- gr_present[surv_gr]
      g_carrying <- g_carriage > threshold
      g_keep <- which(colSums(g_carrying) >= 2L)
      g_first <- vapply(g_keep, function(k) which(g_carrying[, k])[1L], integer(1))
      g_keep <- g_keep[order(-colSums(g_carrying)[g_keep], g_first)]

      share <- if (length(g_keep)) {
        gr_share_sum[g_keep] / gr_present[g_keep]
      } else {
        numeric(0)
      }
      g_rows <- lapply(seq_along(g_keep), function(g) {
        who <- which(g_carrying[, g_keep[g]])
        data.frame(
          group = rep(g, length(who)),
          sample_id = ids[who],
          post_carriage = g_carriage[who, g_keep[g]],
          stringsAsFactors = FALSE
        )
      })
      out$groups <- data.frame(
        group = seq_along(g_keep),
        carriers = as.integer(colSums(g_carrying)[g_keep]),
        post_present = colMeans(!is.na(gr_matched[, g_keep, drop = FALSE])),
        group_share = share
      )
      out$group_carriers <- do.call(rbind, c(list(empty_group_carriers()), g_rows))
    } else {
      out$groups <- data.frame(
        group = integer(0), carriers = integer(0),
        post_present = numeric(0), group_share = numeric(0)
      )
      out$group_carriers <- empty_group_carriers()
    }
  }
  out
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
  if (!length(cores)) {
    return(matrix(NA_integer_, nrow = index$n_steps, ncol = 0L))
  }
  res <- vapply(cores, function(core) {
    from <- index$sample_start[core]
    held <- rle(sort(index$codes[sequence(index$sample_start[core + 1L] - from, from + 1)]))
    most <- held$values[held$lengths > length(core) / 2]
    step <- (most - 1) %/% index$width + 1
    first <- !duplicated(step)
    out <- rep(NA_integer_, index$n_steps)
    out[step[first]] <- as.integer((most[first] - 1) %% index$width + 1)
    out
  }, integer(index$n_steps))
  matrix(res, nrow = index$n_steps, ncol = length(cores))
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

# Posterior families from per-step family IDs `fam_ids` [n_steps x k], where
# `fam_ids[s, c]` is the family ID of posterior clone `c` at step `s` (NA when
# absent), and each clone's `carriers`. Two posterior clones are linked when
# they are clones of one family (or one clone) in more than `threshold` of the
# steps, and a posterior family is a connected component.
posterior_families_from_ids <- function(fam_ids, carriers, threshold) {
  k <- ncol(fam_ids)
  n_steps <- nrow(fam_ids)
  co_family <- matrix(0, k, k)
  if (k > 0L && n_steps > 0L) {
    for (s in seq_len(n_steps)) {
      family <- fam_ids[s, ]
      co_family <- co_family + (outer(family, family, "==") %in% TRUE)
    }
    co_family <- co_family / n_steps
  }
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

empty_group_carriers <- function() {
  data.frame(group = integer(0), sample_id = character(0),
             post_carriage = numeric(0), stringsAsFactors = FALSE)
}

# Every maximal set of vertices all linked to one another in the symmetric
# logical matrix `linked`, with at least two vertices (Bron-Kerbosch with a
# pivot).
maximal_cliques <- function(linked) {
  active <- which(rowSums(linked) > 0L)
  if (length(active) < 2L) {
    return(list())
  }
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
  extend(integer(0), active, integer(0))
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
  blocks <- as_block_stream(chains)
  offsets <- integer(0)
  parts <- list()
  for (load_block in blocks) {
    blk <- NULL
    blk <- load_block()
    n_b <- block_n_steps(blk)
    if (n_b == 0L) next
    c_idx <- attr(blk, "chain")
    if (is.null(c_idx)) c_idx <- 1L
    c_key <- as.character(c_idx)
    prev_off <- if (c_key %in% names(offsets)) offsets[[c_key]] else 0L
    offsets[[c_key]] <- prev_off + n_b

    shared <- lapply(seq_len(n_b), function(t) shared_at_step(blk, t))
    out <- data.frame(
      chain = rep(as.integer(c_idx), n_b),
      step = seq.int(prev_off + 1L, prev_off + n_b),
      shared_clones = lengths(shared),
      carriers = vapply(shared, function(s) length(unique(unlist(s))), integer(1))
    )
    if (families) {
      out$families <- vapply(seq_len(n_b), function(t) {
        families_at_step(blk, t)
      }, integer(1))
    }
    parts[[length(parts) + 1L]] <- out
  }
  blk <- NULL
  if (!length(parts)) {
    empty <- data.frame(
      chain = integer(0), step = integer(0),
      shared_clones = integer(0), carriers = integer(0)
    )
    if (families) empty$families <- integer(0)
    return(empty)
  }
  res <- do.call(rbind, parts)
  rownames(res) <- NULL
  res
}
