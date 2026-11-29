# free_origin (ADR-0017, step 4): each related group has an origin, a site
# drawn uniformly, whose table its founders come from, whatever sites its
# carriers are at. site_freqs fixes the sites' tables.

origin_probe_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 1, num_samples = 3, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}

# Two sites with distinct tables, so that a wrong origin draw shows.
origin_probe_args <- function(data, ...) {
  probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 2L,
    population_labels = setNames(c(1L, 1L, 2L), data$sample_ids),
    group_parents = 2L, free_origin = TRUE,
    # Every clone a member: descent shares, with their levels enumerated,
    # are test-descent-share.R's.
    descent_share = FALSE,
    # Every side at * (the law before sides): test-clone-slot-conditional-sides.R
    # enumerates them.
    parent_sides = FALSE,
    site_freqs = list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7))), ...
  )
}

chisq_p <- function(prob, count) {
  expected <- prob * sum(count)
  big <- expected >= 5
  obs <- c(count[big], sum(count[!big]))
  ex <- c(expected[big], sum(expected[!big]))
  stats::pchisq(sum((obs - ex)^2 / ex), length(obs) - 1, lower.tail = FALSE)
}

# The states pooled by how many clones arose at each site, where a wrong
# origin draw shows most.
origin_margin_p <- function(res) {
  at <- function(d) lengths(regmatches(res$key, gregexpr(paste0("@", d), res$key)))
  g <- paste(at(0), at(1))
  chisq_p(tapply(res$prob, g, sum), tapply(res$count, g, sum))
}

# The clone moves against the exact posterior over the clone state, the
# origins included (clone_slot_probe): a clone's carriers may sit at any
# site, and each family, or while families are held each clone, has an
# origin with prior 1 / D. A uniform origin draw in place of the
# conditional fails every move that draws one at p near 0.
test_that("the clone moves keep the posterior with free origins", {
  data <- origin_probe_data()
  for (hold in c(FALSE, TRUE)) {
    moves <- c("slots", "founders", "families", if (!hold) "split_merge", "all")
    for (move in moves) {
      res <- moire:::clone_slot_probe(origin_probe_args(data),
        coi = c(2L, 2L, 1L), z = c(0L, 0L, 1L),
        latent = list(list(c(0L, 1L)), list(c(0L, 2L)), list(1L)),
        rho = 0.9, gamma = 3, eta = 0.2, draws = 30000L, move = move, xi = 0.6,
        hold_families = hold
      )
      label <- paste(move, if (hold) "held" else "")
      expect_lt(res$joint_spread, 1e-3, label = label)
      expect_lt(res$drift, 1e-3, label = label)
      expect_identical(res$outside, 0L, label = label)
      expect_gt(res$moved, 1000L, label = label)
      expect_gt(chisq_p(res$prob, res$count), 1e-4, label = label)
      expect_gt(origin_margin_p(res), 1e-4, label = label)
    }
  }
})

test_that("free_origin and site_freqs are checked and recorded", {
  data <- origin_probe_data()
  labels <- setNames(c(1L, 1L, 2L), data$sample_ids)
  r <- moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                                 clone_families = TRUE, group_parents = 2L,
                                 population_labels = labels, free_origin = TRUE)
  expect_true(r$model$free_origin)
  expect_false(r$model$fixed_site_freqs)
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                              clone_families = TRUE, group_parents = 2L,
                              free_origin = TRUE),
    "`free_origin` needs `population_labels` and `group_parents` 2 or 3"
  )
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, clone_sharing = TRUE,
                              clone_families = TRUE, group_parents = 0L,
                              population_labels = labels, free_origin = TRUE),
    "`free_origin` needs `population_labels` and `group_parents` 2 or 3"
  )
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, population_labels = labels,
                              site_freqs = list(list(c(0.5, 0.5)), list(c(0.5, 0.5)))),
    "`site_freqs` must be a list of one list per site"
  )
  expect_error(
    moire:::resolve_mcmc_args(data, seed = 1L, num_populations = 2L,
                              site_freqs = list(list(c(1, 1, 1)), list(c(1, 1, 1)))),
    "`site_freqs` needs `population_labels`"
  )
  fixed <- moire:::resolve_mcmc_args(data, seed = 1L, population_labels = labels,
                                     site_freqs = list(list(c(2, 1, 1)), list(c(1, 1, 2))))
  expect_true(fixed$model$fixed_site_freqs)
  expect_equal(fixed$args$site_freqs[[1]][[1]], c(0.5, 0.25, 0.25))
})

test_that("site_freqs holds the tables, and a free-origin fit records origins", {
  data <- origin_probe_data()
  labels <- setNames(c(1L, 1L, 2L), data$sample_ids)
  tables <- list(list(c(0.7, 0.2, 0.1)), list(c(0.1, 0.2, 0.7)))
  fit <- moire::run_mcmc(data, data$is_missing,
    verbose = FALSE, burnin = 20, samples_per_chain = 10, num_chains = 1,
    seed = 3L, clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    population_labels = labels, free_origin = TRUE, site_freqs = tables,
    clone_formation_fraction = 0
  )
  chain <- fit$chains[[1]]
  # [population][locus][step].
  for (site in 1:2) {
    for (step in chain$allele_freqs[[site]][[1]]) {
      expect_equal(step, tables[[site]][[1]], tolerance = 1e-6)
    }
  }
  expect_length(chain$clone_origin, length(chain$clone_family))
  for (t in seq_along(chain$clone_origin)) {
    expect_length(chain$clone_origin[[t]], length(chain$clone_family[[t]]))
    expect_true(all(chain$clone_origin[[t]] %in% 1:2))
  }
})
