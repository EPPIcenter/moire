# Known sites as populations (`population_labels`, ADR-0017 "Next" step 3):
# each site is a population whose labels no move changes.

site_sim <- function(sizes = c(8, 6, 6), drift = c(0.1, 0.2, 0.3),
                     num_loci = 4, num_alleles = 5, seed = 3,
                     clone_sharing_fraction = 0) {
  set.seed(seed)
  ancestral <- moire::simulate_f_model_freqs(num_loci, num_alleles, drift = 0.5)
  sites <- lapply(seq_along(sizes), function(k) {
    freqs <- moire::simulate_f_model_freqs(drift = drift[k], ancestral = ancestral)
    moire::simulate_data(
      coi_rate = 1.5, num_samples = sizes[k],
      epsilon_pos = 0.01, epsilon_neg = 0.05, allele_freqs = freqs,
      missingness = 0, sample_ids = paste0(LETTERS[k], seq_len(sizes[k])),
      clone_sharing_fraction = clone_sharing_fraction, clone_concentration = 1
    )
  })
  data <- do.call(moire::combine_simulated_data, sites)
  list(data = data, site = rep(c("north", "east", "south")[seq_along(sizes)], sizes))
}

resolve_sites <- function(data, ...) {
  moire:::resolve_mcmc_args(data, verbose = FALSE, ...)
}

test_that("population_labels sets num_populations and fixes the labels", {
  sim <- site_sim()
  r <- resolve_sites(sim$data, population_labels = sim$site)
  expect_identical(r$args$num_populations, 3L)
  expect_true(r$args$fixed_labels)
  expect_true(r$model$fixed_labels)
  # Sorted: east, north, south.
  expect_identical(r$args$sites, c("east", "north", "south"))
  expect_identical(r$args$population_labels, match(sim$site, c("east", "north", "south")))
  expect_identical(r$args$initial_population_labels, r$args$population_labels)
  expect_identical(r$args$split_merge_interval, 0L)
  expect_false(r$args$label_gibbs_auto)

  # A factor keeps its level order, less unused levels.
  f <- factor(sim$site, levels = c("west", "south", "north", "east"))
  r <- resolve_sites(sim$data, population_labels = f)
  expect_identical(r$args$sites, c("south", "north", "east"))
  expect_identical(r$args$population_labels, as.integer(droplevels(f)))

  # Integers sort numerically, and a matching num_populations is accepted.
  ints <- c(10L, 2L, 7L)[match(sim$site, c("north", "east", "south"))]
  r <- resolve_sites(sim$data, population_labels = ints, num_populations = 3)
  expect_identical(r$args$sites, c("2", "7", "10"))

  # Names match labels to sample IDs, in any order.
  named <- stats::setNames(sim$site, sim$data$sample_ids)
  r_named <- resolve_sites(sim$data, population_labels = rev(named))
  r_plain <- resolve_sites(sim$data, population_labels = sim$site)
  expect_identical(r_named$args$population_labels, r_plain$args$population_labels)

  r <- resolve_sites(sim$data)
  expect_false(r$args$fixed_labels)
  expect_false(r$model$fixed_labels)
})

test_that("population_labels rejects bad labels and the label moves' options", {
  sim <- site_sim()
  expect_error(resolve_sites(sim$data, population_labels = sim$site[-1]),
               "one site label per sample")
  expect_error(resolve_sites(sim$data, population_labels = replace(sim$site, 2, NA)),
               "one site label per sample")
  expect_error(resolve_sites(sim$data, population_labels = as.list(sim$site)),
               "one site label per sample")
  expect_error(
    resolve_sites(sim$data, population_labels = stats::setNames(sim$site, seq_along(sim$site))),
    "not one for every sample ID"
  )
  expect_error(resolve_sites(sim$data, population_labels = sim$site, num_populations = 4),
               "3 distinct sites")
  expect_error(resolve_sites(sim$data, population_labels = sim$site, num_populations = 1),
               "3 distinct sites")
  for (opt in list(
    list(initial_population_labels = rep(1L, 20)),
    list(population_concentration = 1),
    list(split_merge_interval = 0),
    list(label_gibbs_interval = 1)
  )) {
    expect_error(
      do.call(resolve_sites, c(list(sim$data, population_labels = sim$site), opt)),
      paste0("`", names(opt), "` acts on population labels")
    )
  }
  expect_error(
    resolve_sites(sim$data, population_labels = sim$site, clone_sharing = TRUE,
                  clone_families = TRUE, group_exchange = TRUE),
    "`group_exchange = TRUE` moves samples between populations"
  )
  coords <- cbind(seq_along(sim$site), 0)
  expect_error(
    resolve_sites(sim$data, population_labels = sim$site, spatial = TRUE,
                  coordinates = coords),
    "`spatial = TRUE` cannot be combined with more than one site"
  )
  # One site is one population; the surface can then run.
  r <- resolve_sites(sim$data, population_labels = rep("x", 20), spatial = TRUE,
                     coordinates = coords)
  expect_identical(r$args$num_populations, 1L)
})

test_that("labels, weights and membership never change over a fit", {
  sim <- site_sim()
  fit <- moire::run_mcmc(
    sim$data, verbose = FALSE, burnin = 30, samples_per_chain = 30,
    max_coi = 6, seed = 7L, num_chains = 2, population_labels = sim$site
  )
  truth <- match(sim$site, c("east", "north", "south"))
  shares <- as.numeric(table(truth)) / length(truth)
  for (chain in fit$chains) {
    labels <- do.call(cbind, chain$population_labels)
    expect_true(all(sweep(labels, 2, truth, "==")))
    for (w in chain$population_weights) expect_equal(w, shares, tolerance = 1e-6)
    for (i in seq_along(truth)) {
      for (m in chain$population_membership[[i]]) {
        expect_identical(as.numeric(m), as.numeric(seq_len(3) == truth[i]))
      }
    }
    expect_length(chain$population_drift, 3)
    expect_gt(length(unique(chain$population_drift[[1]])), 1)
    acc <- chain$acceptance_rates[[1]]
    expect_identical(c(acc$split_attempt, acc$merge_attempt, acc$label_attempt),
                     c(0L, 0L, 0L))
    expect_identical(chain$label_schedule[[1]][["gibbs_interval"]], 0)
  }
  expect_true(fit$model$fixed_labels)
  expect_true(is.na(fit$model$label_gibbs_interval))
  expect_identical(fit$sampler_args$sites, c("east", "north", "south"))
  # The weights are not a parameter.
  expect_false("weight" %in% moire::summarize_fit(fit)$parameters$parameter)
  relabelled <- moire::relabel_populations(fit)
  expect_identical(relabelled$pivot, truth)
})

test_that("clone families run within fixed sites, which are not a kin route", {
  sim <- site_sim(sizes = c(10, 8, 8), clone_sharing_fraction = 0.6)
  fit <- moire::run_mcmc(
    sim$data, verbose = FALSE, burnin = 40, samples_per_chain = 20,
    max_coi = 6, seed = 3L, population_labels = sim$site,
    clone_sharing = TRUE, clone_families = TRUE, population_coi = TRUE,
    targeted_tempering = TRUE, pt_chains = 2, tempering_min_group = 1L
  )
  chain <- fit$chains[[1]]
  truth <- match(sim$site, c("east", "north", "south"))
  labels <- do.call(cbind, chain$population_labels)
  expect_true(all(sweep(labels, 2, truth, "==")))
  # Every clone's carriers share a site.
  for (t in seq_along(chain$clone_fill_rate)) {
    carried <- lapply(chain$carried_clones, `[[`, t)
    for (c in unique(unlist(carried))) {
      carriers <- which(vapply(carried, function(x) c %in% x, logical(1)))
      expect_length(unique(truth[carriers]), 1)
    }
  }
  expect_length(chain$lam_coi, 3)
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_false("post_co_population" %in% names(pairs))
  expect_true(all(pairs$post_related <= pmax(pairs$post_co_family, 0) + 1e-12))
})

# Recovery on uneven sites: data-raw/site_labels/site_recovery.R, at a size
# where the drift estimates mean something.
test_that("known sites recover their drift and the ancestral table", {
  skip_unless_slow()
  lib <- test_path("..", "..", "data-raw", "site_labels", "site_recovery_lib.R")
  skip_if_not(file.exists(lib), "needs the source tree's data-raw/")
  source(lib, local = TRUE)
  res <- site_recovery(seed = 1, burnin = 1500, samples = 1000)
  # The large site's drift interval holds its truth, and so do at least
  # three of the four (over seeds 1 to 5, 19 of 20 did).
  covered <- res$drift$lower <= res$drift$truth & res$drift$truth <= res$drift$upper
  expect_true(covered[which.max(res$drift$samples)])
  expect_gte(sum(covered), 3)
  # The ancestral table is nearer the truth than the pooled sample
  # frequencies, which the large site dominates.
  expect_lt(res$ancestral_error[["fit"]], res$ancestral_error[["pooled"]])
  expect_lt(res$ancestral_error[["fit"]], res$ancestral_error[["large_site"]])
})

test_that("kin rates don't count sharing a known site as kinship", {
  set.seed(3)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 12, epsilon_pos = 0.01, epsilon_neg = 0.05,
    locus_freq_alphas = rep(list(rep(1, 4)), 4)
  )
  fit <- moire::run_mcmc(
    data, population_labels = rep(c("a", "b", "c"), each = 4),
    clone_sharing = TRUE, burnin = 20, samples_per_chain = 20,
    verbose = FALSE, seed = 1L
  )
  rates <- moire::summarize_kin_rates(fit, sites = rep(c("a", "b", "c"), each = 4))
  pairs <- moire::summarize_shared_clones(fit)$pairs
  same <- rates[rates$same_site, ]
  i <- match(pairs$sample_1, data$sample_ids)
  j <- match(pairs$sample_2, data$sample_ids)
  expect_equal(same$post_kin_rate_mean,
               mean(pairs$post_related[(i - 1) %/% 4 == (j - 1) %/% 4]))
})
