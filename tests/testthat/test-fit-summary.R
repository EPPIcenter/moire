steps <- function(n, value) rep(value, n)

chain_of <- function(n, coi, relatedness = NULL, mean = 1.5, ...) {
  if (is.null(relatedness)) {
    relatedness <- lapply(coi, function(x) rep(0, length(x)))
  }
  c(
    list(
      coi = coi,
      relatedness = relatedness,
      mean_coi = steps(n, mean),
      posterior_sample = steps(n, 0)
    ),
    list(...)
  )
}

quiet_check <- function(...) {
  flags <- NULL
  capture.output(flags <- check_fit(...))
  flags
}

test_that("effective sample size is the length of a constant series and small for a step", {
  expect_equal(moire:::ess_draws(rep(1, 80)), 80)
  slow <- moire:::ess_draws(rep(c(0, 1), each = 100))
  expect_lt(slow, 20)
  apart <- moire:::split_rhat(list(rep(0, 80), rep(5, 80)))
  expect_gt(apart, 10)
  expect_equal(moire:::split_rhat(list(rep(2, 80), rep(2, 80))), 1)
})

test_that("summarize_coi pools chains and drops the polyclonal probability", {
  n <- 10
  fit <- fake_fit(list(
    chain_of(n, list(steps(n, 1))),
    chain_of(n, list(steps(n, 3)))
  ))
  coi <- summarize_coi(fit)
  expect_false("prob_polyclonal" %in% names(coi))
  expect_equal(coi$post_coi_mean, 2)
  expect_equal(nrow(summarize_coi(fit, merge_chains = FALSE)), 2)
})

test_that("the sample table names inoculations under co-transmission", {
  n <- 12
  psi <- steps(n, 0.5)
  fit <- fake_fit(list(chain_of(
    n,
    coi = list(steps(n, 1)),
    relatedness = list(steps(n, 0.5)),
    co_transmitting = list(steps(n, 1)),
    co_transmission_fraction = list(steps(n, 0.4)),
    co_transmission_duplication = psi
  )), co_transmission = TRUE)
  tab <- summarize_fit(fit)
  expect_equal(tab$samples$post_effective_coi_mean, 1.5)
  expect_equal(tab$samples$post_inoculations_mean, 1)
  expect_equal(tab$samples$post_strain_count_mean, 2)
  expect_false(any(startsWith(names(tab$samples), "post_coi_")))
  expect_false("prob_polyclonal" %in% names(tab$samples))
  params <- tab$parameters
  expect_equal(
    params$parameter,
    c("mean_coi", "co_transmission_fraction", "extra_lineages", "duplication_probability")
  )
  expect_equal(params$post_mean[params$parameter == "extra_lineages"], 0.2)
})

test_that("relatedness is omitted when it was not a parameter", {
  n <- 8
  fit <- fake_fit(
    list(chain_of(n, list(steps(n, 2)), relatedness = list(steps(n, 0)))),
    allow_relatedness = FALSE
  )
  tab <- summarize_fit(fit)
  expect_true("post_coi_mean" %in% names(tab$samples))
  expect_false(any(startsWith(names(tab$samples), "post_relatedness_")))
})

test_that("a wide co-transmission fraction is flagged and a shifted duplication probability is not", {
  n <- 200
  fit <- fake_fit(list(chain_of(
    n,
    coi = list(steps(n, 2)),
    co_transmission_fraction = list(seq(0.01, 0.99, length.out = n)),
    co_transmission_duplication = steps(n, 0.03),
    co_transmitting = list(steps(n, 0))
  )), co_transmission = TRUE)
  flags <- quiet_check(fit)
  frac <- flags$parameter == "co_transmission_fraction"
  expect_true(any(frac & grepl("covers the central", flags$reason)))
  psi <- flags$parameter == "duplication_probability"
  expect_false(any(psi & grepl("covers the central", flags$reason)))
})

test_that("the parameter table and the check cover the clone-sharing parameters", {
  n <- 200
  one <- function(gamma) {
    chain_of(
      n,
      coi = list(steps(n, 2)),
      carried_clones = list(rep(list(integer(0)), n)),
      clone_founders = rep(list(matrix(0L, 2, 0)), n),
      clone_fill_rate = rep(c(0.29, 0.31), n / 2),
      clone_concentration = rep(c(gamma - 0.1, gamma + 0.1), n / 2),
      # Spread well past the Beta(1, 19) prior's central half, [0.015, 0.070].
      founder_mismatch_rate = rep(seq(0.0001, 0.3, length.out = n / 2), 2)
    )
  }
  # The chains disagree on the clone concentration.
  fit <- fake_fit(list(one(2), one(9)), clone_sharing = TRUE)
  params <- summarize_fit(fit)$parameters
  expect_identical(
    params$parameter,
    c("mean_coi", "clone_fill_rate", "clone_concentration", "founder_mismatch_rate")
  )
  expect_equal(params$post_mean[params$parameter == "clone_concentration"], 5.5)
  expect_true(all(is.na(params$population[-1])))

  flags <- quiet_check(fit)
  gamma <- flags$parameter == "clone_concentration"
  expect_true(any(gamma & grepl("split-R-hat", flags$reason)))
  rho <- flags$parameter == "clone_fill_rate"
  expect_false(any(rho & grepl("split-R-hat", flags$reason)))
  eta <- flags$parameter == "founder_mismatch_rate"
  expect_true(any(eta & grepl("covers the central", flags$reason)))
  expect_false(any(gamma & grepl("covers the central", flags$reason)))
})

# Two chains over four samples. S1 and S2 carry one clone at every step of
# the first chain and at the first `together` steps of the second; S3 and
# S4 carry one at every other step of both, so they mix.
co_carriage_fit <- function(together, n = 200) {
  one <- function(first_pair) {
    alternate <- rep(c(TRUE, FALSE), n / 2)
    carried <- c(
      rep(list(lapply(first_pair, function(x) if (x) 1L else integer(0))), 2),
      rep(list(lapply(alternate, function(x) if (x) 2L else integer(0))), 2)
    )
    chain_of(
      n,
      coi = rep(list(steps(n, 2)), 4),
      carried_clones = carried,
      clone_founders = rep(list(matrix(1L, 2, 2)), n),
      clone_fill_rate = rep(c(0.29, 0.31), n / 2),
      clone_concentration = rep(c(1.9, 2.1), n / 2),
      founder_mismatch_rate = rep(c(0.04, 0.06), n / 2)
    )
  }
  fake_fit(list(one(rep(TRUE, n)), one(seq_len(n) <= together)),
           clone_sharing = TRUE)
}

test_that("the check flags an uncertain pair's co-carriage that has not mixed", {
  flags <- quiet_check(co_carriage_fit(together = 20))
  pairs <- flags[flags$parameter == "co_carriage", ]
  expect_identical(pairs$sample_id, "S1")
  expect_match(pairs$reason, "with S2 \\(0\\.55\\): split-R-hat [0-9.]+ exceeds rhat_max")
  expect_true(is.na(pairs$population))
})

test_that("only the pairs with co-carriage nearest one half are checked", {
  # S3 and S4 sit at exactly 0.5, S1 and S2 at 0.55.
  fit <- co_carriage_fit(together = 20)
  flags <- quiet_check(fit, uncertain_pairs = 1)
  expect_false(any(flags$parameter == "co_carriage"))
  expect_error(quiet_check(fit, uncertain_pairs = -1), "`uncertain_pairs`")
})

# One chain of a clone-family fit with no shared clones, whose group drift
# alternates around `drift`.
family_fit <- function(drift, n = 200) {
  fake_fit(list(chain_of(
    n,
    coi = list(steps(n, 2)),
    carried_clones = list(rep(list(integer(0)), n)),
    clone_founders = rep(list(matrix(0L, 2, 0)), n),
    clone_fill_rate = rep(c(0.29, 0.31), n / 2),
    clone_concentration = rep(c(1.9, 2.1), n / 2),
    founder_mismatch_rate = rep(c(0.019, 0.021), n / 2),
    clone_family = rep(list(integer(0)), n),
    group_drift = rep(drift + c(-0.01, 0.01), n / 2),
    family_joining_rate = rep(c(0.45, 0.55), n / 2)
  )), clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
}

test_that("the group drift joins the parameter table, checked against its prior", {
  params <- summarize_fit(family_fit(0.6))$parameters
  expect_identical(params$parameter, c(
    "mean_coi", "clone_fill_rate", "clone_concentration",
    "founder_mismatch_rate", "group_drift"
  ))
  drift <- params[params$parameter == "group_drift", ]
  expect_equal(drift$post_mean, 0.6)
  expect_true(is.na(drift$population))
  expect_false(any(quiet_check(family_fit(0.6))$parameter == "group_drift"))
})

test_that("a clone concentration that stays on its Gamma prior is flagged", {
  n <- 400
  # Spread over the Gamma(1, rate 0.01) prior's central half, [28.8, 139].
  fit <- fake_fit(list(chain_of(
    n,
    coi = list(steps(n, 2)),
    carried_clones = list(rep(list(integer(0)), n)),
    clone_founders = rep(list(matrix(0L, 2, 0)), n),
    clone_fill_rate = steps(n, 0.3),
    clone_concentration = seq(1, 400, length.out = n),
    founder_mismatch_rate = steps(n, 0.05)
  )), clone_sharing = TRUE)
  flags <- quiet_check(fit, ess_min = 1)
  gamma <- flags$parameter == "clone_concentration"
  expect_true(any(gamma & grepl("covers the central", flags$reason)))
})

test_that("a spare population's drift is not flagged and its weight still is", {
  n <- 80
  labels <- list(steps(n, 1L), steps(n, 1L))
  weights <- function(minor) lapply(seq_len(n), function(t) c(1 - minor, minor))
  one <- function(minor, drift2) {
    chain_of(
      n,
      coi = list(steps(n, 2), steps(n, 2)),
      population_labels = labels,
      population_drift = list(steps(n, 0.1), steps(n, drift2)),
      population_weights = weights(minor),
      population_membership = lapply(1:2, function(i) {
        lapply(seq_len(n), function(t) c(0.7, 0.3))
      }),
      allele_freqs = lapply(1:2, function(k) {
        rep(list(rep(list(c(1 / 3, 1 / 3, 1 / 3)), n)), 2)
      })
    )
  }
  fit <- fake_fit(
    list(one(0.01, 0.2), one(0.8, 0.9)),
    num_populations = 2, hierarchical_drift = FALSE, sample_ancestral = FALSE
  )
  flags <- quiet_check(fit)
  drift2 <- flags$parameter == "drift" & flags$population == 2
  expect_false(any(drift2))
  weight2 <- flags$parameter == "weight" & flags$population == 2
  expect_true(any(weight2 & grepl("split-R-hat", flags$reason)))
  tab <- summarize_fit(fit)
  expect_equal(tab$samples$post_membership_1, c(0.7, 0.7))
  expect_lt(tab$parameters$post_occupied[tab$parameters$parameter == "drift" &
    tab$parameters$population == 2], 0.5)
})

test_that("chains that disagree on effective COI are flagged", {
  n <- 40
  stuck <- function(level) {
    chain_of(n, coi = list(steps(n, level), steps(n, 2)))
  }
  fit <- fake_fit(list(stuck(1), stuck(6)))
  flags <- quiet_check(fit, ess_min = 1)
  expect_true(any(flags$sample_id == "S1" & grepl("split-R-hat", flags$reason)))
  expect_false(any(flags$sample_id == "S2" & grepl("split-R-hat", flags$reason)))
})

test_that("a sample whose COI sits at max_coi is flagged, one below it is not", {
  n <- 100
  # S1 at the cap in 5 of 100 draws, S2 never.
  at_cap <- c(steps(95, 6), steps(5, 8))
  fit <- fake_fit(list(chain_of(n, coi = list(at_cap, steps(n, 7)))),
                  max_coi = 8)
  flags <- quiet_check(fit, ess_min = 1)
  cap <- flags[flags$parameter == "coi", ]
  expect_identical(cap$sample_id, "S1")
  expect_match(cap$reason, "max_coi \\(8\\) in 5.0% of draws")
  expect_false(any(quiet_check(fit, ess_min = 1, max_coi_share = 0.1)$parameter == "coi"))
  expect_error(check_fit(fit, max_coi_share = 1), "max_coi_share")
})

test_that("under co-transmission the cap is on inoculations plus co-transmitting ones", {
  n <- 100
  # S1's inoculations are 12 throughout but, with 8 co-transmitting, its
  # strains sit at the cap of 20 in 10 of 100 draws; S2 stays below it.
  chain <- chain_of(n, coi = list(steps(n, 12), steps(n, 12)),
                    co_transmitting = list(c(steps(90, 3), steps(10, 8)),
                                           steps(n, 3)),
                    co_transmission_fraction = list(steps(n, 0.4)),
                    co_transmission_duplication = steps(n, 0.5))
  fit <- fake_fit(list(chain), co_transmission = TRUE, max_coi = 20)
  flags <- quiet_check(fit, ess_min = 1)
  expect_identical(flags$sample_id[flags$parameter == "coi"], "S1")
})

test_that("relabelling moves the co-transmission fraction with the labels", {
  chain <- list(
    population_labels = list(c(2L, 1L), c(2L, 1L)),
    population_membership = list(
      list(c(0.2, 0.8), c(0.8, 0.2)),
      list(c(0.2, 0.8), c(0.8, 0.2))
    ),
    population_weights = list(c(0.2, 0.8), c(0.8, 0.2)),
    population_drift = list(c(0.1, 0.3), c(0.4, 0.5)),
    co_transmission_fraction = list(c(0.1, 0.2), c(0.9, 0.8)),
    allele_freqs = lapply(1:2, function(k) {
      list(lapply(1:2, function(t) c(k, t)))
    })
  )
  model <- list(within_host = "co_transmission", population_coi = FALSE)
  aligned <- moire:::relabel_chain(chain, pivot = c(1L, 1L), num_populations = 2,
                                   model = model)
  expect_equal(aligned$co_transmission_fraction[[1]][1], 0.9)
  expect_equal(aligned$co_transmission_fraction[[2]][1], 0.1)
})

test_that("printing a fit runs the check", {
  n <- 20
  fit <- fake_fit(list(chain_of(n, list(steps(n, 1)))))
  out <- capture.output(print(fit))
  expect_true(any(grepl("effective sample size", out)))
  expect_true(any(grepl("1 sample, 2 loci, 1 chain, 20 retained draws", out)))
})

test_that("the allele-frequency medoid is chosen among every draw, by draw", {
  # Two alleles, so the old column-major reshape could only return draw 1
  # or 2; the medoid here is the fifth of five draws.
  draws <- list(c(0.9, 0.1), c(0.1, 0.9), c(0.8, 0.2), c(0.2, 0.8), c(0.5, 0.5))
  chain <- c(chain_of(5, list(steps(5, 1))), list(allele_freqs = list(list(draws, draws))))
  fit <- fake_fit(list(chain))
  med <- moire::calculate_med_allele_freqs(fit)
  expect_equal(med[[1]], c(0.5, 0.5))
  expect_equal(moire::calculate_med_allele_freqs(fit, merge_chains = FALSE)[[1]][[2]], c(0.5, 0.5))
})

test_that("fit_view() validates requested fields against the model and chains, and serves posterior_recorded", {
  chain <- chain_of(6, list(steps(6, 2)))
  chain$posterior_sample <- c(1, 2, 3, 4, 5, 6)
  fit <- fake_fit(list(chain), thin = 2)
  expect_identical(moire:::fit_view(fit, "coi"), fit)
  expect_error(moire:::fit_view(fit, "no_such_field"), "no_such_field")
  expect_error(moire:::fit_view(fit, "ancestral_freqs"), "ancestral_freqs")
  expect_error(moire:::fit_view(unclass(fit), "coi"), "not a fit from this version")

  view <- moire:::fit_view(fit, c("coi", "posterior_recorded"))
  expect_identical(view$chains[[1]]$posterior_recorded, c(1, 3, 5))

  # A field valid for the model but missing on a hand-built chain still errors.
  incomplete <- fake_fit(list(chain_of(4, list(steps(4, 2)))),
                         clone_sharing = TRUE, clone_families = TRUE, group_parents = 0L)
  expect_error(moire:::fit_view(incomplete, "group_drift"), "group_drift")
})

test_that("coi_cap_flags() reads the resolved max_coi from sampler_args, not args", {
  n <- 100
  at_cap <- c(steps(95, 6), steps(5, 8))
  fit <- fake_fit(list(chain_of(n, coi = list(at_cap, steps(n, 7)))), max_coi = 8)
  # Passed args holds a larger value; the resolved sampler_args cap is 8.
  fit$args$max_coi <- 20
  flags <- quiet_check(fit, ess_min = 1)
  cap <- flags[flags$parameter == "coi", ]
  expect_identical(cap$sample_id, "S1")
  expect_match(cap$reason, "max_coi \\(8\\) in 5.0% of draws")
})

test_that("map_allocation() reads posterior_recorded rather than posterior_sample", {
  chain <- list(
    coi = list(c(1L, 1L, 1L), c(1L, 1L, 1L)),
    population_labels = list(c(1L, 2L, 1L), c(2L, 1L, 2L)),
    posterior_recorded = c(-10, -2, -5)
  )
  fit <- fake_fit(list(chain), num_populations = 2L)
  expect_identical(moire:::map_allocation(fit), c(2L, 1L))
})

test_that("exported summaries route through fit_view() and error naming missing fields", {
  bare <- fake_fit(list(list(coi = list(c(1L, 2L)))))
  expect_error(moire::summarize_epsilon_neg(bare), "eps_neg")
  expect_error(moire::summarize_epsilon_pos(bare), "eps_pos")
  expect_error(moire::summarize_relatedness(bare), "relatedness")
  expect_error(moire::summarize_effective_coi(bare), "relatedness")
  expect_error(moire::summarize_allele_freqs(bare), "allele_freqs")
  expect_error(moire::summarize_he(bare), "allele_freqs")
  expect_error(moire::calculate_med_allele_freqs(bare), "allele_freqs")
  expect_error(moire::summarize_fit(bare), "relatedness|mean_coi")
  expect_error(quiet_check(bare), "relatedness|mean_coi")
  expect_error(moire::plot_chain_swaps(bare), "swap_acceptances|temp_gradient")

  bare_clones <- fake_fit(list(list(coi = list(c(1L, 2L)))), clone_sharing = TRUE)
  expect_error(moire::summarize_shared_clones(bare_clones), "carried_clones")
  expect_error(moire::summarize_kin_rates(bare_clones), "carried_clones")

  bare_pop <- fake_fit(list(list(coi = list(c(1L, 2L)))), num_populations = 2L)
  expect_error(moire::relabel_populations(bare_pop, pivot = 1L), "population_labels")
  expect_error(moire::summarize_ancestral_freqs(bare_pop), "ancestral_freqs")
})
