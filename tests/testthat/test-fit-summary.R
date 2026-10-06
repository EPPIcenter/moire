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

# A fit built by hand, through the same constructor as run_mcmc(), with its
# model declared rather than inferred from the fields the chains carry.
fit_of <- function(chains, num_populations = 1, allow_relatedness = TRUE,
                   within_host = if (allow_relatedness) "related_strains" else "independent_strains",
                   ...) {
  n <- length(chains[[1]]$coi)
  model <- list(
    within_host = within_host, observation = "binary",
    num_populations = as.integer(num_populations), population_coi = FALSE,
    learned_drift_prior = FALSE, sampled_ancestor = FALSE, spatial = FALSE,
    thin = 1L, label_gibbs_interval = NA_integer_
  )
  moire:::new_moire_fit(
    chains = chains,
    model = model,
    args = list(
      data = list(
        sample_ids = paste0("S", seq_len(n)),
        loci = c("L1", "L2"),
        data = lapply(1:2, function(locus) {
          lapply(seq_len(n), function(sample) c(1, 0, 0))
        })
      ),
      num_populations = num_populations,
      num_chains = length(chains),
      allow_relatedness = allow_relatedness,
      omega_alpha = 1,
      omega_beta = 1,
      psi_alpha = 2,
      psi_beta = 4,
      ...
    )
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
  fit <- fit_of(list(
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
  fit <- fit_of(list(chain_of(
    n,
    coi = list(steps(n, 1)),
    relatedness = list(steps(n, 0.5)),
    co_transmitting = list(steps(n, 1)),
    co_transmission_fraction = list(steps(n, 0.4)),
    co_transmission_duplication = psi
  )), within_host = "co_transmission")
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
  fit <- fit_of(
    list(chain_of(n, list(steps(n, 2)), relatedness = list(steps(n, 0)))),
    allow_relatedness = FALSE
  )
  tab <- summarize_fit(fit)
  expect_true("post_coi_mean" %in% names(tab$samples))
  expect_false(any(startsWith(names(tab$samples), "post_relatedness_")))
})

test_that("a wide co-transmission fraction is flagged and a shifted duplication probability is not", {
  n <- 200
  fit <- fit_of(list(chain_of(
    n,
    coi = list(steps(n, 2)),
    co_transmission_fraction = list(seq(0.01, 0.99, length.out = n)),
    co_transmission_duplication = steps(n, 0.03),
    co_transmitting = list(steps(n, 0))
  )), within_host = "co_transmission")
  flags <- quiet_check(fit)
  frac <- flags$parameter == "co_transmission_fraction"
  expect_true(any(frac & grepl("covers the central", flags$reason)))
  psi <- flags$parameter == "duplication_probability"
  expect_false(any(psi & grepl("covers the central", flags$reason)))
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
      })
    )
  }
  fit <- fit_of(
    list(one(0.01, 0.2), one(0.8, 0.9)),
    num_populations = 2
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
  fit <- fit_of(list(stuck(1), stuck(6)))
  flags <- quiet_check(fit, ess_min = 1)
  expect_true(any(flags$sample_id == "S1" & grepl("split-R-hat", flags$reason)))
  expect_false(any(flags$sample_id == "S2" & grepl("split-R-hat", flags$reason)))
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
  fit <- fit_of(list(chain_of(n, list(steps(n, 1)))))
  out <- capture.output(print(fit))
  expect_true(any(grepl("effective sample size", out)))
  expect_true(any(grepl("1 sample, 2 loci, 1 chain, 20 retained draws", out)))
})
