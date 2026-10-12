# Clone sharing (ADR-0014) through run_mcmc() and summarize_shared_clones().

clone_chain <- function(carried) {
  list(coi = lapply(carried, function(steps) rep(2L, length(steps))),
       carried_clones = carried)
}

test_that("co-carriage is the share of steps at which two samples carry one clone", {
  # Ids are per step: at step 2, sample 1 carries clone 1 and samples 2 and
  # 3 clone 2.
  first <- clone_chain(list(
    list(1L, 1L, integer(0), 2L),
    list(1L, 2L, 1L, c(1L, 2L)),
    list(integer(0), 2L, 1L, 3L)
  ))
  second <- clone_chain(list(list(1L, 1L), list(1L, 1L), list(1L, 1L)))
  fit <- fake_fit(list(first, second), clone_sharing = TRUE)

  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_identical(pairs$sample_1, c("S1", "S1", "S2"))
  expect_identical(pairs$sample_2, c("S2", "S3", "S3"))
  expect_equal(pairs$post_co_carriage, c(4 / 6, 2 / 6, 4 / 6))

  by_chain <- moire::summarize_shared_clones(fit, merge_chains = FALSE)$pairs
  expect_equal(by_chain$post_co_carriage, c(0.5, 0, 0.5, 1, 1, 1))
  expect_identical(by_chain$chain, rep(1:2, each = 3))
})

test_that("summarize_shared_clones() refuses a fit without clone sharing", {
  fit <- fake_fit(list(clone_chain(list(list(1L), list(1L)))))
  expect_error(moire::summarize_shared_clones(fit), "`clone_sharing = TRUE`")
})

clone_sim <- function(num_samples = 30, seed = 4) {
  set.seed(seed)
  moire::simulate_data(
    coi_rate = 1.5, num_samples = num_samples,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
}

test_that("a clone-sharing fit records its clones, and its seed reproduces it", {
  data <- clone_sim()
  run <- function() {
    moire::run_mcmc(data, clone_sharing = TRUE, max_shared_clones = 2,
                    burnin = 20, samples_per_chain = 10, verbose = FALSE,
                    seed = 3L)
  }
  fit <- run()
  expect_true(fit$model$clone_sharing)
  expect_identical(fit$sampler_args$max_shared_clones, 2L)
  chain <- fit$chains[[1]]
  expect_length(chain$clone_fill_rate, 10)
  expect_length(chain$clone_concentration, 10)
  expect_length(chain$clone_founders, 10)
  expect_length(chain$carried_clones, 30)
  for (t in 1:10) {
    founders <- chain$clone_founders[[t]]
    expect_identical(nrow(founders), 8L)
    ids <- unlist(lapply(chain$carried_clones, `[[`, t))
    # Ids index the step's founders, and every clone has a carrier.
    expect_setequal(unique(ids), seq_len(ncol(founders)))
    for (i in 1:30) {
      expect_lte(length(chain$carried_clones[[i]][[t]]),
                 min(chain$coi[[i]][t], 2L))
    }
  }

  again <- run()
  again$runtime <- fit$runtime
  again$chains[[1]]$total_runtime <- fit$chains[[1]]$total_runtime
  expect_identical(again$chains, fit$chains)
})
