# summarize_kin_rates(): post_related binned by pair covariates, with the
# interval taken over the per-step rates.

# A chain from `carried`, a list over samples of lists over steps of clone ids.
kin_chain <- function(carried) {
  founders <- lapply(seq_along(carried[[1]]), function(t) {
    matrix(1L, 2, max(c(0L, unlist(lapply(carried, `[[`, t)))))
  })
  list(coi = lapply(carried, function(steps) rep(2L, length(steps))),
       carried_clones = carried, clone_founders = founders)
}

# Related pairs by step: 1 (S1 S2) (S3 S4); 2 (S1 S2) (S1 S3) (S2 S3);
# 3 (S2 S3); 4 (S3 S4).
kin_carried <- list(
  list(1L, 1L, 1L, integer(0)),
  list(1L, 1L, 2L, integer(0)),
  list(2L, 1L, 2L, 1L),
  list(2L, 2L, integer(0), 1L)
)
kin_fit <- function() fake_fit(list(kin_chain(kin_carried)), clone_sharing = TRUE)
kin_sites <- c("A", "A", "B", "B")

test_that("summarize_kin_rates() refuses a fit without clone sharing", {
  fit <- fake_fit(list(kin_chain(list(list(1L), list(1L)))))
  expect_error(moire::summarize_kin_rates(fit), "`clone_sharing = TRUE`")
})

test_that("a bin's kin rate is its share of related pairs at each step, summarised over steps", {
  fit <- kin_fit()
  rates <- moire::summarize_kin_rates(fit, sites = kin_sites, upper_quantile = 0.75)
  expect_identical(rates$same_site, c(FALSE, TRUE))
  expect_identical(rates$pairs, c(4L, 2L))
  different <- c(0, 2 / 4, 1 / 4, 0)
  same <- c(1, 1 / 2, 0, 1 / 2)
  expect_equal(rates$post_kin_rate_mean, c(mean(different), mean(same)))
  expect_equal(rates$post_kin_rate_med, c(median(different), median(same)))
  expect_equal(rates$post_kin_rate_upper,
               c(quantile(different, 0.75, names = FALSE), quantile(same, 0.75, names = FALSE)))

  # The mean is the mean of post_related over the bin's pairs.
  pairs <- moire::summarize_shared_clones(fit)$pairs
  same_pair <- kin_sites[match(pairs$sample_1, paste0("S", 1:4))] ==
    kin_sites[match(pairs$sample_2, paste0("S", 1:4))]
  expect_equal(rates$post_kin_rate_mean,
               as.numeric(tapply(pairs$post_related, same_pair, mean)))

  overall <- moire::summarize_kin_rates(fit)
  expect_identical(overall$pairs, 6L)
  expect_equal(overall$post_kin_rate_mean, mean(pairs$post_related))
})

test_that("covariates cross, and site pairs are unordered", {
  fit <- kin_fit()
  rates <- moire::summarize_kin_rates(fit, dates = as.Date("2026-01-01") + c(0, 10, 0, 10),
                                      lag_breaks = c(0, 7, Inf), sites = kin_sites)
  expect_identical(as.character(rates$lag), c("[0,7)", "[7,Inf)", "[7,Inf)"))
  expect_identical(rates$same_site, c(FALSE, FALSE, TRUE))
  expect_identical(rates$pairs, c(2L, 2L, 2L))
  # (S1 S3) (S2 S4); (S1 S4) (S2 S3); (S1 S2) (S3 S4).
  expect_equal(rates$post_kin_rate_mean, c(1 / 8, 2 / 8, 4 / 8))

  by_pair <- moire::summarize_kin_rates(fit, sites = c("B", "A", "B", "A"), site_pairs = TRUE)
  expect_identical(as.character(by_pair$site_1), c("A", "A", "B"))
  expect_identical(as.character(by_pair$site_2), c("A", "B", "B"))
  expect_identical(by_pair$pairs, c(1L, 4L, 1L))
  expect_equal(by_pair$post_kin_rate_mean, c(0, 6 / 16, 1 / 4))
  expect_false("same_site" %in% names(by_pair))
})

test_that("pairs with a missing covariate or one outside the breaks are dropped and reported", {
  fit <- kin_fit()
  xy <- rbind(S2 = c(3, 4), S1 = c(0, 0), S3 = c(0, 0))
  expect_message(
    rates <- moire::summarize_kin_rates(fit, coordinates = xy, distance_breaks = c(0, 1, 10)),
    "3 of 6 pairs dropped"
  )
  expect_identical(as.character(rates$distance), c("[0,1)", "[1,10)"))
  expect_identical(rates$pairs, c(1L, 2L))
  # (S1 S3); (S1 S2) (S2 S3).
  expect_equal(rates$post_kin_rate_mean, c(1 / 4, 4 / 8))
  dropped <- attr(rates, "dropped_pairs")
  expect_identical(dropped$sample_2, c("S4", "S4", "S4"))

  expect_message(
    moire::summarize_kin_rates(fit, coordinates = unname(xy[c(2, 1, 3, 3), ]),
                               distance_breaks = c(0, 1)),
    "3 of 6 pairs dropped"
  )
  expect_error(moire::summarize_kin_rates(fit, coordinates = xy), "`distance_breaks` is required")
  expect_error(moire::summarize_kin_rates(fit, sites = kin_sites[1:3]), "one entry per sample")
})

test_that("pair covariates can be a data frame of pairs or a function of the pair", {
  fit <- kin_fit()
  from_sites <- moire::summarize_kin_rates(fit, sites = kin_sites)
  site_of <- setNames(kin_sites, paste0("S", 1:4))
  from_function <- moire::summarize_kin_rates(fit, pair_covariates = function(a, b) {
    site_of[a] == site_of[b]
  })
  expect_identical(from_function$covariate, from_sites$same_site)
  expect_equal(from_function$post_kin_rate_mean, from_sites$post_kin_rate_mean)

  listed <- data.frame(sample_1 = c("S2", "S4", "S1"), sample_2 = c("S1", "S3", "S3"),
                       household = c("h1", "h2", "other"))
  expect_message(
    from_frame <- moire::summarize_kin_rates(fit, pair_covariates = listed,
                                             sites = kin_sites),
    "3 of 6 pairs dropped"
  )
  expect_identical(from_frame$household, c("other", "h1", "h2"))
  expect_equal(from_frame$post_kin_rate_mean, c(1 / 4, 2 / 4, 2 / 4))

  expect_error(moire::summarize_kin_rates(fit, pair_covariates = listed[c(1, 1), ]),
               "more than once")
})

test_that("kin rates take every route post_related takes, and can be per chain", {
  families <- kin_chain(kin_carried)
  families$clone_family <- list(c(1L, 1L), c(1L, 2L), c(1L, 1L), 1L)
  families$group_drift <- rep(0.8, 4)
  apart <- kin_chain(kin_carried)
  apart$clone_family <- list(1:2, 1:2, 1:2, 1L)
  apart$group_drift <- rep(0.8, 4)
  fit <- fake_fit(list(families, apart), clone_sharing = TRUE, clone_families = TRUE,
                  group_parents = 0L)
  pairs <- moire::summarize_shared_clones(fit, merge_chains = FALSE)$pairs
  rates <- moire::summarize_kin_rates(fit, merge_chains = FALSE)
  expect_identical(rates$chain, 1:2)
  expect_equal(rates$post_kin_rate_mean,
               as.numeric(tapply(pairs$post_related, pairs$chain, mean)))
  expect_gt(rates$post_kin_rate_mean[1], rates$post_kin_rate_mean[2])

  # With several populations, S1 and S4 share population 2 at steps 1 and
  # 2, when population 1 holds the other three samples.
  chain <- kin_chain(c(kin_carried, list(rep(list(integer(0)), 4))))
  labels <- matrix(1L, 4, 5)
  labels[1:2, c(1, 4)] <- 2L
  chain$population_labels <- lapply(1:5, function(i) labels[, i])
  chain$population_membership <- lapply(1:5, function(i) {
    lapply(labels[, i], function(k) replace(numeric(3), k, 1))
  })
  chain$posterior_sample <- rep(0, 4)
  populations <- fake_fit(list(chain), clone_sharing = TRUE, num_populations = 3L)
  related <- moire::summarize_shared_clones(populations)$pairs$post_related
  rates <- moire::summarize_kin_rates(populations)
  expect_equal(rates$post_kin_rate_mean, mean(related))
  expect_equal(rates$post_kin_rate_mean, (7 / 4 + 2 / 4) / 10)
})

test_that("kin rates read a clone-family fit from run_mcmc()", {
  set.seed(4)
  data <- moire::simulate_data(
    coi_rate = 1.5, num_samples = 30,
    locus_freq_alphas = replicate(8, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.6, clone_concentration = 2
  )
  fit <- moire::run_mcmc(data, clone_sharing = TRUE, clone_families = TRUE,
                         max_shared_clones = 2, burnin = 20, samples_per_chain = 10,
                         num_chains = 2, verbose = FALSE, seed = 3L)
  xy <- cbind(runif(30, 0, 20), runif(30, 0, 20))
  rates <- moire::summarize_kin_rates(fit, coordinates = xy,
                                      distance_breaks = c(0, 5, 10, Inf),
                                      sites = rep(c("A", "B"), 15))
  expect_identical(sum(rates$pairs), 435L)
  expect_true(all(rates$post_kin_rate_lower <= rates$post_kin_rate_mean &
                    rates$post_kin_rate_mean <= rates$post_kin_rate_upper))
  pairs <- moire::summarize_shared_clones(fit)$pairs
  expect_equal(weighted.mean(rates$post_kin_rate_mean, rates$pairs),
               mean(pairs$post_related))
})
