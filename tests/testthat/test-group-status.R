# The group-status move (src/group_status.cpp): several clones of a related
# group take new descent levels and sides together by sequential
# reallocation, with the product of the new path's normalisers over the old
# path's as its Metropolis-Hastings ratio. Here the move alone against the
# exact posterior over the clone state (clone_slot_probe), from draws of it:
# a kernel that keeps the posterior leaves the draws' distribution as it is.
# test-descent-share.R and test-clone-slot-conditional-sides.R run it too,
# but their groups reach two clones at most, where S holds one clone and
# the ratio is one; these scenarios have four samples, so groups of three
# and four, where S holds two or three.
#
# Planted errors: the ratio inverted (old path over new) failed the sides
# scenario at p 3e-36 (pooled 3e-12) over 60,000 draws, and the descent
# scenario at p 0.002 over 60,000 (so 200,000 here). Dropping the old
# path's normalisers is not an error: every normaliser is at most one, so
# the move is then a rejection sampler, which keeps the posterior.

status_probe_data <- function() {
  set.seed(1)
  moire::simulate_data(
    coi_rate = 1, num_samples = 4, locus_freq_alphas = list(rep(1, 3)),
    epsilon_pos = 0.01, epsilon_neg = 0.1
  )
}

status_probe_check <- function(res, pool) {
  for (move in c("status", "families")) {
    count <- res$count[[move]]
    expect_lt(res$drift[[move]], 1e-3, label = move)
    expect_identical(res$outside[[move]], 0L, label = move)
    expect_gt(res$moved[[move]], 10000L, label = move)
    expect_gt(slot_probe_p_value(list(prob = res$prob, count = count)), 1e-4, label = move)
    p <- as.vector(tapply(res$prob, pool, sum))
    n <- as.vector(tapply(count, pool, sum))
    big <- p * sum(n) >= 5
    obs <- c(n[big], if (any(!big)) sum(n[!big]))
    ex <- c(p[big], if (any(!big)) sum(p[!big]))
    expect_gt(stats::chisq.test(obs, p = ex)$p.value, 1e-4, label = move)
  }
}

# Sides, no descent shares: two known sites holding one table whose
# alleles 1 and 2 are rare, so that members who share them pin the
# parents and the clones' sides read one another strongly.
test_that("the group-status move keeps the clone posterior with sides", {
  data <- status_probe_data()
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 1L,
    group_parents = 2L, descent_share = FALSE, parent_sides = TRUE,
    population_labels = setNames(c(1L, 1L, 2L, 2L), data$sample_ids),
    free_origin = TRUE,
    site_freqs = list(list(c(0.06, 0.1, 0.84)), list(c(0.06, 0.1, 0.84)))
  )
  res <- moire:::clone_slot_probe(args,
    coi = c(1L, 1L, 1L, 1L), z = c(0L, 0L, 1L, 1L),
    latent = list(list(0L), list(0L), list(1L), list(1L)),
    rho = 0.9, gamma = 3, eta = 0.05, draws = 60000L, move = c("status", "families"),
    xi = 0.9, member_side = 0.5
  )
  expect_lt(res$joint_spread, 1e-3)
  sided <- lengths(regmatches(res$key, gregexpr("s[12]", res$key)))
  expect_gt(sum(res$prob[sided >= 2]), 0.2)
  status_probe_check(res, sided)
})

# Descent shares at one partial level (a half), no sides, one site.
test_that("the group-status move keeps the clone posterior with descent shares", {
  data <- status_probe_data()
  args <- probe_args(data,
    clone_sharing = TRUE, clone_families = TRUE, max_shared_clones = 1L,
    group_parents = 2L, descent_share = TRUE, descent_share_levels = 1L,
    descent_share_alpha = 1, descent_share_beta = 1, parent_sides = FALSE
  )
  res <- moire:::clone_slot_probe(args,
    coi = c(1L, 1L, 1L, 1L), z = c(0L, 0L, 0L, 0L),
    latent = list(list(0L), list(0L), list(1L), list(2L)),
    rho = 0.9, gamma = 3, eta = 0.2, draws = 200000L, move = c("status", "families"),
    xi = 0.9
  )
  expect_lt(res$joint_spread, 1e-3)
  partial <- lengths(regmatches(res$key, gregexpr("~[1-9]", res$key)))
  expect_gt(sum(res$prob[partial >= 2]), 0.3)
  status_probe_check(res, partial)
})
