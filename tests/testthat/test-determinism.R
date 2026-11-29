test_that("Sampler reset_carried_state aligns a restored engine with a live one", {
  res <- sampler_reset_probe(seed = 17L, n_before = 11L, n_after = 20L)

  expect_identical(res$draws_a, res$draws_b)
  expect_identical(res$memo_a, res$memo_b)
  expect_identical(res$state_after_a, res$state_after_b)
  # Odd number of prior normal draws leaves a cached spare variate in the
  # distribution; resetting must discard it rather than leaving it carried.
  expect_false(identical(res$draws_a$normal, res$draws_without_reset$normal))
})

test_that("Sampler set_engine_state rejects malformed state strings", {
  expect_error(sampler_set_engine_state_probe("not a valid state"))
  expect_error(sampler_set_engine_state_probe(""))
  valid <- sampler_engine_state_probe(seed = 7L, n_draws = 5L)$state
  expect_error(sampler_set_engine_state_probe(paste(valid, "999")))
})

test_that("Sampler engine_state is independent of LC_NUMERIC", {
  old_locale <- Sys.getlocale("LC_NUMERIC")
  on.exit(Sys.setlocale("LC_NUMERIC", old_locale), add = TRUE)

  Sys.setlocale("LC_NUMERIC", "C")
  c_res <- sampler_engine_state_probe(seed = 42L, n_draws = 9L)
  expect_identical(c_res$state, c_res$roundtrip_state)

  candidates <- c("de_DE.UTF-8", "fr_FR.UTF-8", "es_ES.UTF-8", "it_IT.UTF-8", "nl_NL.UTF-8")
  switched <- NA_character_
  for (loc in candidates) {
    ok <- suppressWarnings(Sys.setlocale("LC_NUMERIC", loc))
    if (!is.na(ok) && nzchar(ok)) {
      switched <- ok
      break
    }
  }
  skip_if(is.na(switched), "no non-C LC_NUMERIC locale available")

  other_res <- sampler_engine_state_probe(seed = 42L, n_draws = 9L)
  expect_identical(other_res$state, c_res$state)
  expect_identical(other_res$roundtrip_state, c_res$state)
})

test_that("MCMC finalize and result builder are re-entrant and keep swap_barriers", {
  set.seed(11)
  sim <- simulate_data(
    coi_rate = 2,
    num_samples = 10,
    epsilon_pos = 0.01,
    epsilon_neg = 0.1,
    locus_freq_alphas = rep(list(rep(1, 4)), 5),
    missingness = 0
  )

  for (adapt in c(FALSE, TRUE)) {
    resolved <- resolve_mcmc_args(
      sim,
      verbose = FALSE,
      burnin = 40,
      samples_per_chain = 20,
      pt_chains = 3,
      adapt_temp = adapt,
      pre_adapt_steps = 10,
      temp_adapt_steps = 15,
      seed = 19L
    )
    cargs <- chain_args(resolved, 1L)
    probe <- mcmc_finalize_twice_probe(cargs)

    expect_identical(probe$first, probe$second)
    expect_length(probe$first$swap_barriers, 2L)
    expect_true(all(is.finite(probe$first$swap_barriers)))
    expect_gt(probe$num_swaps, 1)
    expect_equal(
      probe$first$swap_barriers,
      probe$raw_barriers / (probe$num_swaps %/% 2),
      tolerance = 1e-6
    )

    fit <- run_mcmc(
      sim,
      verbose = FALSE,
      burnin = 40,
      samples_per_chain = 20,
      pt_chains = 3,
      adapt_temp = adapt,
      pre_adapt_steps = 10,
      temp_adapt_steps = 15,
      seed = 19L
    )
    expect_identical(probe$first$swap_barriers, fit$chains[[1]]$swap_barriers)
  }
})

test_that("GenotypingData increments generation only on args construction and resets max_alleles", {
  set.seed(13)
  sim_large <- simulate_data(
    coi_rate = 1.5, num_samples = 6,
    locus_freq_alphas = rep(list(rep(1, 6)), 3),
    epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0
  )
  sim_small <- simulate_data(
    coi_rate = 1.5, num_samples = 6,
    locus_freq_alphas = rep(list(rep(1, 3)), 3),
    epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0
  )

  args_large <- chain_args(resolve_mcmc_args(sim_large, verbose = FALSE, seed = 1L), 1L)
  args_small <- chain_args(resolve_mcmc_args(sim_small, verbose = FALSE, seed = 1L), 1L)

  g0 <- genotyping_data_generation_probe()$after
  g1 <- genotyping_data_generation_probe(args_large, copies = 5L)
  expect_identical(g1$before, g0)
  expect_identical(g1$after, g0 + 1)
  expect_identical(g1$max_alleles, 6L)

  g2 <- genotyping_data_generation_probe(args_small, copies = 5L)
  expect_identical(g2$before, g0 + 1)
  expect_identical(g2$after, g0 + 2)
  expect_identical(g2$max_alleles, 3L)

  # Reading generation without args does not increment it.
  g3 <- genotyping_data_generation_probe()
  expect_identical(g3$before, g0 + 2)
  expect_identical(g3$after, g0 + 2)
})

test_that("Sha256 core matches published FIPS 180-4 test vectors", {
  expect_identical(
    sha256_probe(raw(0)),
    "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
  )
  expect_identical(
    sha256_probe(charToRaw("abc")),
    "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
  )
  vec_56 <- charToRaw("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq")
  expect_identical(
    sha256_probe(vec_56),
    "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"
  )
  vec_112 <- charToRaw(paste0(
    "abcdefghbcdefghicdefghijdefghijkefghijklfghijklmghijklmnhijklmno",
    "ijklmnopjklmnopqklmnopqrlmnopqrsmnopqrstnopqrstu"
  ))
  expect_identical(
    sha256_probe(vec_112),
    "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1"
  )
  million_a <- rep(charToRaw("a"), 1000000L)
  expect_identical(
    sha256_probe(million_a),
    "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"
  )

  # Streaming in arbitrary chunk sizes gives the same digest as single-shot.
  for (chunk in c(1L, 7L, 55L, 56L, 63L, 64L, 65L)) {
    expect_identical(
      sha256_probe(vec_112, chunk_size = chunk),
      "cf5b16a778af8380036ce59e7b0492370b249b11e8f07a51afac45037afee9d1"
    )
  }
})

test_that("input_sha256 hashes canonical data without touching GenotypingData", {
  set.seed(23)
  sim <- simulate_data(
    coi_rate = 1.5, num_samples = 8,
    locus_freq_alphas = list(rep(1, 3), rep(1, 5), rep(1, 4)),
    epsilon_pos = 0.01, epsilon_neg = 0.05, missingness = 0.1,
    within_host_evenness = 1, read_depth = 200
  )

  args_base <- chain_args(resolve_mcmc_args(sim, verbose = FALSE, seed = 1L), 1L)
  expect_false(is.null(args_base$read_counts))

  # Calling input_sha256 must not construct GenotypingData or bump generation.
  gen_before <- genotyping_data_generation_probe()$after
  h_base <- input_sha256(args_base)
  gen_after <- genotyping_data_generation_probe()$after
  expect_identical(gen_after, gen_before)
  expect_true(grepl("^[0-9a-f]{64}$", h_base))
  expect_identical(input_sha256(args_base), h_base)

  # Renaming samples, loci, list names, or changing sampler-only options leaves
  # the hash unchanged.
  args_renamed <- args_base
  args_renamed$sample_ids <- paste0("renamed_sample_", seq_along(args_renamed$sample_ids))
  args_renamed$loci <- paste0("renamed_locus_", seq_along(args_renamed$loci))
  names(args_renamed$data) <- args_renamed$loci
  args_renamed$data <- lapply(args_renamed$data, function(loc) {
    names(loc) <- args_renamed$sample_ids
    loc
  })
  args_renamed$seed <- 999L
  args_renamed$burnin <- 1234L
  expect_identical(input_sha256(args_renamed), h_base)

  # Flipping one observed allele changes the hash.
  args_obs <- args_base
  args_obs$data[[1]][[1]][1] <- 1L - args_obs$data[[1]][[1]][1]
  expect_false(identical(input_sha256(args_obs), h_base))

  # Flipping one missingness flag changes the hash.
  args_miss <- args_base
  args_miss$is_missing[1, 1] <- !args_miss$is_missing[1, 1]
  expect_false(identical(input_sha256(args_miss), h_base))

  # Changing one read count changes the hash (including fractional values).
  args_rc <- args_base
  args_rc$read_counts[[1]][[1]][1] <- args_rc$read_counts[[1]][[1]][1] + 0.5
  expect_false(identical(input_sha256(args_rc), h_base))

  # Changing floor_fraction or floor_reads changes the hash when reads are present.
  args_ff <- args_base
  args_ff$floor_fraction <- args_ff$floor_fraction + 0.005
  expect_false(identical(input_sha256(args_ff), h_base))

  args_fr <- args_base
  args_fr$floor_reads <- args_fr$floor_reads + 1
  expect_false(identical(input_sha256(args_fr), h_base))

  # Disabling count_observation drops read_counts and matches data without reads.
  args_no_counts <- chain_args(
    resolve_mcmc_args(sim, count_observation = FALSE, verbose = FALSE, seed = 1L),
    1L
  )
  sim_plain <- sim
  sim_plain$read_counts <- NULL
  sim_plain$depth <- NULL
  sim_plain$detection_floor <- NULL
  args_plain <- chain_args(resolve_mcmc_args(sim_plain, verbose = FALSE, seed = 1L), 1L)
  expect_false(identical(input_sha256(args_no_counts), h_base))
  expect_identical(input_sha256(args_no_counts), input_sha256(args_plain))

  # Site coordinates are hashed when site_field is on.
  sites <- rep(c("s1", "s2", "s3"), length.out = length(sim_plain$sample_ids))
  coords <- cbind(c(0, 10, 20), c(0, 5, 15))
  rownames(coords) <- c("s1", "s2", "s3")
  args_sf <- chain_args(
    resolve_mcmc_args(
      sim_plain,
      population_labels = sites,
      site_field = TRUE,
      site_coordinates = coords,
      verbose = FALSE,
      seed = 1L
    ),
    1L
  )
  h_sf <- input_sha256(args_sf)
  expect_false(identical(h_sf, input_sha256(args_plain)))

  coords_moved <- coords
  coords_moved[2, 1] <- 10.5
  args_sf_moved <- chain_args(
    resolve_mcmc_args(
      sim_plain,
      population_labels = sites,
      site_field = TRUE,
      site_coordinates = coords_moved,
      verbose = FALSE,
      seed = 1L
    ),
    1L
  )
  expect_false(identical(input_sha256(args_sf_moved), h_sf))
})



