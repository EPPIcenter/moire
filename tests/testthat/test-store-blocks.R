# Tests for summarize_acceptance(), summarize_swaps(), and store-aware
# plot_chain_swaps() (R/store_blocks.R, R/utils.R).

local_block_fixtures <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) {
      return(cache)
    }
    sim <- store_test_data(num_samples = 6L, num_loci = 3L, num_alleles = 4L, seed = 501L)

    pt3_live_dir <- tempfile("moire-blocks-pt3-live-")
    pt3_exp_dir <- tempfile("moire-blocks-pt3-exp-")
    pt1_live_dir <- tempfile("moire-blocks-pt1-live-")

    fit_pt3 <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = 40L,
      samples_per_chain = 20L,
      thin = 1L,
      num_chains = 2L,
      pt_chains = c(1, 0.85, 0.7),
      adapt_temp = TRUE,
      pre_adapt_steps = 10L,
      temp_adapt_steps = 10L,
      verbose = FALSE,
      seed = 502L
    )
    store_pt3_live <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = 40L,
      samples_per_chain = 20L,
      thin = 1L,
      num_chains = 2L,
      pt_chains = c(1, 0.85, 0.7),
      adapt_temp = TRUE,
      pre_adapt_steps = 10L,
      temp_adapt_steps = 10L,
      output_dir = pt3_live_dir,
      window = 10L,
      verbose = FALSE,
      seed = 502L
    )
    store_pt3_exp <- export_parquet(fit_pt3, pt3_exp_dir, window = 10L)

    store_pt1_live <- run_mcmc(
      sim,
      is_missing = sim$is_missing,
      burnin = 10L,
      samples_per_chain = 20L,
      thin = 1L,
      num_chains = 2L,
      pt_chains = 1L,
      output_dir = pt1_live_dir,
      window = 10L,
      verbose = FALSE,
      seed = 503L
    )

    cleanup_env <- new.env(parent = emptyenv())
    reg.finalizer(
      cleanup_env,
      function(e) unlink(c(pt3_live_dir, pt3_exp_dir, pt1_live_dir), recursive = TRUE),
      onexit = TRUE
    )

    cache <<- list(
      sim = sim,
      fit_pt3 = fit_pt3,
      store_pt3_live = store_pt3_live,
      store_pt3_exp = store_pt3_exp,
      store_pt1_live = store_pt1_live,
      pt3_live_dir = pt3_live_dir,
      pt3_exp_dir = pt3_exp_dir,
      pt1_live_dir = pt1_live_dir,
      cleanup_env = cleanup_env
    )
    cache
  }
})

# Independent hand-computation of acceptance summary from raw tables & markers.
hand_acceptance <- function(store, phase, by_chain, per_window) {
  phases <- if (identical(phase, "all")) c("burn_in", "sampling") else phase
  samplers <- read_store_table(store, "structure/samplers")
  samplers <- samplers[samplers$chain == 1L, c("sampler", "type", "target"), drop = FALSE]
  sampler_order <- samplers$sampler

  raw_acc <- read_store_table(store, "acceptance", phase = phases)
  if (!nrow(raw_acc)) {
    return(data.frame())
  }
  raw_acc$chain <- as.integer(raw_acc$chain)
  raw_acc$window <- as.integer(raw_acc$window)
  raw_acc$tempered_chain <- as.integer(raw_acc$tempered_chain)
  raw_acc$accepted <- as.numeric(raw_acc$accepted)
  raw_acc$proposed <- as.numeric(raw_acc$proposed)

  # Marker sweeps per (chain, window, phase)
  marker_rows <- list()
  for (c_idx in seq_along(store$run_dirs)) {
    ms <- moire:::closed_windows(store$run_dirs[[c_idx]])
    prev_last <- 0
    for (m in ms) {
      fi <- as.numeric(m$first_iteration)
      li <- as.numeric(m$last_iteration)
      sw <- if (li == 0 || (fi == prev_last && li == prev_last)) 0 else (li - fi + 1)
      prev_last <- li
      if (m$phase %in% phases) {
        marker_rows[[length(marker_rows) + 1L]] <- data.frame(
          chain = as.integer(c_idx),
          window = as.integer(m$window),
          phase = as.character(m$phase),
          sweeps = sw,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  mdf <- do.call(rbind, marker_rows)

  key_cols <- c(
    if (by_chain) "chain",
    if (per_window) "window",
    "phase",
    "tempered_chain",
    "sampler"
  )
  grp_id <- apply(raw_acc[key_cols], 1L, paste, collapse = "\r")
  groups <- split(seq_len(nrow(raw_acc)), grp_id)

  out_rows <- lapply(groups, function(idx) {
    sub <- raw_acc[idx, , drop = FALSE]
    first <- sub[1L, key_cols, drop = FALSE]
    acc_sum <- sum(sub$accepted)
    prop_sum <- sum(sub$proposed)
    rate_val <- if (is.na(prop_sum) || prop_sum == 0) NA_real_ else acc_sum / prop_sum
    chains_in <- unique(sub$chain)
    if (per_window) {
      m_sub <- mdf[mdf$chain %in% chains_in &
                     mdf$window == first$window &
                     mdf$phase == first$phase, , drop = FALSE]
    } else {
      m_sub <- mdf[mdf$chain %in% chains_in &
                     mdf$phase == first$phase, , drop = FALSE]
    }
    s_idx <- match(first$sampler, samplers$sampler)
    cbind(
      first,
      data.frame(
        type = samplers$type[[s_idx]],
        target = samplers$target[[s_idx]],
        accepted = acc_sum,
        proposed = prop_sum,
        rate = rate_val,
        sweeps = sum(m_sub$sweeps),
        stringsAsFactors = FALSE
      )
    )
  })
  res <- do.call(rbind, out_rows)
  ord_args <- list()
  if (by_chain) ord_args[[length(ord_args) + 1L]] <- res$chain
  if (per_window) ord_args[[length(ord_args) + 1L]] <- res$window
  ord_args[[length(ord_args) + 1L]] <- match(res$phase, c("burn_in", "sampling"))
  ord_args[[length(ord_args) + 1L]] <- res$tempered_chain
  ord_args[[length(ord_args) + 1L]] <- match(res$sampler, sampler_order)
  res <- res[do.call(order, ord_args), , drop = FALSE]
  rownames(res) <- NULL
  res
}

test_that("summarize_acceptance matches hand sums across all phase, by_chain, and per_window combinations", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()
  store <- fx$store_pt3_live

  for (ph in c("sampling", "burn_in", "all")) {
    for (bc in c(TRUE, FALSE)) {
      for (pw in c(TRUE, FALSE)) {
        got <- summarize_acceptance(store, phase = ph, by_chain = bc, per_window = pw)
        expected <- hand_acceptance(store, phase = ph, by_chain = bc, per_window = pw)
        expect_identical(names(got), names(expected))
        expect_equal(got, expected, tolerance = 1e-12,
                     info = sprintf("phase=%s by_chain=%s per_window=%s", ph, bc, pw))
        expect_false(any(is.nan(got$rate)))
      }
    }
  }

  # Verify rate is NA where proposed is NA (coi) and where proposed is 0 (split/merge at K=1)
  acc <- summarize_acceptance(store, phase = "sampling", by_chain = TRUE, per_window = FALSE)
  coi_rows <- acc[acc$sampler == "coi", , drop = FALSE]
  expect_true(all(is.na(coi_rows$proposed)))
  expect_true(all(is.na(coi_rows$rate)))
  expect_true(all(coi_rows$sweeps == 20))

  split_rows <- acc[acc$sampler %in% c("split", "merge"), , drop = FALSE]
  expect_true(nrow(split_rows) > 0L)
  expect_true(all(split_rows$proposed == 0))
  expect_true(all(is.na(split_rows$rate)))
  expect_false(any(is.nan(split_rows$rate)))

  af_rows <- acc[acc$sampler == "allele_freq", , drop = FALSE]
  expect_true(all(af_rows$proposed > 0))
  expect_equal(af_rows$rate, af_rows$accepted / af_rows$proposed, tolerance = 1e-12)
})

test_that("summarize_acceptance handles empty phase, zero-sweep Windows (H2), standalone Runs, and moire_fit errors", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()

  # Error on moire_fit with exact spec wording
  expect_error(
    summarize_acceptance(fx$fit_pt3),
    "summarize_acceptance\\(\\) reads a run store; write one with export_parquet\\(fit, dir\\)"
  )

  # Exported store has 0 burn_in Windows -> typed 0-row frame for all key combos
  for (bc in c(TRUE, FALSE)) {
    for (pw in c(TRUE, FALSE)) {
      empty_df <- summarize_acceptance(
        fx$store_pt3_exp, phase = "burn_in", by_chain = bc, per_window = pw
      )
      expect_s3_class(empty_df, "data.frame")
      expect_identical(nrow(empty_df), 0L)
      expected_cols <- c(
        if (bc) "chain",
        if (pw) "window",
        "phase", "tempered_chain", "sampler", "type", "target",
        "accepted", "proposed", "rate", "sweeps"
      )
      expect_identical(names(empty_df), expected_cols)
      if (bc) expect_type(empty_df$chain, "integer")
      if (pw) expect_type(empty_df$window, "integer")
      expect_type(empty_df$phase, "character")
      expect_type(empty_df$tempered_chain, "integer")
      expect_type(empty_df$sampler, "character")
      expect_type(empty_df$type, "character")
      expect_type(empty_df$target, "character")
      expect_type(empty_df$accepted, "double")
      expect_type(empty_df$proposed, "double")
      expect_type(empty_df$rate, "double")
      expect_type(empty_df$sweeps, "double")
    }
  }

  # Exported store sampling sweeps sum across all sampling Windows (20 sweeps)
  exp_acc <- summarize_acceptance(fx$store_pt3_exp, phase = "sampling")
  expect_true(nrow(exp_acc) > 0L)
  expect_true(all(exp_acc$sweeps == 20))

  # Standalone Run (no analysis.rds) works cleanly
  solo_parent <- tempfile("moire-blocks-solo-")
  dir.create(solo_parent, recursive = TRUE)
  on.exit(unlink(solo_parent, recursive = TRUE), add = TRUE)
  file.copy(file.path(fx$pt3_live_dir, "chain-01"), solo_parent, recursive = TRUE)
  solo <- open_moire_store(file.path(solo_parent, "chain-01"))
  expect_null(solo$analysis)
  solo_acc <- summarize_acceptance(solo, phase = "sampling")
  full_c1 <- summarize_acceptance(fx$store_pt3_live, phase = "sampling")
  full_c1 <- full_c1[full_c1$chain == 1L, , drop = FALSE]
  rownames(full_c1) <- NULL
  expect_equal(solo_acc, full_c1, tolerance = 1e-12)

  # H2: Zero-sweep Window (first_iteration == prev_last && last_iteration == prev_last)
  # and init-failure Window (last_iteration == 0) contribute 0 sweeps, not 1.
  h2_dir <- tempfile("moire-blocks-h2-")
  dir.create(h2_dir, recursive = TRUE)
  on.exit(unlink(h2_dir, recursive = TRUE), add = TRUE)
  file.copy(file.path(fx$pt3_live_dir, "chain-01"), h2_dir, recursive = TRUE)
  rd <- file.path(h2_dir, "chain-01")
  # Add a zero-sweep sampling Window 6 with first_iteration == last_iteration == 60
  # (matching Window 5's last_iteration == 60) and a copy of Window 5's acceptance
  # with zeroed deltas.
  acc5 <- as.data.frame(
    nanoparquet::read_parquet(file.path(rd, "acceptance", "window-000005.parquet")),
    stringsAsFactors = FALSE
  )
  acc6 <- acc5
  acc6$window <- rep(6, nrow(acc6))
  acc6$accepted <- rep(0, nrow(acc6))
  acc6$proposed[!is.na(acc6$proposed)] <- 0
  schema <- moire:::store_schema(fx$store_pt3_live$model, fx$store_pt3_live$sampler_args)
  moire:::commit_window(
    run_dir = rd,
    window = 6L,
    tables = list(acceptance = acc6),
    meta = list(first_iteration = 60L, last_iteration = 60L,
                phase = "sampling", recorded_rows = 0L),
    schema = schema
  )
  h2_store <- open_moire_store(rd)
  h2_pw <- summarize_acceptance(h2_store, phase = "sampling", per_window = TRUE)
  expect_true(all(h2_pw$sweeps[h2_pw$window == 6L] == 0))
  h2_agg <- summarize_acceptance(h2_store, phase = "sampling", per_window = FALSE)
  expect_true(all(h2_agg$sweeps == 20))
})

# Independent hand-computation of swap summary on a live store with `chains` rows.
hand_swaps <- function(store, phase, by_chain, per_window) {
  phases <- if (identical(phase, "all")) c("burn_in", "sampling") else phase
  raw_sw <- read_store_table(store, "swaps", phase = phases)
  raw_ch <- read_store_table(store, "chains")
  if (!nrow(raw_sw)) {
    return(data.frame())
  }

  raw_sw$chain <- as.integer(raw_sw$chain)
  raw_sw$window <- as.integer(raw_sw$window)
  raw_sw$temperature_pair <- as.integer(raw_sw$temperature_pair)
  raw_sw$accepted <- as.numeric(raw_sw$accepted)
  raw_sw$attempted <- as.numeric(raw_sw$attempted)
  raw_sw$barrier <- as.numeric(raw_sw$barrier)
  raw_sw$barrier[!is.finite(raw_sw$barrier)] <- NA_real_

  # Resolve (temperature, next_temperature) per (chain, window, temperature_pair)
  # directly from the chains Trace at each Window's last sweep.
  raw_sw$temperature <- NA_real_
  raw_sw$next_temperature <- NA_real_
  for (i in seq_len(nrow(raw_sw))) {
    c_i <- raw_sw$chain[[i]]
    w_i <- raw_sw$window[[i]]
    p_i <- raw_sw$temperature_pair[[i]]
    ch_sub <- raw_ch[raw_ch$chain == c_i & raw_ch$window == w_i, , drop = FALSE]
    max_it <- max(ch_sub$iteration)
    ch_last <- ch_sub[ch_sub$iteration == max_it, , drop = FALSE]
    raw_sw$temperature[[i]] <- ch_last$temperature[ch_last$temperature_slot == p_i]
    raw_sw$next_temperature[[i]] <- ch_last$temperature[ch_last$temperature_slot == (p_i + 1L)]
  }

  mean_or_na <- function(v) {
    v <- v[!is.na(v)]
    if (length(v)) mean(v) else NA_real_
  }

  # First aggregate per chain (if !per_window) so cross-chain aggregation averages
  # each Run's last value / last non-missing barrier.
  if (!per_window) {
    grp_id <- paste(raw_sw$chain, raw_sw$phase, raw_sw$temperature_pair, sep = "\r")
    per_run <- do.call(rbind, lapply(split(seq_len(nrow(raw_sw)), grp_id), function(idx) {
      sub <- raw_sw[idx, , drop = FALSE]
      sub <- sub[order(sub$window), , drop = FALSE]
      last_i <- nrow(sub)
      bars <- sub$barrier[!is.na(sub$barrier)]
      acc_s <- sum(sub$accepted)
      att_s <- sum(sub$attempted)
      data.frame(
        chain = sub$chain[[1L]],
        phase = sub$phase[[1L]],
        temperature_pair = sub$temperature_pair[[1L]],
        temperature = sub$temperature[[last_i]],
        next_temperature = sub$next_temperature[[last_i]],
        accepted = acc_s,
        attempted = att_s,
        rate = if (att_s > 0) acc_s / att_s else NA_real_,
        barrier = if (length(bars)) bars[[length(bars)]] else NA_real_,
        stringsAsFactors = FALSE
      )
    }))
  } else {
    per_run <- raw_sw
    per_run$rate <- ifelse(per_run$attempted > 0, per_run$accepted / per_run$attempted, NA_real_)
    per_run <- per_run[, c(
      "chain", "window", "phase", "temperature_pair",
      "temperature", "next_temperature", "accepted", "attempted", "rate", "barrier"
    )]
  }

  if (!by_chain) {
    key_cols <- c(if (per_window) "window", "phase", "temperature_pair")
    grp_id <- do.call(paste, c(per_run[key_cols], list(sep = "\r")))
    res <- do.call(rbind, lapply(split(seq_len(nrow(per_run)), grp_id), function(idx) {
      sub <- per_run[idx, , drop = FALSE]
      first <- sub[1L, key_cols, drop = FALSE]
      acc_s <- sum(sub$accepted)
      att_s <- sum(sub$attempted)
      cbind(
        first,
        data.frame(
          temperature = mean_or_na(sub$temperature),
          next_temperature = mean_or_na(sub$next_temperature),
          accepted = acc_s,
          attempted = att_s,
          rate = if (att_s > 0) acc_s / att_s else NA_real_,
          barrier = mean_or_na(sub$barrier),
          stringsAsFactors = FALSE
        )
      )
    }))
  } else {
    res <- per_run
  }

  ord_args <- list()
  if (by_chain) ord_args[[length(ord_args) + 1L]] <- res$chain
  if (per_window) ord_args[[length(ord_args) + 1L]] <- res$window
  ord_args[[length(ord_args) + 1L]] <- match(res$phase, c("burn_in", "sampling"))
  ord_args[[length(ord_args) + 1L]] <- res$temperature_pair
  res <- res[do.call(order, ord_args), , drop = FALSE]
  rownames(res) <- NULL
  res
}

test_that("summarize_swaps matches hand sums, chains temperatures, burn_in_ended payload, and AdaptBurnin barriers", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()
  store <- fx$store_pt3_live

  for (ph in c("sampling", "burn_in", "all")) {
    for (bc in c(TRUE, FALSE)) {
      for (pw in c(TRUE, FALSE)) {
        got <- summarize_swaps(store, phase = ph, by_chain = bc, per_window = pw)
        expected <- hand_swaps(store, phase = ph, by_chain = bc, per_window = pw)
        expect_identical(names(got), names(expected))
        expect_equal(got, expected, tolerance = 1e-12,
                     info = sprintf("phase=%s by_chain=%s per_window=%s", ph, bc, pw))
        expect_false(any(is.nan(got$rate)))
      }
    }
  }

  # Aggregated sampling temperatures equal each Run's burn_in_ended payload temperatures
  sw_samp <- summarize_swaps(store, phase = "sampling", by_chain = TRUE, per_window = FALSE)
  for (c_idx in seq_along(store$run_dirs)) {
    bi_temps <- as.numeric(unlist(
      moire:::store_burn_in_ended_payload(store$run_dirs[[c_idx]])$temperatures
    ))
    sub <- sw_samp[sw_samp$chain == c_idx, , drop = FALSE]
    expect_equal(sub$temperature, bi_temps[seq_len(nrow(sub))], tolerance = 1e-12)
    expect_equal(sub$next_temperature, bi_temps[seq_len(nrow(sub)) + 1L], tolerance = 1e-12)
    expect_true(all(is.na(sub$barrier)))
  }

  # AdaptBurnin has non-missing barrier in burn-in Windows and per_window returns it
  sw_bi_pw <- summarize_swaps(store, phase = "burn_in", by_chain = TRUE, per_window = TRUE)
  expect_true(any(!is.na(sw_bi_pw$barrier)))
  expect_true(all(is.na(sw_bi_pw$barrier[sw_bi_pw$window == 0L])))
  sw_bi_agg <- summarize_swaps(store, phase = "burn_in", by_chain = TRUE, per_window = FALSE)
  expect_true(all(!is.na(sw_bi_agg$barrier)))

  # Cross-chain by_chain = FALSE averages each Run's last temperature and last non-missing barrier
  sw_bi_pooled <- summarize_swaps(store, phase = "burn_in", by_chain = FALSE, per_window = FALSE)
  for (p in unique(sw_bi_pooled$temperature_pair)) {
    sub_c <- sw_bi_agg[sw_bi_agg$temperature_pair == p, , drop = FALSE]
    row_p <- sw_bi_pooled[sw_bi_pooled$temperature_pair == p, , drop = FALSE]
    expect_equal(row_p$temperature, mean(sub_c$temperature), tolerance = 1e-12)
    expect_equal(row_p$next_temperature, mean(sub_c$next_temperature), tolerance = 1e-12)
    expect_equal(row_p$barrier, mean(sub_c$barrier), tolerance = 1e-12)
  }
})

test_that("summarize_swaps handles pt_chains = 1, empty phases, H3 empty chains/ fallbacks, and moire_fit errors", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()

  # Error on moire_fit with exact spec wording
  expect_error(
    summarize_swaps(fx$fit_pt3),
    "summarize_swaps\\(\\) reads a run store; write one with export_parquet\\(fit, dir\\)"
  )

  # pt_chains = 1 returns typed 0-row data frame with full schema
  for (bc in c(TRUE, FALSE)) {
    for (pw in c(TRUE, FALSE)) {
      z <- summarize_swaps(fx$store_pt1_live, phase = "all", by_chain = bc, per_window = pw)
      expect_s3_class(z, "data.frame")
      expect_identical(nrow(z), 0L)
      expected_cols <- c(
        if (bc) "chain",
        if (pw) "window",
        "phase", "temperature_pair", "temperature", "next_temperature",
        "accepted", "attempted", "rate", "barrier"
      )
      expect_identical(names(z), expected_cols)
      if (bc) expect_type(z$chain, "integer")
      if (pw) expect_type(z$window, "integer")
      expect_type(z$phase, "character")
      expect_type(z$temperature_pair, "integer")
      expect_type(z$temperature, "double")
      expect_type(z$next_temperature, "double")
      expect_type(z$accepted, "double")
      expect_type(z$attempted, "double")
      expect_type(z$rate, "double")
      expect_type(z$barrier, "double")
    }
  }

  # Exported store: phase = "burn_in" gives typed 0-row frame
  exp_bi <- summarize_swaps(fx$store_pt3_exp, phase = "burn_in")
  expect_identical(nrow(exp_bi), 0L)
  expect_identical(
    names(exp_bi),
    c("chain", "phase", "temperature_pair", "temperature", "next_temperature",
      "accepted", "attempted", "rate", "barrier")
  )

  # H3: Exported store has empty chains/ -> falls back to burn_in_ended$temperatures
  expect_identical(nrow(read_store_table(fx$store_pt3_exp, "chains")), 0L)
  exp_sw <- summarize_swaps(fx$store_pt3_exp, phase = "sampling", by_chain = TRUE)
  expect_true(nrow(exp_sw) > 0L)
  for (c_idx in seq_along(fx$store_pt3_exp$run_dirs)) {
    bi_temps <- as.numeric(unlist(
      moire:::store_burn_in_ended_payload(fx$store_pt3_exp$run_dirs[[c_idx]])$temperatures
    ))
    sub <- exp_sw[exp_sw$chain == c_idx, , drop = FALSE]
    expect_equal(sub$temperature, bi_temps[seq_len(nrow(sub))], tolerance = 1e-12)
    expect_equal(sub$next_temperature, bi_temps[seq_len(nrow(sub)) + 1L], tolerance = 1e-12)
  }

  # H3: 0-recorded_rows Window with empty chains/ falls back to previous Window's temperatures,
  # and attempted == 0 gives rate = NA_real_ (not NaN)
  h3_dir <- tempfile("moire-blocks-h3-")
  dir.create(h3_dir, recursive = TRUE)
  on.exit(unlink(h3_dir, recursive = TRUE), add = TRUE)
  file.copy(file.path(fx$pt3_live_dir, "chain-01"), h3_dir, recursive = TRUE)
  rd <- file.path(h3_dir, "chain-01")
  schema <- moire:::store_schema(fx$store_pt3_live$model, fx$store_pt3_live$sampler_args)
  sw6 <- data.frame(
    window = c(6, 6),
    phase = c("sampling", "sampling"),
    temperature_pair = c(0, 1),
    accepted = c(0, 0),
    attempted = c(0, 0),
    barrier = c(NA_real_, NA_real_),
    stringsAsFactors = FALSE
  )
  moire:::commit_window(
    run_dir = rd,
    window = 6L,
    tables = list(swaps = sw6),
    meta = list(first_iteration = 60L, last_iteration = 60L,
                phase = "sampling", recorded_rows = 0L),
    schema = schema
  )
  h3_store <- open_moire_store(rd)
  h3_pw <- summarize_swaps(h3_store, phase = "sampling", per_window = TRUE)
  w5 <- h3_pw[h3_pw$window == 5L, , drop = FALSE]
  w6 <- h3_pw[h3_pw$window == 6L, , drop = FALSE]
  expect_equal(w6$temperature, w5$temperature, tolerance = 1e-12)
  expect_equal(w6$next_temperature, w5$next_temperature, tolerance = 1e-12)
  expect_true(all(is.na(w6$rate)))
  expect_false(any(is.nan(w6$rate)))

  # H3: Fallback to sampler_args$pt_chains when chains/ and burn_in_ended are absent,
  # and to NA_real_ on a standalone Run with no analysis.rds
  h3_fb_dir <- tempfile("moire-blocks-h3-fb-")
  dir.create(h3_fb_dir, recursive = TRUE)
  on.exit(unlink(h3_fb_dir, recursive = TRUE), add = TRUE)
  file.copy(fx$pt3_live_dir, h3_fb_dir, recursive = TRUE)
  root_fb <- file.path(h3_fb_dir, basename(fx$pt3_live_dir))
  rd_fb <- file.path(root_fb, "chain-01")
  # Keep only Window 0 (burn_in) and strip chains/ so Window 0 has 0 chains rows
  for (w in 1:5) {
    unlink(file.path(rd_fb, "_closed", sprintf("window-%06d", w)))
  }
  m0_path <- file.path(rd_fb, "_closed", "window-000000")
  m0 <- jsonlite::fromJSON(m0_path, simplifyVector = FALSE)
  m0$tables$chains <- 0L
  moire:::write_json_atomic(m0_path, m0, pretty = TRUE)

  # Inside Analysis -> falls back to sampler_args$pt_chains
  st_fb_in <- open_moire_store(rd_fb)
  sw_fb_in <- summarize_swaps(st_fb_in, phase = "burn_in", per_window = TRUE)
  pt_init <- as.numeric(fx$store_pt3_live$sampler_args$pt_chains)
  expect_equal(sw_fb_in$temperature, pt_init[1:2], tolerance = 1e-12)
  expect_equal(sw_fb_in$next_temperature, pt_init[2:3], tolerance = 1e-12)

  # Standalone (remove parent analysis.rds) -> falls back to NA_real_
  unlink(file.path(root_fb, "analysis.rds"))
  st_fb_solo <- open_moire_store(rd_fb)
  expect_null(st_fb_solo$analysis)
  sw_fb_solo <- summarize_swaps(st_fb_solo, phase = "burn_in", per_window = TRUE)
  expect_true(all(is.na(sw_fb_solo$temperature)))
  expect_true(all(is.na(sw_fb_solo$next_temperature)))
})

test_that("plot_chain_swaps on a store matches fit parity, uses exact mid-run attempted counts, aligns by Run number, and handles pt_chains = 1", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()

  # Completed run parity (exported and live vs fit)
  expect_store_base_parity(fx$fit_pt3, fx$store_pt3_exp)
  p_fit <- plot_chain_swaps(fx$fit_pt3)
  p_live <- plot_chain_swaps(fx$store_pt3_live)
  expect_identical(length(p_live), length(p_fit))
  sw_live <- summarize_swaps(fx$store_pt3_live, phase = "sampling", by_chain = TRUE)
  for (i in seq_along(p_live)) {
    expect_s3_class(p_live[[i]], "ggplot")
    sub <- sw_live[sw_live$chain == i, , drop = FALSE]
    temps <- as.numeric(unlist(
      moire:::store_burn_in_ended_payload(fx$store_pt3_live$run_dirs[[i]])$temperatures
    ))
    mid_t <- (temps[-length(temps)] + temps[-1L]) / 2
    expect_equal(p_live[[i]]$data$swap_rate, sub$rate, tolerance = 1e-12)
    expect_equal(p_live[[i]]$data$temp, mid_t, tolerance = 1e-12)
    expect_no_warning(ggplot2::ggplot_build(p_live[[i]]))
  }

  # Mid-run store: drop the last sampling marker (Window 5) from both chains ->
  # swap_rate equals exact accepted / attempted from Window 4 only
  mid_parent <- tempfile("moire-blocks-mid-")
  dir.create(mid_parent, recursive = TRUE)
  on.exit(unlink(mid_parent, recursive = TRUE), add = TRUE)
  file.copy(fx$pt3_live_dir, mid_parent, recursive = TRUE)
  mid_root <- file.path(mid_parent, basename(fx$pt3_live_dir))
  for (cn in c("chain-01", "chain-02")) {
    unlink(file.path(mid_root, cn, "_closed", "window-000005"))
  }
  mid_store <- open_moire_store(mid_root)
  p_mid <- plot_chain_swaps(mid_store)
  expect_identical(length(p_mid), 2L)
  raw_sw <- read_store_table(mid_store, "swaps", phase = "sampling")
  expect_true(any(raw_sw$accepted > 0))
  for (c_idx in 1:2) {
    sub <- raw_sw[raw_sw$chain == c_idx, , drop = FALSE]
    sub <- sub[order(sub$temperature_pair), , drop = FALSE]
    expected_rate <- as.numeric(sub$accepted) / as.numeric(sub$attempted)
    old_wrong_rate <- as.numeric(sub$accepted) / (mid_store$sampler_args$samples_per_chain / 2)
    expect_equal(p_mid[[c_idx]]$data$swap_rate, expected_rate, tolerance = 1e-12)
    if (any(sub$accepted > 0)) {
      expect_false(isTRUE(all.equal(p_mid[[c_idx]]$data$swap_rate, old_wrong_rate)))
    }
    expect_no_warning(ggplot2::ggplot_build(p_mid[[c_idx]]))
  }

  # Mid-run Run-number alignment (M1): drop ALL sampling markers from chain-01,
  # leaving only chain-02 with sampling swaps. Plot 2 must align chain-02's own
  # temp_gradient (not chain-01's), and plot 1 must have 0 rows cleanly.
  unlink(file.path(mid_root, "chain-01", "_closed", "window-000004"))
  mid_c2_only <- open_moire_store(mid_root)
  p_c2 <- plot_chain_swaps(mid_c2_only)
  expect_identical(length(p_c2), 2L)
  expect_identical(nrow(p_c2[[1]]$data), 0L)
  expect_identical(names(p_c2[[1]]$data), c("swap_rate", "temp"))
  expect_no_warning(ggplot2::ggplot_build(p_c2[[1]]))

  c1_temps <- as.numeric(unlist(
    moire:::store_burn_in_ended_payload(mid_c2_only$run_dirs[[1]])$temperatures
  ))
  c2_temps <- as.numeric(unlist(
    moire:::store_burn_in_ended_payload(mid_c2_only$run_dirs[[2]])$temperatures
  ))
  expect_false(isTRUE(all.equal(c1_temps, c2_temps)))
  c2_mid_t <- (c2_temps[-length(c2_temps)] + c2_temps[-1L]) / 2
  c2_sw <- summarize_swaps(mid_c2_only, phase = "sampling", by_chain = TRUE)
  expect_equal(p_c2[[2]]$data$swap_rate, c2_sw$rate, tolerance = 1e-12)
  expect_equal(p_c2[[2]]$data$temp, c2_mid_t, tolerance = 1e-12)
  expect_no_warning(ggplot2::ggplot_build(p_c2[[2]]))

  # Also drop Window 3 on chain-01 so chain-01 has no burn_in_ended event yet
  unlink(file.path(mid_root, "chain-01", "_closed", "window-000003"))
  mid_bi <- open_moire_store(mid_root)
  p_bi <- plot_chain_swaps(mid_bi)
  expect_identical(length(p_bi), 2L)
  expect_identical(nrow(p_bi[[1]]$data), 0L)
  expect_equal(p_bi[[2]]$data$swap_rate, c2_sw$rate, tolerance = 1e-12)
  expect_equal(p_bi[[2]]$data$temp, c2_mid_t, tolerance = 1e-12)
  expect_no_warning(ggplot2::ggplot_build(p_bi[[1]]))
  expect_no_warning(ggplot2::ggplot_build(p_bi[[2]]))

  # pt_chains = 1 store: returns clean 0-row ggplots without error or warning
  p_pt1 <- plot_chain_swaps(fx$store_pt1_live)
  expect_identical(length(p_pt1), 2L)
  for (g in p_pt1) {
    expect_s3_class(g, "ggplot")
    expect_identical(nrow(g$data), 0L)
    expect_identical(names(g$data), c("swap_rate", "temp"))
    expect_no_warning(ggplot2::ggplot_build(g))
  }
})

test_that("plot_chain_swaps(per_window = TRUE) plots per-Window swap rates with burn-in shading and errors on fits", {
  skip_if_not_installed("nanoparquet")
  skip_if_not_installed("jsonlite")

  fx <- local_block_fixtures()

  # Error on moire_fit
  expect_error(
    plot_chain_swaps(fx$fit_pt3, per_window = TRUE),
    "run store"
  )

  # Live pt_chains = 3 store: 2 chains, 6 Windows x 2 pairs = 12 rows per plot
  plots <- plot_chain_swaps(fx$store_pt3_live, per_window = TRUE)
  expect_identical(length(plots), 2L)
  sw_pw <- summarize_swaps(fx$store_pt3_live, phase = "all", by_chain = TRUE, per_window = TRUE)
  for (c_idx in 1:2) {
    g <- plots[[c_idx]]
    expect_s3_class(g, "ggplot")
    expected <- sw_pw[sw_pw$chain == c_idx, , drop = FALSE]
    expect_identical(nrow(g$data), nrow(expected))
    expect_equal(g$data$window, expected$window)
    expect_equal(g$data$temperature_pair, expected$temperature_pair)
    expect_equal(g$data$rate, expected$rate, tolerance = 1e-12)
    # Burn-in shading layer present (GeomRect)
    layer_geoms <- vapply(g$layers, function(l) class(l$geom)[1L], character(1))
    expect_true("GeomRect" %in% layer_geoms)
    expect_no_warning(ggplot2::ggplot_build(g))
  }

  # Exported store (no burn-in Windows) and pt_chains = 1 store both build cleanly
  p_exp <- plot_chain_swaps(fx$store_pt3_exp, per_window = TRUE)
  expect_identical(length(p_exp), 2L)
  for (g in p_exp) {
    expect_s3_class(g, "ggplot")
    expect_no_warning(ggplot2::ggplot_build(g))
  }

  p_pt1_pw <- plot_chain_swaps(fx$store_pt1_live, per_window = TRUE)
  expect_identical(length(p_pt1_pw), 2L)
  for (g in p_pt1_pw) {
    expect_s3_class(g, "ggplot")
    expect_identical(nrow(g$data), 0L)
    expect_no_warning(ggplot2::ggplot_build(g))
  }
})
