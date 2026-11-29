# Diagnostic for the 100-host reactive 26-locus pilot anomalies on build 0c395ab:
#   1) Does longer burn-in (4 chains x 2000+1000 vs 2 chains x 500+300) fix the
#      26-locus `paper` parent-offspring drop (2.0/5.2 previously)?
#   2) What drives the higher COI MAE under `paper` (0.28 vs 0.19 previously)?
#      Inspects COI bias/MAE stratified by true COI (1, 2, 3, 4+), effective COI,
#      eps_pos, eps_neg, relatedness, clone_fill_rate, clone_concentration,
#      founder_mismatch_rate, site_field_*, carried clone counts, and convergence
#      (check_fit(), split-R-hat, ESS).
#
#   Rscript data-raw/transmission_sim/check_burnin_coi.R [/tmp/moire_0c395ab] [out.rds]

args <- commandArgs(trailingOnly = TRUE)
lib <- if (length(args) >= 1L) args[1] else "/tmp/moire_0c395ab"
out_rds <- if (length(args) >= 2L) args[2] else "data-raw/transmission_sim/pilot_out/burnin_coi_diag.rds"
options(width = 150L)

suppressMessages({
  library(moire, lib.loc = lib)
  library(pfsim)
})

panel <- pfsim::mad4hatter_d1
r <- recombination_fractions(panel)
field_loci <- nrow(panel)

make_dataset <- function(seed, n = 100L, num_loci = 26L) {
  set.seed(seed)
  side <- 6L; spacing <- 10
  landscape <- simulate_landscape(
    side = side, size = 100L, num_loci = field_loci,
    num_alleles = sample(4:12, field_loci, replace = TRUE), generations = 600L
  )
  hosts <- make_hosts(1500L, side, spacing, villages = 16L)
  field <- simulate_field(hosts, landscape, r, dispersal = 2, bite_rate = 0.6, cotransmission = 0.5)
  sampled <- sample_field(field, "reactive", n = n, index = 20L, radius = 2)
  observed_loci <- sort(sample.int(field_loci, num_loci))
  sim <- observe_sample(field, sampled, landscape, loci = observed_loci, epsilon_pos = 0.01, epsilon_neg = 0.05)
  truth <- pair_table(field, sampled)
  list(seed = seed, sampled = sampled, sim = sim, truth = truth)
}

run_one_fit <- function(ds, model, regime, chains, burnin, samples) {
  sim <- ds$sim
  sampled <- ds$sampled
  truth <- ds$truth
  seed <- ds$seed

  started <- Sys.time()
  if (model == "none") {
    fit <- moire::run_mcmc(
      sim, sim$is_missing,
      clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
      num_chains = chains, num_cores = chains,
      burnin = burnin, samples_per_chain = samples,
      verbose = FALSE, seed = 1000L + seed
    )
  } else {
    sites <- match(sampled$village, sort(unique(sampled$village)))
    names(sites) <- sim$sample_ids
    site_levels <- factor(sites, levels = seq_len(max(sites)))
    site_coordinates <- cbind(
      x = as.numeric(tapply(sampled$reported_x, site_levels, mean)),
      y = as.numeric(tapply(sampled$reported_y, site_levels, mean))
    )
    rownames(site_coordinates) <- as.character(seq_len(nrow(site_coordinates)))
    fit <- moire::run_mcmc(
      sim, sim$is_missing,
      clone_sharing = TRUE, clone_families = TRUE,
      group_parents = 2L, founder_mismatch_beta = 1e5,
      free_origin = TRUE, population_labels = sites,
      site_field = TRUE, site_coordinates = site_coordinates,
      kin_table_moves = TRUE, kin_table_shift = 0,
      clone_formation_fraction = 0, descent_share = TRUE,
      num_chains = chains, num_cores = chains,
      burnin = burnin, samples_per_chain = samples,
      verbose = FALSE, seed = 1000L + seed
    )
  }
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))

  # Convergence diagnostics
  flags <- invisible(utils::capture.output(fl <- moire::check_fit(fit)))
  # Compute explicit sample effective COI and parameter R-hat/ESS via package internals
  split_rhat_fn <- getFromNamespace("split_rhat", "moire")
  ess_chains_fn <- getFromNamespace("ess_chains", "moire")
  fit_series_fn <- getFromNamespace("fit_series", "moire")
  fit_model_fn <- getFromNamespace("fit_model", "moire")
  sample_ecoi_fn <- getFromNamespace("sample_effective_coi", "moire")

  fmodel <- fit_model_fn(fit)
  n_s <- length(sim$sample_ids)
  ecoi_rhat <- numeric(n_s)
  ecoi_ess <- numeric(n_s)
  coi_rhat <- numeric(n_s)
  coi_ess <- numeric(n_s)
  carried_mean <- numeric(n_s)
  carried_any <- numeric(n_s)
  for (s in seq_len(n_s)) {
    ec_ch <- lapply(fit$chains, function(ch) sample_ecoi_fn(ch, s, fmodel))
    coi_ch <- lapply(fit$chains, function(ch) ch$coi[[s]])
    ecoi_rhat[s] <- split_rhat_fn(ec_ch)
    ecoi_ess[s] <- ess_chains_fn(ec_ch)
    coi_rhat[s] <- split_rhat_fn(coi_ch)
    coi_ess[s] <- ess_chains_fn(coi_ch)
    cc <- unlist(lapply(fit$chains, function(ch) lengths(ch$carried_clones[[s]])), use.names = FALSE)
    carried_mean[s] <- mean(cc)
    carried_any[s] <- mean(cc > 0L)
  }

  pseries <- fit_series_fn(fit)
  param_diag <- do.call(rbind, lapply(pseries, function(ps) {
    vals <- unlist(ps$chains, use.names = FALSE)
    data.frame(
      parameter = ps$parameter,
      population = ps$population,
      post_mean = mean(vals),
      post_med = stats::median(vals),
      rhat = split_rhat_fn(ps$chains),
      ess = ess_chains_fn(ps$chains),
      stringsAsFactors = FALSE
    )
  }))

  # Pairs
  pairs <- moire::summarize_shared_clones(fit)$pairs
  key <- function(x, y) paste(pmin(x, y), pmax(x, y))
  m <- match(key(truth$i, truth$j), key(match(pairs$sample_1, sim$sample_ids), match(pairs$sample_2, sim$sample_ids)))
  tr <- truth
  tr$post_related <- pairs$post_related[m]
  tr$post_descent <- pairs$post_shared_descent[m]

  # Per-sample summaries
  sids <- sim$sample_ids
  coi <- moire::summarize_coi(fit)
  ecoi <- moire::summarize_effective_coi(fit)
  rel <- moire::summarize_relatedness(fit)
  ep <- moire::summarize_epsilon_pos(fit)
  en <- moire::summarize_epsilon_neg(fit)

  idx_c <- match(sids, coi$sample_id)
  idx_e <- match(sids, ecoi$sample_id)
  idx_r <- match(sids, rel$sample_id)
  idx_p <- match(sids, ep$sample_id)
  idx_n <- match(sids, en$sample_id)

  vtab <- table(sampled$village)
  sample_df <- data.frame(
    sample_id = sids,
    village = sampled$village,
    village_n = as.integer(vtab[as.character(sampled$village)]),
    true_coi = as.numeric(sim$sample_cois),
    naive_coi = as.numeric(coi$naive_coi[idx_c]),
    post_coi_mean = coi$post_coi_mean[idx_c],
    post_coi_med = coi$post_coi_med[idx_c],
    post_ecoi_mean = ecoi$post_effective_coi_mean[idx_e],
    post_rel_mean = rel$post_relatedness_mean[idx_r],
    post_eps_pos_mean = ep$post_eps_pos_mean[idx_p],
    post_eps_neg_mean = en$post_eps_neg_mean[idx_n],
    carried_clones_mean = carried_mean,
    carried_any_prob = carried_any,
    ecoi_rhat = ecoi_rhat,
    ecoi_ess = ecoi_ess,
    coi_rhat = coi_rhat,
    coi_ess = coi_ess,
    stringsAsFactors = FALSE
  )

  # Per-chain mean COI and clone_fill_rate to inspect chain disagreement directly
  chain_means <- data.frame(
    chain = seq_along(fit$chains),
    mean_coi = vapply(fit$chains, function(ch) mean(ch$mean_coi), numeric(1)),
    clone_fill_rate = vapply(fit$chains, function(ch) mean(ch$clone_fill_rate), numeric(1)),
    clone_concentration = vapply(fit$chains, function(ch) mean(ch$clone_concentration), numeric(1)),
    founder_mismatch_rate = vapply(fit$chains, function(ch) mean(ch$founder_mismatch_rate), numeric(1)),
    avg_sample_coi = vapply(fit$chains, function(ch) mean(unlist(ch$coi)), numeric(1)),
    avg_eps_pos = vapply(fit$chains, function(ch) mean(unlist(ch$eps_pos)), numeric(1)),
    avg_eps_neg = vapply(fit$chains, function(ch) mean(unlist(ch$eps_neg)), numeric(1)),
    avg_relatedness = vapply(fit$chains, function(ch) mean(unlist(ch$relatedness)), numeric(1))
  )

  list(
    seed = seed, model = model, regime = regime,
    chains = chains, burnin = burnin, samples = samples,
    minutes = minutes,
    truth = tr,
    sample_df = sample_df,
    param_diag = param_diag,
    chain_means = chain_means,
    flags = fl
  )
}

datasets <- list(make_dataset(1L), make_dataset(2L))

specs <- list(
  list(ds_idx = 1L, model = "none",  regime = "short", chains = 2L, burnin = 500L,  samples = 300L),
  list(ds_idx = 1L, model = "paper", regime = "short", chains = 2L, burnin = 500L,  samples = 300L),
  list(ds_idx = 2L, model = "none",  regime = "short", chains = 2L, burnin = 500L,  samples = 300L),
  list(ds_idx = 2L, model = "paper", regime = "short", chains = 2L, burnin = 500L,  samples = 300L),
  list(ds_idx = 1L, model = "none",  regime = "long",  chains = 4L, burnin = 2000L, samples = 1000L),
  list(ds_idx = 1L, model = "paper", regime = "long",  chains = 4L, burnin = 2000L, samples = 1000L),
  list(ds_idx = 2L, model = "none",  regime = "long",  chains = 4L, burnin = 2000L, samples = 1000L),
  list(ds_idx = 2L, model = "paper", regime = "long",  chains = 4L, burnin = 2000L, samples = 1000L)
)

# Run fits cleanly without nested mclapply (run_mcmc uses num_cores = chains),
# printing progress and saving after each fit.
dir.create(dirname(out_rds), recursive = TRUE, showWarnings = FALSE)
results <- vector("list", length(specs))
for (k in seq_along(specs)) {
  sp <- specs[[k]]
  cat(sprintf("[%s] Running %d/%d: seed=%d model=%s regime=%s (%d chains x %d+%d)...\n",
              format(Sys.time(), "%H:%M:%S"), k, length(specs),
              datasets[[sp$ds_idx]]$seed, sp$model, sp$regime, sp$chains, sp$burnin, sp$samples))
  flush.console()
  r_k <- run_one_fit(datasets[[sp$ds_idx]], sp$model, sp$regime, sp$chains, sp$burnin, sp$samples)
  results[[k]] <- r_k
  saveRDS(results[seq_len(k)], out_rds)
  cat(sprintf("  done in %.2f min | COI MAE=%.3f (bias=%+.3f) | flags=%d | max_ecoi_rhat=%.3f | max_param_rhat=%.3f\n",
              r_k$minutes,
              mean(abs(r_k$sample_df$post_coi_mean - r_k$sample_df$true_coi)),
              mean(r_k$sample_df$post_coi_mean - r_k$sample_df$true_coi),
              nrow(r_k$flags),
              max(r_k$sample_df$ecoi_rhat, na.rm = TRUE),
              max(r_k$param_diag$rhat, na.rm = TRUE)))
  flush.console()
}
saveRDS(results, out_rds)

# Print comprehensive report
cat("\n================================================================================\n")
cat("1. PAIR DETECTION & CONVERGENCE: SHORT (2x 500+300) vs LONG (4x 2000+1000)\n")
cat("================================================================================\n")

pair_rows <- do.call(rbind, lapply(results, function(r) {
  tr <- r$truth
  is_neg <- tr$descent_20 == 0
  fmt_k <- function(k) {
    idx <- which(tr$kind == k)
    if (!length(idx)) "-" else sprintf("%d/%d", sum(tr$post_related[idx] > 0.5), length(idx))
  }
  far_hi <- tr$kind == "unrelated" & tr$descent_20 > 0.25
  n_fl <- nrow(r$flags)
  data.frame(
    seed = r$seed, model = r$model, regime = r$regime,
    min = round(r$minutes, 2),
    coi_mae = round(mean(abs(r$sample_df$post_coi_mean - r$sample_df$true_coi)), 3),
    coi_bias = round(mean(r$sample_df$post_coi_mean - r$sample_df$true_coi), 3),
    fp_d20_0 = sprintf("%d/%d", sum(is_neg & tr$post_related > 0.5), sum(is_neg)),
    clone = fmt_k("clone"),
    full_sib = fmt_k("full siblings"),
    half_sib = fmt_k("half siblings"),
    parent_off = fmt_k("parent and offspring"),
    unrel_gt25 = sprintf("%d/%d", sum(far_hi & tr$post_related > 0.5), sum(far_hi)),
    flags = n_fl,
    max_ecoi_rhat = round(max(r$sample_df$ecoi_rhat, na.rm = TRUE), 3),
    min_ecoi_ess = round(min(r$sample_df$ecoi_ess, na.rm = TRUE), 1),
    max_param_rhat = round(max(r$param_diag$rhat, na.rm = TRUE), 3),
    stringsAsFactors = FALSE
  )
}))
print(pair_rows, row.names = FALSE)

cat("\n================================================================================\n")
cat("2. COI BIAS & MAE STRATIFIED BY TRUE COI (1, 2, 3, 4+)\n")
cat("================================================================================\n")
coi_strat <- do.call(rbind, lapply(results, function(r) {
  s <- r$sample_df
  bin <- ifelse(s$true_coi >= 4, "4+", as.character(s$true_coi))
  do.call(rbind, lapply(c("1", "2", "3", "4+", "all"), function(b) {
    idx <- if (b == "all") seq_len(nrow(s)) else which(bin == b)
    if (!length(idx)) return(NULL)
    data.frame(
      seed = r$seed, model = r$model, regime = r$regime,
      true_coi = b, n = length(idx),
      coi_mean = round(mean(s$post_coi_mean[idx]), 3),
      coi_bias = round(mean(s$post_coi_mean[idx] - s$true_coi[idx]), 3),
      coi_mae = round(mean(abs(s$post_coi_mean[idx] - s$true_coi[idx])), 3),
      ecoi_mean = round(mean(s$post_ecoi_mean[idx]), 3),
      rel_mean = round(mean(s$post_rel_mean[idx]), 3),
      eps_pos = round(mean(s$post_eps_pos_mean[idx]), 4),
      eps_neg = round(mean(s$post_eps_neg_mean[idx]), 4),
      clones = round(mean(s$carried_clones_mean[idx]), 3),
      stringsAsFactors = FALSE
    )
  }))
}))
print(coi_strat[coi_strat$regime == "long", ], row.names = FALSE)
cat("\n--- Pooled across seeds 1 & 2 (short vs long) ---\n")
pooled_coi <- do.call(rbind, lapply(c("short", "long"), function(reg) {
  do.call(rbind, lapply(c("none", "paper"), function(mod) {
    sub <- results[vapply(results, function(x) x$regime == reg && x$model == mod, logical(1))]
    s <- do.call(rbind, lapply(sub, `[[`, "sample_df"))
    bin <- ifelse(s$true_coi >= 4, "4+", as.character(s$true_coi))
    do.call(rbind, lapply(c("1", "2", "3", "4+", "all"), function(b) {
      idx <- if (b == "all") seq_len(nrow(s)) else which(bin == b)
      if (!length(idx)) return(NULL)
      data.frame(
        regime = reg, model = mod, true_coi = b, n = length(idx),
        truth_mean = round(mean(s$true_coi[idx]), 3),
        coi_mean = round(mean(s$post_coi_mean[idx]), 3),
        coi_bias = round(mean(s$post_coi_mean[idx] - s$true_coi[idx]), 3),
        coi_mae = round(mean(abs(s$post_coi_mean[idx] - s$true_coi[idx])), 3),
        ecoi_mean = round(mean(s$post_ecoi_mean[idx]), 3),
        rel_mean = round(mean(s$post_rel_mean[idx]), 3),
        eps_pos = round(mean(s$post_eps_pos_mean[idx]), 4),
        eps_neg = round(mean(s$post_eps_neg_mean[idx]), 4),
        clones = round(mean(s$carried_clones_mean[idx]), 3),
        stringsAsFactors = FALSE
      )
    }))
  }))
}))
print(pooled_coi, row.names = FALSE)

cat("\n================================================================================\n")
cat("3. GLOBAL PARAMETERS, ERROR RATES & CONVERGENCE (LONG RUNS)\n")
cat("================================================================================\n")
for (r in results[vapply(results, function(x) x$regime == "long", logical(1))]) {
  cat(sprintf("\n--- seed %d | %s | long (%.2f min, %d check_fit flags) ---\n",
              r$seed, r$model, r$minutes, nrow(r$flags)))
  pd <- r$param_diag
  pd$post_mean <- round(pd$post_mean, 4)
  pd$post_med <- round(pd$post_med, 4)
  pd$rhat <- round(pd$rhat, 3)
  pd$ess <- round(pd$ess, 1)
  print(pd, row.names = FALSE)
  cat("Per-chain means:\n")
  cm <- r$chain_means
  for (cn in setdiff(names(cm), "chain")) cm[[cn]] <- round(cm[[cn]], 4)
  print(cm, row.names = FALSE)
  if (nrow(r$flags) > 0L) {
    cat("check_fit flags (up to 15):\n")
    print(utils::head(r$flags, 15L), row.names = FALSE)
  }
}

cat("\n================================================================================\n")
cat("4. PAIRED SAMPLE-LEVEL DIFFERENCE: PAPER MINUS NONE (LONG RUNS)\n")
cat("================================================================================\n")
for (sd in 1:2) {
  r_none <- results[[which(vapply(results, function(x) x$seed == sd && x$regime == "long" && x$model == "none", logical(1)))]]
  r_pap <- results[[which(vapply(results, function(x) x$seed == sd && x$regime == "long" && x$model == "paper", logical(1)))]]
  sn <- r_none$sample_df
  sp <- r_pap$sample_df
  d_coi <- sp$post_coi_mean - sn$post_coi_mean
  d_abs <- abs(sp$post_coi_mean - sp$true_coi) - abs(sn$post_coi_mean - sn$true_coi)
  cat(sprintf("Seed %d: mean(paper - none) COI = %+.3f, median = %+.3f | mean delta(|err|) = %+.3f\n",
              sd, mean(d_coi), stats::median(d_coi), mean(d_abs)))
  cat(sprintf("  Correlations with delta_COI (paper - none): true_coi=%.2f, naive_coi=%.2f, village_n=%.2f, delta_eps_neg=%.2f, delta_eps_pos=%.2f, delta_rel=%.2f, delta_clones=%.2f\n",
              stats::cor(d_coi, sp$true_coi),
              stats::cor(d_coi, sp$naive_coi),
              stats::cor(d_coi, sp$village_n),
              stats::cor(d_coi, sp$post_eps_neg_mean - sn$post_eps_neg_mean),
              stats::cor(d_coi, sp$post_eps_pos_mean - sn$post_eps_pos_mean),
              stats::cor(d_coi, sp$post_rel_mean - sn$post_rel_mean),
              stats::cor(d_coi, sp$carried_clones_mean - sn$carried_clones_mean)))
  # Show top 8 samples with largest increase in |COI error| under paper
  top_idx <- order(d_abs, decreasing = TRUE)[1:8]
  top_df <- data.frame(
    sample_id = sp$sample_id[top_idx],
    true_coi = sp$true_coi[top_idx],
    naive = sp$naive_coi[top_idx],
    v_n = sp$village_n[top_idx],
    coi_none = round(sn$post_coi_mean[top_idx], 2),
    coi_pap = round(sp$post_coi_mean[top_idx], 2),
    ecoi_none = round(sn$post_ecoi_mean[top_idx], 2),
    ecoi_pap = round(sp$post_ecoi_mean[top_idx], 2),
    rel_none = round(sn$post_rel_mean[top_idx], 2),
    rel_pap = round(sp$post_rel_mean[top_idx], 2),
    eneg_none = round(sn$post_eps_neg_mean[top_idx], 3),
    eneg_pap = round(sp$post_eps_neg_mean[top_idx], 3),
    cl_none = round(sn$carried_clones_mean[top_idx], 2),
    cl_pap = round(sp$carried_clones_mean[top_idx], 2),
    stringsAsFactors = FALSE
  )
  print(top_df, row.names = FALSE)
}
