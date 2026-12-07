#' Post-hoc phasing of within-sample strain proportions from read counts
#'
#' @details Infers per-sample ordered strain proportions, importance-sampling
#'  estimates of per-COI marginal log-likelihoods, and COI posterior weights
#'  from polyallelic read-count data. Conditional on continuous parameters, each
#'  locus marginalizes all latent strain-to-allele assignments via an exact
#'  allele-subset dynamic program; continuous parameters are integrated in
#'  Helmert ILR Weyl-cone coordinates via folded Student-t importance sampling
#'  with Vehtari PSIS diagnostics.
#'
#'  When a `moire_fit` or `moire_store` is supplied in `fit`, each sample uses
#'  its posterior population allele frequencies and the fitted zero-truncated
#'  Poisson COI rate. With `af_mode = "mean"`, each sample plugs in its
#'  membership-weighted posterior mean allele frequencies. With
#'  `af_mode = "draws"`, marginal likelihoods are averaged via log-mean-exp
#'  across `n_af_draws` thinned posterior allele-frequency draws from `fit`
#'  (plug-in propagation of cohort allele-frequency uncertainty; both
#'  within-draw IS variance and across-draw variance are propagated into
#'  `log_z_se`). Because `fit` was estimated on the same cohort, this is a
#'  leave-one-in plug-in approximation rather than a joint posterior over
#'  allele frequencies and phased proportions.
#'
#'  When `relatedness = TRUE`, strain alleles follow an exchangeable Pólya-urn
#'  law parameterized by `urn_r` in `[0, 1)`. At COI \eqn{m = 2} this coincides
#'  with MOIRE's constant-\eqn{r} within-sample relatedness law; at \eqn{m \ge 3}
#'  the urn's conditional sharing probability increases with the number of
#'  earlier strains (see `GLOSSARY.md` and ADR-0026).
#'
#' @export
#'
#' @param fit A `moire_fit` returned by [run_mcmc()], a `moire_store` returned
#'  by [open_moire_store()], or `NULL` when `allele_freqs` is provided directly.
#' @param data Read-count data list from [load_long_form_data()] or
#'  [simulate_data()]. When `NULL`, read from `fit`.
#' @param max_coi Maximum COI \eqn{m \in \{1, \dots, \mathrm{max\_coi}\}} to
#'  evaluate per sample. Capped at `12L` when `dropout = FALSE` and `8L` when
#'  `dropout = TRUE`.
#' @param samples Optional character vector of `sample_ids` or integer indices
#'  to phase (duplicates are not allowed). Defaults to all samples in `data`.
#' @param dropout Logical; enable Poisson template-scale allelic dropout.
#' @param relatedness Logical; enable exchangeable Pólya-urn relatedness
#'  (`urn_r`).
#' @param af_mode How to consume posterior allele frequencies from `fit`:
#'  `"mean"` uses per-sample posterior mean frequencies; `"draws"` averages
#'  marginal likelihoods via log-mean-exp across `n_af_draws` thinned draws.
#' @param n_af_draws Number of thinned posterior allele-frequency draws used
#'  when `af_mode = "draws"`.
#' @param allele_freqs Optional list of per-locus allele-frequency vectors
#'  (matching `data$loci`) overriding `fit`.
#' @param coi_rate Optional positive scalar or per-sample vector giving the
#'  zero-truncated Poisson COI rate \eqn{\lambda} used for COI posterior
#'  weights. Defaults to the fitted posterior mean rate from `fit`, or `2.0`
#'  when `fit` is `NULL`.
#' @param proportion_prior Strictly permutation-invariant prior on strain
#'  proportions in Helmert ILR coordinates: `"logistic_normal"` or
#'  `"dirichlet"`.
#' @param proportion_prior_param Standard deviation for `"logistic_normal"` or
#'  concentration parameter for `"dirichlet"`.
#' @param read_dispersion Read-count Dirichlet-multinomial overdispersion
#'  concentration (distinct from MOIRE's within-host evenness). Accepts:
#'  - `"free"` (default): estimate a per-sample scalar under
#'    `log_read_dispersion_prior` so each sample's posterior depends only on
#'    that sample's data.
#'  - `"estimate"`: two-pass non-oracle cohort estimator using a fast classical
#'    pass without dropout to anchor a panel-wide scalar concentration. Improves
#'    PSIS \eqn{\hat{k}} under `dropout = TRUE` by breaking the
#'    `(log template_scale, log read_dispersion)` ridge, at the cost of making
#'    each sample depend on the selected cohort `samples` and modestly
#'    increasing posterior-mean COI RMSE on simulated phased cohorts (ADR-0026).
#'  - `"auto"`: `"estimate"` when `dropout = TRUE` on two or more samples,
#'    otherwise `"free"` (note: a single sample phased alone uses `"free"` while
#'    a multi-sample call uses `"estimate"`).
#'  - A positive numeric scalar or per-locus vector fixing read overdispersion.
#' @param log_read_dispersion_prior Named numeric vector `c(loc, scale, df)`
#'  for the Student-t prior on global log read overdispersion when estimated.
#' @param eps_fixed Optional fixed sequencing contamination rate in `[0, 1)`.
#'  When `NULL`, estimated under a bounded logit-normal prior.
#' @param eps_max Upper bound in `(0, 1)` on the free contamination rate.
#' @param eps_logit_prior Named numeric vector `c(mean, sd)` for the logit
#'  prior on \eqn{\varepsilon / \varepsilon_{\max}}.
#' @param template_scale_fixed Optional fixed positive template scale when
#'  `dropout = TRUE`. When `NULL`, estimated under `log_template_scale_prior`.
#' @param log_template_scale_prior Named numeric vector `c(loc, scale)` for the
#'  normal prior on log template scale when `dropout = TRUE` and
#'  `template_scale_fixed` is `NULL`.
#' @param urn_r_fixed Optional fixed urn relatedness in `[0, 1)` when
#'  `relatedness = TRUE`. When `NULL`, estimated under `urn_r_prior`.
#' @param urn_r_prior Named numeric vector `c(alpha, beta)` for the Beta prior
#'  on urn relatedness.
#' @param include_zero_read_loci Logical; when `TRUE` and `dropout = TRUE`,
#'  zero-read missing loci are retained as active zero-read observations
#'  contributing \eqn{-B_i \eta_l} to the dropout log-likelihood.
#' @param parasite_density Optional positive numeric vector of per-sample
#'  parasite densities (`NA` allowed for unmeasured samples; in `data$sample_ids`
#'  order or named by sample ID). `NULL` inherits `data$parasite_density` when
#'  present; `FALSE` disables density anchoring. Used only when `dropout = TRUE`
#'  and `template_scale_fixed` is `NULL` (ADR-0030).
#' @param batch Optional per-sample batch labels matching `fit`'s batches when
#'  consuming fitted per-batch `biomass_calibration` draws. `NULL` inherits
#'  `data$batch` when present.
#' @param biomass_calibration_mean,biomass_calibration_sd Fallback Normal prior
#'  on \eqn{\log \alpha_B} when anchoring `parasite_density` without a fitted
#'  `biomass_calibration` in `fit`. Defaults `0` and `1.5`.
#' @param biomass_residual_sd Residual log-scale SD \eqn{\sigma_{\text{resid}}}
#'  linking \eqn{\log B_i} to \eqn{\log \alpha_B + \log D_i} (default `0.75`).
#' @param is_samples Initial folded importance-sampling draw count per
#'  `(sample, coi)`.
#' @param is_max_samples Maximum draw count after adaptive doubling when
#'  PSIS \eqn{\hat{k} \ge \mathrm{psis\_k\_threshold}}.
#' @param psis_k_threshold Vehtari PSIS \eqn{\hat{k}} threshold for adaptive
#'  doubling and diagnostic flagging.
#' @param num_draws Number of SIR posterior draws returned per `(sample, coi)`.
#' @param num_threads Number of C++ worker threads (bitwise-deterministic across
#'  thread counts).
#' @param seed Integer RNG seed.
#'
#' @return An object of class `"moire_phased"` with elements `samples`
#'  (per-sample summary data frame), `by_coi` (per sample and COI
#'  marginal-likelihood/diagnostic table), `details` (per-sample posterior
#'  draws and ordered strain proportions), and `settings`.
phase_samples <- function(
    fit = NULL,
    data = NULL,
    max_coi = 8L,
    samples = NULL,
    dropout = FALSE,
    relatedness = FALSE,
    af_mode = c("mean", "draws"),
    n_af_draws = 8L,
    allele_freqs = NULL,
    coi_rate = NULL,
    proportion_prior = c("logistic_normal", "dirichlet"),
    proportion_prior_param = 1.25,
    read_dispersion = "free",
    log_read_dispersion_prior = c(loc = 4.6, scale = 1.5, df = 4.0),
    eps_fixed = NULL,
    eps_max = 0.05,
    eps_logit_prior = c(mean = -1.8718021769015913, sd = 0.8118050189166082),
    template_scale_fixed = NULL,
    log_template_scale_prior = c(loc = 4.5, scale = 2.0),
    urn_r_fixed = NULL,
    urn_r_prior = c(alpha = 1.0, beta = 3.0),
    include_zero_read_loci = FALSE,
    parasite_density = NULL,
    batch = NULL,
    biomass_calibration_mean = 0.0,
    biomass_calibration_sd = 1.5,
    biomass_residual_sd = 0.75,
    is_samples = 2048L,
    is_max_samples = 4096L,
    psis_k_threshold = 0.70,
    num_draws = 500L,
    num_threads = 1L,
    seed = 1L) {
  af_mode <- match.arg(af_mode)
  proportion_prior <- match.arg(proportion_prior)

  if (!is.logical(dropout) || length(dropout) != 1L || is.na(dropout)) {
    stop("`dropout` must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(relatedness) || length(relatedness) != 1L || is.na(relatedness)) {
    stop("`relatedness` must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(include_zero_read_loci) || length(include_zero_read_loci) != 1L ||
      is.na(include_zero_read_loci)) {
    stop("`include_zero_read_loci` must be TRUE or FALSE", call. = FALSE)
  }

  coi_cap <- if (dropout) 8L else 12L
  if (!is.numeric(max_coi) || length(max_coi) != 1L || is.na(max_coi) ||
      max_coi != as.integer(max_coi) || max_coi < 1L || max_coi > coi_cap) {
    stop(sprintf(
      "`max_coi` must be a single integer between 1 and %d%s",
      coi_cap, if (dropout) " when `dropout = TRUE`" else ""
    ), call. = FALSE)
  }
  max_coi <- as.integer(max_coi)

  validate_positive_scalar(proportion_prior_param, "proportion_prior_param")
  validate_positive_scalar(psis_k_threshold, "psis_k_threshold")
  if (!is.numeric(eps_max) || length(eps_max) != 1L || !is.finite(eps_max) ||
      eps_max <= 0 || eps_max >= 1) {
    stop("`eps_max` must be a single finite number in (0, 1)", call. = FALSE)
  }

  validate_named_prior(
    log_read_dispersion_prior, c("loc", "scale", "df"),
    positive = c("scale", "df"), name = "log_read_dispersion_prior"
  )
  validate_named_prior(
    eps_logit_prior, c("mean", "sd"),
    positive = c("sd"), name = "eps_logit_prior"
  )
  validate_named_prior(
    log_template_scale_prior, c("loc", "scale"),
    positive = c("scale"), name = "log_template_scale_prior"
  )
  validate_named_prior(
    urn_r_prior, c("alpha", "beta"),
    positive = c("alpha", "beta"), name = "urn_r_prior"
  )

  if (!is.null(eps_fixed)) {
    if (!is.numeric(eps_fixed) || length(eps_fixed) != 1L || !is.finite(eps_fixed) ||
        eps_fixed < 0 || eps_fixed >= 1) {
      stop("`eps_fixed` must be NULL or a single finite number in [0, 1)", call. = FALSE)
    }
  }
  if (!is.null(template_scale_fixed)) {
    if (!is.numeric(template_scale_fixed) || length(template_scale_fixed) != 1L ||
        !is.finite(template_scale_fixed) || template_scale_fixed <= 0) {
      stop("`template_scale_fixed` must be NULL or a single positive finite number", call. = FALSE)
    }
  }
  if (!is.null(urn_r_fixed)) {
    if (!is.numeric(urn_r_fixed) || length(urn_r_fixed) != 1L || !is.finite(urn_r_fixed) ||
        urn_r_fixed < 0 || urn_r_fixed >= 1) {
      stop("`urn_r_fixed` must be NULL or a single finite number in [0, 1)", call. = FALSE)
    }
  }

  num_threads <- validate_pos_int(num_threads, "num_threads", min_val = 1L)
  num_draws <- validate_pos_int(num_draws, "num_draws", min_val = 1L)
  is_samples <- validate_pos_int(is_samples, "is_samples", min_val = 64L)
  is_max_samples <- validate_pos_int(is_max_samples, "is_max_samples", min_val = is_samples)
  n_af_draws <- validate_pos_int(n_af_draws, "n_af_draws", min_val = 1L)
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed) || !is.finite(seed)) {
    stop("`seed` must be a single finite integer", call. = FALSE)
  }
  seed <- as.integer(seed)

  data <- resolve_phased_data(fit, data)
  all_sample_ids <- as.character(data$sample_ids)
  loci <- as.character(data$loci)
  n_loci <- length(loci)
  if (n_loci < 1L) {
    stop("`data` contains no loci", call. = FALSE)
  }

  sel_idx <- resolve_phased_sample_indices(samples, all_sample_ids)
  sel_ids <- all_sample_ids[sel_idx]
  n_sel <- length(sel_idx)

  locus_lengths <- vapply(seq_len(n_loci), function(l) {
    length(data$read_counts[[l]][[1L]])
  }, integer(1))
  max_alleles <- max(locus_lengths)

  # Build per-sample count matrices and active-locus indicators.
  counts_list <- vector("list", n_sel)
  active_list <- vector("list", n_sel)
  is_missing <- data$is_missing
  for (idx in seq_len(n_sel)) {
    s_i <- sel_idx[[idx]]
    cm <- matrix(0L, nrow = n_loci, ncol = max_alleles)
    act <- logical(n_loci)
    for (l in seq_len(n_loci)) {
      a_l <- locus_lengths[[l]]
      miss <- !is.null(is_missing) && isTRUE(is_missing[l, s_i])
      if (miss) {
        act[[l]] <- isTRUE(dropout && include_zero_read_loci)
      } else {
        vec <- as.integer(round(as.numeric(data$read_counts[[l]][[s_i]])))
        vec[is.na(vec) | vec < 0L] <- 0L
        cm[l, seq_len(a_l)] <- vec
        act[[l]] <- (sum(vec) > 0L) || isTRUE(dropout && include_zero_read_loci)
      }
    }
    counts_list[[idx]] <- cm
    active_list[[idx]] <- act
  }

  # Extract per-sample allele frequency matrices (posterior mean or thinned draws)
  # and per-sample COI rates, validating allele lengths and names against `data`.
  extracted <- resolve_phased_afs_and_lambda(
    fit = fit,
    data = data,
    data_loci = loci,
    locus_lengths = locus_lengths,
    max_alleles = max_alleles,
    sel_ids = sel_ids,
    af_mode = af_mode,
    n_af_draws = n_af_draws,
    allele_freqs = allele_freqs,
    coi_rate = coi_rate
  )

  eps_fixed_cpp <- if (is.null(eps_fixed)) -1.0 else as.numeric(eps_fixed)[[1L]]
  tscale_fixed_cpp <- if (is.null(template_scale_fixed)) -1.0 else as.numeric(template_scale_fixed)[[1L]]
  urn_r_fixed_cpp <- if (is.null(urn_r_fixed)) -1.0 else as.numeric(urn_r_fixed)[[1L]]

  # Resolve read-overdispersion mode ("auto", "free", "estimate", or fixed numeric).
  disp_spec <- resolve_read_dispersion_mode(read_dispersion, dropout, n_sel, n_loci)

  t_start <- proc.time()[["elapsed"]]
  read_disp_cpp <- disp_spec$fixed_values
  estimated_read_disp <- NA_real_

  # Non-oracle two-pass cohort empirical-Bayes estimator for panel read overdispersion.
  # Pass 1 runs a lightweight classical fit (dropout = FALSE, relatedness = FALSE)
  # across samples with >= 2 observed multi-allelic loci and anchors the cohort
  # overdispersion at the upper quartile (75th percentile) of polyclonal samples'
  # posterior medians, isolating high-template samples from low-template attenuation
  # without using any oracle information.
  if (identical(disp_spec$mode, "estimate")) {
    estimated_read_disp <- estimate_cohort_read_dispersion(
      counts_list = counts_list,
      active_list = active_list,
      locus_lengths = locus_lengths,
      af_draws_list = extracted$af_draws_list,
      coi_rates = extracted$coi_rates,
      max_coi = max_coi,
      proportion_prior = proportion_prior,
      proportion_prior_param = as.numeric(proportion_prior_param),
      eps_fixed_cpp = eps_fixed_cpp,
      eps_logit_prior = eps_logit_prior,
      eps_max = as.numeric(eps_max),
      log_read_dispersion_prior = log_read_dispersion_prior,
      num_threads = num_threads,
      seed = seed
    )
    if (is.finite(estimated_read_disp) && estimated_read_disp > 0) {
      read_disp_cpp <- estimated_read_disp
    } else {
      read_disp_cpp <- NULL
    }
  }

  tscale_anchor <- resolve_phasing_density_anchor(
    fit = fit,
    data = data,
    sel_idx = sel_idx,
    dropout = dropout,
    template_scale_fixed = template_scale_fixed,
    log_template_scale_prior = log_template_scale_prior,
    parasite_density = parasite_density,
    batch = batch,
    biomass_calibration_mean = biomass_calibration_mean,
    biomass_calibration_sd = biomass_calibration_sd,
    biomass_residual_sd = biomass_residual_sd
  )

  raw_results <- phased_folded_is_cohort_cpp(
    counts_list = counts_list,
    active_list = active_list,
    locus_lengths = locus_lengths,
    af_draws_list = extracted$af_draws_list,
    max_coi = max_coi,
    read_disp = read_disp_cpp,
    dropout_enabled = dropout,
    relatedness_enabled = relatedness,
    proportion_prior = proportion_prior,
    proportion_prior_param = as.numeric(proportion_prior_param),
    eps_fixed = eps_fixed_cpp,
    eps_logit_mean = as.numeric(eps_logit_prior[["mean"]]),
    eps_logit_sd = as.numeric(eps_logit_prior[["sd"]]),
    eps_max = as.numeric(eps_max),
    log_disp_loc = as.numeric(log_read_dispersion_prior[["loc"]]),
    log_disp_scale = as.numeric(log_read_dispersion_prior[["scale"]]),
    log_disp_df = as.numeric(log_read_dispersion_prior[["df"]]),
    template_scale_fixed = tscale_fixed_cpp,
    log_template_loc = as.numeric(log_template_scale_prior[["loc"]]),
    log_template_scale = as.numeric(log_template_scale_prior[["scale"]]),
    urn_r_fixed = urn_r_fixed_cpp,
    urn_r_prior_alpha = as.numeric(urn_r_prior[["alpha"]]),
    urn_r_prior_beta = as.numeric(urn_r_prior[["beta"]]),
    is_samples = is_samples,
    is_max_samples = is_max_samples,
    psis_k_threshold = as.numeric(psis_k_threshold),
    num_draws = num_draws,
    num_threads = num_threads,
    seed = seed,
    log_template_loc_vec = tscale_anchor$loc,
    log_template_scale_vec = tscale_anchor$scale
  )
  total_runtime_ms <- (proc.time()[["elapsed"]] - t_start) * 1000.0

  # Assemble COI posteriors under truncated ZTPoisson(lambda_i), summary tables,
  # and per-sample posterior draw lists.
  sample_rows <- vector("list", n_sel)
  by_coi_rows <- vector("list", n_sel * max_coi)
  details <- stats::setNames(vector("list", n_sel), sel_ids)
  row_cursor <- 0L

  for (idx in seq_len(n_sel)) {
    sid <- sel_ids[[idx]]
    lam_i <- extracted$coi_rates[[idx]]
    per_coi <- raw_results[[idx]]

    log_z_vec <- vapply(per_coi, `[[`, numeric(1), "log_z")
    log_z_se_vec <- vapply(per_coi, `[[`, numeric(1), "log_z_se")
    log_prior_m <- ztp_log_prior(seq_len(max_coi), lam_i)
    log_post_unnorm <- log_prior_m + log_z_vec
    finite_mask <- is.finite(log_post_unnorm)
    if (any(finite_mask)) {
      mx <- max(log_post_unnorm[finite_mask])
      w <- ifelse(finite_mask, exp(log_post_unnorm - mx), 0.0)
      coi_prob <- w / sum(w)
    } else {
      coi_prob <- rep(1.0 / max_coi, max_coi)
    }
    coi_map <- as.integer(which.max(coi_prob))
    post_coi_mean <- sum(seq_len(max_coi) * coi_prob)
    p_at_max_coi <- coi_prob[[max_coi]]

    for (m in seq_len(max_coi)) {
      row_cursor <- row_cursor + 1L
      rm <- per_coi[[m]]
      by_coi_rows[[row_cursor]] <- data.frame(
        sample_id = sid,
        coi = as.integer(m),
        log_z = rm$log_z,
        log_z_se = rm$log_z_se,
        coi_prob = coi_prob[[m]],
        psis_k_hat = rm$psis_k_hat,
        ess = rm$ess,
        hit_rate = rm$hit_rate,
        eps_mean = mean(rm$eps_draws),
        read_dispersion_mean = mean_finite(rm$read_disp_draws),
        template_scale_mean = mean_finite(rm$template_scale_draws),
        urn_r_mean = mean_finite(rm$urn_r_draws),
        n_modes = as.integer(rm$n_modes_found),
        stabilizer_order = as.integer(rm$stabilizer_order),
        runtime_ms = rm$runtime_ms,
        stringsAsFactors = FALSE
      )
    }

    best <- per_coi[[coi_map]]
    prop_means <- colMeans(best$p_draws)
    sample_ms <- sum(vapply(per_coi, `[[`, numeric(1), "runtime_ms"))

    sample_rows[[idx]] <- data.frame(
      sample_id = sid,
      coi_map = coi_map,
      post_coi_mean = post_coi_mean,
      p_at_max_coi = p_at_max_coi,
      minor_prop_mean = prop_means[[1L]],
      major_prop_mean = prop_means[[coi_map]],
      eps_mean = mean(best$eps_draws),
      read_dispersion_mean = mean_finite(best$read_disp_draws),
      template_scale_mean = mean_finite(best$template_scale_draws),
      urn_r_mean = mean_finite(best$urn_r_draws),
      psis_k_hat = best$psis_k_hat,
      ess = best$ess,
      log_z_map = best$log_z,
      log_z_se = best$log_z_se,
      coi_rate = lam_i,
      runtime_ms = sample_ms,
      stringsAsFactors = FALSE
    )

    details[[sid]] <- list(
      sample_id = sid,
      coi_map = coi_map,
      post_coi_mean = post_coi_mean,
      p_at_max_coi = p_at_max_coi,
      coi_prob = coi_prob,
      log_z = log_z_vec,
      log_z_se = log_z_se_vec,
      coi_rate = lam_i,
      proportions_mean = prop_means,
      proportions_draws = best$p_draws,
      eps_mean = mean(best$eps_draws),
      eps_draws = best$eps_draws,
      read_dispersion_mean = mean_finite(best$read_disp_draws),
      read_dispersion_draws = best$read_disp_draws,
      template_scale_mean = mean_finite(best$template_scale_draws),
      template_scale_draws = best$template_scale_draws,
      urn_r_mean = mean_finite(best$urn_r_draws),
      urn_r_draws = best$urn_r_draws,
      psis_k_hat = best$psis_k_hat,
      ess = best$ess,
      per_coi = per_coi
    )
  }

  samples_df <- do.call(rbind, sample_rows)
  rownames(samples_df) <- NULL
  by_coi_df <- do.call(rbind, by_coi_rows)
  rownames(by_coi_df) <- NULL

  structure(
    list(
      samples = samples_df,
      by_coi = by_coi_df,
      details = details,
      settings = list(
        max_coi = max_coi,
        dropout = dropout,
        relatedness = relatedness,
        af_mode = af_mode,
        n_af_draws = if (identical(af_mode, "draws")) n_af_draws else 1L,
        proportion_prior = proportion_prior,
        proportion_prior_param = proportion_prior_param,
        read_dispersion_mode = disp_spec$mode,
        estimated_read_dispersion = estimated_read_disp,
        psis_k_threshold = psis_k_threshold,
        num_draws = num_draws,
        num_threads = num_threads,
        seed = seed,
        total_runtime_ms = total_runtime_ms
      )
    ),
    class = "moire_phased"
  )
}

#' @param x A `moire_phased` object returned by [phase_samples()].
#' @param ... Ignored.
#' @rdname phase_samples
#' @export
print.moire_phased <- function(x, ...) {
  n_s <- nrow(x$samples)
  high_k <- sum(is.finite(x$samples$psis_k_hat) &
                x$samples$psis_k_hat >= x$settings$psis_k_threshold)
  # Flag samples placing >= 5% posterior mass at the COI truncation cap.
  cap_warn_prob <- 0.05
  at_cap <- sum(is.finite(x$samples$p_at_max_coi) & x$samples$p_at_max_coi >= cap_warn_prob)
  cat(sprintf(
    "MOIRE post-hoc phasing: %d sample(s), max_coi = %d, dropout = %s, relatedness = %s\n",
    n_s, x$settings$max_coi, x$settings$dropout, x$settings$relatedness
  ))
  disp_str <- if (is.finite(x$settings$estimated_read_dispersion)) {
    sprintf("%s (%.1f)", x$settings$read_dispersion_mode, x$settings$estimated_read_dispersion)
  } else {
    x$settings$read_dispersion_mode
  }
  cat(sprintf(
    "  read_dispersion: %s | wall time: %.1f ms (%.2f ms/sample)\n",
    disp_str, x$settings$total_runtime_ms, x$settings$total_runtime_ms / max(1L, n_s)
  ))
  cat(sprintf(
    "  max PSIS k_hat: %.3f (%d flagged >= %.2f) | %d sample(s) with P(COI = max_coi) >= 0.05\n",
    max(x$samples$psis_k_hat, na.rm = TRUE),
    high_k,
    x$settings$psis_k_threshold,
    at_cap
  ))
  invisible(x)
}

validate_positive_scalar <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    stop(sprintf("`%s` must be a single positive finite number", name), call. = FALSE)
  }
}

validate_pos_int <- function(x, name, min_val = 1L) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || !is.finite(x) || x < min_val) {
    stop(sprintf("`%s` must be an integer >= %d", name, min_val), call. = FALSE)
  }
  as.integer(x)
}

validate_named_prior <- function(x, required, positive, name) {
  if (!is.numeric(x) || is.null(names(x)) || !all(required %in% names(x))) {
    stop(sprintf(
      "`%s` must be a named numeric vector containing %s",
      name, paste(required, collapse = ", ")
    ), call. = FALSE)
  }
  vals <- x[required]
  if (any(!is.finite(vals))) {
    stop(sprintf("`%s` must contain finite numbers", name), call. = FALSE)
  }
  if (length(positive) > 0L && any(vals[positive] <= 0)) {
    stop(sprintf(
      "`%s` entries %s must be strictly positive",
      name, paste(positive, collapse = ", ")
    ), call. = FALSE)
  }
}

resolve_phasing_density_anchor <- function(
    fit, data, sel_idx, dropout, template_scale_fixed,
    log_template_scale_prior, parasite_density, batch,
    biomass_calibration_mean, biomass_calibration_sd, biomass_residual_sd) {
  if (!isTRUE(dropout) || !is.null(template_scale_fixed)) {
    return(list(loc = NULL, scale = NULL))
  }
  dens <- parasite_density
  if (is.null(dens)) {
    dens <- data$parasite_density
  } else if (isFALSE(dens)) {
    dens <- NULL
  }
  if (is.null(dens)) {
    return(list(loc = NULL, scale = NULL))
  }
  ids <- as.character(data$sample_ids)
  sel_ids <- ids[sel_idx]
  if (!is.null(names(dens))) {
    idx <- match(sel_ids, names(dens))
    if (anyNA(idx)) {
      stop("`parasite_density` has names, but not one for every selected sample ID",
           call. = FALSE)
    }
    dens_sel <- as.numeric(unname(dens[idx]))
  } else if (is.numeric(dens) && length(dens) == length(ids)) {
    dens_sel <- as.numeric(dens[sel_idx])
  } else if (is.numeric(dens) && length(dens) == length(sel_idx)) {
    dens_sel <- as.numeric(dens)
  } else {
    stop("`parasite_density` must have one entry per sample in `data` (or per selected sample)",
         call. = FALSE)
  }
  obs <- !is.na(dens_sel)
  if (any(!is.finite(dens_sel[obs])) || any(dens_sel[obs] <= 0)) {
    stop("`parasite_density` values must be positive and finite (NA allowed)",
         call. = FALSE)
  }
  if (!any(obs)) {
    return(list(loc = NULL, scale = NULL))
  }

  # Use posterior mean per-batch calibration from `fit` when available;
  # otherwise use the single-host marginalized calibration prior.
  cal_means <- NULL
  cal_sds <- NULL
  sbatch_sel <- rep(1L, length(sel_idx))
  if (!is.null(fit)) {
    model <- tryCatch(fit_model(fit), error = function(e) NULL)
    if (!is.null(model) && isTRUE(model$biomass_dropout) &&
        isTRUE(model$has_parasite_density)) {
      fv <- fit_view(fit, "biomass_calibration")
      n_b <- length(fv$chains[[1]]$biomass_calibration)
      cal_means <- vapply(seq_len(n_b), function(b) {
        mean(unlist(lapply(fv$chains, function(ch) ch$biomass_calibration[[b]]),
                    use.names = FALSE))
      }, numeric(1))
      cal_sds <- vapply(seq_len(n_b), function(b) {
        stats::sd(unlist(lapply(fv$chains, function(ch) ch$biomass_calibration[[b]]),
                         use.names = FALSE))
      }, numeric(1))
      cal_sds[!is.finite(cal_sds)] <- 0
      sb_all <- fv$sampler_args$sample_batch
      if (!is.null(sb_all) && length(sb_all) == length(ids)) {
        sbatch_sel <- as.integer(sb_all[sel_idx]) + 1L
      } else if (!is.null(batch)) {
        b_chr <- as.character(if (!is.null(names(batch))) batch[ids] else batch)
        bnames <- fv$sampler_args$batch_names
        if (!is.null(bnames)) {
          sbatch_sel <- match(b_chr[sel_idx], bnames)
        }
      }
      if (!is.null(fv$sampler_args$biomass_residual_sd)) {
        biomass_residual_sd <- as.numeric(fv$sampler_args$biomass_residual_sd)
      }
    }
  }

  n_sel <- length(sel_idx)
  loc_vec <- rep(as.numeric(log_template_scale_prior[["loc"]]), n_sel)
  scale_vec <- rep(as.numeric(log_template_scale_prior[["scale"]]), n_sel)
  for (i in which(obs)) {
    if (!is.null(cal_means) && !is.na(sbatch_sel[i]) &&
        sbatch_sel[i] >= 1L && sbatch_sel[i] <= length(cal_means)) {
      b <- sbatch_sel[i]
      loc_vec[i] <- cal_means[b] + log(dens_sel[i])
      scale_vec[i] <- sqrt(cal_sds[b]^2 + biomass_residual_sd^2)
    } else {
      loc_vec[i] <- biomass_calibration_mean + log(dens_sel[i])
      scale_vec[i] <- sqrt(biomass_calibration_sd^2 + biomass_residual_sd^2)
    }
  }
  list(loc = loc_vec, scale = scale_vec)
}

resolve_read_dispersion_mode <- function(read_dispersion, dropout, n_sel, n_loci) {
  if (is.null(read_dispersion)) {
    return(list(mode = "free", fixed_values = NULL))
  }
  if (is.character(read_dispersion) && length(read_dispersion) == 1L) {
    mode <- match.arg(read_dispersion, c("auto", "free", "estimate"))
    if (identical(mode, "auto")) {
      mode <- if (dropout && n_sel >= 2L) "estimate" else "free"
    }
    return(list(mode = mode, fixed_values = NULL))
  }
  if (is.numeric(read_dispersion)) {
    vals <- as.numeric(read_dispersion)
    if (!(length(vals) %in% c(1L, n_loci)) || any(!is.finite(vals) | vals <= 0)) {
      stop("Numeric `read_dispersion` must be positive finite of length 1 or length(data$loci)",
           call. = FALSE)
    }
    return(list(mode = "fixed", fixed_values = vals))
  }
  stop('`read_dispersion` must be "auto", "free", "estimate", NULL, or positive numeric',
       call. = FALSE)
}

# Non-oracle empirical-Bayes pass estimating cohort read overdispersion without
# dropout so Pass 2 avoids the (log template_scale, log read_dispersion) ridge.
estimate_cohort_read_dispersion <- function(
    counts_list,
    active_list,
    locus_lengths,
    af_draws_list,
    coi_rates,
    max_coi,
    proportion_prior,
    proportion_prior_param,
    eps_fixed_cpp,
    eps_logit_prior,
    eps_max,
    log_read_dispersion_prior,
    num_threads,
    seed) {
  # Screen for samples with >= 2 multi-allelic active loci (carrying read-ratio
  # information about overdispersion).
  min_poly_loci <- 2L
  pass1_max_coi <- min(as.integer(max_coi), 5L)
  pass1_is_samples <- 256L
  pass1_num_draws <- 64L
  # Upper-quartile anchor isolates high-template samples from low-template
  # attenuation (keff = disp * W / (disp + W + 1) <= disp).
  cohort_anchor_quantile <- 0.75

  n_poly_loci <- vapply(seq_along(counts_list), function(i) {
    cm <- counts_list[[i]]
    act <- active_list[[i]]
    sum(rowSums(cm > 0L) >= 2L & act)
  }, integer(1))

  cand <- which(n_poly_loci >= min_poly_loci)
  if (length(cand) == 0L) {
    return(NA_real_)
  }
  # Cap Pass 1 at 32 evenly spaced informative samples to keep overhead small.
  max_pass1_samples <- 32L
  if (length(cand) > max_pass1_samples) {
    cand <- cand[unique(as.integer(round(seq(1, length(cand), length.out = max_pass1_samples))))]
  }

  # Use mean AF matrix per candidate sample for fast Pass 1.
  af_pass1 <- lapply(cand, function(i) {
    draws_i <- af_draws_list[[i]]
    if (length(draws_i) == 1L) {
      list(draws_i[[1L]])
    } else {
      list(Reduce(`+`, draws_i) / length(draws_i))
    }
  })

  # Active loci with positive reads only (classical model without dropout).
  act_pass1 <- lapply(cand, function(i) {
    rowSums(counts_list[[i]]) > 0L
  })

  # Unused placeholder priors (dropout and relatedness are off in Pass 1) and
  # safe Pass-1 seed offset (avoids 32-bit integer overflow near INT_MAX).
  pass1_unused_tscale_fixed <- -1.0
  pass1_unused_tscale_loc <- 4.5
  pass1_unused_tscale_sd <- 2.0
  pass1_unused_urn_fixed <- -1.0
  pass1_unused_urn_alpha <- 1.0
  pass1_unused_urn_beta <- 3.0
  pass1_psis_k_threshold <- 0.70
  pass1_seed_offset <- 17
  pass1_seed <- as.integer(((as.numeric(seed) + pass1_seed_offset - 1) %% 2147483646) + 1)

  res1 <- phased_folded_is_cohort_cpp(
    counts_list = counts_list[cand],
    active_list = act_pass1,
    locus_lengths = locus_lengths,
    af_draws_list = af_pass1,
    max_coi = pass1_max_coi,
    read_disp = NULL,
    dropout_enabled = FALSE,
    relatedness_enabled = FALSE,
    proportion_prior = proportion_prior,
    proportion_prior_param = proportion_prior_param,
    eps_fixed = eps_fixed_cpp,
    eps_logit_mean = as.numeric(eps_logit_prior[["mean"]]),
    eps_logit_sd = as.numeric(eps_logit_prior[["sd"]]),
    eps_max = eps_max,
    log_disp_loc = as.numeric(log_read_dispersion_prior[["loc"]]),
    log_disp_scale = as.numeric(log_read_dispersion_prior[["scale"]]),
    log_disp_df = as.numeric(log_read_dispersion_prior[["df"]]),
    template_scale_fixed = pass1_unused_tscale_fixed,
    log_template_loc = pass1_unused_tscale_loc,
    log_template_scale = pass1_unused_tscale_sd,
    urn_r_fixed = pass1_unused_urn_fixed,
    urn_r_prior_alpha = pass1_unused_urn_alpha,
    urn_r_prior_beta = pass1_unused_urn_beta,
    is_samples = pass1_is_samples,
    is_max_samples = pass1_is_samples,
    psis_k_threshold = pass1_psis_k_threshold,
    num_draws = pass1_num_draws,
    num_threads = num_threads,
    seed = pass1_seed
  )

  poly_disp <- numeric(0)
  for (j in seq_along(cand)) {
    per_coi <- res1[[j]]
    lz <- vapply(per_coi, `[[`, numeric(1), "log_z")
    lp <- ztp_log_prior(seq_len(pass1_max_coi), coi_rates[[cand[[j]]]])
    lpost <- lp + lz
    if (!any(is.finite(lpost))) next
    m_hat <- as.integer(which.max(lpost))
    if (m_hat >= 2L) {
      d_draws <- per_coi[[m_hat]]$read_disp_draws
      d_draws <- d_draws[is.finite(d_draws) & d_draws > 0]
      if (length(d_draws) > 0L) {
        poly_disp <- c(poly_disp, stats::median(d_draws))
      }
    }
  }
  if (length(poly_disp) == 0L) {
    return(NA_real_)
  }
  as.numeric(stats::quantile(poly_disp, probs = cohort_anchor_quantile, names = FALSE))
}

mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else mean(x)
}

# Zero-truncated Poisson log prior over m = 1..max_coi.
ztp_log_prior <- function(m_vec, lambda) {
  lam_floor <- 1e-8
  lam <- max(as.numeric(lambda), lam_floor)
  lp <- m_vec * log(lam) - lgamma(m_vec + 1.0)
  mx <- max(lp)
  lp - (mx + log(sum(exp(lp - mx))))
}

resolve_phased_data <- function(fit, data) {
  if (is.null(data)) {
    if (is.null(fit)) {
      stop("`data` must be supplied when `fit` is NULL", call. = FALSE)
    }
    if (inherits(fit, "moire_store")) {
      data <- store_data(fit)
    } else if (inherits(fit, "moire_fit")) {
      data <- fit$args$data
    } else {
      stop("`fit` must be a `moire_fit`, a `moire_store`, or NULL", call. = FALSE)
    }
  }
  if (is.null(data$read_counts) || is.null(data$loci) || is.null(data$sample_ids)) {
    stop("`data` must contain `read_counts`, `loci`, and `sample_ids`", call. = FALSE)
  }
  data
}

resolve_phased_sample_indices <- function(samples, all_sample_ids) {
  if (is.null(samples)) {
    return(seq_along(all_sample_ids))
  }
  if (is.character(samples)) {
    if (length(samples) == 0L) {
      stop("`samples` must select at least one sample", call. = FALSE)
    }
    if (anyDuplicated(samples)) {
      stop("`samples` contains duplicate sample_id(s)", call. = FALSE)
    }
    idx <- match(samples, all_sample_ids)
    if (anyNA(idx)) {
      missing_ids <- samples[is.na(idx)]
      stop("Unknown sample_id(s): ", paste(missing_ids, collapse = ", "), call. = FALSE)
    }
    return(as.integer(idx))
  }
  if (is.numeric(samples)) {
    if (length(samples) == 0L) {
      stop("`samples` must select at least one sample", call. = FALSE)
    }
    idx <- as.integer(samples)
    if (anyNA(idx) || any(samples != idx) || any(idx < 1L | idx > length(all_sample_ids))) {
      stop("Integer `samples` indices must be in 1..length(data$sample_ids)", call. = FALSE)
    }
    if (anyDuplicated(idx)) {
      stop("`samples` contains duplicate sample indices", call. = FALSE)
    }
    return(idx)
  }
  stop("`samples` must be NULL, a character vector of sample IDs, or integer indices", call. = FALSE)
}

extract_locus_allele_names <- function(data_obj, locus_idx) {
  if (is.null(data_obj)) return(NULL)
  if (!is.null(data_obj$data) && length(data_obj$data) >= locus_idx &&
      length(data_obj$data[[locus_idx]]) >= 1L) {
    nms <- names(data_obj$data[[locus_idx]][[1L]])
    if (!is.null(nms)) return(as.character(nms))
  }
  if (!is.null(data_obj$read_counts) && length(data_obj$read_counts) >= locus_idx &&
      length(data_obj$read_counts[[locus_idx]]) >= 1L) {
    nms <- names(data_obj$read_counts[[locus_idx]][[1L]])
    if (!is.null(nms)) return(as.character(nms))
  }
  NULL
}

pack_af_list_to_matrix <- function(af_list, locus_lengths, max_alleles, data = NULL) {
  n_loci <- length(locus_lengths)
  mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
  for (l in seq_len(n_loci)) {
    v <- as.numeric(af_list[[l]])
    a_l <- locus_lengths[[l]]
    if (length(v) != a_l) {
      stop(sprintf("Allele-frequency length mismatch at locus %d: expected %d, got %d",
                   l, a_l, length(v)), call. = FALSE)
    }
    if (any(!is.finite(v) | v < 0)) {
      stop(sprintf("`allele_freqs` at locus %d must be non-negative and finite", l),
           call. = FALSE)
    }
    af_nms <- names(af_list[[l]])
    dat_nms <- extract_locus_allele_names(data, l)
    if (!is.null(af_nms) && !is.null(dat_nms) && !identical(as.character(af_nms), dat_nms)) {
      stop(sprintf("Allele name mismatch between `allele_freqs` and `data` at locus %d", l),
           call. = FALSE)
    }
    s <- sum(v)
    if (s <= 0) {
      stop(sprintf("`allele_freqs` at locus %d must sum to a positive value", l), call. = FALSE)
    }
    mat[l, seq_len(a_l)] <- v / s
  }
  mat
}

resolve_phased_afs_and_lambda <- function(
    fit,
    data,
    data_loci,
    locus_lengths,
    max_alleles,
    sel_ids,
    af_mode,
    n_af_draws,
    allele_freqs,
    coi_rate) {
  n_sel <- length(sel_ids)
  n_loci <- length(data_loci)
  default_standalone_coi_rate <- 2.0

  # Direct allele_freqs override (or fit == NULL).
  if (!is.null(allele_freqs)) {
    if (!is.null(names(allele_freqs))) {
      ord <- match(data_loci, names(allele_freqs))
      if (anyNA(ord)) {
        stop("`allele_freqs` is missing locus/loci from `data$loci`", call. = FALSE)
      }
      allele_freqs <- allele_freqs[ord]
    } else if (length(allele_freqs) != n_loci) {
      stop("`allele_freqs` must have one entry per locus in `data$loci`", call. = FALSE)
    }
    af_mat <- pack_af_list_to_matrix(allele_freqs, locus_lengths, max_alleles, data = data)
    af_draws_list <- replicate(n_sel, list(af_mat), simplify = FALSE)
    lam_vec <- resolve_coi_rate_override(coi_rate, n_sel, default_rate = default_standalone_coi_rate)
    return(list(af_draws_list = af_draws_list, coi_rates = lam_vec))
  }

  if (is.null(fit)) {
    stop("Either `fit` or `allele_freqs` must be supplied", call. = FALSE)
  }

  fit_data <- if (inherits(fit, "moire_store")) {
    store_data(fit)
  } else if (inherits(fit, "moire_fit")) {
    fit$args$data
  } else {
    NULL
  }

  fit <- align_fit(fit)
  model <- fit_model(fit)
  k_pop <- as.integer(model$num_populations)
  fields <- c("allele_freqs", "lam_coi", if (k_pop > 1L) "population_labels")
  view <- fit_view(fit, fields)

  fit_loci_names <- fit_loci(fit)
  locus_map <- match(data_loci, fit_loci_names)
  if (anyNA(locus_map)) {
    stop("Locus/loci in `data` not found in `fit`: ",
         paste(data_loci[is.na(locus_map)], collapse = ", "), call. = FALSE)
  }

  # Validate per-locus allele counts and (when available) allele names between fit and data.
  for (l in seq_len(n_loci)) {
    fl <- locus_map[[l]]
    a_l <- locus_lengths[[l]]
    fit_a_l <- length(view$chains[[1L]]$allele_freqs[[1L]][[fl]][[1L]])
    if (fit_a_l != a_l) {
      stop(sprintf(
        "Allele count mismatch at locus '%s': `data` has %d alleles but `fit` has %d",
        data_loci[[l]], a_l, fit_a_l
      ), call. = FALSE)
    }
    dat_nms <- extract_locus_allele_names(data, l)
    fit_nms <- extract_locus_allele_names(fit_data, fl)
    if (!is.null(dat_nms) && !is.null(fit_nms) && !identical(dat_nms, fit_nms)) {
      stop(sprintf(
        "Allele name mismatch at locus '%s' between `data` and `fit`",
        data_loci[[l]]
      ), call. = FALSE)
    }
  }

  fit_ids <- fit_sample_ids(fit)
  sample_map <- match(sel_ids, fit_ids)
  if (k_pop > 1L && anyNA(sample_map)) {
    stop("Sample(s) in `data` not found in multi-population `fit`: ",
         paste(sel_ids[is.na(sample_map)], collapse = ", "), call. = FALSE)
  }

  # Pool chains: flatten step indices across all retained draws.
  n_chains <- length(view$chains)
  chain_steps <- vapply(view$chains, function(ch) {
    length(ch$allele_freqs[[1L]][[1L]])
  }, integer(1))
  total_steps <- sum(chain_steps)
  if (total_steps < 1L) {
    stop("`fit` has zero retained posterior draws", call. = FALSE)
  }

  step_chain <- rep(seq_len(n_chains), times = chain_steps)
  step_local <- unlist(lapply(chain_steps, seq_len), use.names = FALSE)

  # Extract pooled labels matrix [total_steps x n_sel] when k_pop > 1.
  labels_mat <- NULL
  if (k_pop > 1L) {
    labels_mat <- do.call(rbind, lapply(view$chains, function(ch) {
      lm <- label_matrix(ch)
      lm[, sample_map, drop = FALSE]
    }))
  }

  # Extract per-sample COI rate from fit unless overridden, branching strictly
  # on `fit_model(fit)$population_coi`.
  if (!is.null(coi_rate)) {
    coi_rates <- resolve_coi_rate_override(coi_rate, n_sel, default_rate = default_standalone_coi_rate)
  } else if (isTRUE(model$population_coi)) {
    if (k_pop > 1L) {
      lam_pop_mat <- do.call(rbind, lapply(view$chains, function(ch) {
        do.call(cbind, lapply(seq_len(k_pop), function(k) as.numeric(ch$lam_coi[[k]])))
      }))
      coi_rates <- vapply(seq_len(n_sel), function(idx) {
        z_i <- labels_mat[, idx]
        mean(lam_pop_mat[cbind(seq_len(total_steps), z_i)])
      }, numeric(1))
    } else {
      lam_all <- unlist(lapply(view$chains, function(ch) as.numeric(ch$lam_coi[[1L]])), use.names = FALSE)
      coi_rates <- rep(mean(lam_all), n_sel)
    }
  } else {
    lam_all <- unlist(lapply(view$chains, function(ch) as.numeric(ch$lam_coi)), use.names = FALSE)
    coi_rates <- rep(mean(lam_all), n_sel)
  }

  af_draws_list <- vector("list", n_sel)
  if (identical(af_mode, "mean")) {
    if (k_pop == 1L) {
      mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
      for (l in seq_len(n_loci)) {
        fl <- locus_map[[l]]
        a_l <- locus_lengths[[l]]
        acc <- numeric(a_l)
        for (c_idx in seq_len(n_chains)) {
          acc <- acc + Reduce(`+`, view$chains[[c_idx]]$allele_freqs[[1L]][[fl]])
        }
        acc <- acc / total_steps
        s <- sum(acc)
        if (s > 0) acc <- acc / s
        mat[l, seq_len(a_l)] <- acc
      }
      for (idx in seq_len(n_sel)) {
        af_draws_list[[idx]] <- list(mat)
      }
    } else {
      # Precompute [total_steps x a_l] matrices per (population, locus) once,
      # then form exact draw-level membership-weighted means via colSums().
      af_pop_steps <- lapply(seq_len(k_pop), function(k) {
        lapply(seq_len(n_loci), function(l) {
          fl <- locus_map[[l]]
          do.call(rbind, lapply(seq_len(n_chains), function(c_idx) {
            do.call(rbind, view$chains[[c_idx]]$allele_freqs[[k]][[fl]])
          }))
        })
      })
      for (idx in seq_len(n_sel)) {
        z_i <- labels_mat[, idx]
        pop_steps <- lapply(seq_len(k_pop), function(k) which(z_i == k))
        mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
        for (l in seq_len(n_loci)) {
          a_l <- locus_lengths[[l]]
          acc <- numeric(a_l)
          for (k in seq_len(k_pop)) {
            rows_k <- pop_steps[[k]]
            if (length(rows_k) > 0L) {
              acc <- acc + colSums(af_pop_steps[[k]][[l]][rows_k, , drop = FALSE])
            }
          }
          acc <- acc / total_steps
          s <- sum(acc)
          if (s > 0) acc <- acc / s
          mat[l, seq_len(a_l)] <- acc
        }
        af_draws_list[[idx]] <- list(mat)
      }
    }
  } else {
    # Thinned posterior AF draws for log-mean-exp plug-in marginalization.
    n_use <- min(n_af_draws, total_steps)
    draw_steps <- unique(as.integer(round(seq(1, total_steps, length.out = n_use))))
    n_use <- length(draw_steps)
    for (idx in seq_len(n_sel)) {
      sample_afs <- vector("list", n_use)
      for (d in seq_len(n_use)) {
        t <- draw_steps[[d]]
        c_idx <- step_chain[[t]]
        loc_t <- step_local[[t]]
        k_t <- if (k_pop == 1L) 1L else labels_mat[t, idx]
        mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
        for (l in seq_len(n_loci)) {
          fl <- locus_map[[l]]
          a_l <- locus_lengths[[l]]
          v <- as.numeric(view$chains[[c_idx]]$allele_freqs[[k_t]][[fl]][[loc_t]])
          s <- sum(v)
          if (s > 0) v <- v / s
          mat[l, seq_len(a_l)] <- v
        }
        sample_afs[[d]] <- mat
      }
      af_draws_list[[idx]] <- sample_afs
    }
  }

  list(af_draws_list = af_draws_list, coi_rates = coi_rates)
}

resolve_coi_rate_override <- function(coi_rate, n_sel, default_rate) {
  if (is.null(coi_rate)) {
    return(rep(default_rate, n_sel))
  }
  r <- as.numeric(coi_rate)
  if (any(!is.finite(r) | r <= 0)) {
    stop("`coi_rate` must be positive and finite", call. = FALSE)
  }
  if (length(r) == 1L) {
    return(rep(r, n_sel))
  }
  if (length(r) == n_sel) {
    return(r)
  }
  stop("`coi_rate` must have length 1 or match the number of selected samples", call. = FALSE)
}
