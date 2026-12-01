#' Phase within-sample strain proportions from read counts
#'
#' @details Infers per-sample ordered strain proportions, exact per-COI marginal
#'  log-likelihoods, and COI posterior weights from polyallelic read-count data
#'  using an exact allele-subset dynamic program and Helmert ILR Weyl-cone
#'  folded Student-t importance sampling with Vehtari PSIS diagnostics.
#'
#'  When a `moire_fit` or `moire_store` is supplied in `fit`, each sample uses
#'  its posterior population allele frequencies (either posterior means or
#'  log-mean-exp averaging over `n_af_draws` posterior allele-frequency draws)
#'  and the fitted zero-truncated Poisson COI rate.
#'
#' @export
#'
#' @param fit A `moire_fit` returned by [run_mcmc()], a `moire_store` returned
#'  by [open_moire_store()], or `NULL` when `allele_freqs` is provided directly.
#' @param data Read-count data list from [load_long_form_data()] or
#'  [simulate_data()]. When `NULL`, read from `fit`.
#' @param max_coi Maximum COI \eqn{m \in \{1, \dots, \mathrm{max\_coi}\}} to
#'  evaluate per sample.
#' @param samples Optional character vector of `sample_ids` or integer indices
#'  to phase. Defaults to all samples in `data`.
#' @param dropout Logical; enable Poisson template-biomass allelic dropout.
#' @param relatedness Logical; enable exchangeable Balding-Nichols within-sample
#'  relatedness (`r_ibd`).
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
#' @param kappa Optional fixed read-count Dirichlet-multinomial concentration
#'  (positive scalar or per-locus vector). When `NULL`, estimates a global
#'  scalar per sample under `log_kappa_prior`.
#' @param log_kappa_prior Named numeric vector `c(loc, scale, df)` for the
#'  Student-t prior on global \eqn{\log \kappa} when `kappa` is `NULL`.
#' @param eps_fixed Optional fixed sequencing contamination rate in `[0, 1)`.
#'  When `NULL`, estimated under a bounded logit-normal prior.
#' @param eps_max Upper bound on the free contamination rate.
#' @param eps_logit_prior Named numeric vector `c(mean, sd)` for the logit
#'  prior on \eqn{\varepsilon / \varepsilon_{\max}}.
#' @param biomass_fixed Optional fixed positive template biomass when
#'  `dropout = TRUE`. When `NULL`, estimated under `log_biomass_prior`.
#' @param log_biomass_prior Named numeric vector `c(loc, scale)` for the normal
#'  prior on \eqn{\log B} when `dropout = TRUE` and `biomass_fixed` is `NULL`.
#' @param r_fixed Optional fixed within-sample relatedness in `[0, 1)` when
#'  `relatedness = TRUE`. When `NULL`, estimated under `r_prior`.
#' @param r_prior Named numeric vector `c(alpha, beta)` for the Beta prior on
#'  within-sample relatedness.
#' @param include_zero_read_loci Logical; when `TRUE` and `dropout = TRUE`,
#'  zero-read missing loci are retained as active zero-read observations
#'  contributing \eqn{-B \eta_l} to the dropout log-likelihood.
#' @param is_samples Initial folded importance-sampling draw count per `(sample, coi)`.
#' @param is_max_samples Maximum draw count after adaptive doubling when
#'  PSIS \eqn{\hat{k} \ge \mathrm{psis\_k\_threshold}}.
#' @param psis_k_threshold Vehtari PSIS \eqn{\hat{k}} threshold for adaptive
#'  doubling and diagnostic flagging.
#' @param num_draws Number of SIR posterior draws returned per `(sample, coi)`.
#' @param num_threads Number of C++ worker threads (bitwise-deterministic across
#'  thread counts).
#' @param seed Integer RNG seed.
#'
#' @return An object of class `"moire_phased"` with elements `samples` (per-sample
#'  summary data frame), `by_coi` (per sample and COI evidence/diagnostic table),
#'  `details` (per-sample posterior draws and ordered strain proportions), and
#'  `settings`.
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
    kappa = NULL,
    log_kappa_prior = c(loc = 4.6, scale = 1.5, df = 4.0),
    eps_fixed = NULL,
    eps_max = 0.05,
    eps_logit_prior = c(mean = -1.8718021769015913, sd = 0.8118050189166082),
    biomass_fixed = NULL,
    log_biomass_prior = c(loc = 4.5, scale = 2.0),
    r_fixed = NULL,
    r_prior = c(alpha = 1.0, beta = 3.0),
    include_zero_read_loci = FALSE,
    is_samples = 2048L,
    is_max_samples = 4096L,
    psis_k_threshold = 0.70,
    num_draws = 500L,
    num_threads = 1L,
    seed = 1L) {
  af_mode <- match.arg(af_mode)
  proportion_prior <- match.arg(proportion_prior)

  max_coi <- as.integer(max_coi)
  if (length(max_coi) != 1L || is.na(max_coi) || max_coi < 1L || max_coi > 12L) {
    stop("`max_coi` must be a single integer between 1 and 12", call. = FALSE)
  }
  if (!is.logical(dropout) || length(dropout) != 1L || is.na(dropout)) {
    stop("`dropout` must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(relatedness) || length(relatedness) != 1L || is.na(relatedness)) {
    stop("`relatedness` must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.numeric(proportion_prior_param) || length(proportion_prior_param) != 1L ||
      !is.finite(proportion_prior_param) || proportion_prior_param <= 0) {
    stop("`proportion_prior_param` must be a single positive number", call. = FALSE)
  }
  num_threads <- max(1L, as.integer(num_threads))
  num_draws <- max(1L, as.integer(num_draws))
  is_samples <- max(64L, as.integer(is_samples))
  is_max_samples <- max(is_samples, as.integer(is_max_samples))
  n_af_draws <- max(1L, as.integer(n_af_draws))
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
  # and per-sample COI rates.
  extracted <- resolve_phased_afs_and_lambda(
    fit = fit,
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
  biomass_fixed_cpp <- if (is.null(biomass_fixed)) -1.0 else as.numeric(biomass_fixed)[[1L]]
  r_fixed_cpp <- if (is.null(r_fixed)) -1.0 else as.numeric(r_fixed)[[1L]]

  t_start <- proc.time()[["elapsed"]]
  raw_results <- phased_folded_is_cohort_cpp(
    counts_list = counts_list,
    active_list = active_list,
    locus_lengths = locus_lengths,
    af_draws_list = extracted$af_draws_list,
    max_coi = max_coi,
    kappa = kappa,
    dropout_enabled = dropout,
    relatedness_enabled = relatedness,
    proportion_prior = proportion_prior,
    proportion_prior_param = as.numeric(proportion_prior_param),
    eps_fixed = eps_fixed_cpp,
    eps_logit_mean = as.numeric(eps_logit_prior[["mean"]]),
    eps_logit_sd = as.numeric(eps_logit_prior[["sd"]]),
    eps_max = as.numeric(eps_max),
    mu_kappa_loc = as.numeric(log_kappa_prior[["loc"]]),
    mu_kappa_scale = as.numeric(log_kappa_prior[["scale"]]),
    mu_kappa_df = as.numeric(log_kappa_prior[["df"]]),
    biomass_fixed = biomass_fixed_cpp,
    log_biomass_loc = as.numeric(log_biomass_prior[["loc"]]),
    log_biomass_scale = as.numeric(log_biomass_prior[["scale"]]),
    r_fixed = r_fixed_cpp,
    r_prior_alpha = as.numeric(r_prior[["alpha"]]),
    r_prior_beta = as.numeric(r_prior[["beta"]]),
    is_samples = is_samples,
    is_max_samples = is_max_samples,
    psis_k_threshold = as.numeric(psis_k_threshold),
    num_draws = num_draws,
    num_threads = num_threads,
    seed = seed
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
    coi_mean <- sum(seq_len(max_coi) * coi_prob)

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
        kappa_mean = mean_finite(rm$kappa_draws),
        biomass_mean = mean_finite(rm$biomass_draws),
        r_ibd_mean = mean_finite(rm$r_ibd_draws),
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
      coi_mean = coi_mean,
      minor_prop_mean = prop_means[[1L]],
      major_prop_mean = prop_means[[coi_map]],
      eps_mean = mean(best$eps_draws),
      kappa_mean = mean_finite(best$kappa_draws),
      biomass_mean = mean_finite(best$biomass_draws),
      r_ibd_mean = mean_finite(best$r_ibd_draws),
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
      coi_mean = coi_mean,
      coi_prob = coi_prob,
      log_z = log_z_vec,
      log_z_se = log_z_se_vec,
      coi_rate = lam_i,
      proportions_mean = prop_means,
      proportions_draws = best$p_draws,
      eps_mean = mean(best$eps_draws),
      eps_draws = best$eps_draws,
      kappa_mean = mean_finite(best$kappa_draws),
      kappa_draws = best$kappa_draws,
      biomass_mean = mean_finite(best$biomass_draws),
      biomass_draws = best$biomass_draws,
      r_ibd_mean = mean_finite(best$r_ibd_draws),
      r_ibd_draws = best$r_ibd_draws,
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
  cat(sprintf(
    "MOIRE phased read-count inference: %d sample(s), max_coi = %d, dropout = %s, relatedness = %s\n",
    n_s, x$settings$max_coi, x$settings$dropout, x$settings$relatedness
  ))
  cat(sprintf(
    "  wall time: %.1f ms (%.2f ms/sample), max PSIS k_hat: %.3f (%d flagged >= %.2f)\n",
    x$settings$total_runtime_ms,
    x$settings$total_runtime_ms / max(1L, n_s),
    max(x$samples$psis_k_hat, na.rm = TRUE),
    high_k,
    x$settings$psis_k_threshold
  ))
  invisible(x)
}

mean_finite <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) NA_real_ else mean(x)
}

# Zero-truncated Poisson log prior over m = 1..max_coi.
ztp_log_prior <- function(m_vec, lambda) {
  lam <- max(as.numeric(lambda), 1e-8)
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
    idx <- match(samples, all_sample_ids)
    if (anyNA(idx)) {
      missing_ids <- samples[is.na(idx)]
      stop("Unknown sample_id(s): ", paste(missing_ids, collapse = ", "), call. = FALSE)
    }
    return(as.integer(idx))
  }
  if (is.numeric(samples)) {
    idx <- as.integer(samples)
    if (anyNA(idx) || any(idx < 1L | idx > length(all_sample_ids))) {
      stop("Integer `samples` indices must be in 1..length(data$sample_ids)", call. = FALSE)
    }
    return(idx)
  }
  stop("`samples` must be NULL, a character vector of sample IDs, or integer indices", call. = FALSE)
}

pack_af_list_to_matrix <- function(af_list, locus_lengths, max_alleles) {
  n_loci <- length(locus_lengths)
  mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
  for (l in seq_len(n_loci)) {
    v <- as.numeric(af_list[[l]])
    a_l <- locus_lengths[[l]]
    if (length(v) != a_l) {
      stop(sprintf("Allele-frequency length mismatch at locus %d: expected %d, got %d", l, a_l, length(v)),
           call. = FALSE)
    }
    s <- sum(v)
    if (s > 0) v <- v / s
    mat[l, seq_len(a_l)] <- v
  }
  mat
}

resolve_phased_afs_and_lambda <- function(
    fit,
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
    af_mat <- pack_af_list_to_matrix(allele_freqs, locus_lengths, max_alleles)
    af_draws_list <- replicate(n_sel, list(af_mat), simplify = FALSE)
    lam_vec <- resolve_coi_rate_override(coi_rate, n_sel, default_rate = 2.0)
    return(list(af_draws_list = af_draws_list, coi_rates = lam_vec))
  }

  if (is.null(fit)) {
    stop("Either `fit` or `allele_freqs` must be supplied", call. = FALSE)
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

  # Build lookup from pooled step t -> (chain_idx, local_step).
  step_chain <- rep(seq_len(n_chains), times = chain_steps)
  step_local <- unlist(lapply(chain_steps, seq_len), use.names = FALSE)

  # Precompute population-level posterior mean AF matrices for fast mean mode
  # and membership weighting.
  pop_af_means <- vector("list", k_pop)
  for (k in seq_len(k_pop)) {
    mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
    for (l in seq_len(n_loci)) {
      fl <- locus_map[[l]]
      a_l <- locus_lengths[[l]]
      acc <- numeric(a_l)
      for (c_idx in seq_len(n_chains)) {
        draws_kl <- view$chains[[c_idx]]$allele_freqs[[k]][[fl]]
        acc <- acc + Reduce(`+`, draws_kl)
      }
      acc <- acc / total_steps
      s <- sum(acc)
      if (s > 0) acc <- acc / s
      mat[l, seq_len(a_l)] <- acc
    }
    pop_af_means[[k]] <- mat
  }

  # Extract pooled labels matrix [total_steps x n_sel] when k_pop > 1.
  labels_mat <- NULL
  if (k_pop > 1L) {
    labels_mat <- do.call(rbind, lapply(view$chains, function(ch) {
      lm <- label_matrix(ch)
      lm[, sample_map, drop = FALSE]
    }))
  }

  # Extract per-sample COI rate from fit unless overridden.
  if (!is.null(coi_rate)) {
    coi_rates <- resolve_coi_rate_override(coi_rate, n_sel, default_rate = 2.0)
  } else if (isTRUE(model$population_coi) && k_pop > 1L) {
    lam_pop_mat <- do.call(rbind, lapply(view$chains, function(ch) {
      do.call(cbind, lapply(seq_len(k_pop), function(k) as.numeric(ch$lam_coi[[k]])))
    }))
    coi_rates <- vapply(seq_len(n_sel), function(idx) {
      z_i <- labels_mat[, idx]
      mean(lam_pop_mat[cbind(seq_len(total_steps), z_i)])
    }, numeric(1))
  } else {
    lam_all <- unlist(lapply(view$chains, function(ch) {
      if (is.list(ch$lam_coi)) ch$lam_coi[[1L]] else ch$lam_coi
    }), use.names = FALSE)
    coi_rates <- rep(mean(as.numeric(lam_all)), n_sel)
  }

  af_draws_list <- vector("list", n_sel)
  if (identical(af_mode, "mean")) {
    if (k_pop == 1L) {
      for (idx in seq_len(n_sel)) {
        af_draws_list[[idx]] <- list(pop_af_means[[1L]])
      }
    } else {
      # Membership-weighted posterior mean allele frequencies for each sample.
      for (idx in seq_len(n_sel)) {
        z_i <- labels_mat[, idx]
        mat <- matrix(0.0, nrow = n_loci, ncol = max_alleles)
        for (l in seq_len(n_loci)) {
          fl <- locus_map[[l]]
          a_l <- locus_lengths[[l]]
          acc <- numeric(a_l)
          for (t in seq_len(total_steps)) {
            k_t <- z_i[[t]]
            acc <- acc + view$chains[[step_chain[[t]]]]$allele_freqs[[k_t]][[fl]][[step_local[[t]]]]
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
    # Thinned posterior AF draws for log-mean-exp marginalization.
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
