# Dcifer estimation arm for the Paper 1 transmission-simulation harness.
#
# Runs Dcifer (v1.5.1+) strictly on its own estimates: naive COI via
# dcifer::getCOI(dsmp, lrank = 2) and allele frequencies via
# dcifer::calcAfreq(dsmp, coi, tol = 1e-5). Never uses MOIRE estimates.
#
# Two arms:
#   - dcifer_pooled:  allele frequencies estimated across all sampled hosts;
#                     every pair is evaluated.
#   - dcifer_persite: allele frequencies estimated separately per site
#                     (sampled$facility when present, else sampled$village).
#                     Because dcifer::ibdDat() and dcifer::ibdPair() take only
#                     a single allele-frequency table, between-site pairs cannot
#                     be evaluated with site-specific tables; they are marked
#                     evaluated = FALSE with est_descent = NA, p_value = NA,
#                     called_bh = FALSE, and BH adjustment is computed over
#                     evaluated (within-site) pairs only.
#
# Can be sourced by other scripts (pilot_300.R, etc.) or called directly:
#   Rscript data-raw/transmission_sim/dcifer_arm.R <bundle_in.rds> <out.rds> [num_cores]

# Resolve site vector for sampled hosts (facility if present, else village).
resolve_site_labels <- function(sampled) {
  if ("facility" %in% names(sampled) && !all(is.na(sampled$facility))) {
    list(site = as.character(sampled$facility), site_var = "facility")
  } else if ("village" %in% names(sampled) && !all(is.na(sampled$village))) {
    list(site = as.character(sampled$village), site_var = "village")
  } else {
    list(site = rep("1", nrow(sampled)), site_var = "none")
  }
}

# Convert moire's `sim` (from observe_sample / simulate_data) to Dcifer's `dsmp`
# list for a subset of sample indices `idx`.
# - Respects `sim$is_missing` (n_loci x n_samples logical matrix): missing
#   (locus, sample) entries are zeroed out (Dcifer's missing-locus encoding).
# - Drops alleles unobserved in the subset (matching dcifer::formatDat()) to
#   prevent 0 frequencies and log(0) in dcifer::ibdPair().
# - Drops any locus with zero observed alleles across the entire subset.
sim_to_dcifer_dsmp <- function(sim, idx = seq_along(sim$sample_ids)) {
  n_loci <- length(sim$loci)
  n_total <- length(sim$sample_ids)
  is_missing <- sim$is_missing
  if (!is.null(is_missing)) {
    if (nrow(is_missing) == n_loci && ncol(is_missing) == n_total) {
      missing_mat <- is_missing[, idx, drop = FALSE]
    } else if (nrow(is_missing) == n_total && ncol(is_missing) == n_loci) {
      missing_mat <- t(is_missing[idx, , drop = FALSE])
    } else {
      stop("Unexpected dimensions for sim$is_missing")
    }
  } else {
    missing_mat <- matrix(FALSE, nrow = n_loci, ncol = length(idx))
  }

  ids <- as.character(sim$sample_ids[idx])
  loci <- as.character(sim$loci)

  # Build per-locus sample x allele matrices, zeroing missing loci, then drop
  # unobserved alleles (matching dcifer::formatDat()).
  locus_mats <- vector("list", n_loci)
  keep_loci <- logical(n_loci)
  for (l in seq_len(n_loci)) {
    raw_list <- sim$data[[l]][idx]
    mat <- do.call(rbind, lapply(seq_along(raw_list), function(k) {
      v <- as.integer(raw_list[[k]] > 0)
      if (isTRUE(missing_mat[l, k])) v[] <- 0L
      v
    }))
    anames <- names(raw_list[[1]])
    if (is.null(anames)) anames <- paste0("A", seq_len(ncol(mat)))
    colnames(mat) <- anames
    obs_alleles <- colSums(mat) > 0L
    if (any(obs_alleles)) {
      locus_mats[[l]] <- mat[, obs_alleles, drop = FALSE]
      keep_loci[l] <- TRUE
    }
  }

  kept <- which(keep_loci)
  if (!length(kept)) {
    stop("No observed alleles at any locus in subset")
  }
  kept_loci <- loci[kept]

  dsmp <- vector("list", length(idx))
  names(dsmp) <- ids
  for (k in seq_along(idx)) {
    s_list <- vector("list", length(kept))
    names(s_list) <- kept_loci
    for (pos in seq_along(kept)) {
      mat <- locus_mats[[kept[pos]]]
      v <- as.numeric(mat[k, ])
      names(v) <- colnames(mat)
      s_list[[pos]] <- v
    }
    dsmp[[k]] <- s_list
  }
  dsmp
}

# Safe Dcifer naive COI: getCOI(dsmp, lrank = 2), clamped to >= 1 so calcAfreq()
# never fails on a sample with < lrank non-missing loci.
dcifer_naive_coi <- function(dsmp, lrank = 2L) {
  coi <- as.numeric(dcifer::getCOI(dsmp, lrank = lrank))
  coi[!is.finite(coi) | coi < 1] <- 1
  names(coi) <- names(dsmp)
  coi
}

# Safe allele frequency estimation with Dcifer's own calcAfreq().
# Guards against numerical underflow to exact 0 (which would cause log(0) in
# ibdPair), though dropping unobserved alleles already prevents true zeros.
dcifer_calc_afreq <- function(dsmp, coi, tol = 1e-5) {
  afreq <- dcifer::calcAfreq(dsmp, coi, tol = tol)
  lapply(afreq, function(p) {
    if (any(!is.finite(p) | p <= 0)) {
      p[!is.finite(p) | p <= 0] <- 1e-12
      p <- p / sum(p)
    }
    p
  })
}

# Evaluate all pairs within a single (dsmp, coi, afreq) table.
# Matches dcifer::ibdDat(dsmp, coi, afreq, pval = TRUE, rnull = 0, nr = nr)
# exactly, and also computes exact right-sided p-values under non-zero nulls
# (`extra_rnull`, default c(0.25, 0.30)) for pairs where rhat > rnull (or all
# pairs if desired; when rhat <= rnull the one-sided p-value exceeds 0.5 and
# cannot be significant under BH, though we evaluate exact p-values for all
# pairs where rhat > 0 for complete ranking).
dcifer_eval_within <- function(dsmp, coi, afreq, nr = 1000L, num_cores = 1L,
                               extra_rnull = c(0.25, 0.30)) {
  n <- length(dsmp)
  if (n < 2L) {
    out <- data.frame(
      id_1 = character(), id_2 = character(),
      est_descent = numeric(), p_value = numeric(),
      stringsAsFactors = FALSE
    )
    for (rn in extra_rnull) {
      out[[sprintf("p_value_r%02d", round(rn * 100))]] <- numeric()
    }
    return(out)
  }
  ids <- names(dsmp)
  nloc <- length(afreq)
  log_afreq <- lapply(afreq, log)
  tol <- 1 / nr
  rn_names <- sprintf("p_value_r%02d", round(extra_rnull * 100))

  # All pairs (ix, iy) with ix < iy in canonical order
  ij <- utils::combn(n, 2L)
  n_pairs <- ncol(ij)

  eval_chunk <- function(k_idx) {
    m <- length(k_idx)
    est <- numeric(m)
    pv <- numeric(m)
    pv_extra <- matrix(1.0, nrow = m, ncol = length(extra_rnull))
    for (pos in seq_len(m)) {
      k <- k_idx[pos]
      ix <- ij[1L, k]
      iy <- ij[2L, k]
      rxy <- dcifer::ibdPair(
        list(dsmp[[ix]], dsmp[[iy]]),
        c(coi[[ix]], coi[[iy]]),
        log_afreq,
        M = 1L,
        pval = TRUE,
        confreg = FALSE,
        rnull = 0,
        side = "right",
        mnewton = TRUE,
        freqlog = TRUE,
        tol = tol,
        nloc = nloc
      )
      est[pos] <- rxy$rhat
      pv[pos] <- rxy$pval
      if (length(extra_rnull) && is.finite(rxy$rhat)) {
        for (ri in seq_along(extra_rnull)) {
          rn <- extra_rnull[ri]
          if (rxy$rhat > rn) {
            rxy_n <- dcifer::ibdPair(
              list(dsmp[[ix]], dsmp[[iy]]),
              c(coi[[ix]], coi[[iy]]),
              log_afreq,
              M = 1L,
              pval = TRUE,
              confreg = FALSE,
              rnull = rn,
              side = "right",
              mnewton = TRUE,
              freqlog = TRUE,
              tol = tol,
              nloc = nloc
            )
            pv_extra[pos, ri] <- rxy_n$pval
          }
        }
      }
    }
    list(est = est, pv = pv, pv_extra = pv_extra)
  }

  cores <- max(1L, as.integer(num_cores))
  if (cores > 1L && n_pairs >= 500L && .Platform$OS.type != "windows") {
    chunks <- split(seq_len(n_pairs), cut(seq_len(n_pairs), min(cores * 4L, n_pairs), labels = FALSE))
    parts <- parallel::mclapply(chunks, eval_chunk, mc.cores = cores)
    est <- unlist(lapply(parts, `[[`, "est"), use.names = FALSE)
    pv <- unlist(lapply(parts, `[[`, "pv"), use.names = FALSE)
    pv_extra <- do.call(rbind, lapply(parts, `[[`, "pv_extra"))
  } else {
    res <- eval_chunk(seq_len(n_pairs))
    est <- res$est
    pv <- res$pv
    pv_extra <- res$pv_extra
  }

  out <- data.frame(
    id_1 = ids[ij[1L, ]],
    id_2 = ids[ij[2L, ]],
    est_descent = est,
    p_value = pv,
    stringsAsFactors = FALSE
  )
  for (ri in seq_along(extra_rnull)) {
    out[[rn_names[ri]]] <- pv_extra[, ri]
  }
  out
}

# Build standardized pair table aligned row-for-row with `truth`.
align_dcifer_pairs <- function(truth, sampled, sample_ids, eval_df) {
  site_info <- resolve_site_labels(sampled)
  site <- site_info$site
  key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "\t")

  t_id1 <- as.character(sample_ids[truth$i])
  t_id2 <- as.character(sample_ids[truth$j])
  t_keys <- key(t_id1, t_id2)

  extra_p_cols <- grep("^p_value_r[0-9]+$", names(eval_df), value = TRUE)

  out <- data.frame(
    i = truth$i,
    j = truth$j,
    host_1 = truth$host_1,
    host_2 = truth$host_2,
    sample_1 = t_id1,
    sample_2 = t_id2,
    site_1 = site[truth$i],
    site_2 = site[truth$j],
    same_site = site[truth$i] == site[truth$j],
    evaluated = FALSE,
    est_descent = NA_real_,
    p_value = NA_real_,
    q_value = NA_real_,
    called_bh = FALSE,
    called_p05 = FALSE,
    stringsAsFactors = FALSE
  )
  for (pc in extra_p_cols) {
    suf <- sub("^p_value_", "", pc)
    out[[pc]] <- NA_real_
    out[[paste0("q_value_", suf)]] <- NA_real_
    out[[paste0("called_bh_", suf)]] <- FALSE
  }

  if (nrow(eval_df) > 0L) {
    e_keys <- key(eval_df$id_1, eval_df$id_2)
    m <- match(e_keys, t_keys)
    if (anyNA(m)) stop("Evaluated Dcifer pair not found in truth table")
    out$evaluated[m] <- TRUE
    out$est_descent[m] <- eval_df$est_descent
    out$p_value[m] <- eval_df$p_value
    for (pc in extra_p_cols) {
      out[[pc]][m] <- eval_df[[pc]]
    }
  }

  ev <- out$evaluated & is.finite(out$p_value)
  if (any(ev)) {
    out$q_value[ev] <- stats::p.adjust(out$p_value[ev], method = "BH")
    out$called_bh[ev] <- out$q_value[ev] < 0.05
    out$called_p05[ev] <- out$p_value[ev] < 0.05
    for (pc in extra_p_cols) {
      suf <- sub("^p_value_", "", pc)
      ev_x <- out$evaluated & is.finite(out[[pc]])
      if (any(ev_x)) {
        qc <- paste0("q_value_", suf)
        cc <- paste0("called_bh_", suf)
        out[[qc]][ev_x] <- stats::p.adjust(out[[pc]][ev_x], method = "BH")
        out[[cc]][ev_x] <- out[[qc]][ev_x] < 0.05
      }
    }
  }
  out
}

# Run dcifer_pooled on (sim, sampled, truth).
run_dcifer_pooled <- function(sim, sampled, truth, nr = 1000L, tol = 1e-5,
                              lrank = 2L, num_cores = 1L,
                              extra_rnull = c(0.25, 0.30)) {
  started <- Sys.time()
  dsmp <- sim_to_dcifer_dsmp(sim)
  coi <- dcifer_naive_coi(dsmp, lrank = lrank)
  afreq <- dcifer_calc_afreq(dsmp, coi, tol = tol)
  eval_df <- dcifer_eval_within(dsmp, coi, afreq, nr = nr, num_cores = num_cores,
                                extra_rnull = extra_rnull)
  pairs <- align_dcifer_pairs(truth, sampled, sim$sample_ids, eval_df)
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))
  site_info <- resolve_site_labels(sampled)
  list(
    arm = "dcifer_pooled",
    pairs = pairs,
    coi = coi,
    afreq = afreq,
    minutes = minutes,
    site_var = site_info$site_var,
    n_evaluated = sum(pairs$evaluated),
    n_unevaluated = sum(!pairs$evaluated)
  )
}

# Run dcifer_persite on (sim, sampled, truth): separate allele frequencies per
# site (sampled$facility if present, else sampled$village). Only within-site
# pairs can be evaluated; between-site pairs are marked evaluated = FALSE.
run_dcifer_persite <- function(sim, sampled, truth, nr = 1000L, tol = 1e-5,
                               lrank = 2L, num_cores = 1L,
                               extra_rnull = c(0.25, 0.30)) {
  started <- Sys.time()
  site_info <- resolve_site_labels(sampled)
  site <- site_info$site
  site_levels <- sort(unique(site))

  coi_all <- stats::setNames(rep(NA_real_, length(sim$sample_ids)), as.character(sim$sample_ids))
  afreq_by_site <- stats::setNames(vector("list", length(site_levels)), site_levels)
  eval_parts <- vector("list", length(site_levels))

  for (pos in seq_along(site_levels)) {
    s <- site_levels[pos]
    idx <- which(site == s)
    dsmp_s <- sim_to_dcifer_dsmp(sim, idx = idx)
    coi_s <- dcifer_naive_coi(dsmp_s, lrank = lrank)
    coi_all[names(coi_s)] <- coi_s
    if (length(idx) >= 2L) {
      afreq_s <- dcifer_calc_afreq(dsmp_s, coi_s, tol = tol)
      afreq_by_site[[pos]] <- afreq_s
      eval_parts[[pos]] <- dcifer_eval_within(dsmp_s, coi_s, afreq_s, nr = nr,
                                              num_cores = num_cores,
                                              extra_rnull = extra_rnull)
    }
  }

  eval_df <- do.call(rbind, eval_parts)
  if (is.null(eval_df)) {
    eval_df <- data.frame(
      id_1 = character(), id_2 = character(),
      est_descent = numeric(), p_value = numeric(),
      stringsAsFactors = FALSE
    )
    for (rn in extra_rnull) {
      eval_df[[sprintf("p_value_r%02d", round(rn * 100))]] <- numeric()
    }
  }
  pairs <- align_dcifer_pairs(truth, sampled, sim$sample_ids, eval_df)
  minutes <- as.numeric(difftime(Sys.time(), started, units = "mins"))

  list(
    arm = "dcifer_persite",
    pairs = pairs,
    coi = coi_all,
    afreq = afreq_by_site,
    minutes = minutes,
    site_var = site_info$site_var,
    n_evaluated = sum(pairs$evaluated),
    n_unevaluated = sum(!pairs$evaluated)
  )
}

run_dcifer_arms <- function(sim, sampled, truth, nr = 1000L, tol = 1e-5,
                            lrank = 2L, num_cores = 1L,
                            extra_rnull = c(0.25, 0.30)) {
  list(
    dcifer_pooled = run_dcifer_pooled(sim, sampled, truth, nr = nr, tol = tol,
                                      lrank = lrank, num_cores = num_cores,
                                      extra_rnull = extra_rnull),
    dcifer_persite = run_dcifer_persite(sim, sampled, truth, nr = nr, tol = tol,
                                        lrank = lrank, num_cores = num_cores,
                                        extra_rnull = extra_rnull)
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 2L) {
    stop("Usage: Rscript data-raw/transmission_sim/dcifer_arm.R <input_bundle.rds> <out.rds> [num_cores]")
  }
  suppressMessages(library(dcifer))
  bundle <- readRDS(args[1])
  num_cores <- if (length(args) >= 3L) as.integer(args[3]) else 1L
  res <- run_dcifer_arms(bundle$sim, bundle$sampled, bundle$truth, num_cores = num_cores)
  saveRDS(res, args[2])
  cat(sprintf(
    "dcifer_pooled: %d evaluated, %d BH / %d p<0.05 (%.2f min)\ndcifer_persite (%s): %d evaluated (%d between-site unevaluated), %d BH / %d p<0.05 (%.2f min)\n",
    res$dcifer_pooled$n_evaluated,
    sum(res$dcifer_pooled$pairs$called_bh),
    sum(res$dcifer_pooled$pairs$called_p05),
    res$dcifer_pooled$minutes,
    res$dcifer_persite$site_var,
    res$dcifer_persite$n_evaluated,
    res$dcifer_persite$n_unevaluated,
    sum(res$dcifer_persite$pairs$called_bh),
    sum(res$dcifer_persite$pairs$called_p05),
    res$dcifer_persite$minutes
  ))
}
