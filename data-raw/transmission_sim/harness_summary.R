# Reusable estimation-harness summary for Paper 1 transmission simulations.
#
# Compares arms on the same field + sample:
#   MOIRE `none`, MOIRE `paper`, `dcifer_pooled`, `dcifer_persite`
# over BOTH all pairs and within-site pairs.
#
# Reports:
#   1. Sensitivity by kind of relative (clone, full siblings, half siblings,
#      parent and offspring, other, unrelated) and depth-20 shared-descent bands
#      at nominal rules (MOIRE post_related > 0.5; Dcifer BH q < 0.05 and
#      p < 0.05) AND at matched empirical FPR on descent_20 == 0 pairs
#      (0.1%, 0.5%, and matching MOIRE `paper`'s exact FP count).
#   2. Shared-descent bias and MAE vs truth at depths 1, 5, and 20.
#   3. Kin rate by distance bands vs truth.
#   4. COI MAE and bias stratified by true COI (1, 2, 3, 4+ and overall).
#   5. Between-site kin lost by `dcifer_persite`.
#   6. Runtime (and convergence diagnostics if stored in bundles).
#
# Can be sourced (summarize_bundle(), summarize_bundles(), print_harness_summary())
# or run from CLI on one or more saved bundle .rds files:
#   Rscript data-raw/transmission_sim/harness_summary.R <bundle1.rds> [bundle2.rds ...]

CANONICAL_KINDS <- c("clone", "full siblings", "meiotic siblings", "half siblings", "parent and offspring", "other", "unrelated")
BAND_BREAKS <- c(-Inf, 0, 0.05, 0.125, 0.25, Inf)
BAND_LABELS <- c("0", "up to 0.05", "0.05 to 0.125", "0.125 to 0.25", "over 0.25")
DIST_BREAKS <- c(-Inf, 2, 5, 10, 20, 40, Inf)
DIST_LABELS <- c("0 to 2 km", "2 to 5 km", "5 to 10 km", "10 to 20 km", "20 to 40 km", "over 40 km")

harness_site_vec <- function(sampled) {
  if ("facility" %in% names(sampled) && !all(is.na(sampled$facility))) {
    list(site = as.character(sampled$facility), site_var = "facility")
  } else if ("village" %in% names(sampled) && !all(is.na(sampled$village))) {
    list(site = as.character(sampled$village), site_var = "village")
  } else {
    list(site = rep("1", nrow(sampled)), site_var = "none")
  }
}

# Normalize an arm's pair table to standard columns aligned row-for-row with truth.
normalize_arm_pairs <- function(arm, truth) {
  p <- arm$pairs
  n <- nrow(truth)
  if (nrow(p) != n || !identical(as.integer(p$i), as.integer(truth$i)) ||
      !identical(as.integer(p$j), as.integer(truth$j))) {
    key <- function(a, b) paste(pmin(a, b), pmax(a, b))
    m <- match(key(truth$i, truth$j), key(p$i, p$j))
    if (anyNA(m)) stop("Arm pair table does not match truth pairs for arm: ", arm$arm)
    p <- p[m, , drop = FALSE]
  }

  is_moire <- identical(arm$type, "moire") || "post_related" %in% names(p)
  if (is_moire) {
    pr <- as.numeric(p$post_related)
    pd <- as.numeric(p$post_descent)
    data.frame(
      evaluated = is.finite(pr) & is.finite(pd),
      est_descent = pd,
      post_related = pr,
      called_nom = is.finite(pr) & (pr > 0.5),
      called_p05 = rep(NA, n),
      rank_primary = ifelse(is.finite(pr), pr, -Inf),
      rank_tiebreak = ifelse(is.finite(pd), pd, -Inf),
      stringsAsFactors = FALSE
    )
  } else {
    ev <- as.logical(p$evaluated) & is.finite(p$p_value) & is.finite(p$est_descent)
    pv <- as.numeric(p$p_value)
    ed <- as.numeric(p$est_descent)
    out <- data.frame(
      evaluated = ev,
      est_descent = ifelse(ev, ed, NA_real_),
      post_related = rep(NA_real_, n),
      called_nom = ev & as.logical(p$called_bh),
      called_p05 = ev & as.logical(p$called_p05),
      called_bh_r25 = if ("called_bh_r25" %in% names(p)) ev & as.logical(p$called_bh_r25) else rep(NA, n),
      called_bh_r30 = if ("called_bh_r30" %in% names(p)) ev & as.logical(p$called_bh_r30) else rep(NA, n),
      rank_primary = ifelse(ev, -pv, -Inf),
      rank_tiebreak = ifelse(ev, ed, -Inf),
      stringsAsFactors = FALSE
    )
    out
  }
}

# Call pairs at a target FP budget on `is_neg` (descent_20 == 0 within scope).
# Deterministic without arbitrary tie-breaking: calls all evaluated pairs
# strictly higher in (rank_primary, rank_tiebreak) than the (fp_budget + 1)-th
# highest negative pair (or the top negative pair if fp_budget == 0).
# Guarantees achieved_fp <= fp_budget and reports exact achieved_fp and FPR.
call_at_fp_budget <- function(rank_primary, rank_tiebreak, evaluated, is_neg, fp_budget) {
  n <- length(rank_primary)
  neg_ev <- which(is_neg & evaluated)
  if (!length(neg_ev)) {
    return(list(called = rep(FALSE, n), achieved_fp = 0L, achieved_fpr = NA_real_))
  }
  ord <- order(rank_primary[neg_ev], rank_tiebreak[neg_ev], decreasing = TRUE)
  neg_ord <- neg_ev[ord]

  k_cut <- as.integer(fp_budget) + 1L
  if (k_cut > length(neg_ord)) {
    called <- evaluated
  } else {
    cut_idx <- neg_ord[k_cut]
    cut_p <- rank_primary[cut_idx]
    cut_t <- rank_tiebreak[cut_idx]
    called <- evaluated & (
      (rank_primary > cut_p) |
        (rank_primary == cut_p & rank_tiebreak > cut_t)
    )
  }
  fp <- sum(called & is_neg)
  list(called = called, achieved_fp = fp, achieved_fpr = fp / sum(is_neg))
}

# Sensitivity and FP table for one (scope, rule) combination.
eval_rule_metrics <- function(called, truth_sub, is_neg, evaluated) {
  n_neg <- sum(is_neg)
  fp <- sum(called & is_neg)
  fpr <- if (n_neg > 0L) fp / n_neg else NA_real_

  kind_sens <- vapply(CANONICAL_KINDS, function(k) {
    idx <- which(truth_sub$kind == k)
    if (!length(idx)) NA_real_ else mean(called[idx])
  }, numeric(1))
  kind_called <- vapply(CANONICAL_KINDS, function(k) sum(called & truth_sub$kind == k), integer(1))
  kind_n <- vapply(CANONICAL_KINDS, function(k) sum(truth_sub$kind == k), integer(1))

  kin1_idx <- which(truth_sub$kind != "unrelated")
  kin1_sens <- if (length(kin1_idx)) mean(called[kin1_idx]) else NA_real_

  # Depth-20 bands on pairs unrelated 1 step back (matching pilot_summary.R)
  far_mask <- truth_sub$kind == "unrelated"
  far_band <- cut(truth_sub$descent_20[far_mask], BAND_BREAKS, labels = BAND_LABELS)
  far_called <- called[far_mask]
  band_far_sens <- vapply(BAND_LABELS, function(b) {
    idx <- which(far_band == b)
    if (!length(idx)) NA_real_ else mean(far_called[idx])
  }, numeric(1))
  band_far_n <- vapply(BAND_LABELS, function(b) sum(far_band == b), integer(1))

  # Depth-20 bands on ALL pairs in scope
  all_band <- cut(truth_sub$descent_20, BAND_BREAKS, labels = BAND_LABELS)
  band_all_sens <- vapply(BAND_LABELS, function(b) {
    idx <- which(all_band == b)
    if (!length(idx)) NA_real_ else mean(called[idx])
  }, numeric(1))
  band_all_n <- vapply(BAND_LABELS, function(b) sum(all_band == b), integer(1))

  d20_30_idx <- which(truth_sub$descent_20 >= 0.3)
  d20_30_sens <- if (length(d20_30_idx)) mean(called[d20_30_idx]) else NA_real_

  list(
    n_pairs = nrow(truth_sub),
    n_evaluated = sum(evaluated),
    n_called = sum(called),
    n_neg = n_neg,
    fp = fp,
    fpr = fpr,
    kind_n = kind_n,
    kind_called = kind_called,
    kind_sens = kind_sens,
    kin1_n = length(kin1_idx),
    kin1_called = sum(called[kin1_idx]),
    kin1_sens = kin1_sens,
    d20_30_n = length(d20_30_idx),
    d20_30_called = sum(called[d20_30_idx]),
    d20_30_sens = d20_30_sens,
    band_far_n = band_far_n,
    band_far_sens = band_far_sens,
    band_all_n = band_all_n,
    band_all_sens = band_all_sens
  )
}

# Shared-descent bias & MAE at depths 1, 5, 20 for one arm and scope.
eval_descent_error <- function(est, evaluated, truth_sub) {
  ev <- evaluated & is.finite(est)
  depths <- c(1L, 5L, 20L)
  rows <- list()
  for (d in depths) {
    col <- paste0("descent_", d)
    tr <- truth_sub[[col]]
    subsets <- list(
      all_eval = ev,
      pos_eval = ev & (tr > 0),
      ge30_eval = ev & (tr >= 0.3),
      zero_eval = ev & (tr == 0)
    )
    for (snm in names(subsets)) {
      idx <- which(subsets[[snm]])
      err <- if (length(idx)) est[idx] - tr[idx] else numeric(0)
      rows[[length(rows) + 1L]] <- data.frame(
        depth = d,
        subset = snm,
        n = length(idx),
        truth_mean = if (length(idx)) mean(tr[idx]) else NA_real_,
        est_mean = if (length(idx)) mean(est[idx]) else NA_real_,
        bias = if (length(idx)) mean(err) else NA_real_,
        mae = if (length(idx)) mean(abs(err)) else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

# COI MAE and bias stratified by true COI (1, 2, 3, 4+, all).
eval_coi_table <- function(bundle) {
  true_coi <- as.numeric(bundle$true_coi)
  sids <- as.character(bundle$sample_ids)
  strata <- ifelse(true_coi >= 4, "4+", as.character(true_coi))
  strata_levels <- c("1", "2", "3", "4+", "all")

  extract_coi <- function(arm_name, arm) {
    if (is.null(arm$coi)) return(NULL)
    if (is.data.frame(arm$coi)) {
      idx <- match(sids, as.character(arm$coi$sample_id))
      list(
        mean = as.numeric(arm$coi$post_coi_mean[idx]),
        med = if ("post_coi_med" %in% names(arm$coi)) as.numeric(arm$coi$post_coi_med[idx]) else as.numeric(arm$coi$post_coi_mean[idx])
      )
    } else {
      v <- arm$coi
      vals <- if (!is.null(names(v))) as.numeric(v[sids]) else as.numeric(v)
      list(mean = vals, med = vals)
    }
  }

  out <- list()
  for (anm in names(bundle$arms)) {
    est <- extract_coi(anm, bundle$arms[[anm]])
    if (is.null(est)) next
    for (st in strata_levels) {
      idx <- if (st == "all") seq_along(true_coi) else which(strata == st)
      if (!length(idx)) next
      err <- est$mean[idx] - true_coi[idx]
      err_med <- est$med[idx] - true_coi[idx]
      out[[length(out) + 1L]] <- data.frame(
        arm = anm,
        true_coi_bin = st,
        n = length(idx),
        truth_mean = mean(true_coi[idx]),
        est_mean = mean(est$mean[idx]),
        bias = mean(err),
        mae = mean(abs(err)),
        med_bias = mean(err_med),
        med_mae = mean(abs(err_med)),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

# Kin rate by distance band (and same-site vs different-site) vs truth.
eval_kin_by_distance <- function(norm_arms, truth, same_site) {
  dbin <- cut(truth$distance, DIST_BREAKS, labels = DIST_LABELS, right = TRUE)
  groups <- c(
    list("same site" = which(same_site), "diff site" = which(!same_site)),
    stats::setNames(lapply(DIST_LABELS, function(lbl) which(dbin == lbl)), DIST_LABELS)
  )

  rows <- list()
  for (gnm in names(groups)) {
    idx <- groups[[gnm]]
    if (!length(idx)) next
    row <- data.frame(
      bin = gnm,
      pairs = length(idx),
      truth_kin1 = mean(truth$kind[idx] != "unrelated"),
      truth_d20_ge30 = mean(truth$descent_20[idx] >= 0.3),
      truth_d20_pos = mean(truth$descent_20[idx] > 0),
      stringsAsFactors = FALSE
    )
    for (anm in names(norm_arms)) {
      a <- norm_arms[[anm]]
      row[[paste0(anm, "_nom")]] <- mean(a$called_nom[idx])
      if (any(is.finite(a$post_related[idx]))) {
        row[[paste0(anm, "_mean_pr")]] <- mean(a$post_related[idx])
      }
      if (any(!is.na(a$called_p05[idx]))) {
        row[[paste0(anm, "_p05")]] <- mean(a$called_p05[idx])
      }
    }
    rows[[length(rows) + 1L]] <- row
  }
  do.call(rbind, rows)
}

# Summarize one harness bundle.
summarize_bundle <- function(bundle) {
  truth <- bundle$truth
  sampled <- bundle$sampled
  site_info <- harness_site_vec(sampled)
  same_site <- site_info$site[truth$i] == site_info$site[truth$j]

  arm_names <- names(bundle$arms)
  norm_arms <- stats::setNames(
    lapply(arm_names, function(anm) normalize_arm_pairs(bundle$arms[[anm]], truth)),
    arm_names
  )

  scopes <- list(
    all = seq_len(nrow(truth)),
    within_site = which(same_site)
  )

  scope_results <- list()
  for (sc in names(scopes)) {
    idx <- scopes[[sc]]
    t_sub <- truth[idx, , drop = FALSE]
    is_neg <- t_sub$descent_20 == 0
    n_neg <- sum(is_neg)

    # Reference paper arm's exact FP count in this scope
    ref_paper <- intersect(c("paper_cnt", "paper_bin", "paper"), arm_names)
    paper_fp <- if (length(ref_paper)) {
      sum(norm_arms[[ref_paper[1L]]]$called_nom[idx] & is_neg)
    } else {
      NA_integer_
    }

    rules <- list()
    for (anm in arm_names) {
      a <- norm_arms[[anm]]
      ev <- a$evaluated[idx]
      rp <- a$rank_primary[idx]
      rt <- a$rank_tiebreak[idx]

      # Nominal rule
      is_moire_arm <- anm %in% c("none", "none_cnt", "fmodel_bin", "fmodel_cnt", "paper", "paper_bin", "paper_cnt")
      nom_label <- if (is_moire_arm) "nominal (post>0.5)" else "nominal (BH q<0.05)"
      rules[[paste0(anm, " | ", nom_label)]] <- c(
        list(arm = anm, rule = nom_label),
        eval_rule_metrics(a$called_nom[idx], t_sub, is_neg, ev)
      )
      if (!all(is.na(a$called_p05[idx]))) {
        rules[[paste0(anm, " | nominal (p<0.05)")]] <- c(
          list(arm = anm, rule = "nominal (p<0.05)"),
          eval_rule_metrics(a$called_p05[idx], t_sub, is_neg, ev)
        )
      }
      if ("called_bh_r25" %in% names(a) && !all(is.na(a$called_bh_r25[idx]))) {
        rules[[paste0(anm, " | BH r_null=0.25")]] <- c(
          list(arm = anm, rule = "BH r_null=0.25"),
          eval_rule_metrics(a$called_bh_r25[idx], t_sub, is_neg, ev)
        )
      }
      if ("called_bh_r30" %in% names(a) && !all(is.na(a$called_bh_r30[idx]))) {
        rules[[paste0(anm, " | BH r_null=0.30")]] <- c(
          list(arm = anm, rule = "BH r_null=0.30"),
          eval_rule_metrics(a$called_bh_r30[idx], t_sub, is_neg, ev)
        )
      }

      # Matched empirical FPR rules: 0.1%, 0.5%, and paper's exact FP count
      budgets <- list(
        "FPR 0.1%" = as.integer(floor(0.001 * n_neg)),
        "FPR 0.5%" = as.integer(floor(0.005 * n_neg))
      )
      if (!is.na(paper_fp)) {
        budgets[[sprintf("FPR=paper (%d FP)", paper_fp)]] <- paper_fp
      }
      for (blbl in names(budgets)) {
        res <- call_at_fp_budget(rp, rt, ev, is_neg, budgets[[blbl]])
        rules[[paste0(anm, " | ", blbl)]] <- c(
          list(arm = anm, rule = blbl),
          eval_rule_metrics(res$called, t_sub, is_neg, ev)
        )
      }
    }

    descent_errs <- do.call(rbind, lapply(arm_names, function(anm) {
      a <- norm_arms[[anm]]
      df <- eval_descent_error(a$est_descent[idx], a$evaluated[idx], t_sub)
      df$arm <- anm
      df
    }))

    scope_results[[sc]] <- list(
      scope = sc,
      n_pairs = nrow(t_sub),
      n_neg = n_neg,
      paper_fp = paper_fp,
      rules = rules,
      descent_error = descent_errs
    )
  }

  # Between-site kin lost (directly quantifying what dcifer_persite cannot score)
  between_kin <- data.frame(
    category = c("all pairs", CANONICAL_KINDS, "any 1-step kin", "descent_20 >= 0.3", "descent_20 > 0"),
    total = c(
      nrow(truth),
      vapply(CANONICAL_KINDS, function(k) sum(truth$kind == k), integer(1)),
      sum(truth$kind != "unrelated"),
      sum(truth$descent_20 >= 0.3),
      sum(truth$descent_20 > 0)
    ),
    within_site = c(
      sum(same_site),
      vapply(CANONICAL_KINDS, function(k) sum(truth$kind == k & same_site), integer(1)),
      sum(truth$kind != "unrelated" & same_site),
      sum(truth$descent_20 >= 0.3 & same_site),
      sum(truth$descent_20 > 0 & same_site)
    ),
    stringsAsFactors = FALSE
  )
  between_kin$between_site <- between_kin$total - between_kin$within_site
  between_kin$pct_between <- ifelse(between_kin$total > 0, 100 * between_kin$between_site / between_kin$total, NA_real_)

  runtimes <- vapply(arm_names, function(anm) {
    m <- bundle$arms[[anm]]$minutes
    if (is.null(m)) NA_real_ else as.numeric(m)
  }, numeric(1))

  list(
    meta = bundle$meta,
    site_var = site_info$site_var,
    runtimes = runtimes,
    between_kin = between_kin,
    scopes = scope_results,
    kin_by_distance = eval_kin_by_distance(norm_arms, truth, same_site),
    coi = eval_coi_table(bundle)
  )
}

# Print a clean, publication-ready text report of summarize_bundle().
print_harness_summary <- function(res) {
  m <- res$meta
  cat(sprintf(
    "\n================================================================================\nHARNESS SUMMARY | seed=%s, n=%s, loci=%s, scheme=%s, site_var=%s\n================================================================================\n",
    if (!is.null(m$seed)) m$seed else "?",
    if (!is.null(m$n_hosts)) m$n_hosts else "?",
    if (!is.null(m$loci)) m$loci else "?",
    if (!is.null(m$scheme)) m$scheme else "?",
    res$site_var
  ))
  cat("Runtimes (minutes):\n")
  print(round(res$runtimes, 2))

  cat("\nBetween-site kin breakdown (lost by dcifer_persite, which cannot evaluate between-site pairs):\n")
  bk <- res$between_kin
  bk$pct_between <- round(bk$pct_between, 1)
  print(bk, row.names = FALSE)

  for (sc in c("all", "within_site")) {
    sr <- res$scopes[[sc]]
    cat(sprintf("\n--- SCOPE: %s (%d pairs, %d with descent_20 == 0; paper FP = %s) ---\n",
                sc, sr$n_pairs, sr$n_neg, as.character(sr$paper_fp)))

    # Sensitivity by kind
    rule_names <- names(sr$rules)
    kind_df <- do.call(rbind, lapply(rule_names, function(rn) {
      r <- sr$rules[[rn]]
      fmt_s <- function(k) {
        if (r$kind_n[[k]] == 0L) "-" else sprintf("%d/%d (%.1f%%)", r$kind_called[[k]], r$kind_n[[k]], 100 * r$kind_sens[[k]])
      }
      data.frame(
        arm = r$arm,
        rule = r$rule,
        fp = sprintf("%d (%.3f%%)", r$fp, 100 * r$fpr),
        clone = fmt_s("clone"),
        full_sib = fmt_s("full siblings"),
        half_sib = fmt_s("half siblings"),
        parent_off = fmt_s("parent and offspring"),
        any_1step = sprintf("%d/%d (%.1f%%)", r$kin1_called, r$kin1_n, 100 * r$kin1_sens),
        d20_ge30 = sprintf("%d/%d (%.1f%%)", r$d20_30_called, r$d20_30_n, 100 * r$d20_30_sens),
        stringsAsFactors = FALSE
      )
    }))
    cat("\nSensitivity by kind of relative & depth-20 >= 0.3:\n")
    print(kind_df, row.names = FALSE)

    # Depth-20 bands on pairs unrelated 1 step back
    band_df <- do.call(rbind, lapply(rule_names, function(rn) {
      r <- sr$rules[[rn]]
      row <- data.frame(arm = r$arm, rule = r$rule, stringsAsFactors = FALSE)
      for (b in BAND_LABELS) {
        row[[b]] <- if (r$band_far_n[[b]] == 0L) "-" else sprintf("%.1f%%", 100 * r$band_far_sens[[b]])
      }
      row
    }))
    cat("\nCall rate (%) on pairs unrelated 1 step back, by depth-20 shared-descent band:\n")
    print(band_df, row.names = FALSE)

    # Shared-descent bias & MAE
    de <- sr$descent_error
    de_show <- de[de$subset %in% c("all_eval", "pos_eval", "ge30_eval", "zero_eval"), ]
    de_show$truth_mean <- round(de_show$truth_mean, 4)
    de_show$est_mean <- round(de_show$est_mean, 4)
    de_show$bias <- round(de_show$bias, 4)
    de_show$mae <- round(de_show$mae, 4)
    cat("\nShared-descent bias and MAE vs truth at depths 1, 5, 20 (evaluated pairs):\n")
    print(de_show[, c("arm", "depth", "subset", "n", "truth_mean", "est_mean", "bias", "mae")], row.names = FALSE)
  }

  cat("\n--- KIN RATE (%) BY DISTANCE BAND & SITE RELATIONSHIP (ALL PAIRS) ---\n")
  kd <- res$kin_by_distance
  num_cols <- setdiff(names(kd), c("bin", "pairs"))
  for (cn in num_cols) kd[[cn]] <- round(100 * kd[[cn]], 2)
  print(kd, row.names = FALSE)

  cat("\n--- COI BIAS AND MAE STRATIFIED BY TRUE COI ---\n")
  ct <- res$coi
  for (cn in c("truth_mean", "est_mean", "bias", "mae")) ct[[cn]] <- round(ct[[cn]], 3)
  print(ct, row.names = FALSE)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args)) {
    stop("Usage: Rscript data-raw/transmission_sim/harness_summary.R <bundle1.rds> [bundle2.rds ...]")
  }
  options(width = 160L)
  for (path in args) {
    bundle <- readRDS(path)
    res <- summarize_bundle(bundle)
    print_harness_summary(res)
  }
}
