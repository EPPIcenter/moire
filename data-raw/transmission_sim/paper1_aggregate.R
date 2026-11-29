# Assemble and aggregate Paper 1 CoreHPC transmission-simulator production runs.
#
# Supports both Option B 5-arm runs (none, paper_bin, paper_cnt, dcifer_pooled,
# dcifer_persite) and legacy 4-arm runs (none, paper, dcifer_pooled, dcifer_persite).
#
# Reports per (scheme, loci) cell:
#   1. Observation noise summary (when present), runtimes, convergence, and
#      between-chain pairwise shared-descent correlation & kin-rate SD.
#   2. Pair counts & between-site share (including meiotic siblings E[phi]=1/3).
#   3. Detection by kind at nominal rules (including Dcifer r_null=0.25/0.30 and
#      estimate cutoffs >=0.50, >=0.75) and matched FPR (0.1%, 0.5%, FPR=paper).
#   4. Multi-depth shared-descent bias & MAE (depths 1, 5, 20) + genealogical
#      horizon decay (first_g = 1, 2, 3, 5, 10, 20, >20; same vs diff site).
#   5. Matched-FPR sensitivity stratified by true d3>=0.30 cluster size & max COI.
#   6. Kin rate (%) by site / distance band.
#   7. COI MAE/bias (posterior median AND posterior mean) + effective COI by COI.
#
# Usage:
#   Rscript data-raw/transmission_sim/paper1_aggregate.R <out_dir>

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript data-raw/transmission_sim/paper1_aggregate.R <out_dir>")
}
out_dir <- args[1L]
options(width = 160L)

source("data-raw/transmission_sim/harness_summary.R")

arm_dir <- file.path(out_dir, "arms")
truth_dir <- file.path(out_dir, "truth")
bundle_dir <- file.path(out_dir, "bundles")
dir.create(bundle_dir, recursive = TRUE, showWarnings = FALSE)

truth_files <- sort(list.files(truth_dir, "^truth_(facility|reactive)_s[0-9]+_l[0-9]+\\.rds$", full.names = TRUE))
if (!length(truth_files)) stop("No truth_*.rds files found in ", truth_dir)

parse_key <- function(f) {
  m <- regmatches(basename(f), regexec("^truth_(facility|reactive)_s([0-9]+)_l([0-9]+)\\.rds$", basename(f)))[[1]]
  list(scheme = m[2], seed = as.integer(m[3]), loci = as.integer(m[4]))
}

# Auto-detect complete MOIRE arms PER CELL so partial pulls still summarize
# every completed (cell, arm) cleanly while complete runs include all 8 arms.
candidate_moire <- c("none", "none_cnt", "fmodel_bin", "fmodel_cnt", "paper", "paper_bin", "paper_cnt")
all_detected_moire <- candidate_moire[vapply(candidate_moire, function(nm) {
  length(list.files(arm_dir, paste0("_", nm, "\\.rds$"))) > 0L
}, logical(1))]
if (!length(all_detected_moire)) stop("No MOIRE arm files found in ", arm_dir)
has_v2 <- any(all_detected_moire %in% c("paper_bin", "paper_cnt", "fmodel_bin", "fmodel_cnt", "none_cnt"))

truth_keys <- lapply(truth_files, parse_key)
truth_cell_ids <- vapply(truth_keys, function(k) sprintf("%s_l%03d", k$scheme, k$loci), character(1))
cell_complete_moire <- lapply(split(seq_along(truth_files), truth_cell_ids), function(idxs) {
  prefixes <- vapply(idxs, function(i) {
    k <- truth_keys[[i]]
    sprintf("paper1_%s_s%02d_l%03d", k$scheme, k$seed, k$loci)
  }, character(1))
  all_detected_moire[vapply(all_detected_moire, function(nm) {
    all(file.exists(file.path(arm_dir, paste0(prefixes, "_", nm, ".rds"))))
  }, logical(1))]
})
cell_ref_paper <- lapply(cell_complete_moire, function(ms) {
  if (!length(ms)) return(NA_character_)
  intersect(c("paper_cnt", "paper_bin", "paper", ms), ms)[1L]
})

eval_ecoi_table <- function(bundle, moire_arms_use) {
  true_coi <- as.numeric(bundle$true_coi)
  sids <- as.character(bundle$sample_ids)
  strata <- ifelse(true_coi >= 4, "4+", as.character(true_coi))
  strata_levels <- c("1", "2", "3", "4+", "all")
  out <- list()
  for (anm in intersect(moire_arms_use, names(bundle$arms))) {
    arm <- bundle$arms[[anm]]
    if (is.null(arm$effective_coi)) next
    idx_id <- match(sids, as.character(arm$effective_coi$sample_id))
    est <- as.numeric(arm$effective_coi$post_effective_coi_mean[idx_id])
    for (st in strata_levels) {
      idx <- if (st == "all") seq_along(true_coi) else which(strata == st)
      if (!length(idx)) next
      out[[length(out) + 1L]] <- data.frame(
        arm = anm, true_coi_bin = st, n = length(idx),
        truth_coi_mean = mean(true_coi[idx]),
        ecoi_mean = mean(est[idx]),
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out)
}

# Connected-component size of each pair's d3 >= 0.30 cluster
d3_component_sizes <- function(truth, n_hosts) {
  parent <- seq_len(n_hosts)
  find_root <- function(x) {
    while (parent[x] != x) {
      parent[x] <<- parent[parent[x]]
      x <- parent[x]
    }
    x
  }
  edges <- which(truth$descent_3 >= 0.3)
  for (k in edges) {
    ra <- find_root(truth$i[k])
    rb <- find_root(truth$j[k])
    if (ra != rb) parent[ra] <- rb
  }
  roots <- vapply(seq_len(n_hosts), find_root, integer(1))
  csz <- table(roots)
  # Component size of the pair (defined on edges where both nodes are in same component)
  as.integer(csz[as.character(roots[truth$i])])
}

# Extra pairwise diagnostics per bundle: horizon table, cutoff sweep, cluster/COI stratification
eval_extra_bundle <- function(bundle, ref_paper_arm) {
  tr <- bundle$truth
  same_site <- harness_site_vec(bundle$sampled)$site[tr$i] == harness_site_vec(bundle$sampled)$site[tr$j]
  norm_arms <- stats::setNames(
    lapply(names(bundle$arms), function(anm) normalize_arm_pairs(bundle$arms[[anm]], tr)),
    names(bundle$arms)
  )
  first_g <- rep(Inf, nrow(tr))
  for (g in rev(c(1L, 2L, 3L, 5L, 10L, 20L))) {
    cn <- paste0("descent_", g)
    if (cn %in% names(tr)) first_g[tr[[cn]] > 0] <- g
  }

  # 1. Horizon table (sum of estimates & n per first_g x same_site for exact pooling)
  hor_rows <- list()
  for (g in c(1, 2, 3, 5, 10, 20, Inf)) {
    for (ss in c(TRUE, FALSE)) {
      idx <- which(first_g == g & same_site == ss)
      if (!length(idx)) next
      row <- data.frame(
        first_g = if (is.infinite(g)) ">20" else paste0("g=", g),
        same_site = ss, n = length(idx),
        sum_d1 = sum(tr$descent_1[idx]),
        sum_d5 = sum(tr$descent_5[idx]),
        sum_d20 = sum(tr$descent_20[idx]),
        stringsAsFactors = FALSE
      )
      for (anm in names(norm_arms)) {
        ev <- norm_arms[[anm]]$evaluated[idx]
        vals <- norm_arms[[anm]]$est_descent[idx][ev]
        row[[paste0("sum_", anm)]] <- sum(vals)
        row[[paste0("n_", anm)]] <- length(vals)
      }
      hor_rows[[length(hor_rows) + 1L]] <- row
    }
  }

  # 2. Practical threshold sweep (Dcifer est >= 0.50 / 0.75, MOIRE des >= 0.50)
  u_all <- tr$descent_20 == 0
  u_in <- u_all & same_site
  k1 <- tr$kind != "unrelated"
  k1_bw <- k1 & !same_site
  d3_30 <- tr$descent_3 >= 0.3
  d5_30 <- tr$descent_5 >= 0.3
  d20_30 <- tr$descent_20 >= 0.3
  tally_rule <- function(lbl, called) {
    called[is.na(called)] <- FALSE
    data.frame(
      rule = lbl,
      n_called = sum(called),
      fp_all = sum(called & u_all), neg_all = sum(u_all),
      fp_in = sum(called & u_in), neg_in = sum(u_in),
      k1_c = sum(called & k1), k1_n = sum(k1),
      k1_bw_c = sum(called & k1_bw), k1_bw_n = sum(k1_bw),
      d3_c = sum(called & d3_30), d3_n = sum(d3_30),
      d5_c = sum(called & d5_30), d5_n = sum(d5_30),
      d20_c = sum(called & d20_30), d20_n = sum(d20_30),
      stringsAsFactors = FALSE
    )
  }
  cut_list <- list()
  for (anm in intersect(c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt", "paper", "none"), names(norm_arms))) {
    a <- norm_arms[[anm]]
    cut_list[[length(cut_list) + 1L]] <- tally_rule(paste0(anm, " (R>0.5)"), a$called_nom)
    cut_list[[length(cut_list) + 1L]] <- tally_rule(paste0(anm, " (des>=0.50)"), a$evaluated & a$est_descent >= 0.50)
  }
  dp <- norm_arms$dcifer_pooled
  cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_pool (BH r0)", dp$called_nom)
  if ("called_bh_r25" %in% names(dp) && !all(is.na(dp$called_bh_r25))) {
    cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_pool (BH r25)", dp$called_bh_r25)
  }
  if ("called_bh_r30" %in% names(dp) && !all(is.na(dp$called_bh_r30))) {
    cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_pool (BH r30)", dp$called_bh_r30)
  }
  cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_pool (BH & >=.50)", dp$called_nom & dp$est_descent >= 0.50)
  cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_pool (BH & >=.75)", dp$called_nom & dp$est_descent >= 0.75)
  ds <- norm_arms$dcifer_persite
  cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_site (BH r0)", ds$called_nom)
  if ("called_bh_r25" %in% names(ds) && !all(is.na(ds$called_bh_r25))) {
    cut_list[[length(cut_list) + 1L]] <- tally_rule("dcif_site (BH r25)", ds$called_bh_r25)
  }

  # 3. Matched-FPR (= ref_paper) sensitivity on d3 >= 0.30 stratified by cluster size & max COI
  fp_budget <- sum(norm_arms[[ref_paper_arm]]$called_nom & u_all)
  csz <- d3_component_sizes(tr, length(bundle$sample_ids))
  cbin <- ifelse(csz <= 2L, "size_2", ifelse(csz <= 4L, "size_3-4", "size_5+"))
  mcoi <- pmax(tr$coi_1, tr$coi_2)
  mbin <- ifelse(mcoi == 1L, "maxCOI_1", ifelse(mcoi == 2L, "maxCOI_2", "maxCOI_3+"))
  strat_rows <- list()
  for (anm in names(norm_arms)) {
    a <- norm_arms[[anm]]
    cal <- call_at_fp_budget(a$rank_primary, a$rank_tiebreak, a$evaluated, u_all, fp_budget)$called
    for (str_type in c("cluster", "maxCOI")) {
      vec <- if (str_type == "cluster") cbin else mbin
      levs <- if (str_type == "cluster") c("size_2", "size_3-4", "size_5+") else c("maxCOI_1", "maxCOI_2", "maxCOI_3+")
      for (lv in levs) {
        idx <- which(d3_30 & vec == lv)
        strat_rows[[length(strat_rows) + 1L]] <- data.frame(
          arm = anm, group = str_type, stratum = lv,
          called = sum(cal[idx]), n = length(idx),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  list(
    horizon = do.call(rbind, hor_rows),
    cutoffs = do.call(rbind, cut_list),
    strat = do.call(rbind, strat_rows)
  )
}

bundles_meta <- list()
summaries <- list()
missing_arms <- character(0)

for (tf in truth_files) {
  k <- parse_key(tf)
  cell_id <- sprintf("%s_l%03d", k$scheme, k$loci)
  moire_arm_names <- cell_complete_moire[[cell_id]]
  ref_paper_arm <- cell_ref_paper[[cell_id]]
  prefix <- sprintf("paper1_%s_s%02d_l%03d", k$scheme, k$seed, k$loci)
  # Record any globally detected arms missing from this bundle for reporting
  all_req <- c(
    stats::setNames(file.path(arm_dir, paste0(prefix, "_", all_detected_moire, ".rds")), all_detected_moire),
    dcifer = file.path(arm_dir, paste0(prefix, "_dcifer.rds"))
  )
  miss_any <- all_req[!file.exists(all_req)]
  if (length(miss_any)) missing_arms <- c(missing_arms, basename(miss_any))

  if (!length(moire_arm_names)) next
  req_files <- c(
    stats::setNames(file.path(arm_dir, paste0(prefix, "_", moire_arm_names, ".rds")), moire_arm_names),
    dcifer = file.path(arm_dir, paste0(prefix, "_dcifer.rds"))
  )
  if (any(!file.exists(req_files))) next

  tr <- readRDS(tf)
  moire_arms <- lapply(moire_arm_names, function(nm) readRDS(req_files[[nm]]))
  names(moire_arms) <- moire_arm_names
  dc <- readRDS(req_files[["dcifer"]])
  ref_meta <- moire_arms[[ref_paper_arm]]$meta

  bundle <- list(
    meta = c(tr$meta, list(
      chains = ref_meta$chains,
      burnin = ref_meta$burnin,
      samples = ref_meta$samples
    )),
    facilities = tr$facilities,
    sampled = tr$sampled,
    truth = tr$truth,
    true_coi = tr$true_coi,
    sample_ids = tr$sample_ids,
    obs_stats = tr$obs_stats,
    arms = c(
      moire_arms,
      list(dcifer_pooled = dc$dcifer_pooled, dcifer_persite = dc$dcifer_persite)
    )
  )

  bpath <- file.path(bundle_dir, paste0(prefix, ".rds"))
  saveRDS(bundle, bpath)

  s <- summarize_bundle(bundle)
  s$ecoi <- eval_ecoi_table(bundle, moire_arm_names)
  s$extra <- eval_extra_bundle(bundle, ref_paper_arm)
  s$obs_stats <- tr$obs_stats
  s$diag <- do.call(rbind, lapply(moire_arm_names, function(anm) {
    d <- bundle$arms[[anm]]$diagnostics
    data.frame(
      arm = anm, minutes = bundle$arms[[anm]]$minutes,
      n_flags = d$n_flags, max_ecoi_rhat = d$max_ecoi_rhat,
      q95_ecoi_rhat = d$q95_ecoi_rhat, min_ecoi_ess = d$min_ecoi_ess,
      med_ecoi_ess = d$med_ecoi_ess, max_param_rhat = d$max_param_rhat,
      min_param_ess = d$min_param_ess,
      chain_des_cor_min = if (!is.null(d$chain_des_cor_min)) d$chain_des_cor_min else NA_real_,
      chain_kin_rate_sd = if (!is.null(d$chain_kin_rate_sd)) d$chain_kin_rate_sd else NA_real_,
      stringsAsFactors = FALSE
    )
  }))

  summaries[[cell_id]][[length(summaries[[cell_id]]) + 1L]] <- s
  bundles_meta[[length(bundles_meta) + 1L]] <- k
}

fmt_mr <- function(v, digits = 1L, scale = 1) {
  v <- v[is.finite(v)] * scale
  if (!length(v)) return("NA")
  sprintf("%.*f (%.*f-%.*f)", digits, mean(v), digits, min(v), digits, max(v))
}

report_lines <- capture.output({
  cat("================================================================================\n")
  cat(sprintf("PAPER 1 TRANSMISSION SIMULATOR PRODUCTION SUMMARY (%s)\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))
  cat(sprintf("Mode: %s | Assembled bundles: %d | Missing arm files: %d\n",
              if (has_v2) "Option B (reads + tetrad + r_beta=3)" else "Legacy (binary)",
              length(bundles_meta), length(missing_arms)))
  if (length(missing_arms)) {
    cat("Missing:", paste(head(missing_arms, 20L), collapse = ", "), "\n")
  }
  cat("================================================================================\n\n")

  cell_order <- names(summaries)
  cell_order <- cell_order[order(
    ifelse(grepl("^facility", cell_order), 1L, 2L),
    as.integer(sub(".*_l", "", cell_order))
  )]

  for (cid in cell_order) {
    slist <- summaries[[cid]]
    n_f <- length(slist)
    m0 <- slist[[1L]]$meta
    moire_arm_names <- cell_complete_moire[[cid]]
    all_arm_names <- c(moire_arm_names, "dcifer_pooled", "dcifer_persite")
    ref_paper_arm <- cell_ref_paper[[cid]]
    cat("################################################################################\n")
    cat(sprintf("CELL: %s | scheme=%s | L=%d | %d fields (n=%d, %d chains x %d+%d)\n",
                cid, m0$scheme, m0$loci, n_f, m0$n_hosts, m0$chains, m0$burnin, m0$samples))
    cat("################################################################################\n")

    if (!is.null(slist[[1L]]$obs_stats)) {
      os <- do.call(rbind, lapply(slist, `[[`, "obs_stats"))
      cat(sprintf("Obs stats (mean across fields): miss=%.2f%% | drop_all=%.2f%% | drop_poly=%.2f%% | drop_minor15=%.1f%% | fp/loc=%.4f\n",
                  100 * mean(os[, "missing_loci"]), 100 * mean(os[, "dropout_all"]),
                  100 * mean(os[, "dropout_poly"]), 100 * mean(os[, "dropout_minor15"]),
                  mean(os[, "fp_per_locus"])))
    }

    # 1. Runtimes & convergence
    cat("\n1. Runtimes (min), MOIRE Convergence & Between-Chain Pairwise Agreement:\n")
    diag_all <- do.call(rbind, lapply(slist, `[[`, "diag"))
    diag_tab <- do.call(rbind, lapply(moire_arm_names, function(anm) {
      d <- diag_all[diag_all$arm == anm, ]
      data.frame(
        arm = anm,
        minutes = fmt_mr(d$minutes, 1L),
        flags = fmt_mr(d$n_flags, 0L),
        q95_ecoi_rhat = fmt_mr(d$q95_ecoi_rhat, 3L),
        med_ecoi_ess = fmt_mr(d$med_ecoi_ess, 0L),
        max_param_rhat = fmt_mr(d$max_param_rhat, 3L),
        pair_cor_min = fmt_mr(d$chain_des_cor_min, 4L),
        kin_rate_sd = fmt_mr(d$chain_kin_rate_sd, 5L),
        stringsAsFactors = FALSE
      )
    }))
    print(diag_tab, row.names = FALSE)
    dc_rt <- vapply(c("dcifer_pooled", "dcifer_persite"), function(a) {
      mean(vapply(slist, function(x) x$runtimes[[a]], numeric(1)))
    }, numeric(1))
    cat(sprintf("Dcifer mean runtime (min): pooled=%.2f, persite=%.2f\n", dc_rt[1], dc_rt[2]))

    # 2. Pair counts & between-site share
    cat("\n2. Pair counts & between-site share (mean over fields; pooled totals in parentheses):\n")
    cats <- slist[[1L]]$between_kin$category
    bk_tab <- do.call(rbind, lapply(seq_along(cats), function(idx) {
      tot <- vapply(slist, function(x) x$between_kin$total[idx], integer(1))
      bet <- vapply(slist, function(x) x$between_kin$between_site[idx], integer(1))
      data.frame(
        category = cats[idx],
        mean_total = sprintf("%.1f (%d)", mean(tot), sum(tot)),
        mean_between = sprintf("%.1f (%d)", mean(bet), sum(bet)),
        pooled_pct_between = if (sum(tot) > 0) sprintf("%.1f%%", 100 * sum(bet) / sum(tot)) else "-",
        stringsAsFactors = FALSE
      )
    }))
    print(bk_tab, row.names = FALSE)

    # 3. Pooled detection by kind & matched FPR (all & within_site)
    for (sc in c("all", "within_site")) {
      cat(sprintf("\n3 (%s). Detection by kind (pooled counts across %d fields):\n", sc, n_f))
      rule_keys <- c("nominal", "BH r_null=0.25", "BH r_null=0.30", "FPR 0.1%", "FPR 0.5%", "FPR=paper")
      rows <- list()
      for (rk in rule_keys) {
        for (anm in all_arm_names) {
          matched <- lapply(slist, function(x) {
            rlist <- x$scopes[[sc]]$rules
            hit <- names(rlist)[vapply(rlist, function(r) {
              if (r$arm != anm) return(FALSE)
              if (rk == "nominal") grepl("^nominal \\((post|BH)", r$rule)
              else startsWith(r$rule, rk)
            }, logical(1))]
            if (!length(hit)) NULL else rlist[[hit[1L]]]
          })
          matched <- Filter(Negate(is.null), matched)
          if (!length(matched)) next
          sum_k <- function(field) sum(vapply(matched, function(r) r[[field]], integer(1)))
          sum_kind <- function(field, k) {
            sum(vapply(matched, function(r) if (k %in% names(r[[field]])) r[[field]][[k]] else 0L, integer(1)))
          }
          fmt_p <- function(k) {
            nn <- sum_kind("kind_n", k)
            cc <- sum_kind("kind_called", k)
            if (nn == 0L) "-" else sprintf("%d/%d (%.1f%%)", cc, nn, 100 * cc / nn)
          }
          fp_s <- sum_k("fp"); neg_s <- sum_k("n_neg")
          k1_c <- sum_k("kin1_called"); k1_n <- sum_k("kin1_n")
          d30_c <- sum_k("d20_30_called"); d30_n <- sum_k("d20_30_n")
          rows[[length(rows) + 1L]] <- data.frame(
            rule = rk, arm = anm,
            fp = sprintf("%d (%.3f%%)", fp_s, 100 * fp_s / neg_s),
            clone = fmt_p("clone"),
            full_sib = fmt_p("full siblings"),
            meio_sib = fmt_p("meiotic siblings"),
            half_sib = fmt_p("half siblings"),
            parent_off = fmt_p("parent and offspring"),
            any_1step = sprintf("%d/%d (%.1f%%)", k1_c, k1_n, 100 * k1_c / k1_n),
            d20_ge30 = sprintf("%d/%d (%.1f%%)", d30_c, d30_n, 100 * d30_c / d30_n),
            stringsAsFactors = FALSE
          )
        }
      }
      print(do.call(rbind, rows), row.names = FALSE)
    }

    # 3b. Practical threshold sweep (Dcifer cutoffs & r_null vs MOIRE)
    cat("\n3b. Practical threshold & r_null sweep (pooled across fields):\n")
    cut_all <- do.call(rbind, lapply(slist, function(x) x$extra$cutoffs))
    cut_rules <- unique(cut_all$rule)
    cut_tab <- do.call(rbind, lapply(cut_rules, function(rl) {
      s <- cut_all[cut_all$rule == rl, ]
      nc <- sum(s$n_called)
      data.frame(
        rule = rl,
        all_fpr = sprintf("%.3f%%", 100 * sum(s$fp_all) / sum(s$neg_all)),
        in_fpr = sprintf("%.3f%%", 100 * sum(s$fp_in) / sum(s$neg_in)),
        fdr_d20_0 = if (nc > 0) sprintf("%.1f%%", 100 * sum(s$fp_all) / nc) else "-",
        kin1 = sprintf("%.1f%%", 100 * sum(s$k1_c) / sum(s$k1_n)),
        bw_kin1 = if (sum(s$k1_bw_n) > 0) sprintf("%.1f%%", 100 * sum(s$k1_bw_c) / sum(s$k1_bw_n)) else "-",
        d3_ge30 = sprintf("%.1f%%", 100 * sum(s$d3_c) / sum(s$d3_n)),
        d5_ge30 = sprintf("%.1f%%", 100 * sum(s$d5_c) / sum(s$d5_n)),
        d20_ge30 = sprintf("%.1f%%", 100 * sum(s$d20_c) / sum(s$d20_n)),
        n_called = nc,
        stringsAsFactors = FALSE
      )
    }))
    print(cut_tab, row.names = FALSE)

    # 4. Shared-descent bias & MAE across depths 1, 5, 20 (all & within_site)
    cat("\n4. Shared-descent bias & MAE vs depths 1, 5, 20 (ge30_eval & zero_eval, mean over fields):\n")
    de_rows <- list()
    for (sc in c("all", "within_site")) {
      de_all <- do.call(rbind, lapply(slist, function(x) x$scopes[[sc]]$descent_error))
      for (anm in all_arm_names) {
        row <- data.frame(scope = sc, arm = anm, stringsAsFactors = FALSE)
        for (dp in c(1L, 5L, 20L)) {
          sub <- de_all[de_all$arm == anm & de_all$depth == dp & de_all$subset == "ge30_eval", ]
          row[[sprintf("d%d_ge30", dp)]] <- if (nrow(sub)) sprintf("%+.3f / %.3f", mean(sub$bias), mean(sub$mae)) else "-"
        }
        sub0 <- de_all[de_all$arm == anm & de_all$depth == 20L & de_all$subset == "zero_eval", ]
        row$d20_zero_mae <- if (nrow(sub0)) sprintf("%.4f", mean(sub0$mae)) else "-"
        de_rows[[length(de_rows) + 1L]] <- row
      }
    }
    print(do.call(rbind, de_rows), row.names = FALSE)

    # 4b. Genealogical horizon decay (mean estimate by first_g x same_site)
    cat("\n4b. Mean shared-descent estimate by latest shared ancestor depth (same vs diff site):\n")
    hor_all <- do.call(rbind, lapply(slist, function(x) x$extra$horizon))
    hor_tab <- list()
    for (g in c("g=1", "g=2", "g=3", "g=5", "g=10", "g=20", ">20")) {
      for (ss in c(TRUE, FALSE)) {
        sub <- hor_all[hor_all$first_g == g & hor_all$same_site == ss, ]
        if (!nrow(sub)) next
        nt <- sum(sub$n)
        row <- data.frame(
          first_g = g, scope = if (ss) "same" else "diff", n = nt,
          true_d20 = sprintf("%.3f", sum(sub$sum_d20) / nt),
          stringsAsFactors = FALSE
        )
        for (anm in all_arm_names) {
          nn <- sum(sub[[paste0("n_", anm)]])
          row[[anm]] <- if (nn > 0) sprintf("%.3f", sum(sub[[paste0("sum_", anm)]]) / nn) else "-"
        }
        hor_tab[[length(hor_tab) + 1L]] <- row
      }
    }
    print(do.call(rbind, hor_tab), row.names = FALSE)

    # 5. Matched-FPR (= ref_paper) d3>=0.30 sensitivity by cluster size & max COI
    cat(sprintf("\n5. Matched-FPR (=%s) d3>=0.30 sensitivity by kin-cluster size & max COI:\n", ref_paper_arm))
    st_all <- do.call(rbind, lapply(slist, function(x) x$extra$strat))
    st_tab <- do.call(rbind, lapply(all_arm_names, function(anm) {
      row <- data.frame(arm = anm, stringsAsFactors = FALSE)
      for (lv in c("size_2", "size_3-4", "size_5+", "maxCOI_1", "maxCOI_2", "maxCOI_3+")) {
        s <- st_all[st_all$arm == anm & st_all$stratum == lv, ]
        row[[lv]] <- if (sum(s$n) > 0) sprintf("%.1f%%", 100 * sum(s$called) / sum(s$n)) else "-"
      }
      row
    }))
    print(st_tab, row.names = FALSE)

    # 6. Kin rate by distance band
    cat("\n6. Kin rate (%) by site / distance band (mean over fields):\n")
    kd_all <- do.call(rbind, lapply(slist, `[[`, "kin_by_distance"))
    bins <- unique(kd_all$bin)
    cols <- intersect(c("truth_kin1", "truth_d20_ge30", paste0(all_arm_names, "_nom")), names(kd_all))
    kd_tab <- do.call(rbind, lapply(bins, function(b) {
      sub <- kd_all[kd_all$bin == b, ]
      row <- data.frame(bin = b, mean_pairs = round(mean(sub$pairs), 0), stringsAsFactors = FALSE)
      for (cn in cols) row[[cn]] <- sprintf("%.2f%%", 100 * mean(sub[[cn]], na.rm = TRUE))
      row
    }))
    print(kd_tab, row.names = FALSE)

    # 7. COI (median AND mean) & eCOI stratified by true COI
    cat("\n7. COI MAE (bias) — posterior median (and mean) — and effective COI by true COI:\n")
    coi_all <- do.call(rbind, lapply(slist, `[[`, "coi"))
    ecoi_all <- do.call(rbind, lapply(slist, `[[`, "ecoi"))
    coi_med_tab <- do.call(rbind, lapply(unique(coi_all$arm), function(anm) {
      row <- data.frame(arm = paste0(anm, " [med]"), stringsAsFactors = FALSE)
      for (st in c("all", "1", "2", "3", "4+")) {
        sub <- coi_all[coi_all$arm == anm & coi_all$true_coi_bin == st, ]
        row[[paste0("coi_", st)]] <- if (nrow(sub)) sprintf("%.3f (%+.3f)", mean(sub$med_mae), mean(sub$med_bias)) else "-"
      }
      row
    }))
    coi_mean_tab <- do.call(rbind, lapply(moire_arm_names, function(anm) {
      row <- data.frame(arm = paste0(anm, " [mean]"), stringsAsFactors = FALSE)
      for (st in c("all", "1", "2", "3", "4+")) {
        sub <- coi_all[coi_all$arm == anm & coi_all$true_coi_bin == st, ]
        row[[paste0("coi_", st)]] <- if (nrow(sub)) sprintf("%.3f (%+.3f)", mean(sub$mae), mean(sub$bias)) else "-"
      }
      row
    }))
    print(rbind(coi_med_tab, coi_mean_tab), row.names = FALSE)
    ecoi_tab <- do.call(rbind, lapply(moire_arm_names, function(anm) {
      row <- data.frame(arm = anm, stringsAsFactors = FALSE)
      for (st in c("all", "1", "2", "3", "4+")) {
        sub <- ecoi_all[ecoi_all$arm == anm & ecoi_all$true_coi_bin == st, ]
        row[[paste0("ecoi_", st)]] <- if (nrow(sub)) sprintf("%.3f", mean(sub$ecoi_mean)) else "-"
      }
      row
    }))
    print(ecoi_tab, row.names = FALSE)
    cat("\n")
  }
})

txt_out <- file.path(out_dir, "paper1_summary.txt")
rds_out <- file.path(out_dir, "paper1_summary.rds")
writeLines(report_lines, txt_out)
saveRDS(list(summaries = summaries, missing_arms = missing_arms), rds_out)
cat(paste(report_lines, collapse = "\n"), "\n")
cat("Wrote:", txt_out, "and", rds_out, "\n")
