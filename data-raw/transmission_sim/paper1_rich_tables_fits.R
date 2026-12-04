#!/usr/bin/env Rscript
# Tables from the refitted Paper 1 cells (paper1_rich.R), for
# make_paper1_rich_figures_fits.R: what needs the posterior the arm files
# do not keep.
#
# Usage:
#   Rscript data-raw/transmission_sim/paper1_rich_tables_fits.R [rich_dir] [bundle_dir]
#
# Reads <rich_dir>/rich/rich_*.rds and each one's production bundle (for
# Dcifer's pairs and frequencies); writes <rich_dir>/tables_stage2.rds:
#   repro      how far each refit is from its production arm
#   kindmass   by true kind of pair, the posterior split into one clone,
#              related otherwise, one group only, and neither; and Dcifer's
#              pairs split by significance and estimate
#   sets_true  each true set of samples (one clone line; one component of
#              1-step kin) and its best match among each procedure's sets
#   sets_rep   each reported set and whether it is one true set's samples
#   founders   each posterior clone's founders against its clone line's alleles
#   founder_calib  founders by bin of their posterior probability
#   sitefreq   each site's frequency error, by procedure
#   sitefreq_alleles  every allele of every site of the first field of a cell
#   samples    each sample: relatedness, evenness, slots, origins, and truth
#   kinrate    the kin rate between sites and by distance, with its interval
#              and the true share

suppressPackageStartupMessages(source("data-raw/transmission_sim/harness_summary.R"))
args <- commandArgs(trailingOnly = TRUE)
rich_dir <- if (length(args) >= 1L) args[1L] else "data-raw/transmission_sim/pilot_out/paper1_v2_rich"
bundle_dir <- if (length(args) >= 2L) args[2L] else "data-raw/transmission_sim/pilot_out/paper1_v2_interim/bundles"
files <- sort(list.files(file.path(rich_dir, "rich"), "^rich_paper1_.*\\.rds$", full.names = TRUE))
if (!length(files)) stop("no rich files in ", file.path(rich_dir, "rich"))
clone_cut <- 0.9  # Dcifer's estimate at or above which a significant pair reads as one clone.

kind_class <- function(tr) {
  out <- ifelse(tr$descent_20 == 0, "unrelated", "distant")
  out[tr$kind == "clone"] <- "clone"
  out[tr$kind == "parent and offspring"] <- "parent-offspring"
  out[tr$kind %in% c("full siblings", "meiotic siblings")] <- "siblings"
  out[tr$kind == "half siblings"] <- "half siblings"
  out[tr$kind == "other"] <- "other 1-step"
  out
}
ok <- function(x) !inherits(x, "paper1_rich_error") && !is.null(x)

# Connected components of the samples under edges (two-column index
# matrix): a list of the components of two or more.
components <- function(n, edges) {
  parent <- seq_len(n)
  find <- function(x) { while (parent[x] != x) { parent[x] <<- parent[parent[x]]; x <- parent[x] }; x }
  for (k in seq_len(nrow(edges))) {
    a <- find(edges[k, 1]); b <- find(edges[k, 2])
    if (a != b) parent[a] <- b
  }
  root <- vapply(seq_len(n), find, integer(1))
  sets <- split(seq_len(n), root)
  unname(sets[lengths(sets) >= 2L])
}
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))
best_match <- function(target, sets) {
  if (!length(sets)) return(c(jaccard = 0, exact = 0))
  j <- vapply(sets, function(s) jaccard(target, s), numeric(1))
  c(jaccard = max(j), exact = as.numeric(any(j == 1)))
}

acc <- list()
push <- function(name, df, key) {
  if (is.null(df) || !nrow(df)) return(invisible())
  acc[[name]][[length(acc[[name]]) + 1L]] <<- cbind(key[rep(1L, nrow(df)), , drop = FALSE], df, row.names = NULL)
}

for (f in files) {
  r <- readRDS(f)
  key <- data.frame(scheme = r$meta$scheme, seed = r$meta$seed, loci = r$meta$loci, arm = r$meta$arm, stringsAsFactors = FALSE)
  bfile <- file.path(bundle_dir, sprintf("paper1_%s_s%02d_l%03d.rds", key$scheme, key$seed, key$loci))
  b <- if (file.exists(bfile)) readRDS(bfile) else NULL
  tr <- r$truth; n <- length(r$sample_ids); ex <- r$extras; st <- ex$strain_table
  sp <- r$shared$pairs[r$pair_match, ]
  cls <- kind_class(tr)
  sidx <- function(ids) match(ids, r$sample_ids)
  dp <- if (!is.null(b)) b$arms$dcifer_pooled$pairs else NULL
  if (!is.null(dp)) stopifnot(all(dp$i == tr$i), all(dp$j == tr$j))

  push("repro", data.frame(
    checked = r$meta$checked, minutes = r$meta$minutes, ref_minutes = if (is.null(r$repro$ref_minutes)) NA else r$repro$ref_minutes,
    max_abs_related = if (is.null(r$repro$max_abs_related)) NA else r$repro$max_abs_related,
    max_abs_descent = if (is.null(r$repro$max_abs_descent)) NA else r$repro$max_abs_descent,
    max_abs_coi_mean = if (is.null(r$repro$max_abs_coi_mean)) NA else r$repro$max_abs_coi_mean
  ), key)
  # The figures read the headline arm; the other arms' refits only check
  # that they reproduce production.
  if (key$arm != "paper_cnt") { rm(r, b); next }

  # ---- The posterior of a pair, split by route ----
  mass <- data.frame(
    class = cls,
    m_clone = sp$post_co_carriage,
    m_kin = pmax(sp$post_related - sp$post_co_carriage, 0),
    m_group = pmax(sp$post_co_family - sp$post_related, 0),
    m_none = 1 - sp$post_co_family
  )
  if (!is.null(dp)) {
    sig <- dp$called_bh
    mass$d_clone <- as.numeric(sig & dp$est_descent >= clone_cut)
    mass$d_kin <- as.numeric(sig & dp$est_descent >= 0.3 & dp$est_descent < clone_cut)
    mass$d_low <- as.numeric(sig & dp$est_descent < 0.3)
    mass$d_none <- as.numeric(!sig)
  }
  km <- stats::aggregate(mass[-1], list(class = mass$class), sum)
  km$n <- as.integer(table(mass$class)[km$class])
  push("kindmass", km, key)

  # ---- Sets ----
  by_root <- lapply(split(st$sample, st$root), unique)
  true_clone <- unname(by_root[lengths(by_root) >= 2L])
  kin1 <- tr$kind != "unrelated"
  true_kin <- components(n, cbind(tr$i[kin1], tr$j[kin1]))
  rep_sets <- list(
    clone = list(moire = unname(lapply(split(sidx(r$shared$carriers$sample_id), r$shared$carriers$clone), unique))),
    kin = list(moire = unname(lapply(split(sidx(r$shared$group_carriers$sample_id), r$shared$group_carriers$group), unique)))
  )
  rep_sets$clone$moire <- rep_sets$clone$moire[lengths(rep_sets$clone$moire) >= 2L]
  rep_sets$kin$moire <- rep_sets$kin$moire[lengths(rep_sets$kin$moire) >= 2L]
  # The same from the model's pairs joined at a half, as a pairwise method would.
  e <- sp$post_co_carriage > 0.5; rep_sets$clone$moire_pairs <- components(n, cbind(tr$i[e], tr$j[e]))
  e <- sp$post_related > 0.5; rep_sets$kin$moire_pairs <- components(n, cbind(tr$i[e], tr$j[e]))
  if (!is.null(dp)) {
    e <- dp$called_bh & dp$est_descent >= clone_cut; rep_sets$clone$dcifer <- components(n, cbind(tr$i[e], tr$j[e]))
    e <- dp$called_bh; rep_sets$kin$dcifer_bh <- components(n, cbind(tr$i[e], tr$j[e]))
    e <- dp$called_bh_r25; e[is.na(e)] <- FALSE; rep_sets$kin$dcifer_r25 <- components(n, cbind(tr$i[e], tr$j[e]))
    e <- dp$called_bh & dp$est_descent >= 0.5; rep_sets$kin$dcifer_c50 <- components(n, cbind(tr$i[e], tr$j[e]))
  }
  in_sets <- tabulate(unlist(true_clone), n)
  truth_sets <- list(clone = true_clone, kin = true_kin)
  for (level in names(truth_sets)) {
    tsets <- truth_sets[[level]]
    for (proc in names(rep_sets[[level]])) {
      rs <- rep_sets[[level]][[proc]]
      if (length(tsets)) {
        bm <- t(vapply(tsets, best_match, numeric(2), sets = rs))
        push("sets_true", data.frame(
          level = level, procedure = proc, size = lengths(tsets),
          bridging = vapply(tsets, function(s) any(in_sets[s] >= 2L), logical(1)),
          poly_only = vapply(tsets, function(s) all(r$true_coi[s] >= 2L), logical(1)),
          jaccard = bm[, "jaccard"], exact = bm[, "exact"]
        ), key)
      }
      if (length(rs)) {
        bt <- t(vapply(rs, best_match, numeric(2), sets = tsets))
        # One true set's samples and no others: every sample of the set is
        # in one true set together.
        pure <- vapply(rs, function(s) any(vapply(tsets, function(tt) all(s %in% tt), logical(1))), logical(1))
        push("sets_rep", data.frame(level = level, procedure = proc, size = lengths(rs),
                                    pure = pure, jaccard = bt[, "jaccard"], exact = bt[, "exact"]), key)
      }
    }
  }

  # ---- Founders of the posterior clones against the clone line's alleles ----
  fo <- r$shared$founders
  if (nrow(fo)) {
    obs <- r$observed_loci
    locus_pos <- match(fo$locus, r$loci)
    carriers <- lapply(split(sidx(r$shared$carriers$sample_id), r$shared$carriers$clone), unique)
    clone_rows <- list(); calib_rows <- list()
    for (cl in names(carriers)) {
      s <- carriers[[cl]]
      roots <- st$root[st$sample %in% s]
      tab <- sort(table(roots), decreasing = TRUE)
      top <- as.integer(names(tab)[1L])
      # The clone line every carrier holds, if there is one.
      line_carriers <- unique(st$sample[st$root == top])
      matched <- all(s %in% line_carriers)
      rows <- which(fo$clone == as.integer(cl))
      strain_row <- which(st$root == top & st$sample %in% s)
      truth_allele <- ex$strain_alleles[strain_row[1L], obs[locus_pos[rows]]]
      correct <- fo$founder[rows] == truth_allele
      # What the calls alone give: the allele the most carriers call.
      consensus <- vapply(seq_along(rows), function(k) {
        m <- r$called[[locus_pos[rows[k]]]][s, , drop = FALSE]
        cnt <- colSums(m, na.rm = TRUE)
        if (!any(cnt > 0)) return(0)
        best <- which(cnt == max(cnt))
        as.numeric(truth_allele[k] %in% best) / length(best)
      }, numeric(1))
      w <- st$weight[strain_row]
      clone_rows[[cl]] <- data.frame(
        clone = as.integer(cl), carriers = length(s), mono_carriers = sum(r$true_coi[s] == 1L),
        min_coi = min(r$true_coi[s]), max_weight = if (length(w)) max(w) else NA_real_,
        matched = matched, line_purity = as.numeric(tab[1L]) / length(s),
        accuracy = mean(correct), consensus = mean(consensus),
        mean_post_founder = mean(fo$post_founder[rows]), loci = length(rows)
      )
      if (matched) calib_rows[[cl]] <- data.frame(post_founder = fo$post_founder[rows], correct = correct,
                                                  mono = any(r$true_coi[s] == 1L))
    }
    push("founders", do.call(rbind, clone_rows), key)
    cal <- do.call(rbind, calib_rows)
    if (!is.null(cal)) {
      cal$bin <- cut(cal$post_founder, c(0, 0.5, 0.7, 0.8, 0.9, 0.95, 0.99, 1), include.lowest = TRUE)
      a <- stats::aggregate(cbind(n = 1, correct = cal$correct, sum_p = cal$post_founder) ~ bin + mono, cal, sum)
      push("founder_calib", a, key)
    }
  }

  # ---- Each site's allele frequencies ----
  if (ok(r$allele_freqs) && "population" %in% names(r$allele_freqs)) {
    af <- r$allele_freqs
    af$locus_pos <- match(af$locus, r$loci)
    af$allele_idx <- as.integer(sub(".*_", "", af$allele))
    k_sites <- nrow(ex$site_coordinates)
    truth_of <- function(tab) mapply(function(k, l, a) tab[[k]][[r$observed_loci[l]]][a], af$population, af$locus_pos, af$allele_idx)
    af$truth <- truth_of(ex$site_freq_standing)
    af$background <- truth_of(ex$site_freq_background)
    af$dcifer_site <- NA_real_; af$dcifer_pooled <- NA_real_
    if (!is.null(b)) {
      ds_af <- b$arms$dcifer_persite$afreq; dp_af <- b$arms$dcifer_pooled$afreq
      site_name <- as.character(ex$site_values[af$population])
      af$dcifer_site <- mapply(function(sn, l, a) {
        tab <- ds_af[[sn]]; if (is.null(tab)) return(NA_real_)
        v <- tab[[l]][a]; if (is.null(v) || is.na(v)) 0 else unname(v)
      }, site_name, af$locus, af$allele)
      af$dcifer_pooled <- mapply(function(l, a) { v <- dp_af[[l]][a]; if (is.null(v) || is.na(v)) 0 else unname(v) }, af$locus, af$allele)
    }
    n_site <- tabulate(ex$sites, k_sites)
    rmse <- function(a, b) sqrt(mean((a - b)^2))
    push("sitefreq", do.call(rbind, lapply(seq_len(k_sites), function(k) {
      d <- af[af$population == k, ]
      data.frame(site = k, samples = n_site[k], strains = ex$site_strains[k],
                 rmse_moire = rmse(d$post_allele_freqs_mean, d$truth),
                 rmse_dcifer_site = if (anyNA(d$dcifer_site)) NA_real_ else rmse(d$dcifer_site, d$truth),
                 rmse_dcifer_pooled = rmse(d$dcifer_pooled, d$truth),
                 rmse_moire_background = rmse(d$post_allele_freqs_mean, d$background),
                 cover_moire = mean(d$truth >= d$post_allele_freqs_lower & d$truth <= d$post_allele_freqs_upper),
                 width_moire = mean(d$post_allele_freqs_upper - d$post_allele_freqs_lower))
    })), key)
    if (key$seed == 1L) {
      keep <- af[, c("population", "locus", "allele", "post_allele_freqs_mean", "post_allele_freqs_lower",
                     "post_allele_freqs_upper", "truth", "background", "dcifer_site", "dcifer_pooled")]
      keep$samples <- n_site[keep$population]; keep$strains <- ex$site_strains[keep$population]
      push("sitefreq_alleles", keep, key)
    }
  }

  # ---- Samples ----
  obs <- r$observed_loci
  smp <- data.frame(
    sample_id = r$sample_ids, site = ex$sites, true_coi = as.integer(r$true_coi),
    true_ecoi = rowMeans(ex$lineages[["depth_20"]][, obs, drop = FALSE]),
    true_ecoi_1 = rowMeans(ex$lineages[["depth_1"]][, obs, drop = FALSE]),
    coi_mean = r$coi$post_coi_mean, ecoi_mean = r$effective_coi$post_effective_coi_mean,
    stringsAsFactors = FALSE
  )
  smp$true_relatedness <- ifelse(smp$true_coi >= 2L, 1 - (smp$true_ecoi - 1) / (smp$true_coi - 1), NA_real_)
  if (ok(r$relatedness)) {
    smp$relatedness_mean <- r$relatedness$post_relatedness_mean
    smp$relatedness_lower <- r$relatedness$post_relatedness_lower
    smp$relatedness_upper <- r$relatedness$post_relatedness_upper
  }
  w <- split(st$weight, st$sample)
  smp$true_eff_strains <- vapply(w, function(v) 1 / sum(v^2), numeric(1))
  smp$true_min_weight <- vapply(w, min, numeric(1))
  if (ok(r$evenness)) smp$evenness_mean <- r$evenness$post_evenness_mean
  if (ok(r$eps_pos)) smp$eps_pos_mean <- r$eps_pos$post_eps_pos_mean
  if (ok(r$eps_neg)) smp$eps_neg_mean <- r$eps_neg$post_eps_neg_mean
  # Truth of where a sample's lineages arose: the share of its strains whose
  # clone line arose at its own site, and the same for its strains of a
  # clone line another sample holds.
  shared_root <- st$root %in% as.integer(names(by_root)[lengths(by_root) >= 2L])
  own <- match(st$root_site, ex$site_values) == ex$sites[st$sample]
  smp$true_local_all <- as.numeric(tapply(own, factor(st$sample, seq_len(n)), mean, na.rm = TRUE))
  smp$true_local_shared <- as.numeric(tapply(ifelse(shared_root, own, NA), factor(st$sample, seq_len(n)), mean, na.rm = TRUE))
  smp$true_shared_strains <- as.numeric(tapply(shared_root, factor(st$sample, seq_len(n)), sum))
  if (ok(r$groups_by_sample)) {
    gs <- r$groups_by_sample
    smp <- cbind(smp, gs$per_sample[-1])
    # The true site of the sample's shared clone lines, when one site holds them all.
    true_site <- vapply(seq_len(n), function(i) {
      v <- unique(match(st$root_site[st$sample == i & shared_root], ex$site_values))
      v <- v[!is.na(v)]
      if (length(v) == 1L) v else NA_integer_
    }, integer(1))
    smp$true_shared_site <- true_site
    has_sites <- is.matrix(gs$origin_all) && ncol(gs$origin_all) >= max(ex$sites)
    if (has_sites) {
      own_k <- cbind(seq_len(n), ex$sites)
      smp$origin_local_all <- gs$origin_all[own_k]
      smp$origin_local_linked <- ifelse(gs$origin_linked_weight > 0, gs$origin_linked[own_k], NA_real_)
      smp$origin_at_true_site <- ifelse(!is.na(true_site) & gs$origin_linked_weight > 0,
                                        gs$origin_linked[cbind(seq_len(n), ifelse(is.na(true_site), 1L, true_site))], NA_real_)
      smp$origin_top_site <- ifelse(gs$origin_linked_weight > 0, max.col(gs$origin_linked, ties.method = "first"), NA_integer_)
    } else {
      smp$origin_local_all <- NA_real_
      smp$origin_local_linked <- NA_real_
      smp$origin_at_true_site <- NA_real_
      smp$origin_top_site <- NA_integer_
    }
  }
  push("samples", smp, key)

  # ---- Kin rates with their intervals ----
  if (ok(r$kin_rate_sites)) {
    kr <- r$kin_rate_sites
    s1 <- pmin(ex$sites[tr$i], ex$sites[tr$j]); s2 <- pmax(ex$sites[tr$i], ex$sites[tr$j])
    a1 <- pmin(as.integer(as.character(kr$site_1)), as.integer(as.character(kr$site_2)))
    a2 <- pmax(as.integer(as.character(kr$site_1)), as.integer(as.character(kr$site_2)))
    m <- match(paste(a1, a2), names(tapply(tr$i, paste(s1, s2), length)))
    share <- function(v) as.numeric(tapply(v, paste(s1, s2), mean))[m]
    dist <- as.matrix(stats::dist(ex$site_coordinates))
    push("kinrate", data.frame(
      by = "sites", bin = paste(a1, a2), same_site = a1 == a2, distance = dist[cbind(a1, a2)], pairs = kr$pairs,
      lower = kr$post_kin_rate_lower, med = kr$post_kin_rate_med, upper = kr$post_kin_rate_upper, mean = kr$post_kin_rate_mean,
      true_d20_30 = share(tr$descent_20 >= 0.3), true_d3_30 = share(tr$descent_3 >= 0.3), true_kin1 = share(kin1),
      dcifer_bh = if (is.null(dp)) NA_real_ else share(dp$called_bh),
      dcifer_r25 = if (is.null(dp)) NA_real_ else share(ifelse(is.na(dp$called_bh_r25), FALSE, dp$called_bh_r25))
    ), key)
  }
  if (ok(r$kin_rate_distance)) {
    kr <- r$kin_rate_distance
    band <- cut(tr$reported_distance, c(0, 2, 5, 10, 20, 40, Inf), right = FALSE)
    share <- function(v) as.numeric(tapply(v, band, mean))[match(as.character(kr$distance), levels(band))]
    push("kinrate", data.frame(
      by = "distance", bin = as.character(kr$distance), same_site = NA, distance = NA_real_, pairs = kr$pairs,
      lower = kr$post_kin_rate_lower, med = kr$post_kin_rate_med, upper = kr$post_kin_rate_upper, mean = kr$post_kin_rate_mean,
      true_d20_30 = share(tr$descent_20 >= 0.3), true_d3_30 = share(tr$descent_3 >= 0.3), true_kin1 = share(kin1),
      dcifer_bh = if (is.null(dp)) NA_real_ else share(dp$called_bh),
      dcifer_r25 = if (is.null(dp)) NA_real_ else share(ifelse(is.na(dp$called_bh_r25), FALSE, dp$called_bh_r25))
    ), key)
  }
  cat(sprintf("%s: %d posterior clones, %d posterior groups; refit against arm: max |post_related diff| %s\n",
              basename(f), nrow(r$shared$clones), nrow(r$shared$groups), format(r$repro$max_abs_related, digits = 3)))
}

rbind_fill <- function(dfs) {
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) {
    for (mm in setdiff(cols, names(d))) d[[mm]] <- NA
    d[, cols, drop = FALSE]
  }))
}
out <- lapply(acc, rbind_fill)
out$clone_cut <- clone_cut
dest <- file.path(rich_dir, "tables_stage2.rds")
saveRDS(out, dest)
cat("Wrote", dest, "\n")
