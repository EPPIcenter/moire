#!/usr/bin/env Rscript
# Tables for the Paper 1 figures of what the joint model reports beyond a
# pair's shared descent (make_paper1_rich_figures.R), from the production
# bundles and the truth extras.
#
# Usage:
#   Rscript data-raw/transmission_sim/paper1_rich_tables.R <bundle_dir> <rich_dir>
#
# <bundle_dir> holds paper1_<scheme>_s<seed>_l<loci>.rds (paper1_aggregate.R);
# <rich_dir> holds truth_extras/ (paper1_truth_extras.R) and takes
# tables_stage1.rds:
#   pairs     every pair with shared descent in the last 20 steps, and each
#             procedure's estimate for it
#   null      each procedure's estimates over the pairs with none
#   calib     pairs and truly related pairs by bin of post_related
#   sitepairs each pair of sites: true and estimated share of related pairs
#   samples   each sample: true COI and lineage counts, estimated COI and
#             effective COI
#   sites     each pair of sites: distance and true frequency divergence
#   params    each MOIRE arm's population-level posterior means

suppressPackageStartupMessages(source("data-raw/transmission_sim/harness_summary.R"))
args <- commandArgs(trailingOnly = TRUE)
bundle_dir <- if (length(args) >= 1L) args[1L] else "data-raw/transmission_sim/pilot_out/paper1_v2_interim/bundles"
rich_dir <- if (length(args) >= 2L) args[2L] else "data-raw/transmission_sim/pilot_out/paper1_v2_rich"

files <- sort(list.files(bundle_dir, "^paper1_(facility|reactive)_s[0-9]+_l[0-9]+\\.rds$", full.names = TRUE))
moire_arms <- c("paper_cnt", "paper_bin", "fmodel_cnt", "fmodel_bin", "none_cnt", "none")
calib_breaks <- c(0, 0.02, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.98, 1)

kind_class <- function(tr) {
  out <- ifelse(tr$descent_20 == 0, "unrelated", "distant")
  out[tr$kind == "clone"] <- "clone"
  out[tr$kind == "parent and offspring"] <- "parent-offspring"
  out[tr$kind %in% c("full siblings", "meiotic siblings")] <- "siblings"
  out[tr$kind == "half siblings"] <- "half siblings"
  out[tr$kind == "other"] <- "other 1-step"
  out
}

# Half the squared difference between two sites' frequencies over the
# pooled table's heterozygosity, summed over loci: under the site field
# its expectation is variance * (1 - (1 - nugget) exp(-distance / length)).
divergence <- function(freq, pooled, loci) {
  k <- length(freq)
  het <- sum(vapply(loci, function(l) sum(pooled[[l]] * (1 - pooled[[l]])), numeric(1)))
  out <- matrix(0, k, k)
  for (a in seq_len(k)) for (b in seq_len(k)) {
    out[a, b] <- sum(vapply(loci, function(l) sum((freq[[a]][[l]] - freq[[b]][[l]])^2), numeric(1))) / (2 * het)
  }
  # Each site's own spread about the pooled table: F at distance 0.
  own <- vapply(seq_len(k), function(a) {
    sum(vapply(loci, function(l) sum((freq[[a]][[l]] - pooled[[l]])^2), numeric(1))) / het
  }, numeric(1))
  list(pair = out, own = own)
}

acc <- list(pairs = list(), null = list(), calib = list(), sitepairs = list(),
            samples = list(), sites = list(), params = list())
push <- function(name, df, key) {
  df <- cbind(key[rep(1L, nrow(df)), , drop = FALSE], df, row.names = NULL)
  acc[[name]][[length(acc[[name]]) + 1L]] <<- df
}

for (f in files) {
  m <- regmatches(basename(f), regexec("^paper1_(facility|reactive)_s([0-9]+)_l([0-9]+)\\.rds$", basename(f)))[[1]]
  key <- data.frame(scheme = m[2], seed = as.integer(m[3]), loci = as.integer(m[4]), stringsAsFactors = FALSE)
  b <- readRDS(f)
  ex <- readRDS(file.path(rich_dir, "truth_extras", sprintf("extras_%s_s%02d.rds", key$scheme, key$seed)))
  tr <- b$truth
  site <- harness_site_vec(b$sampled)$site
  stopifnot(nrow(ex$strain_table) == sum(b$true_coi), identical(as.integer(table(ex$strain_table$sample)), as.integer(b$true_coi)))
  same_site <- site[tr$i] == site[tr$j]
  cls <- kind_class(tr)
  arms <- intersect(moire_arms, names(b$arms))
  dp <- b$arms$dcifer_pooled$pairs; ds <- b$arms$dcifer_persite$pairs
  stopifnot(all(dp$i == tr$i), all(dp$j == tr$j), all(ds$i == tr$i), all(ds$j == tr$j))

  # Pairs.
  est <- data.frame(
    i = tr$i, j = tr$j, class = cls, kind = tr$kind, same_site = same_site,
    distance = tr$distance, coi_max = pmax(tr$coi_1, tr$coi_2),
    descent_1 = tr$descent_1, descent_3 = tr$descent_3, descent_20 = tr$descent_20,
    dcifer_pooled = dp$est_descent, dcifer_pooled_called = dp$called_bh,
    dcifer_pooled_called_r25 = dp$called_bh_r25,
    dcifer_persite = ifelse(ds$evaluated, ds$est_descent, NA_real_),
    dcifer_persite_called = ds$evaluated & ds$called_bh,
    stringsAsFactors = FALSE
  )
  for (a in arms) {
    stopifnot(all(b$arms[[a]]$pairs$i == tr$i), all(b$arms[[a]]$pairs$j == tr$j))
    est[[paste0(a, "_descent")]] <- b$arms[[a]]$pairs$post_descent
    est[[paste0(a, "_related")]] <- b$arms[[a]]$pairs$post_related
  }
  push("pairs", est[cls != "unrelated", ], key)

  # Estimates over the pairs with no shared descent in 20 steps.
  un <- est[cls == "unrelated", ]
  est_cols <- c(paste0(arms, "_descent"), "dcifer_pooled", "dcifer_persite")
  push("null", do.call(rbind, lapply(est_cols, function(cn) {
    v <- un[[cn]]; v <- v[!is.na(v)]
    data.frame(procedure = sub("_descent$", "", cn), n = length(v), mean = mean(v),
               q05 = stats::quantile(v, 0.05), q25 = stats::quantile(v, 0.25),
               q50 = stats::quantile(v, 0.5), q75 = stats::quantile(v, 0.75),
               q90 = stats::quantile(v, 0.9), q95 = stats::quantile(v, 0.95), q99 = stats::quantile(v, 0.99),
               q999 = stats::quantile(v, 0.999), max = max(v),
               over_10 = mean(v >= 0.10), over_25 = mean(v >= 0.25), over_50 = mean(v >= 0.50),
               stringsAsFactors = FALSE)
  })), key)

  # Calibration of post_related.
  for (a in arms) {
    p <- est[[paste0(a, "_related")]]
    bin <- cut(p, calib_breaks, include.lowest = TRUE)
    push("calib", data.frame(
      arm = a, bin = levels(bin), n = as.integer(table(bin)),
      mean_p = as.numeric(tapply(p, bin, mean)),
      kin1 = as.integer(tapply(tr$kind != "unrelated", bin, sum)),
      d3_30 = as.integer(tapply(tr$descent_3 >= 0.3, bin, sum)),
      d20_30 = as.integer(tapply(tr$descent_20 >= 0.3, bin, sum)),
      d20_any = as.integer(tapply(tr$descent_20 > 0, bin, sum)),
      stringsAsFactors = FALSE
    ), key)
  }

  # Share of related pairs between each pair of sites.
  s1 <- pmin(site[tr$i], site[tr$j]); s2 <- pmax(site[tr$i], site[tr$j])
  sp <- paste(s1, s2)
  agg <- function(v) as.numeric(tapply(v, sp, mean, na.rm = TRUE))
  sp_df <- data.frame(
    site_pair = names(tapply(tr$i, sp, length)), pairs = as.integer(tapply(tr$i, sp, length)),
    same_site = as.logical(tapply(same_site, sp, all)),
    true_kin1 = agg(tr$kind != "unrelated"), true_d3_30 = agg(tr$descent_3 >= 0.3),
    true_d20_30 = agg(tr$descent_20 >= 0.3), true_d20_any = agg(tr$descent_20 > 0),
    true_mean_d20 = agg(tr$descent_20),
    dcifer_pooled_bh = agg(dp$called_bh), dcifer_pooled_r25 = agg(dp$called_bh_r25),
    dcifer_pooled_mean = agg(dp$est_descent),
    dcifer_persite_bh = agg(ifelse(ds$evaluated, ds$called_bh, NA)),
    stringsAsFactors = FALSE
  )
  for (a in arms) {
    sp_df[[paste0(a, "_related")]] <- agg(est[[paste0(a, "_related")]])
    sp_df[[paste0(a, "_descent")]] <- agg(est[[paste0(a, "_descent")]])
  }
  push("sitepairs", sp_df, key)

  # Samples: truth over the cell's observed loci.
  obs <- b$meta$observed_loci
  sids <- as.character(b$sample_ids)
  smp <- data.frame(
    sample_id = sids, site = site, true_coi = as.integer(b$true_coi),
    true_distinct_alleles = rowMeans(ex$distinct_alleles[, obs, drop = FALSE]),
    dcifer_coi = as.numeric(b$arms$dcifer_pooled$coi[sids]),
    stringsAsFactors = FALSE
  )
  for (dn in names(ex$lineages)) smp[[paste0("true_ecoi_", dn)]] <- rowMeans(ex$lineages[[dn]][, obs, drop = FALSE])
  for (a in arms) {
    co <- b$arms[[a]]$coi; ec <- b$arms[[a]]$effective_coi
    ic <- match(sids, co$sample_id); ie <- match(sids, ec$sample_id)
    smp[[paste0(a, "_coi_mean")]] <- co$post_coi_mean[ic]
    smp[[paste0(a, "_coi_med")]] <- co$post_coi_med[ic]
    smp[[paste0(a, "_coi_lower")]] <- co$post_coi_lower[ic]
    smp[[paste0(a, "_coi_upper")]] <- co$post_coi_upper[ic]
    smp[[paste0(a, "_ecoi_mean")]] <- ec$post_effective_coi_mean[ie]
    smp[[paste0(a, "_ecoi_lower")]] <- ec$post_effective_coi_lower[ie]
    smp[[paste0(a, "_ecoi_upper")]] <- ec$post_effective_coi_upper[ie]
  }
  push("samples", smp, key)

  # Sites: true divergence between each pair, two definitions of a site's table.
  bg <- divergence(ex$site_freq_background, ex$pooled_freq, obs)
  sg <- divergence(ex$site_freq_standing, ex$pooled_freq, obs)
  k <- nrow(ex$site_coordinates)
  dist <- as.matrix(stats::dist(ex$site_coordinates))
  ij <- which(upper.tri(dist, diag = TRUE), arr.ind = TRUE)
  n_site <- tabulate(ex$sites, k)
  push("sites", data.frame(
    site_1 = ij[, 1], site_2 = ij[, 2], distance = dist[ij],
    n_1 = n_site[ij[, 1]], n_2 = n_site[ij[, 2]],
    strains_1 = ex$site_strains[ij[, 1]], strains_2 = ex$site_strains[ij[, 2]],
    div_background = ifelse(ij[, 1] == ij[, 2], bg$own[ij[, 1]], bg$pair[ij]),
    div_standing = ifelse(ij[, 1] == ij[, 2], sg$own[ij[, 1]], sg$pair[ij]),
    stringsAsFactors = FALSE
  ), key)

  # Population-level posterior means, and the truth each has.
  for (a in arms) {
    pd <- b$arms[[a]]$diagnostics$param_diag
    push("params", data.frame(
      arm = a, parameter = pd$parameter, population = pd$population,
      post_mean = pd$post_mean, post_med = pd$post_med, rhat = pd$rhat, ess = pd$ess,
      true_mean_coi = mean(b$true_coi), minutes = b$arms[[a]]$minutes,
      stringsAsFactors = FALSE
    ), key)
  }
  cat(sprintf("%s: %d arms, %d related pairs\n", basename(f), length(arms), sum(cls != "unrelated")))
}

rbind_fill <- function(dfs) {
  cols <- unique(unlist(lapply(dfs, names)))
  do.call(rbind, lapply(dfs, function(d) {
    for (mm in setdiff(cols, names(d))) d[[mm]] <- NA
    d[, cols, drop = FALSE]
  }))
}
out <- lapply(acc, rbind_fill)
out$calib_breaks <- calib_breaks
dest <- file.path(rich_dir, "tables_stage1.rds")
saveRDS(out, dest)
cat("Wrote", dest, "\n")
