#!/usr/bin/env Rscript
# Paper 1 figures that need the posterior the arm files do not keep: stage 2
# of make_paper1_rich_figures.R, from the refitted cells (paper1_rich.R,
# tabulated by paper1_rich_tables_fits.R).
#
# Usage:
#   Rscript data-raw/transmission_sim/make_paper1_rich_figures_fits.R [rich_dir] [fig_dir] [scheme] [loci]
#
# Reads <rich_dir>/tables_stage2.rds and draws one cell (default: facility
# sampling at the largest panel refitted), with <suffix> _l<loci>:
#   rich4_sets<suffix>          the posterior of a pair by route, and sets of
#                               samples against the true clone lines and kin
#   rich5_shared_clone<suffix>  a shared clone's founders against its
#                               clone line's alleles, monoclonal carrier or not
#   rich6_site_frequencies<suffix>  each site's frequencies against the truth
#   rich7_samples<suffix>       relatedness within a sample, the origin of a
#                               sample's related groups, kin rate intervals

source("data-raw/transmission_sim/paper1_fig_common.R")
args <- commandArgs(trailingOnly = TRUE)
rich_dir <- if (length(args) >= 1L) args[1L] else "data-raw/transmission_sim/pilot_out/paper1_v2_rich"
fig_dir <- if (length(args) >= 2L) args[2L] else "manuscript/figures"
tab <- readRDS(file.path(rich_dir, "tables_stage2.rds"))
scheme <- if (length(args) >= 3L) args[3L] else "facility"
avail <- sort(unique(tab$repro$loci[tab$repro$scheme == scheme]))
loci <- if (length(args) >= 4L) as.integer(args[4L]) else max(avail)
suffix <- sprintf("_%s_l%03d", scheme, loci)
cell <- function(d) d[d$scheme == scheme & d$loci == loci, , drop = FALSE]
fields <- length(unique(cell(tab$repro)$seed))
cell_caption <- sprintf("%s sampling, %d loci, %d fields of 300 samples, refitted with the production data, seed and build.",
                        tools::toTitleCase(scheme), loci, fields)
caption_theme <- theme(plot.caption = element_text(size = 7.5, color = "#4A4A4A", hjust = 0))
se <- function(v) if (length(v) > 1L) stats::sd(v) / sqrt(length(v)) else 0
moire_blue <- ARM_COLORS[["paper_cnt"]]; dcifer_red <- ARM_COLORS[["dcifer_pooled"]]

# ==============================================================================
# rich4: routes and sets
# ==============================================================================
build_rich4 <- function() {
  km <- cell(tab$kindmass)
  classes <- c("clone", "siblings", "parent-offspring", "half siblings", "distant", "unrelated")
  class_lab <- c(clone = "Clone", siblings = "Siblings", `parent-offspring` = "Parent and\noffspring",
                 `half siblings` = "Half\nsiblings", distant = "2 to 20\nsteps back", unrelated = "No shared\ndescent")
  km <- km[km$class %in% classes, ]
  tot <- stats::aggregate(km[c("m_clone", "m_kin", "m_group", "m_none", "d_clone", "d_kin", "d_low", "d_none", "n")],
                          list(class = km$class), sum)
  routes <- c("One clone", "Related, not one clone", "Linked below 0.3", "Not linked")
  long <- rbind(
    data.frame(procedure = "MOIRE: posterior probability", class = tot$class, route = rep(routes, each = nrow(tot)),
               share = c(tot$m_clone, tot$m_kin, tot$m_group, tot$m_none) / tot$n),
    data.frame(procedure = sprintf("Dcifer (pooled): share of pairs"), class = tot$class, route = rep(routes, each = nrow(tot)),
               share = c(tot$d_clone, tot$d_kin, tot$d_low, tot$d_none) / tot$n)
  )
  long$class <- factor(long$class, classes); long$route <- factor(long$route, rev(routes))
  long$procedure <- factor(long$procedure, unique(long$procedure))
  n_lab <- stats::setNames(sprintf("%s\nn = %s", class_lab[classes], format(tot$n[match(classes, tot$class)], big.mark = ",", trim = TRUE)), classes)
  route_cols <- c("One clone" = "#0B3C5D", "Related, not one clone" = "#2A9D8F", "Linked below 0.3" = "#B7D3DF", "Not linked" = "#E8EAED")
  pA <- ggplot(long, aes(class, share, fill = route)) +
    geom_col(width = 0.72, color = "white", linewidth = 0.5) +
    facet_wrap(~procedure, nrow = 1) +
    scale_fill_manual(values = route_cols, name = NULL, breaks = routes) +
    scale_x_discrete(labels = n_lab) +
    scale_y_continuous(labels = label_percent(), expand = expansion(mult = c(0, 0.02))) +
    labs(title = "How a pair is related, by its true kind",
         subtitle = sprintf(paste0("MOIRE: the pair's posterior split into carrying one shared clone, shared descent of 0.3 or more otherwise,\n",
                                   "one related group with shared descent below 0.3, and none.\n",
                                   "Dcifer: significant pairs (null 0) with an estimate of %.1f or more, of 0.3 to %.1f and under 0.3, and the pairs not significant"),
                            tab$clone_cut, tab$clone_cut),
         x = "True kind of the pair", y = "Share") +
    theme_genetics() + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.5))

  # B. True sets and their best match among the reported sets.
  proc_lab <- c(moire = "MOIRE posterior sets", moire_pairs = "MOIRE pairs joined at 0.5",
                dcifer = "Dcifer joined, estimate 0.9 or more", dcifer_bh = "Dcifer joined, null 0",
                dcifer_c50 = "Dcifer joined, estimate 0.5 or more", dcifer_r25 = "Dcifer joined, null 0.25")
  proc_col <- c(moire = moire_blue, moire_pairs = "#56B4E9", dcifer = "#7B3294", dcifer_bh = dcifer_red,
                dcifer_c50 = "#E69F00", dcifer_r25 = "#A04000")
  stt <- cell(tab$sets_true)
  stt$size_bin <- cut(stt$size, c(1, 2, 4, Inf), labels = c("2", "3 or 4", "5 or more"))
  level_lab <- c(clone = "Samples of one clone line", kin = "Samples joined by 1-step kin")
  per_field <- stats::aggregate(cbind(jaccard, exact) ~ level + procedure + size_bin + seed, stt, mean)
  sm <- do.call(data.frame, stats::aggregate(jaccard ~ level + procedure + size_bin, per_field, function(v) c(mean = mean(v), se = se(v))))
  cnt <- stats::aggregate(jaccard ~ level + size_bin, stt[stt$procedure == "moire", ], length)
  sm$level_lab <- factor(level_lab[sm$level], level_lab)
  cnt$level_lab <- factor(level_lab[cnt$level], level_lab)
  sm$procedure <- factor(sm$procedure, names(proc_lab))
  dodge <- position_dodge(width = 0.55)
  pB <- ggplot(sm, aes(size_bin, jaccard.mean, color = procedure, group = procedure)) +
    geom_linerange(aes(ymin = jaccard.mean - jaccard.se, ymax = pmin(1, jaccard.mean + jaccard.se)), position = dodge, linewidth = 0.45) +
    geom_point(aes(shape = procedure), position = dodge, size = 2.2) +
    geom_text(data = cnt, aes(size_bin, -0.08, label = sprintf("n = %d", jaccard)), inherit.aes = FALSE, size = 2.5, color = "#555555") +
    facet_wrap(~level_lab, nrow = 1) +
    scale_color_manual(values = proc_col, labels = proc_lab, name = NULL, drop = TRUE) +
    scale_shape_manual(values = c(moire = 16, moire_pairs = 1, dcifer = 15, dcifer_bh = 15, dcifer_c50 = 17, dcifer_r25 = 18),
                       labels = proc_lab, name = NULL, drop = TRUE) +
    scale_y_continuous(limits = c(-0.12, 1), breaks = seq(0, 1, 0.25)) +
    labs(title = "True sets recovered",
         subtitle = "Each true set's overlap (Jaccard) with the reported set nearest it; mean and standard error over fields",
         x = "Samples in the true set", y = "Overlap with nearest reported set") +
    theme_genetics() + theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2, byrow = TRUE))

  # C. Reported sets: how many, how large, and how many are one true set's samples.
  sr <- cell(tab$sets_rep)
  rs <- do.call(rbind, lapply(split(sr, list(sr$level, sr$procedure), drop = TRUE), function(d) {
    pf <- stats::aggregate(cbind(pure, size) ~ seed, d, mean)
    data.frame(level = d$level[1], procedure = d$procedure[1], sets = nrow(d) / fields,
               pure = mean(pf$pure), pure_se = se(pf$pure), largest = mean(tapply(d$size, d$seed, max)))
  }))
  rs$level_lab <- factor(level_lab[rs$level], level_lab)
  rs$procedure <- factor(rs$procedure, rev(names(proc_lab)))
  pC <- ggplot(rs, aes(pure, procedure, color = procedure)) +
    geom_linerange(aes(xmin = pmax(0, pure - pure_se), xmax = pmin(1, pure + pure_se)), linewidth = 0.45) +
    geom_point(size = 2.4) +
    geom_text(aes(x = 1.04, label = sprintf("%.0f set%s a field, largest %.0f", sets, ifelse(round(sets) == 1, "", "s"), largest)), hjust = 0, size = 2.5, color = "#333333") +
    facet_wrap(~level_lab, ncol = 1, scales = "free_y") +
    scale_color_manual(values = proc_col, guide = "none") +
    scale_y_discrete(labels = sub(", ", ",\n", proc_lab)) +
    scale_x_continuous(limits = c(0, 1.75), breaks = seq(0, 1, 0.25), labels = label_percent()) +
    labs(title = "Reported sets that are one true set's samples",
         subtitle = "Share of reported sets all of whose samples lie in one true set; mean and standard error over fields",
         x = "Share of reported sets", y = NULL) +
    theme_genetics() + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(color = "#EBEBEB", linewidth = 0.3),
                             axis.text.y = element_text(size = 7.5, lineheight = 0.9))

  fig <- (pA / pB / pC) + plot_layout(heights = c(1, 0.9, 1.35)) +
    plot_annotation(tag_levels = "A", caption = cell_caption, theme = caption_theme)
  save_fig(fig, fig_dir, paste0("rich4_sets", suffix), 9.4, 12.6)
}

# ==============================================================================
# rich5: the shared clone inside a polyclonal sample
# ==============================================================================
build_rich5 <- function() {
  fo <- cell(tab$founders)
  fo <- fo[fo$matched, ]
  fo$carrier_kind <- factor(ifelse(fo$mono_carriers > 0, "A monoclonal carrier", "Polyclonal carriers only"),
                            c("A monoclonal carrier", "Polyclonal carriers only"))
  long <- rbind(
    data.frame(fo[c("seed", "carrier_kind", "carriers", "max_weight")], method = "MOIRE founders", acc = fo$accuracy),
    data.frame(fo[c("seed", "carrier_kind", "carriers", "max_weight")], method = "Allele most carriers call", acc = fo$consensus)
  )
  long$method <- factor(long$method, unique(long$method))
  mcol <- c("MOIRE founders" = moire_blue, "Allele most carriers call" = "#8E8E8E")
  cnt <- stats::aggregate(acc ~ carrier_kind, long[long$method == "MOIRE founders", ], length)
  mean_df <- stats::aggregate(acc ~ carrier_kind + method, long, mean)
  dodge <- position_dodge(width = 0.7)
  pA <- ggplot(long, aes(carrier_kind, acc, color = method)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.18, jitter.height = 0, dodge.width = 0.7, seed = 1), size = 0.9, alpha = 0.45) +
    geom_point(data = mean_df, aes(group = method), position = dodge, shape = 95, size = 9, color = "#1A1A1A") +
    geom_text(data = mean_df, aes(label = sprintf("%.1f%%", 100 * acc), group = method, y = 1.035), position = dodge, size = 2.6, color = "#333333") +
    geom_text(data = cnt, aes(carrier_kind, 0.42, label = sprintf("%d posterior clones", acc)), inherit.aes = FALSE, size = 2.6, color = "#555555") +
    scale_color_manual(values = mcol, name = NULL) +
    scale_y_continuous(limits = c(0.4, 1.05), breaks = seq(0.4, 1, 0.1), labels = label_percent()) +
    labs(title = "A shared clone's alleles, locus by locus",
         subtitle = "Share of loci at which a posterior clone's founder is its\nclone line's true allele. One point a posterior clone; bar and label: mean",
         x = NULL, y = "Loci correct") +
    theme_genetics() + theme(legend.position = "bottom") + guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1)))

  # B. For polyclonal carriers only: accuracy against the clone's largest
  # share of any carrier.
  po <- long[long$carrier_kind == "Polyclonal carriers only" & !is.na(long$max_weight), ]
  po$w_bin <- cut(po$max_weight, c(0, 0.25, 0.5, 0.75, 1), include.lowest = TRUE,
                  labels = c("under 25%", "25 to 50%", "50 to 75%", "over 75%"))
  pw <- do.call(data.frame, stats::aggregate(acc ~ w_bin + method, po, function(v) c(mean = mean(v), se = se(v), n = length(v))))
  pB <- ggplot(pw, aes(w_bin, acc.mean, color = method, group = method)) +
    geom_linerange(aes(ymin = acc.mean - acc.se, ymax = pmin(1, acc.mean + acc.se)), linewidth = 0.45) +
    geom_line(linewidth = 0.7) + geom_point(size = 2) +
    geom_text(data = pw[pw$method == "MOIRE founders", ], aes(y = 0.42, label = sprintf("n = %d", acc.n)), size = 2.5, color = "#555555") +
    scale_color_manual(values = mcol, guide = "none") +
    scale_y_continuous(limits = c(0.4, 1.02), breaks = seq(0.4, 1, 0.1), labels = label_percent()) +
    labs(title = "When every carrier is polyclonal",
         subtitle = "By the clone's largest true share of any\ncarrier's parasites; mean and standard error",
         x = "Largest share of a carrier", y = "Loci correct") +
    theme_genetics() + theme(axis.text.x = element_text(size = 7.5))

  # C. Calibration of a founder's posterior probability.
  fc <- cell(tab$founder_calib)
  fc <- stats::aggregate(cbind(n, correct, sum_p) ~ bin + mono, fc, sum)
  fc$mean_p <- fc$sum_p / fc$n; fc$obs <- fc$correct / fc$n
  fc <- cbind(fc, wilson(fc$correct, fc$n))
  fc$carrier_kind <- factor(ifelse(fc$mono, "A monoclonal carrier", "Polyclonal carriers only"),
                            c("A monoclonal carrier", "Polyclonal carriers only"))
  fc <- fc[fc$n >= 10, ]
  pC <- ggplot(fc, aes(mean_p, obs, color = carrier_kind)) +
    geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.45) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.8) +
    scale_color_manual(values = c("A monoclonal carrier" = "#9ECAE1", "Polyclonal carriers only" = "#08519C"), name = NULL) +
    scale_x_continuous(limits = c(0.3, 1), breaks = seq(0.4, 1, 0.2)) + scale_y_continuous(limits = c(0.3, 1), breaks = seq(0.4, 1, 0.2)) +
    coord_equal() +
    labs(title = "Calibration of a founder",
         subtitle = "Loci binned by the founder's posterior\nprobability; 95% interval",
         x = "Posterior probability of the founder", y = "Share correct") +
    theme_genetics() + theme(legend.position = "bottom", legend.direction = "vertical")

  fig <- (pA | pB | pC) + plot_layout(widths = c(1.35, 1, 1)) +
    plot_annotation(tag_levels = "A", caption = paste(cell_caption, "Posterior clones all of whose carriers hold one true clone line."), theme = caption_theme)
  save_fig(fig, fig_dir, paste0("rich5_shared_clone", suffix), 10.4, 4.9)
}

# ==============================================================================
# rich6: each site's allele frequencies
# ==============================================================================
build_rich6 <- function() {
  sf <- cell(tab$sitefreq)
  sf <- sf[sf$strains >= 100 & sf$samples >= 2, ]
  procs <- c(moire = "rmse_moire", dcifer_site = "rmse_dcifer_site", dcifer_pooled = "rmse_dcifer_pooled")
  plab <- c(moire = "MOIRE (site field, counts): the site's table", dcifer_site = "Dcifer (per-site): calcAfreq on the site's samples",
            dcifer_pooled = "Dcifer (pooled): one table for every site")
  pcol <- c(moire = moire_blue, dcifer_site = ARM_COLORS[["dcifer_persite"]], dcifer_pooled = dcifer_red)
  long <- do.call(rbind, lapply(names(procs), function(p) data.frame(sf[c("seed", "site", "samples")], procedure = p, rmse = sf[[procs[[p]]]])))
  long <- long[!is.na(long$rmse), ]
  long$procedure <- factor(long$procedure, names(procs))
  long$n_bin <- cut(long$samples, c(0, 10, 20, 30, 45, 70, Inf), labels = c("2 to 10", "11 to 20", "21 to 30", "31 to 45", "46 to 70", "over 70"))
  bm <- do.call(data.frame, stats::aggregate(rmse ~ n_bin + procedure, long, function(v) c(mean = mean(v), se = se(v), n = length(v))))
  pA <- ggplot(long, aes(samples, rmse, color = procedure)) +
    geom_point(size = 0.9, alpha = 0.4) +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, linewidth = 0.9, span = 1) +
    scale_color_manual(values = pcol, labels = plab, name = NULL) +
    scale_x_log10(breaks = c(2, 5, 10, 20, 50, 100)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Error of a site's allele frequencies, by its sample count",
         subtitle = "Root mean squared error over every allele of every locus, against the strains\nstanding at the site. One point a site; line: local mean",
         x = "Samples from the site", y = "Root mean squared error") +
    theme_genetics() + theme(legend.position = "bottom", legend.direction = "vertical")

  # B. One small and one large site of the first field.
  al <- cell(tab$sitefreq_alleles)
  al <- al[al$strains >= 100, ]
  if (nrow(al)) {
    sizes <- unique(al[c("population", "samples")])
    sizes <- sizes[order(sizes$samples), ]
    pick <- c(sizes$population[which(sizes$samples >= 5)[1]], sizes$population[nrow(sizes)])
    ex <- al[al$population %in% pick, ]
    ex$site_lab <- factor(sprintf("Site of %d samples", ex$samples), sprintf("Site of %d samples", sizes$samples[match(pick, sizes$population)]))
    exl <- rbind(
      data.frame(ex[c("site_lab", "truth")], procedure = "moire", est = ex$post_allele_freqs_mean,
                 lo = ex$post_allele_freqs_lower, hi = ex$post_allele_freqs_upper),
      data.frame(ex[c("site_lab", "truth")], procedure = "dcifer_site", est = ex$dcifer_site, lo = NA, hi = NA)
    )
    exl <- exl[!is.na(exl$est), ]
    exl$procedure <- factor(exl$procedure, c("moire", "dcifer_site"))
    short <- c(moire = "MOIRE (site field, counts)", dcifer_site = "Dcifer (per-site)")
    pB <- ggplot(exl, aes(truth, est, color = procedure)) +
      geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
      geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.25, alpha = 0.35, na.rm = TRUE) +
      geom_point(size = 0.8, alpha = 0.6) +
      facet_grid(procedure ~ site_lab, labeller = labeller(procedure = short)) +
      scale_color_manual(values = pcol, guide = "none") +
      scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      coord_equal() +
      labs(title = "Two sites of one field", subtitle = "One point an allele; line: MOIRE's 95% interval",
           x = "True frequency at the site", y = "Estimated frequency") +
      theme_genetics()
  } else {
    pB <- patchwork::plot_spacer()
  }
  fig <- (pA | pB) + plot_layout(widths = c(1.25, 1)) +
    plot_annotation(tag_levels = "A", caption = paste(cell_caption, "Sites with 100 or more standing strains."), theme = caption_theme)
  save_fig(fig, fig_dir, paste0("rich6_site_frequencies", suffix), 10.4, 5.6)
}

# ==============================================================================
# rich7: within a sample, origins, and kin rate intervals
# ==============================================================================
build_rich7 <- function() {
  s <- cell(tab$samples)
  # A. Relatedness within a sample against the pedigree's.
  x <- s[s$true_coi >= 2 & !is.na(s$relatedness_mean), ]
  x$t_bin <- cut(x$true_relatedness, c(-Inf, 0.02, 0.1, 0.25, 0.5, 0.75, Inf),
                 labels = c("under\n0.02", "0.02 to\n0.1", "0.1 to\n0.25", "0.25 to\n0.5", "0.5 to\n0.75", "over\n0.75"))
  xb <- do.call(data.frame, stats::aggregate(cbind(relatedness_mean, true_relatedness) ~ t_bin, x, function(v) c(mean = mean(v), se = se(v), n = length(v))))
  pA <- ggplot(x, aes(t_bin, relatedness_mean)) +
    geom_jitter(width = 0.2, height = 0, size = 0.7, alpha = 0.3, color = moire_blue) +
    geom_point(data = xb, aes(y = true_relatedness.mean), shape = 4, size = 2.6, stroke = 1, color = ARM_COLORS[["truth"]]) +
    geom_point(data = xb, aes(y = relatedness_mean.mean), shape = 95, size = 10, color = "#08306B") +
    geom_text(data = xb, aes(y = 1.03, label = sprintf("n = %d", relatedness_mean.n)), size = 2.4, color = "#555555") +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, 0.25)) +
    labs(title = "Relatedness within a sample",
         subtitle = sprintf("Polyclonal samples. Point: a sample's posterior mean. Bar: their mean.\nCross: mean true relatedness (r = %.2f over samples)",
                            stats::cor(x$relatedness_mean, x$true_relatedness)),
         x = "True relatedness (lineages lost to shared descent, per strain after the first)", y = "Posterior mean relatedness") +
    theme_genetics() + theme(axis.text.x = element_text(size = 7.5))

  # B. Where a sample's related groups arose.
  o <- s[!is.na(s$origin_local_linked) & s$post_any_linked >= 0.5 & !is.na(s$true_local_shared), ]
  o$truth <- factor(ifelse(o$true_local_shared >= 0.5, "Clone line arose\nat the sample's site", "Clone line arose\nat another site"),
                    c("Clone line arose\nat the sample's site", "Clone line arose\nat another site"))
  ob <- do.call(data.frame, stats::aggregate(origin_local_linked ~ truth, o, function(v) c(mean = mean(v), se = se(v), n = length(v))))
  pB <- ggplot(o, aes(truth, origin_local_linked)) +
    geom_jitter(width = 0.22, height = 0, size = 0.7, alpha = 0.3, color = moire_blue) +
    geom_point(data = ob, aes(y = origin_local_linked.mean), shape = 95, size = 10, color = "#08306B") +
    geom_text(data = ob, aes(y = 1.06, label = sprintf("mean %.2f, n = %d", origin_local_linked.mean, origin_local_linked.n)), size = 2.5, color = "#333333") +
    scale_y_continuous(limits = c(0, 1.08), breaks = seq(0, 1, 0.25)) +
    labs(title = "Origin of a sample's related groups",
         subtitle = "Samples that share a clone line with another sample.\nPosterior probability that the group's origin is the sample's own site",
         x = "Where the shared clone line truly arose", y = "Posterior probability origin is own site") +
    theme_genetics()

  # C. Kin rate by distance, with its interval, against the true share.
  kr <- cell(tab$kinrate)
  kd <- kr[kr$by == "distance", ]
  lev <- c("[0,2)", "[2,5)", "[5,10)", "[10,20)", "[20,40)", "[40,Inf)")
  kd$bin <- factor(kd$bin, lev, labels = c("0 to 2", "2 to 5", "5 to 10", "10 to 20", "20 to 40", "over 40"))
  kd <- kd[!is.na(kd$bin), ]
  cover <- mean(kd$true_d20_30 >= kd$lower - 1e-12 & kd$true_d20_30 <= kd$upper + 1e-12)
  ks <- kr[kr$by == "sites", ]
  cover_sites <- mean(ks$true_d20_30 >= ks$lower - 1e-12 & ks$true_d20_30 <= ks$upper + 1e-12)
  dodge <- position_dodge(width = 0.75)
  tr <- scales::transform_pseudo_log(sigma = 0.0005, base = 10)
  pC <- ggplot(kd, aes(bin, mean, group = seed)) +
    geom_linerange(aes(ymin = lower, ymax = upper), position = dodge, color = moire_blue, linewidth = 0.5) +
    geom_point(position = dodge, color = moire_blue, size = 1.1) +
    geom_point(aes(y = true_d20_30), position = dodge, shape = 4, size = 1.5, stroke = 0.7, color = ARM_COLORS[["truth"]]) +
    scale_y_continuous(transform = tr, breaks = c(0, 0.001, 0.003, 0.01, 0.03, 0.1), labels = function(v) sprintf("%g%%", 100 * v)) +
    labs(title = "Kin rate by distance, with its interval",
         subtitle = sprintf(paste0("One line a field: posterior mean and 95%% interval. Cross: the share of the field's pairs with true shared descent of 0.3 or more.\n",
                                   "The interval holds that share in %.0f%% of field-by-band cells, and in %.0f%% of pairs of sites"),
                            100 * cover, 100 * cover_sites),
         x = "Distance between the two samples as reported (km)", y = "Share of pairs related") +
    theme_genetics()

  fig <- ((pA | pB) + plot_layout(widths = c(1.4, 1))) / pC + plot_layout(heights = c(1, 0.9)) +
    plot_annotation(tag_levels = "A", caption = cell_caption, theme = caption_theme)
  save_fig(fig, fig_dir, paste0("rich7_samples", suffix), 9.6, 8.4)
}

for (b in list(build_rich4, build_rich5, build_rich6, build_rich7)) {
  tryCatch(b(), error = function(e) message("FAILED: ", conditionMessage(e)))
}
