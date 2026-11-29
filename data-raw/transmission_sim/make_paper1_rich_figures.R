#!/usr/bin/env Rscript
# Paper 1 figures of what the joint model reports and a pairwise plug-in
# method does not, with the truth of the transmission simulator beside it.
#
# Usage:
#   Rscript data-raw/transmission_sim/make_paper1_rich_figures.R [rich_dir] [fig_dir]
#
# Stage 1 reads <rich_dir>/tables_stage1.rds (paper1_rich_tables.R: the
# production bundles and the truth extras):
#   rich1_pairwise_scale   a pair's estimate against its true shared descent,
#                          by kind of relative, and the calibration of the
#                          posterior probability that a pair is related
#   rich2_within_sample    effective COI against the true lineage count
#   rich3_between_sites    the site field's frequency divergence by distance,
#                          and the share of related pairs between sites
# Stage 2 (make_paper1_rich_figures_fits.R) reads the refitted cells.
#
# Terms follow GLOSSARY.md: relatedness is within a sample, the pairwise
# quantity is shared descent, and Dcifer's pairwise number is Dcifer's
# estimate.

source("data-raw/transmission_sim/paper1_fig_common.R")
args <- commandArgs(trailingOnly = TRUE)
rich_dir <- if (length(args) >= 1L) args[1L] else "data-raw/transmission_sim/pilot_out/paper1_v2_rich"
fig_dir <- if (length(args) >= 2L) args[2L] else "manuscript/figures"
tab <- readRDS(file.path(rich_dir, "tables_stage1.rds"))

head_arm <- "paper_cnt"
cell_of <- function(d) ifelse(d$scheme == "facility", sprintf("L = %d", d$loci), sprintf("Reactive (L = %d)", d$loci))
n_fields <- function(d) length(unique(d$seed))

# ==============================================================================
# rich1: a pair's estimate against the truth
# ==============================================================================
build_rich1 <- function(scheme = "facility", loci = 100L) {
  p <- tab$pairs[tab$pairs$scheme == scheme & tab$pairs$loci == loci, ]
  nl <- tab$null[tab$null$scheme == scheme & tab$null$loci == loci, ]
  procs <- c(paper_cnt = "paper_cnt_descent", dcifer_pooled = "dcifer_pooled")
  classes <- c("clone", "siblings", "parent-offspring", "half siblings", "distant", "unrelated")
  class_lab <- c(clone = "Clone", siblings = "Siblings", `parent-offspring` = "Parent and\noffspring",
                 `half siblings` = "Half\nsiblings", distant = "2 to 20\nsteps back", unrelated = "No shared\ndescent")

  # A. Estimate by kind of relative: median, quartiles, 5th and 95th.
  box <- do.call(rbind, lapply(names(procs), function(pr) {
    rel <- do.call(rbind, lapply(setdiff(classes, "unrelated"), function(cl) {
      v <- p[[procs[[pr]]]][p$class == cl]
      q <- stats::quantile(v, c(0.05, 0.25, 0.5, 0.75, 0.95))
      data.frame(procedure = pr, class = cl, n = length(v), q05 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q95 = q[5])
    }))
    # Pairs with no shared descent were summarised by field: average the
    # fields' quantiles.
    u <- nl[nl$procedure == pr, ]
    rbind(rel, data.frame(procedure = pr, class = "unrelated", n = sum(u$n), q05 = mean(u$q05), q25 = mean(u$q25),
                          q50 = mean(u$q50), q75 = mean(u$q75), q95 = mean(u$q95)))
  }))
  truth <- do.call(rbind, lapply(classes, function(cl) {
    v <- if (cl == "unrelated") 0 else p$descent_20[p$class == cl]
    data.frame(class = cl, truth = mean(v), n = if (cl == "unrelated") sum(nl$n[nl$procedure == "paper_cnt"]) else length(v))
  }))
  box$class <- factor(box$class, classes); truth$class <- factor(truth$class, classes)
  box$procedure <- factor(box$procedure, names(procs))
  xlab <- stats::setNames(sprintf("%s\nn = %s", class_lab[classes], format(truth$n, big.mark = ",", trim = TRUE)), classes)
  dodge <- position_dodge(width = 0.62)
  pA <- ggplot(box, aes(x = class, color = procedure, fill = procedure)) +
    geom_segment(data = truth, aes(x = as.integer(class) - 0.42, xend = as.integer(class) + 0.42, y = truth, yend = truth),
                 inherit.aes = FALSE, color = ARM_COLORS[["truth"]], linewidth = 0.7, linetype = "22") +
    geom_linerange(aes(ymin = q05, ymax = q95), position = dodge, linewidth = 0.5) +
    geom_crossbar(aes(y = q50, ymin = q25, ymax = q75), position = dodge, width = 0.5, linewidth = 0.4,
                  alpha = 0.25, middle.linewidth = 1.1) +
    scale_color_manual(values = ARM_COLORS[names(procs)], labels = ARM_LABELS[names(procs)], name = NULL) +
    scale_fill_manual(values = ARM_COLORS[names(procs)], labels = ARM_LABELS[names(procs)], name = NULL) +
    scale_x_discrete(labels = xlab) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0.01, 0.02))) +
    labs(title = "Estimate by the pair's true kind",
         subtitle = "Box: quartiles and median. Line: 5th to 95th percentile. Dashed: mean true shared descent over 20 steps",
         x = NULL, y = "Estimated shared descent") +
    theme_genetics() + theme(legend.position = "bottom")

  # B. Mean estimate by true shared descent.
  breaks <- c(0, 0.05, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1)
  p$bin <- cut(p$descent_20, breaks, include.lowest = TRUE)
  procs_b <- c(procs, dcifer_persite = "dcifer_persite")
  curve <- do.call(rbind, lapply(names(procs_b), function(pr) {
    v <- p[[procs_b[[pr]]]]; ok <- !is.na(v)
    out <- data.frame(procedure = pr,
                      truth = as.numeric(tapply(p$descent_20[ok], p$bin[ok], mean)),
                      est = as.numeric(tapply(v[ok], p$bin[ok], mean)),
                      lo = as.numeric(tapply(v[ok], p$bin[ok], stats::quantile, 0.25)),
                      hi = as.numeric(tapply(v[ok], p$bin[ok], stats::quantile, 0.75)),
                      n = as.integer(table(p$bin[ok])))
    u <- nl[nl$procedure == pr, ]
    rbind(data.frame(procedure = pr, truth = 0, est = stats::weighted.mean(u$mean, u$n),
                     lo = mean(u$q25), hi = mean(u$q75), n = sum(u$n)), out)
  }))
  curve <- curve[curve$n >= 20, ]
  curve$procedure <- factor(curve$procedure, names(procs_b))
  pB <- ggplot(curve, aes(truth, est, color = procedure, fill = procedure)) +
    geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.13, color = NA) +
    geom_line(linewidth = 0.8) +
    geom_point(aes(shape = procedure), size = 1.9, stroke = 0.4, color = "white") +
    scale_color_manual(values = ARM_COLORS[names(procs_b)], labels = ARM_LABELS[names(procs_b)], name = NULL) +
    scale_fill_manual(values = ARM_COLORS[names(procs_b)], labels = ARM_LABELS[names(procs_b)], name = NULL) +
    scale_shape_manual(values = ARM_SHAPES[names(procs_b)], labels = ARM_LABELS[names(procs_b)], name = NULL) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    coord_equal() +
    labs(title = "Estimate against true shared descent",
         subtitle = "Mean and quartiles by bin of the truth.\nPer-site Dcifer: pairs within a site only",
         x = "True shared descent (20 steps)", y = "Estimated shared descent") +
    theme_genetics() + theme(legend.position = "bottom")

  # C. Calibration of the posterior probability that a pair is related.
  cal <- tab$calib[tab$calib$arm == head_arm & tab$calib$scheme == scheme, ]
  cal <- stats::aggregate(cbind(n, d20_30, sum_p = mean_p * n) ~ bin + loci, cal, sum)
  cal$mean_p <- cal$sum_p / cal$n; cal$obs <- cal$d20_30 / cal$n
  cal <- cbind(cal, wilson(cal$d20_30, cal$n))
  cal$loci <- factor(cal$loci, names(LOCI_COLORS))
  pC <- ggplot(cal, aes(mean_p, obs, color = loci)) +
    geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_linerange(aes(ymin = lo, ymax = hi), linewidth = 0.4, alpha = 0.8) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.5) +
    scale_color_manual(values = LOCI_COLORS, name = "Loci") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    coord_equal() +
    labs(title = "Calibration of the posterior probability",
         subtitle = sprintf("%s. Pairs binned by their posterior\nprobability of shared descent of 0.3 or more; 95%% interval", ARM_LABELS[[head_arm]]),
         x = "Posterior probability related", y = "Share with true shared descent of 0.3 or more") +
    theme_genetics() + theme(legend.position = "bottom")

  fig <- (pA / (pB | pC)) + plot_layout(heights = c(0.85, 1)) + plot_annotation(
    tag_levels = "A",
    caption = sprintf("%s sampling, %d loci, %d fields of 300 samples. Calibration: every facility panel.",
                      tools::toTitleCase(scheme), loci, n_fields(p)),
    theme = theme(plot.caption = element_text(size = 7.5, color = "#4A4A4A", hjust = 0))
  )
  save_fig(fig, fig_dir, "rich1_pairwise_scale", 9.2, 8.6)
}

# ==============================================================================
# rich2: effective COI against the lineages truly in the sample
# ==============================================================================
build_rich2 <- function(scheme = "facility", loci = 100L) {
  s <- tab$samples[tab$samples$scheme == scheme, ]
  x <- s[s$loci == loci & s$true_coi >= 2, ]
  x$coi_grp <- factor(ifelse(x$true_coi >= 5, "5+", as.character(x$true_coi)), c("2", "3", "4", "5+"))
  coi_cols <- c("2" = "#9ECAE1", "3" = "#4292C6", "4" = "#08519C", "5+" = "#08306B")
  lim <- c(1, max(6, ceiling(max(x$true_ecoi_depth_20))))

  # A. Effective COI against the two truths that bracket it.
  long <- rbind(
    data.frame(truth = x$true_ecoi_depth_20, est = x$paper_cnt_ecoi_mean, coi_grp = x$coi_grp,
               target = "Distinct lineages per locus\n(descent traced 20 steps back)"),
    data.frame(truth = x$true_distinct_alleles, est = x$paper_cnt_ecoi_mean, coi_grp = x$coi_grp,
               target = "Distinct alleles per locus\n(identity by state)")
  )
  long$target <- factor(long$target, unique(long$target))
  stat <- do.call(rbind, lapply(split(long, long$target), function(d) {
    data.frame(target = d$target[1], lab = sprintf("r = %.2f\nmean error %+.2f", stats::cor(d$truth, d$est), mean(d$est - d$truth)))
  }))
  pA <- ggplot(long, aes(truth, est)) +
    geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_point(aes(color = coi_grp), size = 0.8, alpha = 0.55) +
    geom_text(data = stat, aes(x = lim[1] + 0.1, y = lim[2] - 0.1, label = lab), hjust = 0, vjust = 1, size = 2.8, color = "#333333") +
    facet_wrap(~target, nrow = 1) +
    scale_color_manual(values = coi_cols, name = "True COI") +
    scale_x_continuous(limits = lim, breaks = 1:10) + scale_y_continuous(limits = lim, breaks = 1:10) +
    coord_equal() +
    labs(title = "Effective COI of polyclonal samples",
         subtitle = sprintf("%s, posterior mean; one point a sample", ARM_LABELS[[head_arm]]),
         x = "Truth", y = "Effective COI") +
    theme_genetics() + guides(color = guide_legend(override.aes = list(size = 2.2, alpha = 1)))

  # B. Within one COI: does effective COI follow the lineages? Dcifer's COI
  # is one integer for the stratum.
  strata <- c("2", "3", "4")
  xs <- x[x$coi_grp %in% strata, ]
  xs$deficit <- xs$true_coi - xs$true_ecoi_depth_20
  xs$deficit_bin <- cut(xs$deficit, c(-Inf, 0.05, 0.25, 0.5, 1, Inf),
                        labels = c("under\n0.05", "0.05 to\n0.25", "0.25 to\n0.5", "0.5 to\n1", "over\n1"))
  procs <- c(paper_cnt = "paper_cnt_ecoi_mean", dcifer_pooled = "dcifer_coi")
  within <- do.call(rbind, lapply(names(procs), function(pr) {
    a <- stats::aggregate(xs[[procs[[pr]]]], list(coi = xs$coi_grp, bin = xs$deficit_bin), function(v) c(mean(v), stats::sd(v) / sqrt(length(v)), length(v)))
    data.frame(procedure = pr, coi = a$coi, bin = a$bin, est = a$x[, 1], se = a$x[, 2], n = a$x[, 3])
  }))
  tr <- stats::aggregate(xs$true_ecoi_depth_20, list(coi = xs$coi_grp, bin = xs$deficit_bin), mean)
  tr <- data.frame(procedure = "truth", coi = tr$coi, bin = tr$bin, est = tr$x, se = 0, n = NA)
  within <- rbind(within[within$n >= 5, ], tr[paste(tr$coi, tr$bin) %in% paste(within$coi, within$bin)[within$n >= 5], ])
  within$procedure <- factor(within$procedure, c("truth", names(procs)))
  within$coi_lab <- factor(sprintf("True COI %s", within$coi), sprintf("True COI %s", strata))
  est_lab <- c(truth = "True lineages per locus", paper_cnt = "MOIRE effective COI", dcifer_pooled = "Dcifer COI (getCOI)")
  pB <- ggplot(within, aes(bin, est, color = procedure, group = procedure)) +
    geom_linerange(aes(ymin = est - se, ymax = est + se), linewidth = 0.4) +
    geom_line(aes(linetype = procedure), linewidth = 0.7) +
    geom_point(aes(shape = procedure), size = 1.9) +
    facet_wrap(~coi_lab, nrow = 1, scales = "free_y") +
    scale_color_manual(values = c(truth = ARM_COLORS[["truth"]], ARM_COLORS[names(procs)]), labels = est_lab, name = NULL) +
    scale_linetype_manual(values = c(truth = "22", paper_cnt = "solid", dcifer_pooled = "solid"), labels = est_lab, name = NULL) +
    scale_shape_manual(values = c(truth = 4, paper_cnt = 16, dcifer_pooled = 15), labels = est_lab, name = NULL) +
    labs(title = "Within one COI, effective COI follows how related the strains are",
         subtitle = "Samples grouped by the lineages their strains lose to shared descent (COI less true lineages per locus); mean and standard error",
         x = "Lineages lost to shared descent among the sample's strains", y = "Mean over samples") +
    theme_genetics() + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.5))

  # C. Error against each truth as loci are added.
  sp <- s[s$true_coi >= 2, ]
  err <- do.call(rbind, lapply(split(sp, list(sp$loci, sp$seed)), function(d) {
    data.frame(loci = d$loci[1], seed = d$seed[1],
               target = c("Distinct lineages (20 steps)", "Distinct alleles"),
               bias = c(mean(d$paper_cnt_ecoi_mean - d$true_ecoi_depth_20), mean(d$paper_cnt_ecoi_mean - d$true_distinct_alleles)),
               cover = c(mean(d$true_ecoi_depth_20 >= d$paper_cnt_ecoi_lower & d$true_ecoi_depth_20 <= d$paper_cnt_ecoi_upper),
                         mean(d$true_distinct_alleles >= d$paper_cnt_ecoi_lower & d$true_distinct_alleles <= d$paper_cnt_ecoi_upper)))
  }))
  es <- stats::aggregate(cbind(bias, cover) ~ loci + target, err, mean)
  es$se <- stats::aggregate(bias ~ loci + target, err, function(v) stats::sd(v) / sqrt(length(v)))$bias
  tcol <- c("Distinct lineages (20 steps)" = "#08519C", "Distinct alleles" = "#8C6BB1")
  pC <- ggplot(es, aes(factor(loci), bias, color = target, group = target)) +
    geom_hline(yintercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_linerange(aes(ymin = bias - se, ymax = bias + se), linewidth = 0.4) +
    geom_line(linewidth = 0.7) + geom_point(size = 1.9) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * cover), vjust = ifelse(bias > 0, -1.1, 1.9)), size = 2.5, color = "#333333") +
    scale_color_manual(values = tcol, name = "Against") +
    scale_y_continuous(limits = c(-0.6, 0.6)) +
    labs(title = "Mean error by panel size",
         subtitle = "Polyclonal samples; mean and standard\nerror over fields. Label: share of 95%\nintervals holding that truth",
         x = "Loci", y = "Effective COI less truth") +
    theme_genetics() + theme(legend.position = "bottom", legend.direction = "vertical")

  fig <- ((pA + plot_layout(guides = "keep")) | pC) + plot_layout(widths = c(2.1, 1))
  fig <- (fig / pB) + plot_layout(heights = c(1.1, 0.9)) + plot_annotation(
    tag_levels = "A",
    caption = sprintf("%s sampling, %d fields of 300 samples; A and C at %d loci.",
                      tools::toTitleCase(scheme), n_fields(s), loci),
    theme = theme(plot.caption = element_text(size = 7.5, color = "#4A4A4A", hjust = 0))
  )
  save_fig(fig, fig_dir, "rich2_within_sample", 9.6, 8.2)
}

# ==============================================================================
# rich3: between sites
# ==============================================================================
build_rich3 <- function(loci = 100L) {
  scheme_lab <- c(facility = "Facility sampling (9 sites)", reactive = "Reactive sampling (16 villages)")
  st <- tab$sites[tab$sites$loci == loci & tab$sites$site_1 != tab$sites$site_2, ]
  # A site's table from n strains adds about 1 / (2n) to its divergence from
  # another, so keep the sites with 100 or more.
  st <- st[st$strains_1 >= 100 & st$strains_2 >= 100, ]
  pm <- tab$params[tab$params$loci == loci & tab$params$arm == head_arm, ]
  field_par <- function(nm) { v <- pm[pm$parameter == nm, ]; stats::setNames(v$post_mean, paste(v$scheme, v$seed)) }
  variance <- field_par("site_field_variance"); len <- field_par("site_field_length"); nug <- field_par("site_field_nugget")
  dgrid <- seq(0.5, 60, length.out = 120)
  curves <- do.call(rbind, lapply(names(variance), function(k) {
    data.frame(key = k, scheme = sub(" .*", "", k), distance = dgrid,
               div = variance[[k]] * (1 - (1 - nug[[k]]) * exp(-dgrid / len[[k]])))
  }))
  mean_curve <- stats::aggregate(div ~ scheme + distance, curves, mean)
  st$band <- cut(st$distance, c(0, 5, 10, 15, 20, 25, 30, 40, 50, 80))
  band <- stats::aggregate(cbind(distance, div_standing, div_background) ~ band + scheme, st, mean)
  lab <- function(d) { d$scheme_lab <- factor(scheme_lab[d$scheme], scheme_lab); d }
  pA <- ggplot(lab(st), aes(distance, div_standing)) +
    geom_point(color = "#9AA0A6", size = 0.7, alpha = 0.45) +
    geom_line(data = lab(curves), aes(y = div, group = key), color = ARM_COLORS[[head_arm]], alpha = 0.22, linewidth = 0.35) +
    geom_line(data = lab(mean_curve), aes(y = div), color = ARM_COLORS[[head_arm]], linewidth = 1) +
    geom_point(data = lab(band), shape = 4, size = 2.2, stroke = 0.9, color = ARM_COLORS[["truth"]]) +
    facet_wrap(~scheme_lab, nrow = 1) +
    scale_x_continuous(limits = c(0, 60), breaks = seq(0, 60, 10)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    labs(title = "Allele-frequency divergence between sites, by distance",
         subtitle = paste0("Grey: each pair of sites, from the strains standing at each (sites of 100 strains or more). Crosses: their mean by distance band.\n",
                           "Blue: the site field's variance (1 - (1 - nugget) exp(-distance / length)) at each fit's posterior means, and the mean over fits"),
         x = "Distance between sites (km)", y = "Frequency divergence (as F)") +
    theme_genetics()

  # B. Share of related pairs between each pair of sites.
  sp <- tab$sitepairs[tab$sitepairs$loci == loci & !tab$sitepairs$same_site & tab$sitepairs$pairs >= 100, ]
  procs <- c(paper_cnt = "paper_cnt_related", dcifer_pooled = "dcifer_pooled_bh", dcifer_r25 = "dcifer_pooled_r25")
  proc_lab <- c(paper_cnt = "MOIRE (site field, counts)\nposterior kin rate",
                dcifer_pooled = "Dcifer (pooled)\nshare significant, null 0",
                dcifer_r25 = "Dcifer (pooled)\nshare significant, null 0.25")
  proc_col <- c(paper_cnt = ARM_COLORS[["paper_cnt"]], dcifer_pooled = ARM_COLORS[["dcifer_pooled"]], dcifer_r25 = "#A04000")
  conn <- do.call(rbind, lapply(names(procs), function(pr) {
    data.frame(procedure = pr, scheme = sp$scheme, truth = sp$true_d20_30, est = sp[[procs[[pr]]]], pairs = sp$pairs)
  }))
  conn$procedure <- factor(conn$procedure, names(procs))
  cs <- do.call(rbind, lapply(split(conn, conn$procedure), function(d) {
    data.frame(procedure = d$procedure[1],
               lab = sprintf("r = %.2f\ntotal %.2f x truth", stats::cor(d$truth, d$est), sum(d$est * d$pairs) / sum(d$truth * d$pairs)))
  }))
  tr <- scales::transform_pseudo_log(sigma = 0.002, base = 10)
  brk <- c(0, 0.003, 0.01, 0.03, 0.1, 0.3)
  pB <- ggplot(conn, aes(truth, est)) +
    geom_abline(slope = 1, intercept = 0, color = ARM_COLORS[["truth"]], linetype = "22", linewidth = 0.5) +
    geom_point(aes(color = procedure), size = 0.9, alpha = 0.45) +
    geom_text(data = cs, aes(x = 0.42, y = 0, label = lab), hjust = 1, vjust = 0, size = 2.7, color = "#333333") +
    facet_wrap(~procedure, nrow = 1, labeller = as_labeller(proc_lab)) +
    scale_color_manual(values = proc_col, guide = "none") +
    scale_x_continuous(transform = tr, breaks = brk, labels = function(v) sprintf("%g%%", 100 * v), limits = c(0, 0.45)) +
    scale_y_continuous(transform = tr, breaks = brk, labels = function(v) sprintf("%g%%", 100 * v), limits = c(0, 0.45)) +
    coord_equal() +
    labs(title = "Share of related pairs between two sites",
         subtitle = sprintf("One point a pair of sites with 100 or more sample pairs, %d fields a scheme, both schemes. Axes compressed above 0.2%%", n_fields(sp)),
         x = "True share with shared descent of 0.3 or more", y = "Estimated share") +
    theme_genetics()

  fig <- (pA / pB) + plot_layout(heights = c(1, 1.05)) + plot_annotation(
    tag_levels = "A",
    caption = sprintf("%d loci. Divergence between two sites: half the squared difference of their frequencies over the pooled table's heterozygosity, summed over loci.", loci),
    theme = theme(plot.caption = element_text(size = 7.5, color = "#4A4A4A", hjust = 0))
  )
  save_fig(fig, fig_dir, "rich3_between_sites", 9.2, 8.2)
}

build_rich1()
build_rich2()
build_rich3()
