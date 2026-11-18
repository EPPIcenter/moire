# Shared descent (summarize_shared_clones(), ADR-0017 step 6) against
# Dcifer's pairwise relatedness on the same samples, to read: Dcifer is
# another model's estimate, not the truth (ADR-0015), but it shares none
# of this model's structure, so where the two agree the answer does not
# rest on clones and related groups.
#
#   Rscript data-raw/real_data/descent_vs_dcifer.R <pairs.rds> <dcifer.rds> <out_dir>
#
# <pairs.rds> is descent_plots.R's (the fits' pairs, with and without
# descent shares); <dcifer.rds> is data-raw/between_host_relatedness/
# dcifer.R's. Prints each kind of pair's Dcifer estimate, and each band of
# Dcifer's estimates' shared descent, and draws the two against each other.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(ggplot2))
pairs <- readRDS(a[1])
dc <- readRDS(a[2])
out_dir <- a[3]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
ids <- rownames(dc$rhat)
at <- function(m, p) {
  i <- match(p$sample_1, ids)
  j <- match(p$sample_2, ids)
  ifelse(i > j, m[cbind(i, j)], m[cbind(j, i)])
}
q_all <- dc$pval
q_all[lower.tri(q_all)] <- stats::p.adjust(dc$pval[lower.tri(dc$pval)], "BH")
report <- function(p, label) {
  r <- at(dc$rhat, p)
  q <- at(q_all, p)
  kind <- ifelse(p$post_co_carriage > 0.5, "share a clone",
          ifelse(p$post_related > 0.5, "related, no shared clone",
          ifelse(p$post_co_family > 0.5, "distant relatives", "none of these")))
  kind <- factor(kind, c("share a clone", "related, no shared clone", "distant relatives", "none of these"))
  cat(sprintf("\n== %s: %d pairs; Dcifer significant (BH q < 0.05): %d\n", label, nrow(p), sum(q < 0.05)))
  cat("Dcifer's estimate by this model's kind of pair\n")
  print(data.frame(
    kind = levels(kind), pairs = as.vector(table(kind)),
    shared_descent = round(as.vector(tapply(p$post_shared_descent, kind, mean)), 2),
    dcifer_median = round(as.vector(tapply(r, kind, stats::median)), 2),
    dcifer_q25 = round(as.vector(tapply(r, kind, stats::quantile, 0.25)), 2),
    dcifer_q75 = round(as.vector(tapply(r, kind, stats::quantile, 0.75)), 2),
    dcifer_significant = round(as.vector(tapply(q < 0.05, kind, mean)), 3)
  ), row.names = FALSE)
  band <- cut(r, c(-Inf, 0.25, 0.5, 0.9, Inf), labels = c("under 0.25", "0.25 to 0.5", "0.5 to 0.9", "0.9 or more"),
              right = FALSE)
  sig <- q < 0.05
  cat("This model's reading of Dcifer's significant pairs, by Dcifer's estimate\n")
  print(data.frame(
    dcifer = levels(band), pairs = as.vector(table(band[sig])),
    shared_descent = round(as.vector(tapply(p$post_shared_descent[sig], band[sig], mean)), 2),
    related = round(as.vector(tapply(p$post_related[sig] > 0.5, band[sig], mean)), 2),
    in_one_group = round(as.vector(tapply(p$post_co_family[sig] > 0.5, band[sig], mean)), 2),
    share_a_clone = round(as.vector(tapply(p$post_co_carriage[sig] > 0.5, band[sig], mean)), 2)
  ), row.names = FALSE)
  flagged <- sig | p$post_shared_descent >= 0.1
  cat(sprintf("Among the %d pairs either flags (Dcifer significant, or shared descent 0.1 or more): correlation %.2f; both %d, Dcifer alone %d, this model alone %d\n",
              sum(flagged), stats::cor(r[flagged], p$post_shared_descent[flagged]),
              sum(sig & p$post_shared_descent >= 0.1), sum(sig & p$post_shared_descent < 0.1),
              sum(!sig & p$post_shared_descent >= 0.1)))
  data.frame(shared = p$post_shared_descent, dcifer = r, flagged = flagged)
}
with <- report(pairs$with, "with descent shares")
invisible(report(pairs$without, "without descent shares"))

ink <- "#0b0b0b"
ink2 <- "#52514e"
blue <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
d <- with[with$flagged, ]
p <- ggplot(d, aes(shared, dcifer)) +
  geom_bin2d(binwidth = c(0.04, 0.04)) +
  geom_abline(slope = 1, intercept = 0, colour = "#0b0b0b", linewidth = 0.4) +
  scale_fill_gradientn(colours = blue, trans = "log10", name = "Pairs") +
  coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(title = "Shared descent against Dcifer's estimate, pair by pair",
       subtitle = sprintf("%s: the %d pairs either flags (Dcifer significant, or shared descent 0.1 or more)",
                          if (dc$region == "all") "Namibia" else dc$region, nrow(d)),
       x = "Shared descent (this model, posterior mean)", y = "Dcifer's relatedness estimate",
       caption = paste("The line is where the two are equal. Dcifer takes COI and allele frequencies from",
                       if (identical(dc$estimates, "dcifer")) "its own estimators." else "a one-population fit.")) +
  theme_minimal(base_size = 11) +
  theme(text = element_text(colour = ink), axis.text = element_text(colour = ink2),
        panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e4e3df", linewidth = 0.3),
        plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(colour = ink2),
        plot.caption = element_text(colour = ink2, hjust = 0), legend.position = "right",
        plot.background = element_rect(fill = "#fcfcfb", colour = NA))
ggsave(file.path(out_dir, "4_dcifer.png"), p, width = 7.5, height = 6.5, dpi = 150)
