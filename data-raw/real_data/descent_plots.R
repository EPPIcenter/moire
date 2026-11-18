# Figures that descent shares (ADR-0017, step 6) make possible, from a
# known_sites_fit.R fit with them and one of the same data without, to
# read (real data are interpreted, not gated):
#
#   1 spectrum   how many pairs sit at each shared descent, with descent
#                shares and without: without them a pair of one related
#                group is at its group's value (0.48 for unrelated parents,
#                more with the group's parent likeness) or shares a clone
#   2 distance   the share of pairs that share a clone, are related without
#                one (shared descent 0.3 or more), and are distant relatives
#                (one related group, under 0.3), by distance
#   3 cluster    the shared descent of every pair in the largest cluster of
#                linked samples
#
#   Rscript data-raw/real_data/descent_plots.R <lib> <descent fit.rds> <fit without.rds> <out_dir>
#
# The pairs are summarize_shared_clones()'s `pairs` table alone (the figures
# read no other, and its posterior clones and groups take as long again),
# a quarter of a second a recorded step at 2,585 samples; they are kept in
# <out_dir>/pairs.rds and read from there if it exists.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages({
  library(moire, lib.loc = a[1])
  library(ggplot2)
})
# A compute node has no X11 for png()'s default device.
if (capabilities("cairo")) options(bitmapType = "cairo")
out_dir <- a[4]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
on <- readRDS(a[2])
cache <- file.path(out_dir, "pairs.rds")
if (file.exists(cache)) {
  pairs <- readRDS(cache)
} else {
  pairs <- list(with = moire:::shared_clone_pairs(on$fit),
                without = moire:::shared_clone_pairs(readRDS(a[3])$fit))
  saveRDS(pairs, cache)
}

ink <- "#0b0b0b"
ink2 <- "#52514e"
grid_col <- "#e4e3df"
blue <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
tier_cols <- c("Share a clone" = "#2a78d6", "Related, no shared clone" = "#eb6834",
               "Distant relatives" = "#1baf7a")
theme_set(theme_minimal(base_size = 11) + theme(
  text = element_text(colour = ink), axis.text = element_text(colour = ink2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
  plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(colour = ink2),
  plot.caption = element_text(colour = ink2, hjust = 0), legend.position = "top",
  strip.text = element_text(face = "bold", hjust = 0, colour = ink),
  plot.background = element_rect(fill = "#fcfcfb", colour = NA)
))
save <- function(p, name, w = 8, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
}
region <- if (on$region == "all") "Namibia" else on$region

# 1. The spectrum of shared descent among pairs with any (0.02 or more).
spectrum <- do.call(rbind, lapply(names(pairs), function(arm) {
  x <- pairs[[arm]]$post_shared_descent
  data.frame(arm = if (arm == "with") "With descent shares" else "Without",
             shared = x[x >= 0.02])
}))
spectrum$arm <- factor(spectrum$arm, c("Without", "With descent shares"))
counts <- table(spectrum$arm)
p <- ggplot(spectrum, aes(shared)) +
  geom_histogram(breaks = seq(0, 1, by = 0.04), fill = blue[4], colour = "#fcfcfb", linewidth = 0.4) +
  facet_wrap(~arm, ncol = 1) +
  scale_x_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1), expand = c(0.01, 0)) +
  labs(title = "Where pairs sit between unrelated and one clone, without and with descent shares",
       subtitle = sprintf("%s: pairs by their posterior mean shared descent (0.02 or more; %d without, %d with)",
                          region, counts[["Without"]], counts[["With descent shares"]]),
       x = "Shared descent (1: share a clone; about 0.5 or more: two members of one related group)",
       y = "Pairs of samples",
       caption = paste("Two members of one group share 0.48 if its parents are unrelated, and more the more alike they are. Without",
                       "descent shares a lower value is a pair in one group at only some steps; with them it can also be a pair",
                       "held at a partial share.", sep = "\n"))
save(p, "1_spectrum", 9.5, 6)

# 2. Three kinds of pair by distance: the posterior probability of each.
first <- as.data.frame(moire::namibia_data)
if (on$region != "all") first <- first[first$Region == on$region, ]
ids <- on$fit$args$data$sample_ids
first <- first[match(ids, first$sample_id), ]
fac <- utils::read.csv("data-raw/spatial_namibia/facilities.csv", stringsAsFactors = FALSE)
xy <- as.matrix(fac[match(first$HealthFacility, fac$HealthFacility), c("east_km", "north_km")])
w <- pairs$with
i <- match(w$sample_1, ids)
j <- match(w$sample_2, ids)
d <- sqrt(rowSums((xy[i, , drop = FALSE] - xy[j, , drop = FALSE])^2))
same <- first$HealthFacility[i] == first$HealthFacility[j]
far <- max(d)
breaks <- c(-1, 0.5, 25, 50, 100, if (far > 100) c(200, if (far > 200) Inf))
labels <- c("same facility", "under 25", "25 to 50", "50 to 100",
            if (far > 100) c("100 to 200", if (far > 200) "over 200"))
bin <- cut(ifelse(same, 0, pmax(d, 0.6)), breaks, labels = labels)
tiers <- data.frame(
  "Share a clone" = w$post_co_carriage,
  "Related, no shared clone" = pmax(w$post_related - w$post_co_carriage, 0),
  "Distant relatives" = pmax(w$post_co_family - w$post_related, 0),
  check.names = FALSE
)
by_bin <- do.call(rbind, lapply(names(tiers), function(tier) {
  data.frame(bin = levels(bin), tier = tier,
             share = as.numeric(tapply(tiers[[tier]], bin, mean)),
             pairs = as.numeric(table(bin)))
}))
by_bin <- by_bin[by_bin$pairs >= 50, ]
by_bin$bin <- factor(by_bin$bin, labels)
by_bin$tier <- factor(by_bin$tier, names(tier_cols))
ends <- by_bin[by_bin$bin == levels(droplevels(by_bin$bin))[nlevels(droplevels(by_bin$bin))], ]
p <- ggplot(by_bin, aes(bin, share, colour = tier, group = tier)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.6) +
  ggrepel::geom_text_repel(data = ends, aes(label = tier), colour = ink2, hjust = 0, nudge_x = 0.15,
                           direction = "y", size = 3, segment.colour = NA, seed = 1) +
  scale_y_log10(labels = scales::label_percent(accuracy = 0.01)) +
  scale_x_discrete(expand = expansion(mult = c(0.08, 0.45))) +
  scale_colour_manual(values = tier_cols, name = NULL) +
  labs(title = "Shared clones are the most local; other kin reach further",
       subtitle = sprintf("%s: share of sample pairs of each kind, by the distance between their facilities", region),
       x = "Distance between the samples' facilities (km)", y = "Share of pairs (log scale)",
       caption = paste("Related: shared descent 0.3 or more. Distant relatives: in one related group, under 0.3; on simulated data",
                       "unrelated samples are linked this weakly at 0.04% to 0.16% of pairs, so read that line against that floor.",
                       "Bins with 50 pairs or more.", sep = "\n"))
save(p, "2_tiers_by_distance", 9, 5.5)

# 3. The largest cluster of linked samples (in one group at more than half
# the steps), every pair's shared descent, ordered by clustering.
n <- length(ids)
linked <- matrix(FALSE, n, n)
linked[cbind(i, j)] <- w$post_co_family > 0.5
linked <- linked | t(linked)
comp <- seq_len(n)
repeat {
  nxt <- pmin(comp, apply(linked, 1, function(r) if (any(r)) min(comp[r]) else Inf))
  if (identical(nxt, comp)) break
  comp <- nxt
}
biggest <- which(comp == as.integer(names(which.max(table(comp)))))
S <- matrix(0, n, n)
S[cbind(i, j)] <- w$post_shared_descent
S <- S + t(S)
sub <- S[biggest, biggest]
ord <- stats::hclust(stats::as.dist(1 - sub), method = "average")$order
cells <- expand.grid(a = seq_along(ord), b = seq_along(ord))
cells$shared <- sub[cbind(ord[cells$a], ord[cells$b])]
cells$shared[cells$a == cells$b] <- NA
p <- ggplot(cells, aes(a, b, fill = shared)) +
  geom_raster() +
  scale_fill_gradientn(colours = c("#fcfcfb", blue), limits = c(0, 1), na.value = "#fcfcfb",
                       name = "Shared descent", breaks = c(0, 0.25, 0.5, 1)) +
  scale_y_reverse(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  coord_fixed() +
  labs(title = "Inside the largest cluster: clones, members, and a looser fringe",
       subtitle = sprintf("%s: the %d samples of the largest set linked through related groups; every pair's shared descent",
                          region, length(biggest)),
       x = NULL, y = NULL,
       caption = "Darkest blocks share a clone (1); mid blue are members of one group (about 0.5 or more); pale cells are distant relatives.") +
  theme(axis.text = element_blank(), panel.grid = element_blank(), legend.position = "right")
save(p, "3_cluster", 8.8, 7.2)
cat(sprintf("%s: %d pairs with shared descent 0.02 or more; largest cluster %d samples\n",
            region, sum(w$post_shared_descent >= 0.02), length(biggest)))
print(by_bin[order(by_bin$tier, by_bin$bin), ], digits = 3, row.names = FALSE)
