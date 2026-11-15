# The spatial side of a known_sites_fit.R fit of the Namibia data, to read
# (ADR-0017: real data are interpreted, not gated). Five figures:
#
#   1 map:        facilities, sized by samples, coloured by mean COI
#   2 fst:        each pair of sites' F_ST from the fitted site tables
#                 against distance
#   3 kin:        the share of host pairs that are kin, by distance
#   4 network:    expected kin pairs between facilities, on the map
#   5 group_span: how far apart a related group's carriers are
#
#   Rscript data-raw/real_data/spatial_plots.R <lib> <fit.rds> <agreement.rds> <out_dir>
#
# <agreement.rds> is chain_agreement.R's, which holds each pair's
# post_related per chain. Kin is pooled over the chains.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages({
  library(moire, lib.loc = a[1])
  library(ggplot2)
})
x <- readRDS(a[2])
agree <- readRDS(a[3])
out_dir <- a[4]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fit <- x$fit
chains <- fit$chains

ink <- "#0b0b0b"
ink2 <- "#52514e"
grid_col <- "#e4e3df"
blue <- c("#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b")
pair_cols <- c("within Kavango" = "#2a78d6", "within Zambezi" = "#eb6834",
               "Kavango to Zambezi" = "#1baf7a")
theme_set(theme_minimal(base_size = 11) + theme(
  text = element_text(colour = ink), axis.text = element_text(colour = ink2),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = grid_col, linewidth = 0.3),
  plot.title = element_text(face = "bold", size = 12), plot.subtitle = element_text(colour = ink2),
  plot.caption = element_text(colour = ink2, hjust = 0), legend.position = "top",
  plot.background = element_rect(fill = "#fcfcfb", colour = NA)
))
save <- function(p, name, w = 8, h = 5.5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 150)
}

# Samples, their sites and coordinates.
long <- as.data.frame(moire::namibia_data)
if (x$region != "all") long <- long[long$Region == x$region, ]
ids <- fit$args$data$sample_ids
first <- long[match(ids, long$sample_id), ]
fac <- utils::read.csv("data-raw/spatial_namibia/facilities.csv", stringsAsFactors = FALSE)
fac <- fac[match(x$sites, fac$HealthFacility), ]
fac$region <- vapply(fac$HealthFacility, function(h) first$Region[match(h, first$HealthFacility)], "")
site <- match(first$HealthFacility, fac$HealthFacility)
n <- length(ids)
xy <- as.matrix(fac[site, c("east_km", "north_km")])
region <- first$Region

# 1. The map: facilities by mean COI. The facilities lie along the river,
# about ten times wider than tall, so the maps stretch north-south.
stretch <- 4L
fac$samples <- tabulate(site, nrow(fac))
fac$coi <- tapply(rowMeans(agree$coi), factor(site, seq_len(nrow(fac))), mean)
p <- ggplot(fac, aes(east_km, north_km)) +
  geom_point(aes(size = samples, fill = coi), shape = 21, colour = "#fcfcfb", stroke = 0.6) +
  ggrepel::geom_text_repel(data = fac[fac$samples >= 100, ], aes(label = HealthFacility),
                            size = 2.8, colour = ink2, min.segment.length = 0,
                            segment.colour = grid_col, box.padding = 0.5, seed = 1) +
  scale_fill_gradientn(colours = blue[2:7], name = "Mean COI") +
  scale_size_area(max_size = 11, name = "Samples") +
  guides(size = guide_legend(override.aes = list(fill = "#86b6ef"))) +
  coord_fixed(ratio = stretch) +
  labs(title = "Facilities, sized by samples, coloured by mean COI",
       subtitle = sprintf("%s: %d samples at %d facilities. North-south stretched %dx",
                          if (x$region == "all") "Namibia" else x$region, n, nrow(fac), stretch),
       caption = "Mean COI: each sample's posterior mean, averaged per facility. Facilities with 100 samples or more are named.",
       x = "East (km)", y = "North (km)") +
  theme(legend.position = "right")
save(p, "1_map", 10, 5)

# 2. F_ST between sites from the fitted tables (Hudson's, ratio of
# averages over loci), per recorded step every 20th, then averaged.
steps <- seq(20, length(chains[[1]]$allele_freqs[[1]][[1]]), by = 20)
num_sites <- nrow(fac)
fst_sum <- matrix(0, num_sites, num_sites)
draws <- 0
for (ch in chains) {
  for (t in steps) {
    tabs <- lapply(seq_len(num_sites), function(s) lapply(ch$allele_freqs[[s]], `[[`, t))
    hw <- sapply(tabs, function(tb) vapply(tb, function(p) 1 - sum(p^2), 0))  # loci x sites
    for (s in seq_len(num_sites - 1)) for (u in (s + 1):num_sites) {
      hb <- vapply(seq_along(tabs[[s]]), function(l) 1 - sum(tabs[[s]][[l]] * tabs[[u]][[l]]), 0)
      f <- 1 - mean((hw[, s] + hw[, u]) / 2) / mean(hb)
      fst_sum[s, u] <- fst_sum[s, u] + f
    }
    draws <- draws + 1
  }
}
fst <- fst_sum / draws
pairs <- which(upper.tri(fst), arr.ind = TRUE)
pair_type <- function(r1, r2) {
  ifelse(r1 == r2, ifelse(r1 == "Kavango", "within Kavango", "within Zambezi"), "Kavango to Zambezi")
}
site_d <- as.matrix(dist(fac[, c("east_km", "north_km")]))
fd <- data.frame(km = site_d[pairs], fst = fst[pairs],
                 type = pair_type(fac$region[pairs[, 1]], fac$region[pairs[, 2]]))
p <- ggplot(fd, aes(km, fst, colour = type)) +
  geom_point(size = 2.4, alpha = 0.85) +
  scale_colour_manual(values = pair_cols, name = NULL) +
  labs(title = "Sites differ more with distance, and most between the two regions",
       subtitle = sprintf("F_ST between each pair of facilities' fitted allele tables (posterior mean); %d pairs", nrow(fd)),
       x = "Distance between facilities (km)", y = "F_ST")
save(p, "2_fst_by_distance")

# 3. Kin by distance: mean pooled post_related over host pairs, binned.
up <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
related <- rowMeans(agree$per_pair)
d <- sqrt(rowSums((xy[up[, 1], , drop = FALSE] - xy[up[, 2], , drop = FALSE])^2))
same_site <- site[up[, 1]] == site[up[, 2]]
type <- pair_type(region[up[, 1]], region[up[, 2]])
breaks <- c(-1, 0.5, 25, 50, 100, 200, 300, 500)
labels <- c("same facility", "under 25", "25 to 50", "50 to 100", "100 to 200", "200 to 300", "over 300")
bin <- cut(ifelse(same_site, 0, pmax(d, 0.6)), breaks, labels = labels)
kd <- stats::aggregate(related, list(bin = bin, type = type), function(v) c(mean = mean(v), n = length(v)))
kd <- data.frame(bin = kd$bin, type = kd$type, share = kd$x[, "mean"], pairs = kd$x[, "n"])
kd <- kd[kd$pairs >= 50, ]
p <- ggplot(kd, aes(bin, share, colour = type, group = type)) +
  geom_line(linewidth = 0.7) +
  geom_point(size = 2.6) +
  scale_y_log10(labels = scales::label_percent(accuracy = 0.01)) +
  scale_colour_manual(values = pair_cols, name = NULL) +
  labs(title = "Kin are mostly local",
       subtitle = "Share of host pairs that are kin (shared clone or related group), pooled over 4 chains; bins with 50 pairs or more",
       x = "Distance between the hosts' facilities (km)", y = "Share of pairs that are kin (log scale)",
       caption = "Kin calls are from a fit whose chains still disagree on about one kin pair in eight (chain_agreement.R).")
save(p, "3_kin_by_distance", 9, 5.5)

# 4. Expected kin pairs between facilities, on the map.
k_sites <- matrix(0, num_sites, num_sites)
for (s in seq_len(num_sites)) for (u in seq_len(num_sites)) {
  if (u <= s) next
  sel <- (site[up[, 1]] == s & site[up[, 2]] == u) | (site[up[, 1]] == u & site[up[, 2]] == s)
  k_sites[s, u] <- sum(related[sel] > 0.5)
}
fac$within <- vapply(seq_len(num_sites), function(s) {
  sum(related[site[up[, 1]] == s & site[up[, 2]] == s] > 0.5)
}, 0)
edges <- data.frame(pairs, kin = k_sites[pairs])
names(edges)[1:2] <- c("s", "u")
edges <- edges[edges$kin >= 3, ]
edges <- cbind(edges, x = fac$east_km[edges$s], y = fac$north_km[edges$s],
               xend = fac$east_km[edges$u], yend = fac$north_km[edges$u])
p <- ggplot() +
  geom_segment(data = edges[order(edges$kin), ], aes(x, y, xend = xend, yend = yend, linewidth = kin, colour = kin),
               alpha = 0.7, lineend = "round") +
  geom_point(data = fac, aes(east_km, north_km, size = within), shape = 21, fill = "#52514e",
             colour = "#fcfcfb", stroke = 0.6) +
  scale_linewidth(range = c(0.3, 3), name = "Kin pairs between") +
  scale_colour_gradientn(colours = blue[3:7], guide = "none") +
  scale_size_area(max_size = 9, name = "Kin pairs within") +
  coord_fixed(ratio = stretch) +
  labs(title = "Kin link neighbouring facilities most, but some span the two regions",
       subtitle = sprintf("Host pairs called kin (pooled post_related above 0.5) between facilities, 3 or more. North-south stretched %dx", stretch),
       caption = "Dots are sized by kin pairs within a facility.",
       x = "East (km)", y = "North (km)") +
  theme(legend.position = "right")
save(p, "4_kin_network", 10, 5)

# 5. How far apart a related group's carriers are: every 20th recorded
# step of each chain, every group with carriers at two facilities or more
# or two hosts or more.
span <- list()
for (r in seq_along(chains)) {
  ch <- chains[[r]]
  for (t in steps) {
    fam <- ch$clone_family[[t]]
    if (!length(fam)) next
    carriers <- split(rep(seq_len(n), times = vapply(ch$carried_clones, function(s) length(s[[t]]), 0L)),
                      fam[unlist(lapply(ch$carried_clones, `[[`, t))])
    for (g in carriers) {
      g <- unique(g)
      if (length(g) < 2) next
      span[[length(span) + 1]] <- data.frame(
        hosts = length(g), km = max(dist(xy[g, , drop = FALSE])),
        regions = length(unique(region[g]))
      )
    }
  }
}
span <- do.call(rbind, span)
span$size <- cut(span$hosts, c(1, 2, 4, 9, Inf), labels = c("2 hosts", "3 to 4", "5 to 9", "10 or more"))
sb <- stats::aggregate(km ~ size, span, function(v) c(
  same = mean(v == 0), under50 = mean(v > 0 & v < 50), to200 = mean(v >= 50 & v < 200), over200 = mean(v >= 200)))
sb <- data.frame(size = sb$size, sb$km)
sl <- stats::reshape(sb, direction = "long", varying = c("same", "under50", "to200", "over200"),
                     v.names = "share", timevar = "reach", times = c("one facility", "under 50 km", "50 to 200 km", "200 km or more"))
sl$reach <- factor(sl$reach, c("one facility", "under 50 km", "50 to 200 km", "200 km or more"))
counts <- table(span$size)
p <- ggplot(sl, aes(size, share, fill = reach)) +
  geom_col(width = 0.65, colour = "#fcfcfb", linewidth = 0.5) +
  scale_fill_manual(values = c(blue[7], blue[5], blue[3], "#e4e3df"), name = "Carriers span") +
  scale_x_discrete(labels = function(l) sprintf("%s\n(%s)", l, format(as.integer(counts[l]), big.mark = ",", trim = TRUE))) +
  scale_y_continuous(labels = scales::label_percent()) +
  labs(title = "Most related groups sit at one facility; large ones spread",
       subtitle = "Largest distance between a related group's carriers, by group size (group-steps in brackets); every 20th step of 4 chains",
       x = "Hosts in the group", y = "Share of groups")
save(p, "5_group_span", 9, 5)

cat(sprintf("site field: variance %.3f, length %.0f km, nugget %.2f (posterior means)\n",
            mean(unlist(lapply(chains, `[[`, "site_field_variance"))),
            mean(unlist(lapply(chains, `[[`, "site_field_length"))),
            mean(unlist(lapply(chains, `[[`, "site_field_nugget")))))
print(kd, digits = 3, row.names = FALSE)
cat("F_ST by pair type:\n")
print(stats::aggregate(fst ~ type, fd, function(v) round(c(mean = mean(v), min = min(v), max = max(v)), 4)))
print(sb, digits = 2)
