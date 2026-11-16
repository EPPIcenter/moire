# Would a real-data fit read differently from each of its chains alone?
# chain_agreement.R asks whether the chains agree on the sampler's terms
# (R-hat, split kin pairs); this asks whether their differences reach
# the quantities we interpret (ADR-0017: real data are read, not gated).
# For each chain alone, and pooled:
#
#   COI       mean posterior-mean COI per district; share of samples whose
#             posterior mean COI is above 1.5
#   kin       the share of host pairs that are kin (mean post_related) by
#             distance and region, and pairs called kin (above 0.5) within
#             facilities, within regions and between them
#   F_ST      Hudson's F_ST between facilities' fitted tables, mean within
#             each region and between the regions, and its slope on distance
#
#   Rscript data-raw/real_data/chain_interpretation.R <lib> <fit.rds> <agreement.rds>

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
x <- readRDS(a[2])
agree <- readRDS(a[3])
fit <- x$fit
chains <- fit$chains
nc <- length(chains)
cols <- c(sprintf("chain%d", seq_len(nc)), "pooled")

long <- as.data.frame(moire::namibia_data)
if (x$region != "all") long <- long[long$Region == x$region, ]
ids <- fit$args$data$sample_ids
first <- long[match(ids, long$sample_id), ]
fac <- utils::read.csv("data-raw/spatial_namibia/facilities.csv", stringsAsFactors = FALSE)
fac <- fac[match(x$sites, fac$HealthFacility), ]
site <- match(first$HealthFacility, fac$HealthFacility)
fac$region <- first$Region[match(fac$HealthFacility, first$HealthFacility)]
xy <- as.matrix(fac[site, c("east_km", "north_km")])
n <- length(ids)
show <- function(title, m, digits = 3) {
  cat("\n", title, "\n", sep = "")
  print(round(m, digits))
}

# COI.
coi <- cbind(agree$coi, rowMeans(agree$coi))
colnames(coi) <- cols
by_district <- apply(coi, 2, function(v) tapply(v, first$HealthDistrict, mean))
show("Mean COI by district", by_district, 2)
show("Share of samples with posterior mean COI above 1.5", t(colMeans(coi > 1.5)))

# Kin.
up <- which(upper.tri(matrix(FALSE, n, n)), arr.ind = TRUE)
rel <- cbind(agree$per_pair, rowMeans(agree$per_pair))
colnames(rel) <- cols
same_site <- site[up[, 1]] == site[up[, 2]]
r1 <- first$Region[up[, 1]]
r2 <- first$Region[up[, 2]]
type <- ifelse(r1 != r2, "between regions", paste("within", r1))
d <- sqrt(rowSums((xy[up[, 1], , drop = FALSE] - xy[up[, 2], , drop = FALSE])^2))
bin <- cut(ifelse(same_site, 0, pmax(d, 0.6)), c(-1, 0.5, 25, 50, 100, 200, 300, 500),
           labels = c("same facility", "<25 km", "25-50", "50-100", "100-200", "200-300", ">300"))
grp <- interaction(type, bin, drop = TRUE, sep = ", ")
keep <- names(which(table(grp) >= 50))
share <- apply(rel, 2, function(v) tapply(v, grp, mean))[keep, , drop = FALSE]
show("Share of host pairs that are kin (mean post_related, x 1000), by region and distance", share * 1000, 2)
level <- ifelse(same_site, "same facility", type)
called <- apply(rel > 0.5, 2, function(v) tapply(v, level, sum))
show("Pairs called kin (post_related above 0.5)", called, 0)
dist_pairs <- apply(rel, 2, function(v) tapply(v, first$HealthDistrict[up[, 1]] != first$HealthDistrict[up[, 2]], mean))
if (length(unique(first$HealthDistrict)) > 1) {
  dpair <- paste(pmin(first$HealthDistrict[up[, 1]], first$HealthDistrict[up[, 2]]),
                 pmax(first$HealthDistrict[up[, 1]], first$HealthDistrict[up[, 2]]), sep = "-")
  between <- first$HealthDistrict[up[, 1]] != first$HealthDistrict[up[, 2]]
  dk <- apply(rel[between, , drop = FALSE], 2, function(v) tapply(v, dpair[between], mean))
  show("Kin share between districts (x 1000)", dk * 1000, 2)
  show("Rank of each district pair by kin share, per chain (1 = most)",
       apply(-dk, 2, rank), 0)
}

# F_ST per chain, every 40th recorded step.
num_sites <- nrow(fac)
site_d <- as.matrix(stats::dist(fac[, c("east_km", "north_km")]))
pairs <- which(upper.tri(site_d), arr.ind = TRUE)
ptype <- ifelse(fac$region[pairs[, 1]] != fac$region[pairs[, 2]], "between regions",
                paste("within", fac$region[pairs[, 1]]))
fst_chain <- sapply(chains, function(ch) {
  steps <- seq(40, length(ch$allele_freqs[[1]][[1]]), by = 40)
  acc <- numeric(nrow(pairs))
  for (t in steps) {
    tabs <- lapply(seq_len(num_sites), function(s) lapply(ch$allele_freqs[[s]], `[[`, t))
    hw <- sapply(tabs, function(tb) vapply(tb, function(p) 1 - sum(p^2), 0))
    acc <- acc + vapply(seq_len(nrow(pairs)), function(k) {
      s <- pairs[k, 1]
      u <- pairs[k, 2]
      hb <- vapply(seq_along(tabs[[s]]), function(l) 1 - sum(tabs[[s]][[l]] * tabs[[u]][[l]]), 0)
      1 - mean((hw[, s] + hw[, u]) / 2) / mean(hb)
    }, 0)
  }
  acc / length(steps)
})
fst_chain <- cbind(fst_chain, rowMeans(fst_chain))
colnames(fst_chain) <- cols
fs <- apply(fst_chain, 2, function(v) tapply(v, ptype, mean))
slope <- apply(fst_chain, 2, function(v) unname(stats::coef(stats::lm(v ~ site_d[pairs]))[2]) * 100)
show("Mean F_ST between facilities", rbind(fs, "slope per 100 km" = slope), 4)
