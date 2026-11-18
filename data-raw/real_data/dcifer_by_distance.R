# Dcifer's significant pairs by the distance between their facilities, in
# descent_plots.R's distance bins, to read beside that script's figure 2:
# does Dcifer's relatedness fall with distance as shared descent does, and
# how much of it is left far apart? Real data are interpreted, not gated
# (ADR-0017), and Dcifer is another model's estimate, not the truth.
#
#   Rscript data-raw/real_data/dcifer_by_distance.R <lib> <dcifer.rds>
#
# <dcifer.rds> is data-raw/between_host_relatedness/dcifer.R's, for a
# region of namibia_data or all. Prints, for each bin, the share of pairs
# significant (BH q < 0.05) in each band of Dcifer's estimate.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
dc <- readRDS(a[2])
ids <- rownames(dc$rhat)
first <- as.data.frame(moire::namibia_data)
first <- first[match(ids, first$sample_id), ]
fac <- utils::read.csv("data-raw/spatial_namibia/facilities.csv", stringsAsFactors = FALSE)
xy <- as.matrix(fac[match(first$HealthFacility, fac$HealthFacility), c("east_km", "north_km")])

pairs <- which(lower.tri(dc$rhat), arr.ind = TRUE)
i <- pairs[, 1]
j <- pairs[, 2]
r <- dc$rhat[pairs]
sig <- stats::p.adjust(dc$pval[pairs], "BH") < 0.05
d <- sqrt(rowSums((xy[i, , drop = FALSE] - xy[j, , drop = FALSE])^2))
same <- first$HealthFacility[i] == first$HealthFacility[j]
far <- max(d)
breaks <- c(-1, 0.5, 25, 50, 100, if (far > 100) c(200, if (far > 200) Inf))
labels <- c("same facility", "under 25", "25 to 50", "50 to 100",
            if (far > 100) c("100 to 200", if (far > 200) "over 200"))
bin <- cut(ifelse(same, 0, pmax(d, 0.6)), breaks, labels = labels)
band <- cut(r, c(-Inf, 0.25, 0.5, 0.9, Inf), right = FALSE,
            labels = c("under 0.25", "0.25 to 0.5", "0.5 to 0.9", "0.9 or more"))

share <- function(keep) 100 * as.numeric(tapply(keep, bin, mean))
by_bin <- data.frame(bin = levels(bin), pairs = as.vector(table(bin)),
                     significant = share(sig))
for (b in rev(levels(band))) by_bin[[b]] <- share(sig & band == b)
by_bin$median_estimate <- as.numeric(tapply(r[sig], bin[sig], stats::median))
cat(sprintf("%s: %d samples, %d pairs, %d significant (BH q < 0.05, %.2f%%)\n",
            dc$region, length(ids), length(r), sum(sig), 100 * mean(sig)))
cat("Percent of each bin's pairs that are significant, in all and by Dcifer's estimate\n")
print(by_bin, digits = 3, row.names = FALSE)
