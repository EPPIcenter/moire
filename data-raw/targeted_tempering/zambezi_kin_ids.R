# ADR-0016, ticket 14: the sample IDs of the plain fit's 22- and 11-sample
# groups (zambezi_groups.R's reference: chain 1's modal labels over the
# second half), one per line, for zambezi_groups_fit.R's TEMPERED_IDS.
#
#   Rscript data-raw/targeted_tempering/zambezi_kin_ids.R <lib> <plain_fit.rds> <out.txt>

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
plain_fit <- readRDS(a[2])
ids <- plain_fit$args$data$sample_ids
labels <- moire:::label_matrix(plain_fit$chains[[1]])
labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
plain <- apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
sizes <- sort(table(plain), decreasing = TRUE)
groups <- lapply(names(sizes)[-1], function(p) which(plain == as.integer(p)))
names(groups) <- as.integer(sizes[-1])
kin <- ids[sort(c(groups[["22"]], groups[["11"]]))]
writeLines(as.character(kin), a[3])
cat(sprintf("%d samples (plain populations of %s)\n", length(kin), paste(sizes, collapse = ", ")))
