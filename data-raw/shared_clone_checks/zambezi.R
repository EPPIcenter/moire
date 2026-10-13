# ADR-0014, check 5: on Zambezi (namibia_data, Region == "Zambezi"), a
# K = 8 fit with clone sharing should find at least 90% of Dcifer's
# near-clonal pairs (r >= 0.9, BH q < 0.05) as co-carriage >= 0.5, and its
# chains should agree on the partition into populations. Run from the
# package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi.R <lib> <dcifer.rds> <fit.rds> [chains] [sweeps] [families] ["<extra run_mcmc args>"]
#
# <lib> holds the moire build to check; <dcifer.rds> is the output of
# data-raw/between_host_relatedness/dcifer.R for Zambezi (all samples).
# The fit is saved to <fit.rds>, and read from there instead if it exists,
# so the numbers can be recomputed without refitting. [sweeps] is the
# burn-in and the samples per chain (default 5000 each, thinned by 5).
# With [families] TRUE the fit has clone families, and ADR-0015's check 5
# follows: at least 95% of the near-clonal pairs same-clone or same-family
# (co-family >= 0.5), in every chain.
# Progress goes to stdout (verbose = TRUE): run it in the background.

args <- commandArgs(trailingOnly = TRUE)
lib <- args[1]
dcifer <- readRDS(args[2])
fit_path <- args[3]
num_chains <- if (length(args) >= 4) as.integer(args[4]) else 4L
sweeps <- if (length(args) >= 5) as.integer(args[5]) else 5000L
families <- length(args) >= 6 && as.logical(args[6])
extra <- eval(parse(text = paste0("list(", if (length(args) >= 7) args[7] else "", ")")))
suppressMessages(library(moire, lib.loc = lib))

long <- as.data.frame(moire::namibia_data)
long <- long[long$Region == "Zambezi", c("sample_id", "locus", "allele")]
data <- load_long_form_data(long)

if (file.exists(fit_path)) {
  fit <- readRDS(fit_path)
} else {
  fit <- do.call(run_mcmc, c(list(
    data, num_populations = 8, clone_sharing = TRUE, clone_families = families,
    num_chains = num_chains, num_cores = num_chains,
    burnin = sweeps, samples_per_chain = sweeps, thin = 5,
    seed = 2026L, verbose = TRUE
  ), extra))
  saveRDS(fit, fit_path)
}
cat(sprintf("\nZambezi K = 8 with clone sharing%s: %d samples, %d chains, %.1f minutes\n",
            if (families) " and clone families" else "",
            length(data$sample_ids), length(fit$chains),
            as.numeric(fit$runtime, units = "mins")))

# Dcifer's near-clonal pairs, on sample ids.
ids <- rownames(dcifer$rhat)
pairs <- which(lower.tri(dcifer$rhat), arr.ind = TRUE)
r <- dcifer$rhat[pairs]
q <- p.adjust(dcifer$pval[pairs], "BH")
near_clonal <- r >= 0.9 & q < 0.05
pair_key <- function(a, b) paste(pmin(a, b), pmax(a, b))
near_keys <- pair_key(ids[pairs[near_clonal, 1]], ids[pairs[near_clonal, 2]])

co_carriage <- function(pairs_table) {
  setNames(pairs_table$post_co_carriage,
           pair_key(as.character(pairs_table$sample_1),
                    as.character(pairs_table$sample_2)))
}
pooled <- summarize_shared_clones(fit)
co <- co_carriage(pooled$pairs)
found <- co[near_keys] >= 0.5
cat(sprintf("Dcifer near-clonal pairs: %d; found as co-carriage >= 0.5: %d (%.1f%%)\n",
            length(near_keys), sum(found), 100 * mean(found)))
by_chain <- summarize_shared_clones(fit, merge_chains = FALSE)$pairs
for (k in sort(unique(by_chain$chain))) {
  co_k <- co_carriage(by_chain[by_chain$chain == k, ])
  cat(sprintf("  chain %d: %.1f%% found\n", k, 100 * mean(co_k[near_keys] >= 0.5)))
}
missed <- near_keys[!found]
if (length(missed)) {
  cat(sprintf("  missed pairs' co-carriage: median %.2f, max %.2f\n",
              median(co[missed]), max(co[missed])))
}
other <- setdiff(names(co)[co >= 0.5], near_keys)
all_r <- setNames(r, pair_key(ids[pairs[, 1]], ids[pairs[, 2]]))
cat(sprintf("Pairs at co-carriage >= 0.5 that Dcifer does not call near-clonal: %d (Dcifer r median %.2f)\n",
            length(other), if (length(other)) median(all_r[other]) else NA))
if (families) {
  co_family <- function(pairs_table) {
    setNames(pairs_table$post_co_family,
             pair_key(as.character(pairs_table$sample_1),
                      as.character(pairs_table$sample_2)))
  }
  fam <- co_family(pooled$pairs)
  cat(sprintf("Near-clonal pairs same-clone or same-family (co-family >= 0.5): %d (%.1f%%)\n",
              sum(fam[near_keys] >= 0.5), 100 * mean(fam[near_keys] >= 0.5)))
  for (k in sort(unique(by_chain$chain))) {
    fam_k <- co_family(by_chain[by_chain$chain == k, ])
    phi <- fit$chains[[k]]$family_copying_rate
    rates <- fit$chains[[k]]$acceptance_rates[[1]]
    cat(sprintf("  chain %d: %.1f%%; phi %.2f (90%% %.2f to %.2f); clone split %d/%d, merge %d/%d accepted\n",
                k, 100 * mean(fam_k[near_keys] >= 0.5), mean(phi),
                quantile(phi, 0.05), quantile(phi, 0.95),
                rates$clone_split_accept, rates$clone_split_attempt,
                rates$clone_merge_accept, rates$clone_merge_attempt))
  }
  linked <- setdiff(names(fam)[fam >= 0.5], c(near_keys, names(co)[co >= 0.5]))
  cat(sprintf("Pairs families add beyond co-carriage and near-clonal: %d (Dcifer r median %.2f)\n",
              length(linked), if (length(linked)) median(all_r[linked]) else NA))
  cat(sprintf("Families of two or more clones per step: median %.0f\n",
              median(pooled$steps$families)))
}
steps <- pooled$steps
cat(sprintf("Shared clones per step: median %.0f (95%% %.0f to %.0f); carriers median %.0f\n",
            median(steps$shared_clones), quantile(steps$shared_clones, 0.025),
            quantile(steps$shared_clones, 0.975), median(steps$carriers)))

adjusted_rand <- function(a, b) {
  tab <- table(a, b)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(length(a), 2)
  maximum <- (pairs(rowSums(tab)) + pairs(colSums(tab))) / 2
  if (maximum == expected) return(1)
  (pairs(tab) - expected) / (maximum - expected)
}
labels <- lapply(fit$chains, moire:::label_matrix)
modal <- lapply(labels, function(z) {
  apply(z, 2, function(x) as.integer(names(which.max(table(x)))))
})
agree <- combn(length(modal), 2, function(ij) adjusted_rand(modal[[ij[1]]], modal[[ij[2]]]))
cat(sprintf("K = 8: pairwise ARI of the chains' modal labels: %s\n",
            paste(sprintf("%.2f", agree), collapse = " ")))
for (k in seq_along(labels)) {
  occupied <- apply(labels[[k]], 1, function(z) length(unique(z)))
  cat(sprintf("  chain %d: modal population sizes %s; one occupied population at %.1f%% of steps (mean %.2f occupied)\n",
              k, paste(sort(table(modal[[k]]), decreasing = TRUE), collapse = " "),
              100 * mean(occupied == 1), mean(occupied)))
}
