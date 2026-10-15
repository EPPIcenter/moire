# ADR-0014 check 4 and ADR-0015 check 5 as amended on 2026-10-15: on
# Zambezi at K = 8, the populations a plain fit (no clone sharing) makes of
# clone carriers are absorbed once clones are shared, and the others stay.
# A plain population counts as made of carriers when at least
# `carrier_share` of its samples carry a shared clone at most steps of the
# clone fit; the clone fit keeps a plain population when one of its
# populations holds at least `kept_share` of the plain population's samples
# and draws at least `kept_share` of its own from it. The check passes when
# every chain of the clone fit absorbs every population made of carriers.
# Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_populations.R <lib> <clone_fit.rds> <plain_fit.rds> [chains] [burnin] [samples]
#
# <clone_fit.rds> is a fit saved by zambezi.R (families on). The plain fit
# is read from <plain_fit.rds>, or run (K = 8, [chains] chains, default 4,
# [burnin] 2000 and [samples] 500 sweeps) and saved there.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
clone_file <- a[2]
plain_file <- a[3]
chains <- if (length(a) >= 4) as.integer(a[4]) else 4L
burnin <- if (length(a) >= 5) as.integer(a[5]) else 2000L
samples <- if (length(a) >= 6) as.integer(a[6]) else 500L
suppressMessages(library(moire, lib.loc = lib))

num_populations <- 8L
carrier_share <- 0.8
kept_share <- 0.8

read_fit <- function(file) {
  x <- readRDS(file)
  if (is.null(x$chains)) x$fit else x
}
clone_fit <- read_fit(clone_file)
plain_fit <- if (file.exists(plain_file)) {
  read_fit(plain_file)
} else {
  long <- as.data.frame(moire::namibia_data)
  data <- load_long_form_data(long[long$Region == "Zambezi", c("sample_id", "locus", "allele")])
  fit <- run_mcmc(data, num_populations = num_populations, burnin = burnin,
                  samples_per_chain = samples, num_chains = chains,
                  num_cores = chains, verbose = FALSE, seed = 1L)
  saveRDS(fit, plain_file)
  fit
}

# Each sample's most frequent label over a chain's second half.
modal_labels <- function(chain) {
  labels <- moire:::label_matrix(chain)
  labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
  apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
}

# Per sample, the share of a clone chain's second-half steps at which it
# carries a clone that another sample carries too.
carrier_frequency <- function(chain) {
  steps <- seq_along(chain$clone_family)
  steps <- steps[(length(steps) %/% 2):length(steps)]
  carrying <- sapply(steps, function(s) {
    carried <- lapply(chain$carried_clones, `[[`, s)
    shared <- which(tabulate(unlist(carried), length(chain$clone_family[[s]])) >= 2)
    vapply(carried, function(v) any(v %in% shared), logical(1))
  })
  rowMeans(carrying)
}

plain <- modal_labels(plain_fit$chains[[1]])
cat(sprintf("plain fit chain 1: populations of %s samples\n",
            paste(sort(table(plain), decreasing = TRUE), collapse = ", ")))
passed <- TRUE
for (k in seq_along(clone_fit$chains)) {
  chain <- clone_fit$chains[[k]]
  clone <- modal_labels(chain)
  carrier <- carrier_frequency(chain) > 0.5
  cat(sprintf("\nclone fit chain %d: populations of %s samples\n", k,
              paste(sort(table(clone), decreasing = TRUE), collapse = ", ")))
  for (p in names(sort(table(plain), decreasing = TRUE))) {
    members <- which(plain == as.integer(p))
    made_of_carriers <- mean(carrier[members]) >= carrier_share
    kept <- any(vapply(unique(clone[members]), function(q) {
      in_q <- clone == q
      mean(in_q[members]) >= kept_share && mean(plain[in_q] == as.integer(p)) >= kept_share
    }, logical(1)))
    if (made_of_carriers && kept) passed <- FALSE
    cat(sprintf("  plain population of %3d: %3.0f%% carriers%s; %s (clone-fit populations %s)\n",
                length(members), 100 * mean(carrier[members]),
                if (made_of_carriers) ", made of carriers" else "",
                if (kept) "kept" else "absorbed",
                paste(names(table(clone[members])), table(clone[members]), sep = ":", collapse = " ")))
  }
}
cat(sprintf("\n%s: every population made of carriers absorbed in every chain\n",
            if (passed) "PASS" else "FAIL"))
