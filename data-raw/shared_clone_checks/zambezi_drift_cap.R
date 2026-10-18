# Ticket 10 (related groups): on Zambezi at K = 8 without clone sharing,
# which populations of the plain fit survive when the drift prior is capped
# at `max_population_drift`. Each fit is zambezi_populations.R's plain fit (4 chains,
# 2000 + 500 sweeps, seed 1) with `max_population_drift` set. A plain population
# survives in a chain of the capped fit when one of that chain's
# populations holds at least `kept_share` of its samples and draws at least
# `kept_share` of its own from it (zambezi_populations.R's rule). The
# reference is chain 1 of the uncapped fit; its other chains are reported
# against it too, as the baseline. Run from the package root:
#
#   Rscript data-raw/shared_clone_checks/zambezi_drift_cap.R <lib> <dir> [caps] [cores]
#
# Fits are read from <dir>/zambezi_plain_<cap>.rds, or run and saved there;
# `off` is the uncapped fit (max_population_drift = 0.99). caps defaults to
# off,0.15,0.25,0.35; cores (default 4) is passed to run_mcmc().

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
dir <- a[2]
caps <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else c("off", "0.15", "0.25", "0.35")
cores <- if (length(a) >= 4) as.integer(a[4]) else 4L
suppressMessages(library(moire, lib.loc = lib))

kept_share <- 0.8

fit_file <- function(cap) file.path(dir, sprintf("zambezi_plain_%s.rds", cap))
fit_at <- function(cap) {
  file <- fit_file(cap)
  if (file.exists(file)) return(readRDS(file))
  long <- as.data.frame(moire::namibia_data)
  data <- load_long_form_data(long[long$Region == "Zambezi", c("sample_id", "locus", "allele")])
  started <- Sys.time()
  fit <- run_mcmc(data, num_populations = 8L, burnin = 2000L, samples_per_chain = 500L,
                  num_chains = 4L, num_cores = cores, verbose = TRUE, seed = 1L,
                  max_population_drift = if (cap == "off") 0.99 else as.numeric(cap))
  cat(sprintf("fit at max_population_drift %s: %.1f min\n", cap,
              as.numeric(difftime(Sys.time(), started, units = "mins"))))
  saveRDS(fit, file)
  fit
}

# Each sample's most frequent label over a chain's second half.
modal_labels <- function(chain) {
  labels <- moire:::label_matrix(chain)
  labels <- labels[(nrow(labels) %/% 2):nrow(labels), , drop = FALSE]
  apply(labels, 2, function(x) as.integer(names(which.max(table(x)))))
}

# Posterior mean drift of each population over the steps it is occupied.
mean_drift <- function(chain) {
  labels <- moire:::label_matrix(chain)
  vapply(seq_along(chain$population_drift), function(k) {
    occupied <- apply(labels, 1, function(z) any(z == k))
    if (!any(occupied)) NA_real_ else mean(chain$population_drift[[k]][occupied])
  }, numeric(1))
}

describe <- function(chain) {
  labels <- modal_labels(chain)
  drift <- mean_drift(chain)
  sizes <- sort(table(labels), decreasing = TRUE)
  paste(sprintf("%d (F %.2f)", as.integer(sizes), drift[as.integer(names(sizes))]),
        collapse = ", ")
}

fits <- lapply(setNames(caps, caps), fit_at)
reference <- modal_labels(fits[[if ("off" %in% caps) "off" else 1]]$chains[[1]])
plain <- names(sort(table(reference), decreasing = TRUE))
cat(sprintf("reference (uncapped, chain 1): populations of %s samples\n",
            paste(sort(table(reference), decreasing = TRUE), collapse = ", ")))

survival <- list()
for (cap in caps) {
  cat(sprintf("\nmax_drift %s\n", cap))
  for (k in seq_along(fits[[cap]]$chains)) {
    chain <- fits[[cap]]$chains[[k]]
    labels <- modal_labels(chain)
    kept <- vapply(plain, function(p) {
      members <- which(reference == as.integer(p))
      any(vapply(unique(labels[members]), function(q) {
        in_q <- labels == q
        mean(in_q[members]) >= kept_share &&
          mean(reference[in_q] == as.integer(p)) >= kept_share
      }, logical(1)))
    }, logical(1))
    survival[[cap]] <- rbind(survival[[cap]], kept)
    cat(sprintf("  chain %d: %s\n", k, describe(chain)))
  }
}
cat("\nreference populations kept, chains of each fit (rows) by population size (columns)\n")
for (cap in caps) {
  m <- survival[[cap]]
  colnames(m) <- as.integer(sort(table(reference), decreasing = TRUE))
  rownames(m) <- paste0(cap, " chain ", seq_len(nrow(m)))
  print(ifelse(m, "kept", "-"), quote = FALSE)
}
