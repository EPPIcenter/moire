# Extracted from test-populations.R:394

# prequel ----------------------------------------------------------------------
two_population_data <- function(hi = 0.45, n_loci = 8, n_per_pop = 20,
                                mean_coi = 1.5, seed = 11) {
  set.seed(seed)
  lo <- (1 - 2 * hi) / 2
  make_freqs <- function(v) {
    af <- lapply(seq_len(n_loci), function(l) {
      names(v) <- paste0("L", l, "_", 1:4)
      v
    })
    names(af) <- paste0("L", seq_len(n_loci))
    af
  }
  sim_pop <- function(af, prefix) {
    s <- moire::simulate_data(
      mean_coi = mean_coi, num_samples = n_per_pop,
      epsilon_pos = 0.01, epsilon_neg = 0.05,
      allele_freqs = af, missingness = 0
    )
    s$sample_ids <- paste0(prefix, seq_len(n_per_pop))
    s
  }
  a <- sim_pop(make_freqs(c(hi, hi, lo, lo)), "A")
  b <- sim_pop(make_freqs(c(lo, lo, hi, hi)), "B")
  data <- list(
    data = lapply(seq_len(n_loci), function(l) c(a$data[[l]], b$data[[l]])),
    sample_ids = c(a$sample_ids, b$sample_ids),
    loci = a$loci,
    is_missing = cbind(a$is_missing, b$is_missing)
  )
  names(data$data) <- data$loci
  list(
    data = data,
    truth = rep(1:2, each = n_per_pop),
    allele_freqs = list(a$allele_freqs, b$allele_freqs)
  )
}
run_pops <- function(data, ...) {
  args <- list(
    data = data, is_missing = data$is_missing, verbose = FALSE,
    burnin = 200, samples_per_chain = 100, max_coi = 6, seed = 99L
  )
  dots <- list(...)
  args[names(dots)] <- dots
  do.call(moire::run_mcmc, args)
}
modal_labels <- function(chain) {
  labels <- do.call(rbind, chain$population_labels)
  apply(labels, 1, function(x) as.integer(names(which.max(table(x)))))
}

# test -------------------------------------------------------------------------
sim <- two_population_data(n_loci = 4, n_per_pop = 8)
sim$data$is_missing[] <- TRUE
occupancy <- function(gibbs_interval) {
    res <- run_pops(sim$data, num_populations = 4, burnin = 500, samples_per_chain = 6000,
                    split_merge_interval = 0, population_concentration = 0.5,
                    label_gibbs_interval = gibbs_interval, seed = 4L)
    chain <- res$chains[[1]]
    labels <- moire:::label_matrix(chain)
    list(occupied = tabulate(apply(labels, 1, function(z) length(unique(z))), 4) / nrow(labels),
         acc = chain$acceptance_rates[[1]],
         membership = chain$population_membership)
  }
gibbs <- occupancy(1L)
mixed <- occupancy(10L)
expect_lt(max(abs(gibbs$occupied - mixed$occupied)), 0.03)
expect_equal(gibbs$acc$label_attempt, 0)
expect_gt(mixed$acc$label_attempt, 0)
expect_lte(mixed$acc$label_accept, mixed$acc$label_attempt)
expect_equal(mixed$acc$label_accept, mixed$acc$label_attempt)
one_hot <- sapply(mixed$membership[[1]], function(m) all(m %in% c(0, 1)))
expect_gt(mean(one_hot), 0.8)
expect_true(all(sapply(mixed$membership[[1]], sum) == 1))
