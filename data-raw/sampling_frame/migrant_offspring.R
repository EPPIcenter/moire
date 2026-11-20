# A migrant's offspring (parent law, second version, design/specs/
# parent-law-redesign.md): does the model read the descent share of a clone
# at site B whose parental alleles come from a related group at site A and
# whose other alleles are B's? Two sites with tables drifted F from a
# common one; at A a related group of four member clones, each carried by
# three single-strain hosts; at B one clone carried by three hosts that
# takes, at each locus, one of the group's parents' alleles (either
# parent, chosen afresh) with probability SHARE and otherwise an allele
# drawn from B's table; and background hosts at both sites. Fitted with
# known sites, free origins, two parents and descent shares, by the
# library given, so that builds can be compared on the same data (one
# library per run; a package cannot be swapped inside one R process):
#
#   Rscript data-raw/sampling_frame/migrant_offspring.R <lib> <label> <out.rds>
#
# REPS (default 4) data sets at each F in FS (default "0.03,0.1"), LOCI
# (default 26) loci of 10 alleles, SHARE (default 0.5), CORES (default 8),
# BURNIN (3000) and SAMPLES (1500). Reports per F the share of steps B's
# clone is in A's group ("linked"), its descent share when linked, and,
# where the fit records outsider origins, how often its outsider origin is
# B when linked, and the posterior mean of the outsider local rate psi
# (the chance that a clone's outsider origin is its group's origin).

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
label <- a[2]
out <- a[3]
reps <- as.integer(Sys.getenv("REPS", "4"))
fs <- as.numeric(strsplit(Sys.getenv("FS", "0.03,0.1"), ",")[[1]])
num_loci <- as.integer(Sys.getenv("LOCI", "26"))
share <- as.numeric(Sys.getenv("SHARE", "0.5"))
cores <- as.integer(Sys.getenv("CORES", "8"))
burnin <- as.integer(Sys.getenv("BURNIN", "3000"))
samples <- as.integer(Sys.getenv("SAMPLES", "1500"))
suppressMessages(library(moire, lib.loc = lib))

num_alleles <- 10L
background <- 40L  # hosts per site
carriers <- 3L
members <- 4L

rdirichlet <- function(alpha) {
  x <- stats::rgamma(length(alpha), alpha)
  x / sum(x)
}

simulate_one <- function(rep, f) {
  set.seed(1000L * rep + round(1000 * f))
  common <- lapply(seq_len(num_loci), function(l) rdirichlet(rep(1, num_alleles)))
  theta <- (1 - f) / f
  site <- lapply(1:2, function(k) lapply(common, function(p) rdirichlet(theta * p)))
  draw <- function(k) vapply(site[[k]], function(p) sample.int(num_alleles, 1L, prob = p), 1L)
  parents <- cbind(draw(1), draw(1))
  member <- function() parents[cbind(seq_len(num_loci), sample.int(2L, num_loci, TRUE))]
  migrant <- ifelse(stats::runif(num_loci) < share, member(), draw(2))
  hosts <- list()
  labels <- character(0)
  role <- character(0)
  for (k in 1:2) {
    for (i in seq_len(background)) {
      coi <- 1L + min(stats::rpois(1, 0.6), 3L)
      hosts[[length(hosts) + 1L]] <- replicate(coi, draw(k))
      labels <- c(labels, c("A", "B")[k])
      role <- c(role, "background")
    }
  }
  for (m in seq_len(members)) {
    founder <- member()
    for (i in seq_len(carriers)) {
      hosts[[length(hosts) + 1L]] <- matrix(founder, ncol = 1)
      labels <- c(labels, "A")
      role <- c(role, paste0("member", m))
    }
  }
  for (i in seq_len(carriers)) {
    hosts[[length(hosts) + 1L]] <- matrix(migrant, ncol = 1)
    labels <- c(labels, "B")
    role <- c(role, "migrant")
  }
  n <- length(hosts)
  ids <- paste0("S", seq_len(n))
  data <- lapply(seq_len(num_loci), function(l) {
    lapply(hosts, function(h) as.integer(seq_len(num_alleles) %in% h[l, ]))
  })
  list(data = data, sample_ids = ids, loci = paste0("L", seq_len(num_loci)),
       is_missing = matrix(FALSE, num_loci, n),
       labels = stats::setNames(labels, ids), role = role)
}

fit_one <- function(job) {
  sim <- job$sim
  fit <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, population_labels = sim$labels,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2,
    free_origin = TRUE, descent_share = TRUE,
    burnin = burnin, samples_per_chain = samples, thin = 1,
    verbose = FALSE, seed = job$rep, pt_chains = 1
  )
  chain <- fit$chains[[1]]
  migrant <- which(sim$role == "migrant")
  member <- which(sim$role == "member1")
  steps <- seq_along(chain$clone_family)
  rows <- lapply(steps, function(t) {
    held <- lapply(chain$carried_clones, `[[`, t)
    m <- as.integer(names(which.max(table(unlist(held[migrant])))))
    a <- as.integer(names(which.max(table(unlist(held[member])))))
    if (!length(m) || !length(a)) return(c(NA, NA, NA))
    fam <- chain$clone_family[[t]]
    linked <- fam[m] == fam[a]
    s <- chain$clone_descent_share[[t]][m]
    o <- if (!is.null(chain$clone_outsider_origin)) {
      chain$clone_outsider_origin[[t]][m]
    } else {
      NA
    }
    c(linked, s, o)
  })
  x <- do.call(rbind, rows)
  linked <- x[, 1] == 1
  b_site <- 2L  # sites are numbered in label order, A then B
  psi <- if (!is.null(chain$outsider_local_rate)) mean(unlist(chain$outsider_local_rate)) else NA
  data.frame(
    lib = label, f = job$f, share = share, loci = num_loci, rep = job$rep, psi = psi,
    linked = mean(linked, na.rm = TRUE),
    share_linked = if (any(linked, na.rm = TRUE)) mean(x[linked, 2], na.rm = TRUE) else NA,
    outsider_b = if (any(linked, na.rm = TRUE)) mean(x[linked, 3] == b_site, na.rm = TRUE) else NA
  )
}

jobs <- list()
for (f in fs) {
  for (rep in seq_len(reps)) {
    jobs[[length(jobs) + 1L]] <- list(sim = simulate_one(rep, f), f = f, rep = rep)
  }
}
started <- Sys.time()
res <- do.call(rbind, parallel::mclapply(jobs, fit_one, mc.cores = cores,
                                         mc.preschedule = FALSE))
cat(sprintf("%s: %d fits, %.1f minutes\n", label, length(jobs),
            as.numeric(difftime(Sys.time(), started, units = "mins"))))
print(res, digits = 3)
print(stats::aggregate(cbind(linked, share_linked, outsider_b, psi) ~ f, res, mean,
                       na.action = stats::na.pass), digits = 3)
saveRDS(res, out)
