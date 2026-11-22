# Full siblings in hosts of several strains: a small, fast pedigree
# testbed (about 10 to 30 seconds a run at 100 to 150 loci) for whether
# relatives carried beside unrelated strains are grouped, read as members
# and phased. One group of full siblings (offspring of two unrelated
# parents, each locus from either evenly, mutation 0.02), each in a host
# beside `beside` unrelated strains, and `background` hosts of unrelated
# strains (COI Poisson(1), at least one); allele counts 3 to 10 a locus
# (ALLELES in the environment, an R expression, for others), frequencies
# flat Dirichlet, error rates 0.005 and 0.05. Fitted with clone_sharing,
# clone_families and group_parents = 2 at run_mcmc()'s defaults otherwise.
#
#   Rscript data-raw/shared_clone_checks/mixed_host_siblings.R <lib> <loci> <seed> [sibs] [beside] [background] [burnin] [samples] [chains]
#
# Defaults: 4 siblings, 1 strain beside each, 12 background hosts, 300
# burn-in, 500 samples, 4 chains. START=truth in the environment starts
# the siblings in one related group (initial_families; their founders as
# run_mcmc() starts them). Prints, per chain and fifth of the recorded
# steps: the share of sibling pairs with clones in one related group; the
# siblings' member reading and the share of the loci where their host's
# strains differ at which their clone holds their own allele, both for
# their clone in the group holding most of the siblings; and the chain's
# mean log likelihood and log posterior. The header gives the own-allele
# share a clone would reach were the parents known: at a locus where
# another of the host's strains carries a parent's allele the two cannot
# be told apart.
#
# What it showed (2026-11-21, build 6840a5a): with the founder-phase move,
# four siblings each beside one strain read as members in every chain at
# 150 loci (0.2 to 0.6 without it). Two siblings each beside two strains
# at 100 loci and 3 to 10 alleles are grouped at 0 to 0.4 of steps, the
# chains agreeing, and a start at the true group leaves it: the data do
# not hold the pair together, two hosts of three strains sharing an allele
# by chance at most loci. At 12 to 20 alleles a locus every chain groups
# them.
a <- commandArgs(TRUE)
lib <- a[1]; L <- as.integer(a[2]); seed <- as.integer(a[3])
arg <- function(k, d) if (length(a) >= k) as.integer(a[k]) else d
sibs <- arg(4, 4L); beside <- arg(5, 1L); background <- arg(6, 12L)
burnin <- arg(7, 300L); samples <- arg(8, 500L); chains <- arg(9, 4L)
suppressMessages(library(moire, lib.loc = lib))
set.seed(seed)
alleles <- sample(eval(parse(text = Sys.getenv("ALLELES", "3:10"))), L, replace = TRUE)
freqs <- lapply(seq_len(L), function(l) { x <- stats::rgamma(alleles[l], 1)
  stats::setNames(x / sum(x), paste0("L", l, "_", seq_len(alleles[l]))) })
names(freqs) <- paste0("L", seq_len(L))
strain <- function() vapply(freqs, function(p) sample.int(length(p), 1L, prob = p), integer(1))
p1 <- strain(); p2 <- strain()
child <- function() { x <- ifelse(stats::runif(L) < 0.5, p2, p1); hit <- stats::runif(L) < 0.02
  x[hit] <- vapply(which(hit), function(l) sample.int(length(freqs[[l]]), 1L, prob = freqs[[l]]), integer(1)); x }
kids <- replicate(sibs, child())
strains <- c(
  lapply(seq_len(background), function(i) { m <- max(1L, stats::rpois(1, 1)); x <- matrix(replicate(m, strain()), nrow = L); storage.mode(x) <- "integer"; x }),
  lapply(seq_len(sibs), function(k) { x <- unname(cbind(kids[, k], if (beside > 0) matrix(replicate(beside, strain()), nrow = L))); storage.mode(x) <- "integer"; x }))
sim <- moire::simulate_data(num_samples = length(strains), allele_freqs = freqs, strains = strains,
                            epsilon_pos = 0.005, epsilon_neg = 0.05)
rel <- background + seq_len(sibs)
extra <- if (Sys.getenv("START") == "truth") list(initial_families = c(rep(NA, background), rep("g", sibs))) else list()
t0 <- Sys.time()
fit <- do.call(moire::run_mcmc, c(list(sim, sim$is_missing, clone_sharing = TRUE, clone_families = TRUE,
  group_parents = 2L, num_chains = chains, num_cores = chains, burnin = burnin, samples_per_chain = samples,
  verbose = FALSE, seed = 100L * seed + L), extra))
mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
# ceiling: at ambiguous loci, own allele identifiable unless another strain's allele is a parent's
ceil <- mean(vapply(rel, function(i) { S <- strains[[i]]; own <- S[, 1]; if (ncol(S) < 2) return(NA_real_)
  o <- S[, -1, drop = FALSE]; amb <- rowSums(o != own) > 0; clash <- rowSums(o != own & (o == p1 | o == p2)) > 0
  mean(ifelse(clash[amb], 0.5, 1)) }, numeric(1)))
cat(sprintf("%s%s: %d loci, seed %d, %d siblings each beside %d strains, %d background hosts; %d chains x (%d + %d); %.1f minutes; own-allele ceiling %.2f\n",
            basename(lib), if (Sys.getenv("START") == "truth") " (truth start)" else "", L, seed, sibs, beside, background, chains, burnin, samples, mins, ceil))
blocks <- split(seq_len(samples), ceiling(seq_len(samples) / (samples / 5)))
for (r in seq_along(fit$chains)) {
  ch <- fit$chains[[r]]
  per <- t(vapply(seq_len(samples), function(t) {
    fam <- ch$clone_family[[t]]; F <- ch$clone_founders[[t]]; part <- ch$clone_partial[[t]]
    held <- lapply(ch$carried_clones[rel], `[[`, t)
    top <- as.integer(names(which.max(table(fam[unlist(held)]))))
    v <- vapply(seq_along(rel), function(k) {
      S <- strains[[rel[k]]]; own <- S[, 1]; fc <- held[[k]][fam[held[[k]]] == top][1]
      if (is.na(fc)) return(c(0, NA, NA))
      amb <- if (ncol(S) > 1) rowSums(S[, -1, drop = FALSE] != own) > 0 else rep(FALSE, L)
      c(1, part[fc] == 0L, if (any(amb)) mean(F[amb, fc] == own[amb]) else mean(F[, fc] == own))
    }, numeric(3))
    pairs <- utils::combn(seq_along(rel), 2)
    together <- mean(apply(pairs, 2, function(q) length(intersect(fam[held[[q[1]]]], fam[held[[q[2]]]])) > 0))
    c(grouped = together, member = mean(v[2, ], na.rm = TRUE), own = mean(v[3, ], na.rm = TRUE))
  }, numeric(3)))
  b <- vapply(blocks, function(ix) colMeans(per[ix, , drop = FALSE], na.rm = TRUE), numeric(3))
  cat(sprintf("  chain %d  pairs in one group %s | member %s | own allele %s | llik %.0f post %.0f\n", r,
              paste(sprintf("%.2f", b["grouped", ]), collapse = " "), paste(sprintf("%.2f", b["member", ]), collapse = " "),
              paste(sprintf("%.2f", b["own", ]), collapse = " "), mean(ch$llik_sample), mean(ch$posterior_sample)))
}
