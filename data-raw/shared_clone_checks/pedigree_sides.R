# Pedigrees against the parent law's sides (parent law, second version,
# (b)): related groups whose relatives the per-locus side could not
# represent, each pair's posterior mean shared descent against its
# pedigree value, and the posterior over sides where a truth exists.
#
# Each data set has 40 hosts of unrelated strains and seven groups, each
# relative in a host of its own beside unrelated strains (COI zero-
# truncated Poisson at 1, its relative one of them):
#
#   full       four full siblings, offspring of two unrelated parents
#   half       two full siblings (members), two half siblings of theirs
#              through parent 1 (offspring of parent 1 and an outsider
#              each) and one through parent 2
#   nephew     two full siblings and the offspring of a third, unsampled
#              one and an outsider
#   cousins    two full siblings, two offspring of one unsampled sibling
#              (half siblings of one another) and one of another
#              (their cousin)
#   parent     a sampled parent and three of its offspring by an
#              unsampled mate
#   grandchild two full siblings and an offspring of the first by an
#              outsider
#   selfed     four offspring of one parent selfed
#
# An offspring takes each locus from either parent, evenly, loci
# unlinked, and at a mutation rate of 0.02 (run_mcmc()'s
# parent_mismatch_rate) a fresh allele from the frequencies. Allele
# counts are 3 to 10 a locus, frequencies flat Dirichlet; observed by
# simulate_data() at error rates 0.005 and 0.05. A pair's pedigree shared
# descent is the chance that its two strains carry one allele by descent
# at a locus, mutation aside, estimated from 20,000 loci of founder labels
# passed down the pedigree. Fitted with clone_sharing, clone_families and
# group_parents = 2 at run_mcmc()'s defaults otherwise (descent shares,
# parent likeness and, on a build that has them, sides).
#
#   Rscript data-raw/shared_clone_checks/pedigree_sides.R <lib> <out dir> [loci] [seeds] [chains] [burnin] [samples] [cores]
#
# [loci] and [seeds] are R expressions (defaults c(26, 150) and 1); one
# fit per loci and seed, fits [cores] (default 4) at a time. Defaults: 4
# chains, 3000 burn-in, 1000 samples. One library per process, so run it
# once per build (on this branch and on its base, 1b8cb2a) to compare.
# Each fit is saved to <out dir>/fit_l<loci>_s<seed>.rds with its truth,
# and the report printed and saved to <out dir>/report.txt (report_truth.txt
# with START=truth; REUSE=true in
# the environment reports from the saved fits that exist): per group and
# pair type its pedigree shared descent, the posterior mean
# (post_shared_descent) and post_related, averaged over the pairs of the
# type; with sides, per relative, the posterior chance that it is a member
# and that it is at a side, and for pairs of relatives the chance that
# they are at one side or at opposite sides, read from the group holding
# most of the group's relatives at each step. The member reading is also
# given by chain, to tell chains that disagree from a posterior that does.
# The report closes with the fits together by the strains in the relatives'
# hosts (a pair by its host of more strains: 1, 2, or 3 and more): pairs'
# post_related and shared descent by degree of kinship and loci, the
# relatives' share of steps in their group, and unrelated pairs'
# post_related. A relative beside unrelated strains is read from fewer
# loci, those where its allele can be told from theirs.
#
# START=truth in the environment starts each fit at the pedigree groups:
# every relative's strain a clone of its own, the clones of one pedigree
# group in one related group (run_mcmc()'s initial_families; each starts
# a member, at no side), the rest as run_mcmc() starts them. Its fits are
# saved as fit_l<loci>_s<seed>_truth.rds. Whether relatives read as
# non-members from there leave the start (the posterior prefers it) or
# keep it (a chain from elsewhere could not reach it) tells the two apart.
#
# ALLELES in the environment, an R expression such as 12:20, gives the
# allele counts a locus in place of 3 to 10; give such fits an <out dir> of
# their own. Two hosts of several strains share an allele by chance at most
# loci of few alleles, so relatives in such hosts are read from the loci's
# diversity as much as from their number.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out_dir <- a[2]
loci_set <- if (length(a) >= 3) eval(parse(text = a[3])) else c(26, 150)
seeds <- if (length(a) >= 4) eval(parse(text = a[4])) else 1
chains <- if (length(a) >= 5) as.integer(a[5]) else 4L
burnin <- if (length(a) >= 6) as.integer(a[6]) else 3000L
samples <- if (length(a) >= 7) as.integer(a[7]) else 1000L
cores <- if (length(a) >= 8) as.integer(a[8]) else 4L
start <- Sys.getenv("START")
if (!start %in% c("", "truth")) stop("START is empty or truth")
suffix <- if (start == "truth") "_truth" else ""
suppressMessages(library(moire, lib.loc = lib))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

background_hosts <- 40L
# Allele counts a locus are drawn from these (ALLELES, an R expression).
allele_counts <- eval(parse(text = Sys.getenv("ALLELES", "3:10")))
mutation <- 0.02

# A pedigree: genomes by name, each a founder (NULL) or the cross of two
# named genomes (one name twice for selfing); the sampled ones in order.
pedigrees <- list(
  full = list(genomes = list(P1 = NULL, P2 = NULL, A = c("P1", "P2"), B = c("P1", "P2"),
                             C = c("P1", "P2"), D = c("P1", "P2")),
              sampled = c("A", "B", "C", "D")),
  half = list(genomes = list(P1 = NULL, P2 = NULL, X1 = NULL, X2 = NULL, X3 = NULL,
                             A = c("P1", "P2"), B = c("P1", "P2"), H1 = c("P1", "X1"),
                             H2 = c("P1", "X2"), H3 = c("P2", "X3")),
              sampled = c("A", "B", "H1", "H2", "H3")),
  nephew = list(genomes = list(P1 = NULL, P2 = NULL, X = NULL, A = c("P1", "P2"),
                               B = c("P1", "P2"), S = c("P1", "P2"), N = c("S", "X")),
                sampled = c("A", "B", "N")),
  cousins = list(genomes = list(P1 = NULL, P2 = NULL, X1 = NULL, X2 = NULL, X3 = NULL,
                                A = c("P1", "P2"), B = c("P1", "P2"), S1 = c("P1", "P2"),
                                S2 = c("P1", "P2"), N1 = c("S1", "X1"), N2 = c("S1", "X2"),
                                N3 = c("S2", "X3")),
                 sampled = c("A", "B", "N1", "N2", "N3")),
  parent = list(genomes = list(P1 = NULL, P2 = NULL, O1 = c("P1", "P2"), O2 = c("P1", "P2"),
                               O3 = c("P1", "P2")),
                sampled = c("P1", "O1", "O2", "O3")),
  grandchild = list(genomes = list(P1 = NULL, P2 = NULL, X = NULL, A = c("P1", "P2"),
                                   B = c("P1", "P2"), C = c("A", "X")),
                    sampled = c("A", "B", "C")),
  selfed = list(genomes = list(P = NULL, A = c("P", "P"), B = c("P", "P"), C = c("P", "P"),
                               D = c("P", "P")),
                sampled = c("A", "B", "C", "D"))
)
# Where the model has a truth for a relative's side: "*" (a member of
# both parents, a nephew), "side" (one parent's), and for pairs whether
# two relatives are at one side ("same") or opposite sides ("opposite").
side_truth <- list(
  full = list(single = c(A = "*", B = "*", C = "*", D = "*")),
  half = list(single = c(A = "*", B = "*", H1 = "side", H2 = "side", H3 = "side"),
              pairs = list(c("H1", "H2", "same"), c("H1", "H3", "opposite"),
                           c("H2", "H3", "opposite"))),
  nephew = list(single = c(A = "*", B = "*", N = "*")),
  cousins = list(single = c(A = "*", B = "*"), pairs = list(c("N1", "N2", "same"))),
  parent = list(single = c(P1 = "side", O1 = "*", O2 = "*", O3 = "*")),
  grandchild = list(single = c(A = "side", C = "side"), pairs = list(c("A", "C", "same"))),
  selfed = list(single = c(A = "*", B = "*", C = "*", D = "*"))
)

# Genomes down a pedigree at each locus, from founders drawn by `founder`:
# each locus from either parent evenly, then mutated by `mutate`.
descend <- function(pedigree, founder, mutate, num_loci) {
  out <- list()
  for (name in names(pedigree$genomes)) {
    from <- pedigree$genomes[[name]]
    out[[name]] <- if (is.null(from)) founder() else {
      second <- stats::runif(num_loci) < 0.5
      mutate(ifelse(second, out[[from[2]]], out[[from[1]]]))
    }
  }
  out
}

# Each pair of sampled relatives' pedigree shared descent: founder labels
# unique to each founder genome and locus, passed down without mutation.
pedigree_descent <- function(pedigree, loci = 20000L) {
  next_label <- 0L
  founder <- function() {
    next_label <<- next_label + loci
    seq_len(loci) + next_label
  }
  genomes <- descend(pedigree, founder, identity, loci)
  s <- pedigree$sampled
  pairs <- utils::combn(s, 2)
  stats::setNames(apply(pairs, 2, function(p) mean(genomes[[p[1]]] == genomes[[p[2]]])),
                  apply(pairs, 2, paste, collapse = "-"))
}

simulate <- function(num_loci, seed) {
  set.seed(seed)
  alleles <- sample(allele_counts, num_loci, replace = TRUE)
  freqs <- lapply(seq_len(num_loci), function(l) {
    x <- stats::rgamma(alleles[l], 1)
    stats::setNames(x / sum(x), paste0("L", l, "_", seq_len(alleles[l])))
  })
  names(freqs) <- paste0("L", seq_len(num_loci))
  strain <- function() {
    vapply(freqs, function(p) sample.int(length(p), 1L, prob = p), integer(1))
  }
  mutate <- function(x) {
    hit <- stats::runif(num_loci) < mutation
    x[hit] <- vapply(which(hit), function(l) {
      sample.int(length(freqs[[l]]), 1L, prob = freqs[[l]])
    }, integer(1))
    x
  }
  coi <- function() {
    repeat {
      m <- stats::rpois(1, 1)
      if (m > 0) return(m)
    }
  }
  relatives <- list()
  group_of <- character(0)
  name_of <- character(0)
  for (g in names(pedigrees)) {
    genomes <- descend(pedigrees[[g]], strain, mutate, num_loci)
    for (s in pedigrees[[g]]$sampled) {
      relatives[[length(relatives) + 1L]] <- genomes[[s]]
      group_of <- c(group_of, g)
      name_of <- c(name_of, s)
    }
  }
  hosts <- background_hosts + length(relatives)
  strains <- lapply(seq_len(hosts), function(i) {
    m <- coi()
    own <- if (i > background_hosts) relatives[[i - background_hosts]]
    count <- m - !is.null(own)
    fresh <- if (count > 0) matrix(replicate(count, strain()), nrow = num_loci)
    x <- unname(cbind(own, fresh))
    storage.mode(x) <- "integer"
    x
  })
  sim <- moire::simulate_data(num_samples = hosts, allele_freqs = freqs, strains = strains,
                              epsilon_pos = 0.005, epsilon_neg = 0.05)
  sim$group_of <- c(rep(NA_character_, background_hosts), group_of)
  sim$relative <- c(rep(NA_character_, background_hosts), name_of)
  sim
}

fit_one <- function(job) {
  saved <- file.path(out_dir, sprintf("fit_l%d_s%d%s.rds", job$loci, job$seed, suffix))
  if (Sys.getenv("REUSE") == "true" && file.exists(saved)) {
    return(readRDS(saved))
  }
  sim <- simulate(job$loci, job$seed)
  started <- Sys.time()
  given <- if (start == "truth") list(initial_families = sim$group_of) else list()
  fit <- do.call(moire::run_mcmc, c(list(sim, sim$is_missing,
    clone_sharing = TRUE, clone_families = TRUE, group_parents = 2L,
    num_chains = chains, num_cores = 1, burnin = burnin, samples_per_chain = samples,
    verbose = FALSE, seed = 100L * job$seed + job$loci
  ), given))
  res <- list(job = job, sim = sim, fit = fit,
              minutes = as.numeric(difftime(Sys.time(), started, units = "mins")))
  saveRDS(res, saved)
  res
}

# For each step and group's relative: its clone in the group holding most
# of the group's relatives' clones (NA if none), and that clone's side
# (0 for *, NA without sides) and whether it is a member.
relative_readings <- function(chain, hosts) {
  steps <- length(chain$clone_family)
  side <- matrix(NA_integer_, steps, length(hosts))
  member <- matrix(NA, steps, length(hosts))
  for (t in seq_len(steps)) {
    family <- chain$clone_family[[t]]
    held <- lapply(chain$carried_clones[hosts], `[[`, t)
    clones <- unlist(held)
    if (!length(clones)) next
    top <- as.integer(names(which.max(table(family[clones]))))
    for (k in seq_along(hosts)) {
      own <- held[[k]][family[held[[k]]] == top]
      if (!length(own)) next
      c <- own[1]
      side[t, k] <- if (is.null(chain$clone_side)) 0L else chain$clone_side[[t]][c]
      member[t, k] <- if (is.null(chain$clone_partial)) TRUE else chain$clone_partial[[t]][c] == 0L
    }
  }
  list(side = side, member = member)
}

jobs <- do.call(c, lapply(loci_set, function(l) lapply(seeds, function(s) list(loci = l, seed = s))))
results <- parallel::mclapply(jobs, function(job) try(fit_one(job)), mc.cores = cores,
                              mc.preschedule = FALSE)

report <- character(0)
say <- function(...) {
  line <- sprintf(...)
  cat(line, "\n", sep = "")
  report <<- c(report, line)
}
say("pedigree sides: %d background hosts, groups %s; library %s",
    background_hosts, paste(names(pedigrees), collapse = ", "), lib)
say("%d to %d alleles a locus", min(allele_counts), max(allele_counts))
say("%d chains x (%d burn-in + %d samples) a fit%s", chains, burnin, samples,
    if (start == "truth") ", started at the pedigree groups" else "")
truths <- lapply(pedigrees, pedigree_descent)
pair_rows <- list()
relative_rows <- list()
strains_class <- function(coi) c("1", "2", "3+")[pmin(coi, 3L)]
for (res in results) {
  if (inherits(res, "try-error")) {
    say("a fit failed: %s", as.character(res))
    next
  }
  sim <- res$sim
  sides <- !is.null(res$fit$chains[[1]]$clone_side)
  pairs <- moire::summarize_shared_clones(res$fit)$pairs
  index <- function(ids) match(ids, sim$sample_ids)
  i <- index(pairs$sample_1)
  j <- index(pairs$sample_2)
  say("%d loci, seed %d (%.1f minutes), sides %s", res$job$loci, res$job$seed, res$minutes,
      sides)
  for (g in names(pedigrees)) {
    hosts <- which(sim$group_of == g)
    who <- sim$relative[hosts]
    say("  %s", g)
    truth <- truths[[g]]
    for (pair in names(truth)) {
      ends <- strsplit(pair, "-")[[1]]
      h <- hosts[match(ends, who)]
      row <- which((i == h[1] & j == h[2]) | (i == h[2] & j == h[1]))
      say("    %-7s pedigree %.3f  shared descent %.3f  related %.3f", pair, truth[[pair]],
          pairs$post_shared_descent[row], pairs$post_related[row])
      pair_rows[[length(pair_rows) + 1L]] <- data.frame(
        loci = res$job$loci, selfed = g == "selfed", pedigree = truth[[pair]],
        strains = strains_class(max(sim$sample_cois[h])),
        related = pairs$post_related[row], descent = pairs$post_shared_descent[row]
      )
    }
    readings <- lapply(res$fit$chains, relative_readings, hosts)
    side <- do.call(rbind, lapply(readings, `[[`, "side"))
    member <- do.call(rbind, lapply(readings, `[[`, "member"))
    by_chain <- function(k) {
      paste(vapply(readings, function(r) sprintf("%.2f", mean(r$member[, k], na.rm = TRUE)),
                   character(1)), collapse = " ")
    }
    for (k in seq_along(who)) {
      grouped <- !is.na(side[, k])
      st <- side_truth[[g]]$single[who[k]]
      say("    %-7s in the group %.2f  member %.2f (by chain %s)  at a side %s%s", who[k],
          mean(grouped), mean(member[grouped, k]), by_chain(k),
          if (sides) sprintf("%.2f", mean(side[grouped, k] != 0L)) else "-",
          if (is.na(st)) "" else sprintf(" (truth %s)", st))
      relative_rows[[length(relative_rows) + 1L]] <- data.frame(
        loci = res$job$loci, strains = strains_class(sim$sample_cois[hosts[k]]),
        grouped = mean(grouped)
      )
    }
    for (p in side_truth[[g]]$pairs) {
      a1 <- match(p[1], who)
      a2 <- match(p[2], who)
      both <- !is.na(side[, a1]) & !is.na(side[, a2])
      same <- side[both, a1] != 0L & side[both, a1] == side[both, a2]
      opposite <- side[both, a1] != 0L & side[both, a2] != 0L & side[both, a1] != side[both, a2]
      say("    %s-%s one side %s  opposite sides %s  (truth %s, %d steps both grouped)",
          p[1], p[2], if (sides) sprintf("%.2f", mean(same)) else "-",
          if (sides) sprintf("%.2f", mean(opposite)) else "-", p[3], sum(both))
    }
  }
  unrelated <- is.na(sim$group_of[i]) | is.na(sim$group_of[j]) |
    sim$group_of[i] != sim$group_of[j]
  say("  unrelated pairs: shared descent %.4f  related %.4f  over %d pairs",
      mean(pairs$post_shared_descent[unrelated]), mean(pairs$post_related[unrelated]),
      sum(unrelated))
  pair_rows[[length(pair_rows) + 1L]] <- data.frame(
    loci = res$job$loci, selfed = FALSE, pedigree = 0,
    strains = strains_class(pmax(sim$sample_cois[i], sim$sample_cois[j]))[unrelated],
    related = pairs$post_related[unrelated], descent = pairs$post_shared_descent[unrelated]
  )
}

# The fits together, by the strains in the relatives' hosts.
by_strains <- function(rows, value, title) {
  if (!nrow(rows)) {
    return(invisible())
  }
  say("  %s", title)
  for (l in sort(unique(rows$loci))) {
    cells <- vapply(c("1", "2", "3+"), function(k) {
      x <- rows[[value]][rows$loci == l & rows$strains == k]
      if (length(x)) sprintf("%s: %.3f (%d)", k, mean(x), length(x)) else sprintf("%s: -", k)
    }, character(1))
    say("    %3d loci  %s", l, paste(cells, collapse = "   "))
  }
}
all_pairs <- do.call(rbind, pair_rows)
all_relatives <- do.call(rbind, relative_rows)
if (!is.null(all_pairs)) {
  say("by the strains in the pair's host of more strains (mean, and the number of pairs or relatives)")
  degrees <- list(
    "first degree (pedigree shared descent 0.45 to 0.55)" =
      !all_pairs$selfed & abs(all_pairs$pedigree - 0.5) < 0.05,
    "second degree (0.2 to 0.3)" = !all_pairs$selfed & abs(all_pairs$pedigree - 0.25) < 0.05,
    "selfed siblings" = all_pairs$selfed,
    "unrelated (other groups and background)" = !all_pairs$selfed & all_pairs$pedigree == 0
  )
  for (d in names(degrees)) {
    by_strains(all_pairs[degrees[[d]], ], "related", sprintf("%s, related", d))
    if (d != names(degrees)[4]) {
      by_strains(all_pairs[degrees[[d]], ], "descent", sprintf("%s, shared descent", d))
    }
  }
  by_strains(all_relatives, "grouped", "relatives, share of steps in their group")
}
writeLines(report, file.path(out_dir, sprintf("report%s.txt", suffix)))
