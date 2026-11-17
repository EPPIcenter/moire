# Can unlinked loci tell a link between two related groups from what the
# model has today (ADR-0017, step 6, "nested kin")? Lineage A is a sibship
# of two parents; a member m of A recombines with an unrelated strain X;
# their offspring B1..Bn are siblings of each other, of m's, and half
# relatives of A's other members. This simulates founders directly (no
# MCMC, no genotyping error, the tables known) under five truths and takes
# the log-likelihood of each description of data-raw/nested_kin/reference_law.R:
#
#   truth                       the description that is right
#   nested, m sampled           named parent (m is A's first clone)
#   nested, m not sampled       group link
#   unrelated                   own (B a sibship of two other parents)
#   siblings                    member (B's clones are more siblings of A)
#   independent half relatives  partial at 0.5 (each clone of B from another
#                               unsampled member of A and another outsider)
#
# with a sixth description, `named_rev`: A's group has a parent equal to
# a clone of B (B upstream of A, through a sampled clone). For direction
# there are two more readings, neither a description of its own: the
# group link read the other way is the same law (reference_law.R, check
# 3), and `hub_swap` takes A's first clone as a member of B's group and a
# parent of the group of A's other clones, which is the named parent at
# that clone but for the mismatch rate.
#
# Settings: 26, 50, 100 and 150 loci (the first loci of one panel of 150);
# 1, 2, 3 and 5 clones of B; 2, 4 and 6 of A; tables of 10 and of 4
# alleles, each locus's a Dirichlet(1, ..., 1) draw, new for each
# replicate. Founders are exact recombinants (SIM_ETA = 0); the
# descriptions keep the parent mismatch rate, 0.02.
#
# What is not summed out with its own prior in a description is treated
# two ways, kept apart:
#   max  the partial members' one descent share at its best level of
#        0.1 to 0.9, and the named parent at its best clone
#   sum  the share uniform over the nine levels and the named parent
#        uniform over the clones it could be (the marginal likelihood)
# The parents are summed out with the table as their prior in every
# description, so they cost nothing more. Neither column holds a prior on
# the structure itself (how likely a link, a partial member or a second
# group is before the data); `top_pen` shows the sum column with PENALTY
# (log 100) taken from the three link descriptions against today's three.
#
#   Rscript data-raw/nested_kin/identifiability.R <out> run
#   Rscript data-raw/nested_kin/identifiability.R <out> summarize
#
# REPS (500), CORES (2), SIM_ETA (0), PENALTY (log 100) and SEED (1) in the
# environment set the run. `run` writes <out>/identifiability_runs.rds, one
# row a replicate, setting and number of loci; `summarize` writes
# <out>/identifiability_summary.csv and prints the tables
# (<out>/identifiability_summary.txt).

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: identifiability.R <out> run|summarize")
out <- a[1]
stage <- a[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
env_num <- function(name, default) {
  v <- Sys.getenv(name)
  if (nzchar(v)) as.numeric(v) else default
}
reps <- env_num("REPS", 500)
cores <- env_num("CORES", 2)
sim_eta <- env_num("SIM_ETA", 0)
penalty <- env_num("PENALTY", log(100))
seed <- env_num("SEED", 1)

eta <- 0.02
kappas <- seq(0.1, 0.9, by = 0.1)
loci_grid <- c(26, 50, 100, 150)
truths <- c("nested_m", "nested", "unrelated", "siblings", "half")
truth_names <- c(nested_m = "nested, m sampled", nested = "nested, m not sampled",
                 unrelated = "unrelated", siblings = "siblings",
                 half = "independent half relatives")
right <- c(nested_m = "named", nested = "link", unrelated = "own",
           siblings = "member", half = "partial")
descriptions <- c("own", "member", "partial", "named", "link", "named_rev")
link_descriptions <- c("named", "link", "named_rev")

script_dir <- function() {
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(f)) dirname(normalizePath(f)) else "data-raw/nested_kin"
}

# --- The descriptions' masses, every locus of a panel at once -----------
#
# `P` is loci x alleles (each row a table), `XA` and `XB` loci x clones.
# The same sums as reference_law.R, as arrays over [locus, a1, a2]: with
# F_G[a1, a2] the chance of group G's clones given its parents' alleles and
# H_G[s] = sum_x p_x F_G[s, x],
#   own           (sum_s p_s H_A[s]) (sum_s p_s H_B[s])
#   member        sum p_a1 p_a2 F_A F_B
#   partial       sum p_a1 p_a2 F_A prod_j (kappa c_j / 2 + (1 - kappa) p_xj)
#   named parent  own_A H_B[x_m]
#   group link    (1 - eta) sum_s p_s H_A[s] H_B[s] + eta own_A own_B
# Returns loci x descriptions, with a column for each level of the share
# and for each clone a named parent could be.
locus_masses <- function(P, XA, XB) {
  L <- nrow(P)
  K <- ncol(P)
  second <- rep(seq_len(K), each = K)
  at <- function(M, x) M[cbind(seq_len(L), x)]
  p_first <- array(P, c(L, K, K))
  p_second <- array(P[, second], c(L, K, K))
  weight <- p_first * p_second
  # The share of the two parents carrying a clone's founder, and its
  # table mass.
  carried <- function(x) {
    E <- matrix(0, L, K)
    E[cbind(seq_len(L), x)] <- 1
    (array(E, c(L, K, K)) + array(E[, second], c(L, K, K))) / 2
  }
  carry_a <- lapply(seq_len(ncol(XA)), function(i) carried(XA[, i]))
  carry_b <- lapply(seq_len(ncol(XB)), function(j) carried(XB[, j]))
  mass_a <- lapply(seq_len(ncol(XA)), function(i) at(P, XA[, i]))
  mass_b <- lapply(seq_len(ncol(XB)), function(j) at(P, XB[, j]))
  given <- function(carry, mass, share) {
    res <- 1
    for (i in seq_along(carry)) {
      res <- res * (share * carry[[i]] + (1 - share) * mass[[i]])
    }
    res
  }
  f_a <- given(carry_a, mass_a, 1 - eta)
  f_b <- given(carry_b, mass_b, 1 - eta)
  h_a <- rowSums(f_a * p_second, dims = 2)
  h_b <- rowSums(f_b * p_second, dims = 2)
  own_a <- rowSums(P * h_a)
  own_b <- rowSums(P * h_b)
  wa <- weight * f_a
  # hub_swap: A's first clone with B's clones, a parent of A's others.
  h_rest <- rowSums(given(carry_a[-1], mass_a[-1], 1 - eta) * p_second, dims = 2)
  first <- XA[, 1]
  b_with_first <- mass_a[[1]] * ((1 - eta) * at(h_b, first) + eta * own_b)
  res <- cbind(
    own = own_a * own_b,
    member = rowSums(wa * f_b, dims = 1),
    vapply(kappas, function(k) rowSums(wa * given(carry_b, mass_b, k), dims = 1),
           numeric(L)),
    vapply(seq_len(ncol(XA)), function(m) own_a * at(h_b, XA[, m]), numeric(L)),
    link = (1 - eta) * rowSums(P * h_a * h_b) + eta * own_a * own_b,
    vapply(seq_len(ncol(XB)), function(m) own_b * at(h_a, XB[, m]), numeric(L)),
    hub_swap = b_with_first * at(h_rest, first)
  )
  colnames(res) <- c("own", "member", paste0("partial_", kappas),
                     paste0("named_", seq_len(ncol(XA))), "link",
                     paste0("named_rev_", seq_len(ncol(XB))), "hub_swap")
  res
}

# The sums above against the oracle's loops, on a few loci.
check_against_reference <- function() {
  source(file.path(script_dir(), "reference_law.R"), local = TRUE)
  worst <- 0
  for (K in c(4, 6)) {
    for (shape in list(c(2, 1), c(3, 3), c(4, 2))) {
      L <- 4
      P <- matrix(rexp(L * K), L, K)
      P <- P / rowSums(P)
      XA <- matrix(sample(K, L * shape[1], replace = TRUE), L)
      XB <- matrix(sample(K, L * shape[2], replace = TRUE), L)
      fast <- locus_masses(P, XA, XB)
      for (l in seq_len(L)) {
        p <- P[l, ]
        xa <- XA[l, ]
        xb <- XB[l, ]
        slow <- c(
          mass_own(p, xa, xb, eta), mass_member(p, xa, xb, eta),
          vapply(kappas, function(k) mass_partial(p, xa, xb, k, eta), 0),
          vapply(seq_along(xa), function(m) mass_named_parent(p, xa, xb, m, eta), 0),
          mass_group_link(p, xa, xb, eta),
          vapply(seq_along(xb), function(m) mass_named_parent(p, xb, xa, m, eta), 0),
          mass_named_parent(p, c(xa[1], xb), xa[-1], 1, eta)
        )
        worst <- max(worst, abs(log(fast[l, ]) - log(slow)))
      }
    }
  }
  if (worst > 1e-10) stop("the panel sums differ from reference_law.R by ", worst)
  worst
}

# --- Founders under each truth ------------------------------------------

strain <- function(P) {
  cumulative <- P %*% upper.tri(diag(ncol(P)), diag = TRUE)
  1L + as.integer(rowSums(runif(nrow(P)) > cumulative[, -ncol(P), drop = FALSE]))
}
# A recombinant of two genomes: one's allele at each locus, chosen
# uniformly, or at rate SIM_ETA a fresh draw.
child <- function(g1, g2, P) {
  res <- ifelse(runif(length(g1)) < 0.5, g1, g2)
  if (sim_eta > 0) {
    fresh <- runif(length(g1)) < sim_eta
    res[fresh] <- strain(P)[fresh]
  }
  res
}
children <- function(n, g1, g2, P) {
  vapply(seq_len(n), function(i) child(g1, g2, P), integer(nrow(P)))
}
simulate_founders <- function(truth, P, na, nb) {
  p1 <- strain(P)
  p2 <- strain(P)
  XA <- children(na, p1, p2, P)
  XB <- switch(truth,
    nested_m = children(nb, XA[, 1], strain(P), P),
    nested = children(nb, child(p1, p2, P), strain(P), P),
    unrelated = children(nb, strain(P), strain(P), P),
    siblings = children(nb, p1, p2, P),
    half = vapply(seq_len(nb), function(j) child(child(p1, p2, P), strain(P), P),
                  integer(nrow(P)))
  )
  list(XA = XA, XB = XB)
}

# --- run ----------------------------------------------------------------

log_mean_exp <- function(x) {
  m <- max(x)
  m + log(mean(exp(x - m)))
}

one_setting <- function(task) {
  set.seed(seed * 100000 + task$id)
  L <- max(loci_grid)
  rows <- vector("list", reps)
  for (r in seq_len(reps)) {
    P <- matrix(rexp(L * task$K), L, task$K)
    P <- P / rowSums(P)
    f <- simulate_founders(task$truth, P, task$na, task$nb)
    cum <- apply(log(locus_masses(P, f$XA, f$XB)), 2, cumsum)[loci_grid, , drop = FALSE]
    cols <- colnames(cum)
    partial <- cum[, startsWith(cols, "partial_"), drop = FALSE]
    named <- cum[, grepl("^named_[0-9]", cols), drop = FALSE]
    named_rev <- cum[, startsWith(cols, "named_rev_"), drop = FALSE]
    rows[[r]] <- data.frame(
      truth = task$truth, K = task$K, na = task$na, nb = task$nb,
      loci = loci_grid, rep = r,
      own = cum[, "own"], member = cum[, "member"],
      partial_max = apply(partial, 1, max),
      partial_sum = apply(partial, 1, log_mean_exp),
      kappa_hat = kappas[apply(partial, 1, which.max)],
      named_max = apply(named, 1, max),
      named_sum = apply(named, 1, log_mean_exp),
      named_first = named[, 1],
      named_best = apply(named, 1, which.max),
      link = cum[, "link"],
      named_rev_max = apply(named_rev, 1, max),
      named_rev_sum = apply(named_rev, 1, log_mean_exp),
      hub_swap = cum[, "hub_swap"]
    )
  }
  do.call(rbind, rows)
}

if (stage == "run") {
  set.seed(seed)
  cat(sprintf("panel sums against reference_law.R: largest |difference| in log mass %.1e\n",
              check_against_reference()))
  tasks <- expand.grid(truth = truths, K = c(10, 4), na = c(2, 4, 6),
                       nb = c(1, 2, 3, 5), stringsAsFactors = FALSE)
  tasks <- lapply(seq_len(nrow(tasks)), function(i) c(as.list(tasks[i, ]), id = i))
  started <- Sys.time()
  res <- parallel::mclapply(tasks, one_setting, mc.cores = cores, mc.preschedule = FALSE)
  failed <- vapply(res, inherits, TRUE, "try-error")
  if (any(failed)) stop("settings failed: ", paste(which(failed), collapse = " "))
  runs <- do.call(rbind, res)
  rownames(runs) <- NULL
  attr(runs, "settings") <- list(reps = reps, sim_eta = sim_eta, eta = eta, seed = seed)
  saveRDS(runs, file.path(out, "identifiability_runs.rds"))
  cat(sprintf("%d settings, %d replicates each, %.1f minutes: %s\n", length(tasks), reps,
              as.numeric(difftime(Sys.time(), started, units = "mins")),
              file.path(out, "identifiability_runs.rds")))
}

# --- summarize ----------------------------------------------------------

if (stage == "summarize") {
  runs <- readRDS(file.path(out, "identifiability_runs.rds"))
  settings <- attr(runs, "settings")
  # Each description's log-likelihood, with what is not summed out at its
  # best (`max`) or summed (`sum`).
  ll <- function(d, how) {
    cbind(own = d$own, member = d$member,
          partial = d[[paste0("partial_", how)]], named = d[[paste0("named_", how)]],
          link = d$link, named_rev = d[[paste0("named_rev_", how)]])
  }
  top <- function(m, true) m[, true] > apply(m[, colnames(m) != true, drop = FALSE], 1, max)
  groups <- split(runs, list(runs$truth, runs$K, runs$na, runs$nb, runs$loci), drop = TRUE)
  summary <- do.call(rbind, lapply(groups, function(d) {
    truth <- d$truth[1]
    true <- right[[truth]]
    s <- ll(d, "sum")
    x <- ll(d, "max")
    handicap <- ifelse(colnames(s) %in% link_descriptions, penalty, 0)
    pen <- sweep(s, 2, handicap)
    rivals <- setdiff(descriptions, true)
    row <- data.frame(truth = truth, K = d$K[1], na = d$na[1], nb = d$nb[1],
                      loci = d$loci[1], reps = nrow(d), true = true)
    for (rival in descriptions) {
      row[[paste0("diff_", rival)]] <- if (rival == true) NA else mean(s[, true] - s[, rival])
      row[[paste0("se_", rival)]] <- if (rival == true) NA else
        sd(s[, true] - s[, rival]) / sqrt(nrow(d))
      row[[paste0("beats_", rival)]] <- if (rival == true) NA else mean(s[, true] > s[, rival])
      row[[paste0("maxdiff_", rival)]] <- if (rival == true) NA else mean(x[, true] - x[, rival])
    }
    row$top_sum <- mean(top(s, true))
    row$top_max <- mean(top(x, true))
    row$top_pen <- mean(top(pen, true))
    row$kappa_hat <- mean(d$kappa_hat)
    row$cost_kappa <- mean(d$partial_max - d$partial_sum)
    row$cost_named <- mean(d$named_max - d$named_sum)
    # The named parent: how often the best clone is the first (m, when it
    # is sampled), and the first clone's named parent against the link.
    row$first_is_best <- mean(d$named_best == 1)
    row$first_minus_link <- mean(d$named_first - d$link)
    row$first_beats_link <- mean(d$named_first > d$link)
    row$link_minus_named_max <- mean(d$link - d$named_max)
    row$link_beats_named_max <- mean(d$link > d$named_max)
    row$named_minus_rev <- mean(d$named_sum - d$named_rev_sum)
    row$named_beats_rev <- mean(d$named_sum > d$named_rev_sum)
    row$named_max_minus_rev_max <- mean(d$named_max - d$named_rev_max)
    row$named_max_beats_rev_max <- mean(d$named_max > d$named_rev_max)
    row$first_minus_swap <- mean(d$named_first - d$hub_swap)
    row$first_abs_swap <- mean(abs(d$named_first - d$hub_swap))
    row$first_beats_swap <- mean(d$named_first > d$hub_swap)
    # Which rival is highest when the right description is not.
    winner <- colnames(s)[apply(s, 1, which.max)]
    wrong <- winner[winner != true]
    row$usual_winner <- if (length(wrong)) names(which.max(table(wrong))) else ""
    row
  }))
  summary <- summary[order(match(summary$truth, truths), -summary$K, summary$na,
                           summary$nb, summary$loci), ]
  rownames(summary) <- NULL
  utils::write.csv(summary, file.path(out, "identifiability_summary.csv"), row.names = FALSE)

  sink(file.path(out, "identifiability_summary.txt"), split = TRUE)
  cat(sprintf("%d replicates a setting, founders' mismatch %.2f, the descriptions' %.2f, penalty %.2f\n",
              settings$reps, settings$sim_eta, settings$eta, penalty))
  cat("Columns: the mean over replicates of the right description's log-likelihood less each rival's\n")
  cat("(sum: the share uniform on 0.1 to 0.9 and the named parent uniform over the clones), then the\n")
  cat("share of replicates in which the right description is the highest of the six: top_sum, top_max\n")
  cat("(share and named parent at their best) and top_pen (sum, the link descriptions less the penalty);\n")
  cat("else: the rival most often highest (sum) when the right description is not.\n")
  for (truth in truths) {
    d <- summary[summary$truth == truth, ]
    rivals <- setdiff(descriptions, right[[truth]])
    cat(sprintf("\n== %s: %s is right ==\n", truth_names[[truth]], right[[truth]]))
    cat(sprintf("%3s %3s %3s %5s |%s | %7s %7s %7s  %s\n", "K", "nA", "nB", "loci",
                paste(sprintf("%10s", rivals), collapse = ""), "top_sum", "top_max", "top_pen",
                "else"))
    for (i in seq_len(nrow(d))) {
      cat(sprintf("%3d %3d %3d %5d |%s | %7.3f %7.3f %7.3f  %s\n", d$K[i], d$na[i], d$nb[i], d$loci[i],
                  paste(sprintf("%10.2f", unlist(d[i, paste0("diff_", rivals)])), collapse = ""),
                  d$top_sum[i], d$top_max[i], d$top_pen[i], d$usual_winner[i]))
    }
  }

  # Is m the parent, or only a member of A?
  cat("\n== Named parent against group link ==\n")
  cat("nested, m sampled: the named parent at m less the group link, how often it is higher, and how\n")
  cat("often m is the clone of A with the highest named-parent likelihood.\n")
  cat("nested, m not sampled: the group link less the named parent at its best clone, how often higher.\n")
  cat(sprintf("%3s %3s %3s %5s | %10s %7s %9s | %10s %7s\n", "K", "nA", "nB", "loci",
              "m - link", "higher", "m is best", "link - best", "higher"))
  with_m <- summary[summary$truth == "nested_m", ]
  without <- summary[summary$truth == "nested", ]
  for (i in seq_len(nrow(with_m))) {
    cat(sprintf("%3d %3d %3d %5d | %10.2f %7.3f %9.3f | %10.2f %7.3f\n", with_m$K[i], with_m$na[i],
                with_m$nb[i], with_m$loci[i], with_m$first_minus_link[i],
                with_m$first_beats_link[i], with_m$first_is_best[i],
                without$link_minus_named_max[i], without$link_beats_named_max[i]))
  }

  # Direction.
  cat("\n== Direction, nested with m sampled ==\n")
  cat("The group link is the same law both ways. With m sampled, two other readings of B upstream:\n")
  cat("  swap  m a member of B's group and a parent of A's other clones (the named parent at m but\n")
  cat("        for the mismatch rate): named at m less swap, its mean size, how often named is higher\n")
  cat("  rev   a clone of B named as a parent of A's group (sum: each uniform over its group's\n")
  cat("        clones): named less rev, how often higher\n")
  cat(sprintf("%3s %3s %3s %5s | %8s %8s %6s | %8s %6s\n", "K", "nA", "nB", "loci",
              "m - swap", "|.|", "higher", "- rev", "higher"))
  for (i in seq_len(nrow(with_m))) {
    cat(sprintf("%3d %3d %3d %5d | %8.2f %8.2f %6.3f | %8.2f %6.3f\n",
                with_m$K[i], with_m$na[i], with_m$nb[i], with_m$loci[i],
                with_m$first_minus_swap[i], with_m$first_abs_swap[i], with_m$first_beats_swap[i],
                with_m$named_minus_rev[i], with_m$named_beats_rev[i]))
  }

  cat("\n== What the share and the named parent cost when summed (max less sum), and the share read ==\n")
  cat(sprintf("%-28s %3s %3s %3s %5s | %10s %10s %9s\n", "truth", "K", "nA", "nB", "loci",
              "share", "named", "kappa_hat"))
  show <- summary[summary$na == 4 & summary$loci %in% c(26, 150) & summary$nb %in% c(1, 3), ]
  for (i in seq_len(nrow(show))) {
    cat(sprintf("%-28s %3d %3d %3d %5d | %10.2f %10.2f %9.2f\n", truth_names[[show$truth[i]]],
                show$K[i], show$na[i], show$nb[i], show$loci[i], show$cost_kappa[i],
                show$cost_named[i], show$kappa_hat[i]))
  }
  sink()
}
