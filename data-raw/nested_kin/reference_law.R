# What is the founder law of a link between two related groups (ADR-0017,
# step 6, "nested kin")? Lineage A is a sibship of two parents; a member m
# of A recombines with an unrelated strain X; their offspring B1..Bn are
# siblings of each other (shared descent 0.5), of m's (0.5) and half
# relatives of A's other members (0.25). Today's model holds B as a related
# group of its own (and loses B's link to A) or as partial members of A at
# a descent share near a half (and loses B's sharing of X's alleles).
#
# This file is the oracle for that question: the mass of the founders of
# A's clones (`xa`) and B's clones (`xb`) at one locus under each
# description, by a sum over every tuple of the latent parents' alleles.
# Plain loops, for reading against, not for speed.
#
#   own           A a related group, B a related group (today's parent law)
#   member        B's clones are members of A's group (more siblings)
#   partial       B's clones are partial members of A's group at descent
#                 share kappa (today's descent shares)
#   named parent  B's group has one parent equal to clone m of A, whose
#                 founder is known, and one parent drawn from the table
#   group link    B's group has one parent that is an unsampled member of
#                 A's group, summed out with A's parents, and one parent
#                 drawn from the table
#
# In every description a member's founder is one of its group's two
# parents' alleles, chosen uniformly, or at rate `eta` (the parent mismatch
# rate, 0.02) a fresh draw from the table `p`. A partial member's is a
# parent's allele with probability kappa and otherwise a draw from the
# background table `background` (in a fit, the mean of the sites' tables).
# Alleles are 1-based. Loci are independent, so a panel's log mass is the
# sum of its loci's (`panel_log_mass`).
#
# Sourced, it defines the functions (data-raw/nested_kin/identifiability.R
# checks its faster sums against them). Run, it checks `own` and `partial`
# against the package (`founder_law_probe` and `group_parent_terms`), the
# link laws against a simulated pedigree, and the identities between the
# descriptions, and writes what it prints to <out>/reference_law_validation.txt:
#
#   Rscript data-raw/nested_kin/reference_law.R <lib> <out>

# The chance of a member's founder `x` (one or several) given its group's
# parents' alleles: a parent's, chosen uniformly, or at rate eta a fresh
# draw from the table.
member_chance <- function(x, parents, p, eta) {
  carried <- vapply(x, function(xi) mean(parents == xi), 0)
  (1 - eta) * carried + eta * p[x]
}

# The chance of a partial member's founder at descent share kappa: a
# parent's allele at that share, otherwise a draw from the background.
partial_chance <- function(x, parents, kappa, background) {
  carried <- vapply(x, function(xi) mean(parents == xi), 0)
  kappa * carried + (1 - kappa) * background[x]
}

# One related group: its two parents are independent draws from the table.
# Today's parent law (UrnFounderLaw::parents_log_mass, two parents).
mass_group <- function(p, x, eta) {
  total <- 0
  for (a1 in seq_along(p)) {
    for (a2 in seq_along(p)) {
      total <- total + p[a1] * p[a2] * prod(member_chance(x, c(a1, a2), p, eta))
    }
  }
  total
}

# own: A and B are related groups with nothing between them.
mass_own <- function(p, xa, xb, eta) {
  mass_group(p, xa, eta) * mass_group(p, xb, eta)
}

# member: B's clones are more members of A's group.
mass_member <- function(p, xa, xb, eta) {
  mass_group(p, c(xa, xb), eta)
}

# partial: B's clones are partial members of A's group at descent share
# `kappa` (one value, or one per clone of B).
mass_partial <- function(p, xa, xb, kappa, eta, background = p) {
  kappa <- rep_len(kappa, length(xb))
  total <- 0
  for (a1 in seq_along(p)) {
    for (a2 in seq_along(p)) {
      parents <- c(a1, a2)
      total <- total + p[a1] * p[a2] *
        prod(member_chance(xa, parents, p, eta)) *
        prod(partial_chance(xb, parents, kappa, background))
    }
  }
  total
}

# named parent: B's group's parents are clone `m` of A (the index into
# `xa`), whose founder is known, and a draw `u` from the table. A's clones,
# m among them, are a related group as in `own`.
mass_named_parent <- function(p, xa, xb, m, eta) {
  given_m <- 0
  for (u in seq_along(p)) {
    given_m <- given_m + p[u] * prod(member_chance(xb, c(xa[m], u), p, eta))
  }
  mass_group(p, xa, eta) * given_m
}

# group link: B's group's parents are `r`, an unsampled member of A's group
# (one of A's parents' alleles, chosen uniformly, or at rate `link_eta` a
# fresh draw), and a draw `u` from the table. No clone of A need be the
# parent. `link_eta = 0` makes r an exact recombinant of A's parents.
mass_group_link <- function(p, xa, xb, eta, link_eta = eta) {
  total <- 0
  for (a1 in seq_along(p)) {
    for (a2 in seq_along(p)) {
      in_a <- p[a1] * p[a2] * prod(member_chance(xa, c(a1, a2), p, eta))
      for (r in seq_along(p)) {
        r_given <- member_chance(r, c(a1, a2), p, link_eta)
        for (u in seq_along(p)) {
          total <- total + in_a * r_given * p[u] *
            prod(member_chance(xb, c(r, u), p, eta))
        }
      }
    }
  }
  total
}

# Two related groups with one parent in common (half sibships): the common
# parent's allele s and each group's other parent's are draws from the
# table. Not one of the descriptions asked about: the check below shows the
# group link at link_eta = 0 is this law.
mass_shared_parent <- function(p, xa, xb, eta) {
  total <- 0
  for (s in seq_along(p)) {
    for (x in seq_along(p)) {
      for (y in seq_along(p)) {
        total <- total + p[s] * p[x] * p[y] *
          prod(member_chance(xa, c(s, x), p, eta)) *
          prod(member_chance(xb, c(s, y), p, eta))
      }
    }
  }
  total
}

# A panel's log mass: `mass` (one of the functions above) at each locus,
# with `tables` a list of one table a locus and `xa`, `xb` loci x clones.
panel_log_mass <- function(mass, tables, xa, xb, ...) {
  sum(vapply(seq_along(tables), function(l) {
    log(mass(tables[[l]], xa[l, ], xb[l, ], ...))
  }, 0))
}

# --- Run as a script: the checks ---------------------------------------

if (sys.nframe() == 0L) {
  a <- commandArgs(trailingOnly = TRUE)
  if (length(a) < 2) stop("usage: reference_law.R <lib> <out>")
  library(moire, lib.loc = a[1])
  dir.create(a[2], recursive = TRUE, showWarnings = FALSE)
  report <- file.path(a[2], "reference_law_validation.txt")
  sink(report, split = TRUE)
  set.seed(1)
  eta <- 0.02
  kappas <- seq(0.1, 0.9, by = 0.1)
  # The package holds a table in single precision; rounding ours the same
  # way separates that from any difference in the law.
  as_float <- function(x) {
    readBin(writeBin(x, raw(), size = 4), "numeric", size = 4, n = length(x))
  }
  dirichlet <- function(k) { g <- rexp(k); g / sum(g) }
  cases <- list()
  for (k in c(4, 10)) {
    for (na in c(2, 4, 6)) {
      for (nb in c(1, 2, 3, 5)) {
        for (rep in 1:3) {
          p <- dirichlet(k)
          cases[[length(cases) + 1]] <- list(
            p = p, background = dirichlet(k),
            xa = sample(k, na, replace = TRUE, prob = p),
            xb = sample(k, nb, replace = TRUE, prob = p)
          )
        }
      }
    }
  }
  cat(sprintf("%d cases: tables of 4 and 10 alleles, 2 to 6 clones of A, 1 to 5 of B, eta %.2f\n\n",
              length(cases), eta))

  # 1. own against the package's parent law: founder_law_probe's log_mass
  # (which gives one founder the table's mass) and group_parent_terms'
  # `apart` (the sum over the parents).
  own_diff <- function(round_table) {
    worst <- c(probe = 0, terms = 0)
    for (case in cases) {
      p <- if (round_table) as_float(case$p) / sum(as_float(case$p)) else case$p
      for (x in list(case$xa, case$xb, c(case$xa, case$xb))) {
        ours <- log(mass_group(p, x, eta))
        probe <- moire:::founder_law_probe(case$p, x, 2L, eta)$log_mass
        terms <- moire:::group_parent_terms(
          list(case$p), matrix(x, nrow = 1), rep(1 - eta, length(x)),
          matrix(p[x], nrow = 1), eta
        )$apart
        worst <- pmax(worst, abs(c(probe, terms) - ours))
      }
    }
    worst
  }
  cat("1. own (one related group's mass) against the package, largest |difference| in log mass\n")
  d <- own_diff(FALSE)
  cat(sprintf("   tables in double:            founder_law_probe %.2e   group_parent_terms %.2e\n", d[1], d[2]))
  d <- own_diff(TRUE)
  cat(sprintf("   tables rounded to single:    founder_law_probe %.2e   group_parent_terms %.2e\n\n", d[1], d[2]))

  # 2. partial against the package: A's clones at a member's share, B's at
  # kappa, their other alleles from the table or from another background.
  partial_diff <- function(round_table, other_background) {
    worst <- c(probe = 0, terms = 0)
    for (case in cases) {
      p <- if (round_table) as_float(case$p) / sum(as_float(case$p)) else case$p
      background <- if (other_background) case$background else p
      x <- c(case$xa, case$xb)
      for (kappa in kappas) {
        shares <- c(rep(1 - eta, length(case$xa)), rep(kappa, length(case$xb)))
        fresh <- c(p[case$xa], background[case$xb])
        ours <- log(mass_partial(p, case$xa, case$xb, kappa, eta, background))
        probe <- moire:::founder_law_probe(case$p, x, 2L, eta,
                                           shares = shares, fresh = fresh)$log_mass
        terms <- moire:::group_parent_terms(
          list(case$p), matrix(x, nrow = 1), shares, matrix(fresh, nrow = 1), eta
        )$apart
        worst <- pmax(worst, abs(c(probe, terms) - ours))
      }
    }
    worst
  }
  cat("2. partial (B's clones at descent shares 0.1 to 0.9) against the package, largest |difference|\n")
  for (other in c(FALSE, TRUE)) {
    for (round_table in c(FALSE, TRUE)) {
      d <- partial_diff(round_table, other)
      cat(sprintf("   background %-18s tables %-18s founder_law_probe %.2e   group_parent_terms %.2e\n",
                  if (other) "another table," else "the group's table,",
                  if (round_table) "rounded to single:" else "in double:", d[1], d[2]))
    }
  }
  # Each clone of B at its own share.
  worst <- 0
  for (case in cases) {
    kappa <- sample(kappas, length(case$xb), replace = TRUE)
    p <- as_float(case$p) / sum(as_float(case$p))
    shares <- c(rep(1 - eta, length(case$xa)), kappa)
    fresh <- c(p[case$xa], case$background[case$xb])
    probe <- moire:::founder_law_probe(case$p, c(case$xa, case$xb), 2L, eta,
                                       shares = shares, fresh = fresh)$log_mass
    worst <- max(worst, abs(probe - log(mass_partial(p, case$xa, case$xb, kappa, eta,
                                                     case$background))))
  }
  cat(sprintf("   a share of its own for each clone of B (tables rounded to single): %.2e\n\n", worst))

  # 3. Identities between the descriptions.
  worst <- c(sum_m = 0, direction = 0, shared = 0, one_b = 0, kappa0 = 0, member = 0)
  for (case in cases) {
    p <- case$p
    xa <- case$xa
    xb <- case$xb
    link <- mass_group_link(p, xa, xb, eta)
    # The named parent summed over the founder of one more, unsampled,
    # clone of A is the group link.
    summed <- sum(vapply(seq_along(p), function(xm) {
      mass_named_parent(p, c(xa, xm), xb, length(xa) + 1, eta)
    }, 0))
    worst["sum_m"] <- max(worst["sum_m"], abs(log(summed) - log(link)))
    # The group link read the other way: A's group has a parent that is an
    # unsampled member of B's.
    worst["direction"] <- max(worst["direction"],
                              abs(log(mass_group_link(p, xb, xa, eta)) - log(link)))
    # With an exact recombinant (link_eta = 0) it is two groups sharing a
    # parent.
    worst["shared"] <- max(worst["shared"],
                           abs(log(mass_group_link(p, xa, xb, eta, link_eta = 0)) -
                                 log(mass_shared_parent(p, xa, xb, eta))))
    # One clone of B: the group link is a partial member at (1 - eta)^2 / 2.
    worst["one_b"] <- max(worst["one_b"],
                          abs(log(mass_group_link(p, xa, xb[1], eta)) -
                                log(mass_partial(p, xa, xb[1], (1 - eta)^2 / 2, eta))))
    # A descent share of 0 is a draw from the background, and of 1 - eta
    # from the table a member.
    worst["kappa0"] <- max(worst["kappa0"],
                           abs(log(mass_partial(p, xa, xb, 0, eta, case$background)) -
                                 log(mass_group(p, xa, eta)) - sum(log(case$background[xb]))))
    worst["member"] <- max(worst["member"],
                           abs(log(mass_partial(p, xa, xb, 1 - eta, eta)) -
                                 log(mass_member(p, xa, xb, eta))))
  }
  cat("3. Identities, largest |difference| in log mass over the cases\n")
  cat(sprintf("   named parent summed over an unsampled clone m of A = group link:    %.2e\n", worst["sum_m"]))
  cat(sprintf("   group link A -> B = group link B -> A (direction):                  %.2e\n", worst["direction"]))
  cat(sprintf("   group link at link_eta 0 = two groups sharing one parent:           %.2e\n", worst["shared"]))
  cat(sprintf("   group link, one clone of B = partial at (1 - eta)^2 / 2 = %.4f:    %.2e\n",
              (1 - eta)^2 / 2, worst["one_b"]))
  cat(sprintf("   partial at share 0 = own group times the background's masses:       %.2e\n", worst["kappa0"]))
  cat(sprintf("   partial at share 1 - eta, background the table = member:            %.2e\n\n", worst["member"]))

  # 4. Each description is a distribution: its masses over every set of
  # founders (3 alleles, 2 clones of A, 2 of B) sum to one.
  p <- c(0.5, 0.3, 0.2)
  background <- c(0.2, 0.2, 0.6)
  configs <- as.matrix(expand.grid(rep(list(1:3), 4)))
  over_configs <- function(mass, ...) {
    apply(configs, 1, function(x) mass(p, x[1:2], x[3:4], ...))
  }
  laws <- list(
    own = over_configs(mass_own, eta),
    member = over_configs(mass_member, eta),
    partial = over_configs(mass_partial, 0.5, eta, background),
    named = over_configs(mass_named_parent, 1, eta),
    link = over_configs(mass_group_link, eta)
  )
  cat("4. Sum of each description's masses over all 81 sets of founders (3 alleles, 2 + 2 clones)\n")
  for (name in names(laws)) cat(sprintf("   %-8s %.15f\n", name, sum(laws[[name]])))
  # The named parent read the other way: m (A's first clone) a member of
  # B's group and a parent of the group of A's other clones. Without a
  # mismatch the two are one law; with it they differ, on founders that
  # need no mismatch only a little.
  swapped <- function(e) {
    apply(configs, 1, function(x) mass_named_parent(p, x[c(1, 3, 4)], x[2], 1, e))
  }
  exact <- over_configs(mass_named_parent, 1, 0)
  possible <- exact > 0
  cat("   The named parent at m against m as a member of B's group and the parent of A's others:\n")
  cat(sprintf("     no mismatch: largest |difference| in mass %.2e (%d of 81 sets possible)\n",
              max(abs(exact - swapped(0))), sum(possible)))
  gap <- abs(log(laws$named) - log(swapped(eta)))
  cat(sprintf("     eta %.2f: largest |difference| in log mass %.3f on the possible sets, %.2f on the rest\n",
              eta, max(gap[possible]), max(gap[!possible])))

  # 5. The link laws against the pedigree itself, simulated with the
  # model's mismatch: A's clones and m from two parents, B's from m and a
  # fresh strain. With m among A's clones (the first) the founders'
  # frequencies are the named parent's masses; with m unsampled, the
  # group link's.
  draws <- 400000
  child <- function(g1, g2) {
    n <- length(g1)
    out <- ifelse(runif(n) < 0.5, g1, g2)
    fresh <- runif(n) < eta
    out[fresh] <- sample(3, sum(fresh), replace = TRUE, prob = p)
    out
  }
  strain <- function() sample(3, draws, replace = TRUE, prob = p)
  key <- function(m) (m[, 1] - 1) + 3 * (m[, 2] - 1) + 9 * (m[, 3] - 1) + 27 * (m[, 4] - 1) + 1
  simulated <- function(m_sampled) {
    p1 <- strain(); p2 <- strain(); x <- strain()
    m <- child(p1, p2)
    a1 <- if (m_sampled) m else child(p1, p2)
    a2 <- child(p1, p2)
    tabulate(key(cbind(a1, a2, child(m, x), child(m, x))), 81)
  }
  cat(sprintf("\n5. Founders' frequencies in %d simulated pedigrees against the law (chi-squared, 80 df)\n", draws))
  for (m_sampled in c(TRUE, FALSE)) {
    count <- simulated(m_sampled)
    for (name in c("named", "link", "own")) {
      expected <- laws[[name]] * draws
      stat <- sum((count - expected)^2 / expected)
      cat(sprintf("   m %-12s against %-8s largest |freq - mass| %.5f   chi-squared %9.1f   p %.3g\n",
                  if (m_sampled) "sampled," else "not sampled,", name,
                  max(abs(count / draws - laws[[name]])), stat,
                  stats::pchisq(stat, 80, lower.tail = FALSE)))
    }
  }
  sink()
  cat("written to", report, "\n")
}
