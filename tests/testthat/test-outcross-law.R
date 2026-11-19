# The parent law with outcrosses (ADR-0017, step 8): partial members of a
# related group that share one outsider parent and one side of the group's
# parents. Checked against direct sums over every parents' alleles, every
# side and every outsider allele.

# The package holds a table in single precision and normalises it in double;
# the sums below take it the same way.
as_float <- function(x) {
  readBin(writeBin(x, raw(), size = 4), "numeric", size = 4, n = length(x))
}
norm_float <- function(table) as_float(table) / sum(as_float(table))

# log mass of founders `x` of one group of M parents with table `p`
# (normalised): a member (outcross 0, share 1 - eta) is a parent's allele,
# chosen uniformly, or at rate eta a draw from p; a partial member (outcross
# 0, another share) a parent's allele at its share, otherwise a draw from
# the background `q`; an outcross (founders of one positive id) shares an
# outsider's allele X, drawn from q, and a side u, one of the parents chosen
# uniformly, each founder being u's allele or X's, chosen uniformly, or at
# rate eta a draw from p and q equally (the parent law's second version).
outcross_g <- function(xc, u, X, p, q, eta) {
  (1 - eta) * ((u == xc) + (X == xc)) / 2 + eta * (p[xc] + q[xc]) / 2
}
outcross_G <- function(xs, u, p, q, eta) {
  sum(vapply(seq_along(q), function(X) q[X] * prod(outcross_g(xs, u, X, p, q, eta)), 0))
}
brute_mass <- function(p, q, x, eta, shares = rep(1 - eta, length(x)),
                       outcross = rep(0L, length(x)), M = 2) {
  member <- outcross == 0 & shares == 1 - eta
  partial <- outcross == 0 & !member
  ids <- unique(outcross[outcross > 0])
  tuples <- as.matrix(expand.grid(rep(list(seq_along(p)), M)))
  log(sum(apply(tuples, 1, function(par) {
    carried <- vapply(x, function(xi) mean(par == xi), 0)
    f <- prod(p[par]) *
      prod(((1 - eta) * carried + eta * p[x])[member]) *
      prod((shares * carried + (1 - shares) * q[x])[partial])
    for (s in ids) {
      xs <- x[outcross == s]
      f <- f * mean(vapply(par, function(u) outcross_G(xs, u, p, q, eta), 0))
    }
    f
  })))
}
# The same were the parents one genome P.
brute_one_parent <- function(p, q, x, eta, shares, outcross) {
  out <- outcross > 0
  fresh <- ifelse(shares == 1 - eta, p[x], q[x])
  ids <- unique(outcross[out])
  log(sum(vapply(seq_along(p), function(P) {
    f <- p[P] * prod((shares * (P == x) + (1 - shares) * fresh)[!out])
    for (s in ids) f <- f * outcross_G(x[outcross == s], P, p, q, eta)
    f
  }, 0)))
}
# The probe, fresh masses from p for members and from q for the rest.
probe <- function(table, q, x, eta, shares = rep(1 - eta, length(x)),
                  outcross = rep(0L, length(x)), M = 2L, ...) {
  p <- norm_float(table)
  member <- outcross == 0 & shares == 1 - eta
  fresh <- ifelse(member, p[x], q[x])
  moire:::founder_law_probe(table, x, M, eta, shares = shares, fresh = fresh,
                            outcross = as.integer(outcross), ...)
}

table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
other <- c(0.1, 0.15, 0.3, 0.3, 0.15)
eta <- 0.03

cases <- list(
  # members and an outcross of 2, of 3
  list(x = c(1L, 2L, 1L, 3L, 4L), outcross = c(0, 0, 0, 1, 1)),
  list(x = c(1L, 2L, 2L, 1L, 3L, 4L), outcross = c(0, 0, 0, 2, 2, 2)),
  # two outcrosses in one group
  list(x = c(1L, 2L, 1L, 3L, 2L, 4L, 4L), outcross = c(0, 0, 3, 3, 0, 5, 5)),
  # alongside partial members at assorted shares
  list(x = c(1L, 2L, 3L, 5L, 1L, 4L, 2L), outcross = c(0, 0, 0, 0, 1, 1, 0),
       shares = c(1 - eta, 1 - eta, 0.3, 0.7, 0.5, 0.5, 0.1)),
  # an outcross founder's allele shown by no other founder
  list(x = c(1L, 2L, 1L, 5L, 2L), outcross = c(0, 0, 0, 1, 1)),
  # repeated alleles within an outcross
  list(x = c(2L, 3L, 4L, 4L, 4L), outcross = c(0, 0, 1, 1, 1)),
  list(x = c(2L, 3L, 2L, 4L, 2L, 4L), outcross = c(0, 0, 1, 1, 1, 1)),
  # an outcross and no members
  list(x = c(3L, 5L), outcross = c(1, 1)),
  list(x = c(1L, 3L, 3L), outcross = c(0, 4, 4), shares = c(0.6, 0.2, 0.2))
)
with_shares <- function(case) {
  if (is.null(case$shares)) rep(1 - eta, length(case$x)) else case$shares
}

test_that("an outcross's mass is the direct sum over parents, side and outsider", {
  for (q_table in list(other, table)) {
    q <- if (identical(q_table, table)) norm_float(table) else q_table
    for (case in cases) {
      for (M in 2:3) {
        shares <- with_shares(case)
        res <- probe(table, q, case$x, eta, shares, case$outcross, M = M)
        expected <- brute_mass(norm_float(table), q, case$x, eta, shares, case$outcross, M)
        expect_equal(res$log_mass, expected, tolerance = 1e-10)
        expect_equal(res$log_mass_alone, expected, tolerance = 1e-10)
      }
    }
  }
  # Four alleles, another eta.
  four <- c(0.55, 0.25, 0.15, 0.05)
  q4 <- c(0.2, 0.2, 0.2, 0.4)
  x <- c(1L, 1L, 2L, 3L, 4L, 4L, 1L)
  outcross <- c(0, 0, 0, 1, 1, 2, 2)
  expect_equal(probe(four, q4, x, 0.1, outcross = outcross)$log_mass,
               brute_mass(norm_float(four), q4, x, 0.1, outcross = outcross),
               tolerance = 1e-10)
})

test_that("an outcross of one founder is a partial member at (1 - eta) / 2 when its outsider is local", {
  # With q = p a mismatched allele is p's, so the founder takes a parent's
  # allele at (1 - eta) / 2 and p's otherwise. With another q it takes p's
  # at eta / 2 besides, so it is no partial member (the law's second
  # version weighs the two origins a half each instead).
  p <- norm_float(table)
  for (M in 2:3) {
    for (x in list(c(1L, 2L, 3L), c(1L, 2L, 5L), c(1L, 1L, 1L))) {
      as_outcross <- probe(table, p, x, eta, outcross = c(0, 0, 1), M = M)
      as_partial <- probe(table, p, x, eta, shares = c(1 - eta, 1 - eta, (1 - eta) / 2), M = M)
      expect_equal(as_outcross$log_mass, as_partial$log_mass, tolerance = 1e-12)
      expect_equal(as_outcross$predictive, as_partial$predictive, tolerance = 1e-12)
    }
  }
})

# With q = p a group of members A and an outcross B is two groups that share
# a parent (data-raw/nested_kin/reference_law.R): sum_s p_s H_A(s) H_B(s),
# H_G(s) = sum_y p_y prod_(c in G) f(x_c | s, y). The outcross's side is an
# exact recombinant of A's parents, so the two agree exactly; the group
# link, whose shared parent is a member of A with its own mismatch, is
# (1 - eta) of this plus eta times A and B as groups apart.
member_f <- function(xs, parents, p, eta) {
  vapply(xs, function(xi) (1 - eta) * mean(parents == xi) + eta * p[xi], 0)
}
H <- function(xs, s, p, eta) {
  sum(vapply(seq_along(p), function(y) p[y] * prod(member_f(xs, c(s, y), p, eta)), 0))
}
group_mass <- function(xs, p, eta) sum(vapply(seq_along(p), function(s) p[s] * H(xs, s, p, eta), 0))
group_link <- function(xa, xb, p, eta) {
  total <- 0
  for (a1 in seq_along(p)) for (a2 in seq_along(p)) {
    in_a <- p[a1] * p[a2] * prod(member_f(xa, c(a1, a2), p, eta))
    for (r in seq_along(p)) {
      r_given <- member_f(r, c(a1, a2), p, eta)
      for (u in seq_along(p)) {
        total <- total + in_a * r_given * p[u] * prod(member_f(xb, c(r, u), p, eta))
      }
    }
  }
  total
}

test_that("with q = p an outcross is a group sharing one parent with the members", {
  p <- norm_float(table)
  for (xs in list(list(a = c(1L, 2L, 1L), b = c(3L, 4L)),
                  list(a = c(1L, 2L), b = c(2L, 5L, 5L)),
                  list(a = c(3L, 3L, 4L, 1L), b = c(1L, 1L, 2L)))) {
    x <- c(xs$a, xs$b)
    outcross <- rep(c(0L, 1L), c(length(xs$a), length(xs$b)))
    res <- probe(table, p, x, eta, outcross = outcross)
    shared <- sum(vapply(seq_along(p), function(s) {
      p[s] * H(xs$a, s, p, eta) * H(xs$b, s, p, eta)
    }, 0))
    expect_equal(res$log_mass, log(shared), tolerance = 1e-10)
    expect_equal(log(group_link(xs$a, xs$b, p, eta)),
                 log((1 - eta) * exp(res$log_mass) +
                       eta * group_mass(xs$a, p, eta) * group_mass(xs$b, p, eta)),
                 tolerance = 1e-10)
  }
})

test_that("the predictive with an outcross is the ratio of masses and sums to one", {
  for (q in list(other, norm_float(table))) {
    for (case in cases) {
      for (M in 2:3) {
        shares <- with_shares(case)
        res <- probe(table, q, case$x, eta, shares, case$outcross, M = M)
        expect_equal(sum(res$predictive), 1, tolerance = 1e-10)
        base <- brute_mass(norm_float(table), q, case$x, eta, shares, case$outcross, M)
        ratio <- vapply(seq_along(table), function(a) {
          exp(brute_mass(norm_float(table), q, c(case$x, a), eta, c(shares, 1 - eta),
                         c(case$outcross, 0), M) - base)
        }, 0)
        expect_equal(res$predictive, ratio, tolerance = 1e-10)
      }
    }
  }
})

test_that("the two readings of two parents take outcrosses: one genome and apart", {
  tables <- list(table, c(0.5, 0.3, 0.2), c(0.35, 0.3, 0.2, 0.15))
  backgrounds <- list(other, c(0.2, 0.2, 0.6), c(0.1, 0.4, 0.1, 0.4))
  founders <- rbind(c(1L, 2L, 1L, 3L, 4L, 5L), c(1L, 1L, 2L, 3L, 2L, 3L),
                    c(4L, 1L, 2L, 2L, 3L, 1L))
  shares <- c(1 - eta, 1 - eta, 0.4, 0.5, 0.5, 1 - eta)
  # Two outcrosses, one, and with q = p.
  for (outcross in list(c(0L, 0L, 0L, 1L, 1L, 0L), c(0L, 2L, 2L, 1L, 1L, 0L))) {
    for (l in seq_along(tables)) {
      p <- norm_float(tables[[l]])
      for (q in list(backgrounds[[l]], p)) {
        res <- probe(tables[[l]], q, founders[l, ], eta, shares, outcross)
        expect_equal(res$alike, brute_one_parent(p, q, founders[l, ], eta, shares, outcross),
                     tolerance = 1e-10)
        expect_equal(res$apart, brute_mass(p, q, founders[l, ], eta, shares, outcross),
                     tolerance = 1e-10)
      }
    }
  }
})

# The law at parent likeness h (parent law, second version, (c)): the
# parents are one genome with chance h, separate draws otherwise.
brute_mixed <- function(h, p, q, x, eta, shares, outcross) {
  log(h * exp(brute_one_parent(p, q, x, eta, shares, outcross)) +
        (1 - h) * exp(brute_mass(p, q, x, eta, shares, outcross)))
}

test_that("at a parent likeness the mass mixes the readings, with shares and outcrosses", {
  for (q_table in list(other, table)) {
    q <- if (identical(q_table, table)) norm_float(table) else q_table
    for (case in cases) {
      shares <- with_shares(case)
      for (h in c(0.3, 0.8, 1)) {
        res <- probe(table, q, case$x, eta, shares, case$outcross, likeness = h)
        expected <- brute_mixed(h, norm_float(table), q, case$x, eta, shares, case$outcross)
        expect_equal(res$log_mass, expected, tolerance = 1e-10)
        expect_equal(res$log_mass_alone, expected, tolerance = 1e-10)
      }
      # At 0 it is the law of separate parents, to the bit.
      expect_identical(probe(table, q, case$x, eta, shares, case$outcross, likeness = 0),
                       probe(table, q, case$x, eta, shares, case$outcross))
    }
  }
})

test_that("at a parent likeness the predictive is the ratio of mixed masses", {
  for (q in list(other, norm_float(table))) {
    for (case in cases) {
      shares <- with_shares(case)
      p <- norm_float(table)
      for (h in c(0.3, 1)) {
        # A member, and a partial member at 0.4 whose other alleles are q's.
        member <- case$outcross == 0 & shares == 1 - eta
        res <- moire:::founder_law_probe(table, case$x, 2L, eta, shares = shares,
                                         fresh = ifelse(member, p[case$x], q[case$x]),
                                         outcross = as.integer(case$outcross),
                                         likeness = h, share = 0.4, share_fresh = q)
        expect_equal(sum(res$predictive), 1, tolerance = 1e-10)
        base <- brute_mixed(h, p, q, case$x, eta, shares, case$outcross)
        for (share in c(1 - eta, 0.4)) {
          ratio <- vapply(seq_along(table), function(a) {
            exp(brute_mixed(h, p, q, c(case$x, a), eta, c(shares, share),
                            c(case$outcross, 0)) - base)
          }, 0)
          got <- if (share == 0.4) res$share_predictive else res$predictive
          expect_equal(got, ratio, tolerance = 1e-10)
        }
      }
    }
  }
})

test_that("a single founder's mass does not read the parent likeness", {
  p <- norm_float(table)
  for (x in 1:5) {
    for (share in c(1 - eta, 0.3)) {
      fresh <- if (share == 1 - eta) p[x] else other[x]
      masses <- vapply(c(0, 0.4, 1), function(h) {
        moire:::founder_law_probe(table, x, 2L, eta, shares = share, fresh = fresh,
                                  likeness = h)$log_mass
      }, 0)
      expect_identical(masses, rep(masses[1], 3))
      expect_equal(masses[1], log(share * p[x] + (1 - share) * fresh), tolerance = 1e-12)
    }
  }
  # Its predictive of a second founder does: two founders' mass.
  pair <- function(h) {
    moire:::founder_law_probe(table, 2L, 2L, eta, likeness = h)$predictive
  }
  expect_gt(pair(1)[2], pair(0)[2])
})

test_that("with no outcross the law is identical to the call without one", {
  for (M in c(0L, 2L, 3L)) {
    for (x in list(1L, c(1L, 2L), c(1L, 2L, 1L, 4L), c(5L, 4L, 3L, 2L, 1L, 1L))) {
      none <- rep(0L, length(x))
      expect_identical(moire:::founder_law_probe(table, x, M, eta, outcross = none),
                       moire:::founder_law_probe(table, x, M, eta))
      shares <- c(1 - eta, 0.4, 0.7, 1 - eta, 0.2, 1 - eta)[seq_along(x)]
      fresh <- other[x]
      expect_identical(
        moire:::founder_law_probe(table, x, M, eta, shares = shares, share = 0.3,
                                  fresh = fresh, share_fresh = other, outcross = none),
        moire:::founder_law_probe(table, x, M, eta, shares = shares, share = 0.3,
                                  fresh = fresh, share_fresh = other)
      )
    }
  }
})

test_that("an outcross under the urn is an error", {
  expect_error(moire:::founder_law_probe(table, c(1L, 2L), 0L, 0, drift = 0.4,
                                         outcross = c(1L, 1L)),
               "an outcross needs the parent law")
})
