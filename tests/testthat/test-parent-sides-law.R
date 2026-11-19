# The parent law with a side on each clone (parent law, second version,
# (b)): with two parents a clone at side m takes parent m's allele at every
# locus, at side * a parent chosen afresh at each. Checked against direct
# sums over both parents' alleles, every outcross's outsider and, with a
# parent likeness, both readings of the parents.

as_float <- function(x) {
  readBin(writeBin(x, raw(), size = 4), "numeric", size = 4, n = length(x))
}
norm_float <- function(table) as_float(table) / sum(as_float(table))

# A founder's chance of allele xc given the parents' alleles `par` and its
# side: parent `side`'s at side 1 or 2, a parent's chosen uniformly at 0.
carried_at <- function(xc, par, side) {
  if (side == 0) mean(par == xc) else as.numeric(par[side] == xc)
}
side_g <- function(xc, u, X, p, q, eta) {
  (1 - eta) * ((u == xc) + (X == xc)) / 2 + eta * (p[xc] + q[xc]) / 2
}
side_G <- function(xs, u, p, q, eta) {
  sum(vapply(seq_along(q), function(X) q[X] * prod(side_g(xs, u, X, p, q, eta)), 0))
}
# The founders' mass with the parents apart (`par` two draws from p) or
# alike (one draw, both parents equal). A member (share 1 - eta, outcross 0)
# has its other alleles from p, the rest from q; an outcross takes G at its
# side's parent, or the mean over the parents at side *.
brute_sides <- function(p, q, x, eta, sides, shares = rep(1 - eta, length(x)),
                        outcross = rep(0L, length(x)), alike = FALSE) {
  member <- outcross == 0 & shares == 1 - eta
  ids <- unique(outcross[outcross > 0])
  tuples <- if (alike) {
    cbind(seq_along(p), seq_along(p))
  } else {
    as.matrix(expand.grid(seq_along(p), seq_along(p)))
  }
  sum(apply(tuples, 1, function(par) {
    f <- if (alike) p[par[1]] else prod(p[par])
    for (i in which(outcross == 0)) {
      fresh <- if (member[i]) p[x[i]] else q[x[i]]
      f <- f * (shares[i] * carried_at(x[i], par, sides[i]) + (1 - shares[i]) * fresh)
    }
    for (s in ids) {
      at <- outcross == s
      side <- sides[which(at)[1]]
      us <- if (side == 0) par else par[side]
      f <- f * mean(vapply(us, function(u) side_G(x[at], u, p, q, eta), 0))
    }
    f
  }))
}
brute_mixed <- function(p, q, x, eta, sides, h = 0, ...) {
  apart <- brute_sides(p, q, x, eta, sides, ...)
  if (h == 0) {
    return(log(apart))
  }
  log(h * brute_sides(p, q, x, eta, sides, alike = TRUE, ...) + (1 - h) * apart)
}
# (`founder_shares`, not `shares`, which `share` in `...` would match.)
probe_sides <- function(table, q, x, eta, sides,
                        founder_shares = rep(1 - eta, length(x)),
                        outcross = rep(0L, length(x)), h = 0, ...) {
  p <- norm_float(table)
  member <- outcross == 0 & founder_shares == 1 - eta
  fresh <- ifelse(member, p[x], q[x])
  moire:::founder_law_probe(table, x, 2L, eta, shares = founder_shares, fresh = fresh,
                            outcross = as.integer(outcross), likeness = h,
                            sides = as.integer(sides), ...)
}

table <- c(0.4, 0.25, 0.2, 0.1, 0.05)
other <- c(0.1, 0.15, 0.3, 0.3, 0.15)
eta <- 0.03

side_cases <- list(
  # a sampled parent and its offspring
  list(x = c(1L, 2L, 1L), sides = c(1, 0, 0)),
  # both parents sampled, with two offspring
  list(x = c(1L, 2L, 1L, 2L), sides = c(1, 2, 0, 0)),
  # half siblings through one parent and through opposite parents
  list(x = c(1L, 3L, 1L, 4L), sides = c(0, 0, 1, 1), shares = c(0.97, 0.97, 0.5, 0.5)),
  list(x = c(1L, 3L, 1L, 4L), sides = c(0, 0, 1, 2), shares = c(0.97, 0.97, 0.5, 0.5)),
  # a parent and its offspring by an outsider at one side
  list(x = c(2L, 2L, 5L, 2L), sides = c(2, 0, 2, 0), shares = c(0.97, 0.97, 0.4, 0.97)),
  # an outcross at side 1 beside members and a partial member at side 2
  list(x = c(1L, 2L, 3L, 1L, 4L, 2L), sides = c(0, 0, 2, 1, 1, 0),
       shares = c(0.97, 0.97, 0.6, NA, NA, 0.97), outcross = c(0, 0, 0, 1, 1, 0)),
  # two outcrosses at opposite sides
  list(x = c(1L, 2L, 1L, 3L, 2L, 4L), sides = c(0, 0, 1, 1, 2, 2),
       shares = c(0.97, 0.97, NA, NA, NA, NA), outcross = c(0, 0, 3, 3, 5, 5)),
  # every side * (the law before sides)
  list(x = c(1L, 2L, 1L, 3L, 4L), sides = c(0, 0, 0, 0, 0),
       shares = c(0.97, 0.97, 0.3, NA, NA), outcross = c(0, 0, 0, 1, 1))
)
fill_shares <- function(case) {
  shares <- if (is.null(case$shares)) rep(1 - eta, length(case$x)) else case$shares
  # An outcross's founders do not read their share.
  shares[is.na(shares)] <- 0.5
  shares
}
case_outcross <- function(case) {
  if (is.null(case$outcross)) rep(0L, length(case$x)) else case$outcross
}

test_that("with sides the mass is the direct sum over the parents, apart and alike", {
  p <- norm_float(table)
  for (case in side_cases) {
    shares <- fill_shares(case)
    outcross <- case_outcross(case)
    for (h in c(0, 0.35)) {
      res <- probe_sides(table, other, case$x, eta, case$sides, shares, outcross, h = h)
      want <- brute_mixed(p, other, case$x, eta, case$sides, h = h, shares = shares,
                          outcross = outcross)
      expect_equal(res$log_mass, want, tolerance = 1e-6)
      expect_equal(res$log_mass_alone, want, tolerance = 1e-6)
      # The two readings: sides enter apart only.
      expect_equal(res$apart, log(brute_sides(p, other, case$x, eta, case$sides,
                                              shares = shares, outcross = outcross)),
                   tolerance = 1e-6)
      expect_equal(res$alike, log(brute_sides(p, other, case$x, eta, case$sides,
                                              shares = shares, outcross = outcross,
                                              alike = TRUE)),
                   tolerance = 1e-6)
    }
  }
})

test_that("the predictive at each side is the ratio of masses with one more founder there", {
  p <- norm_float(table)
  for (case in side_cases) {
    shares <- fill_shares(case)
    outcross <- case_outcross(case)
    for (h in c(0, 0.6)) {
      base <- brute_mixed(p, other, case$x, eta, case$sides, h = h, shares = shares,
                          outcross = outcross)
      for (share in c(1 - eta, 0.4)) {
        res <- probe_sides(table, other, case$x, eta, case$sides, shares, outcross,
                           h = h, share = share, share_fresh = if (share == 1 - eta) p else other)
        for (side in 0:2) {
          ratio <- vapply(seq_along(p), function(a) {
            exp(brute_mixed(p, other, c(case$x, a), eta, c(case$sides, side), h = h,
                            shares = c(shares, share), outcross = c(outcross, 0L)) - base)
          }, 0)
          got <- if (side == 0) res$share_predictive else res$side_share_predictive[[side]]
          expect_equal(got, ratio, tolerance = 1e-5)
          expect_equal(sum(got), 1, tolerance = 1e-6)
        }
        # The predictive at * is the mean of the sides'.
        expect_equal(res$predictive,
                     (res$side_predictive[[1]] + res$side_predictive[[2]]) / 2,
                     tolerance = 1e-12)
      }
    }
  }
})

test_that("a group's law does not read the side of its only unit", {
  p <- norm_float(table)
  # One founder at any side and share, and one outcross at any side.
  for (side in 0:2) {
    for (share in c(1 - eta, 0.3)) {
      res <- probe_sides(table, other, 3L, eta, side, share, h = 0.4)
      fresh <- if (share == 1 - eta) p[3] else other[3]
      expect_equal(res$log_mass, log(share * p[3] + (1 - share) * fresh), tolerance = 1e-6)
    }
    one_block <- probe_sides(table, other, c(1L, 2L, 2L), eta, rep(side, 3),
                             rep(0.5, 3), outcross = c(4, 4, 4), h = 0.4)
    star <- probe_sides(table, other, c(1L, 2L, 2L), eta, rep(0, 3), rep(0.5, 3),
                        outcross = c(4, 4, 4), h = 0.4)
    expect_equal(one_block$log_mass, star$log_mass, tolerance = 1e-10)
  }
})

test_that("a side swaps with the other when every side does", {
  # The parents are exchangeable: swapping sides 1 and 2 everywhere leaves
  # the mass unchanged.
  for (case in side_cases) {
    shares <- fill_shares(case)
    outcross <- case_outcross(case)
    swapped <- c(0, 2, 1)[case$sides + 1]
    a <- probe_sides(table, other, case$x, eta, case$sides, shares, outcross, h = 0.2)
    b <- probe_sides(table, other, case$x, eta, swapped, shares, outcross, h = 0.2)
    expect_equal(a$log_mass, b$log_mass, tolerance = 1e-10)
    expect_equal(a$side_predictive[[1]], b$side_predictive[[2]], tolerance = 1e-10)
  }
})

test_that("a side needs two parents", {
  expect_error(moire:::founder_law_probe(table, c(1L, 2L), 3L, eta, sides = c(1L, 0L)),
               "two parents")
  expect_error(moire:::founder_law_probe(table, c(1L, 2L), 0L, 0, sides = c(1L, 0L)),
               "parent law")
})
