# Exactness, power-sum formal-exp parity, reverse-mode adjoints, backward-DP
# conditional sampling, power-sum SALT cache, sampler state invariants, label
# conditionals, high-A_l clone-group fallback, checkpoints, and on-demand
# latent recording for exact EGF latent-genotype marginalization
# (src/egf_marginal.h).

# Brute-force reference over all 2^A - 1 non-empty latent genotypes g, using
# MOIRE's own positive-term TransmissionProcess and exact binary observation
# probabilities.
brute_force_egf <- function(obs_calls, frequencies, q_pos, q_neg,
                            base, trials, rate, max_coi,
                            founders = integer(0), mismatch_rate = 0.0) {
  A <- length(obs_calls)
  n_masks <- bitwShiftL(1L, A) - 1L
  log_terms <- numeric(n_masks)
  for (mask in seq_len(n_masks)) {
    latent <- which(bitwAnd(mask, bitwShiftL(1L, seq_len(A) - 1L)) != 0L)
    in_g <- rep(FALSE, A)
    in_g[latent] <- TRUE
    psi <- ifelse(
      in_g,
      ifelse(obs_calls == 1L, 1.0 - q_neg, q_neg),
      ifelse(obs_calls == 1L, q_pos, 1.0 - q_pos)
    )
    if (any(psi == 0.0)) {
      log_obs <- -Inf
    } else {
      log_obs <- sum(log(psi))
    }
    tx <- moire:::transmission_probe(
      latent = latent, frequencies = frequencies,
      base = base, trials = trials, rate = rate, max_coi = max_coi,
      founders = founders, mismatch_rate = mismatch_rate
    )$log_likelihood
    log_terms[mask] <- log_obs + tx
  }
  mx <- max(log_terms)
  if (!is.finite(mx)) {
    return(list(log_likelihood = -Inf, cond_probs = rep(0, n_masks)))
  }
  w <- exp(log_terms - mx)
  tot <- sum(w)
  list(log_likelihood = mx + log(tot), cond_probs = w / tot)
}

test_that("EgfMarginal matches brute-force enumeration across plain, edge, and founder cases", {
  # Note: transmission_probe returns float log_likelihood (precision ~1e-6),
  # whereas a pure double brute force matches EgfMarginal to <= 1e-13.
  # Verify both against pure-double enumeration to <= 1e-11 AND against
  # transmission_probe to float tolerance.
  brute_force_double <- function(obs_calls, p, q_pos, q_neg,
                                 base, trials, rate,
                                 founders = integer(0), eta = 0.0) {
    A <- length(obs_calls)
    top <- base + trials
    f <- length(founders)
    if (f > top) {
      return(list(log_likelihood = -Inf,
                  cond_probs = rep(0, bitwShiftL(1L, A) - 1L)))
    }
    # Raised lineage law: each clone's strain is a lineage of its own
    # (LineageLaw::with_clone_strains, ADR-0014 amended 2026-11-29).
    eff_base <- max(base, f)
    eff_trials <- top - eff_base
    w_d <- numeric(top)
    for (k in 0:eff_trials) {
      w_d[eff_base + k] <- dbinom(k, eff_trials, rate)
    }
    # Spanning probability for subset g with covered set U at n fresh lineages:
    # n! [x^n] exp(r x) prod_{a in g \ U} (exp(p_a x) - 1)
    egf_g_cov <- function(g, U, max_n) {
      poly <- numeric(max_n + 1L)
      poly[1L] <- 1.0
      r_mass <- sum(p[U])
      if (max_n >= 1L && r_mass > 0.0) {
        for (k in seq_len(max_n)) {
          poly[k + 1L] <- poly[k] * r_mass / k
        }
      }
      uncov <- setdiff(g, U)
      for (a in uncov) {
        pa <- p[a]
        nxt <- numeric(max_n + 1L)
        for (j in seq_len(max_n)) {
          coef_j <- (pa^j) / factorial(j)
          for (m in j:max_n) {
            nxt[m + 1L] <- nxt[m + 1L] + coef_j * poly[m - j + 1L]
          }
        }
        poly <- nxt
      }
      poly * factorial(0:max_n)
    }

    n_masks <- bitwShiftL(1L, A) - 1L
    probs_g <- numeric(n_masks)
    for (mask in seq_len(n_masks)) {
      g <- which(bitwAnd(mask, bitwShiftL(1L, seq_len(A) - 1L)) != 0L)
      in_g <- rep(FALSE, A)
      in_g[g] <- TRUE
      p_obs <- prod(ifelse(
        in_g,
        ifelse(obs_calls == 1L, 1.0 - q_neg, q_neg),
        ifelse(obs_calls == 1L, q_pos, 1.0 - q_pos)
      ))
      if (p_obs == 0.0) next
      if (f == 0L) {
        cov_vec <- egf_g_cov(g, integer(0), top)
        p_tx <- sum(w_d[eff_base:top] * cov_vec[(eff_base:top) + 1L])
      } else {
        p_tx <- 0.0
        for (s in 0:(bitwShiftL(1L, f) - 1L)) {
          pres <- which(bitwAnd(s, bitwShiftL(1L, seq_len(f) - 1L)) != 0L)
          t_sz <- length(pres)
          if (t_sz > top) next
          U <- unique(founders[pres])
          if (!all(U %in% g)) next
          w_s <- ((1.0 - eta)^t_sz) * (eta^(f - t_sz))
          if (w_s == 0.0) next
          cov_vec <- egf_g_cov(g, U, top - t_sz)
          for (d in max(eff_base, t_sz):top) {
            p_tx <- p_tx + w_s * w_d[d] * cov_vec[d - t_sz + 1L]
          }
        }
      }
      probs_g[mask] <- p_obs * p_tx
    }
    tot <- sum(probs_g)
    list(log_likelihood = if (tot > 0) log(tot) else -Inf,
         cond_probs = if (tot > 0) probs_g / tot else probs_g)
  }

  cases <- list(
    list(name = "plain A=5 related",
         obs = c(1L, 0L, 1L, 0L, 0L), p = c(0.35, 0.25, 0.20, 0.15, 0.05),
         qp = 0.01, qn = 0.08, base = 1L, trials = 4L, rate = 0.6,
         founders = integer(0), eta = 0.0),
    list(name = "plain A=7 co_transmission",
         obs = c(0L, 1L, 0L, 1L, 1L, 0L, 0L),
         p = c(0.3, 0.2, 0.15, 0.12, 0.10, 0.08, 0.05),
         qp = 0.005, qn = 0.04, base = 2L, trials = 2L, rate = 1 / 3,
         founders = integer(0), eta = 0.0),
    list(name = "all-zero barcode",
         obs = c(0L, 0L, 0L, 0L, 0L), p = c(0.4, 0.3, 0.15, 0.10, 0.05),
         qp = 0.02, qn = 0.10, base = 1L, trials = 3L, rate = 0.5,
         founders = integer(0), eta = 0.0),
    list(name = "all-one barcode d=1",
         obs = c(1L, 1L, 1L, 1L), p = c(0.5, 0.25, 0.15, 0.10),
         qp = 0.03, qn = 0.07, base = 1L, trials = 0L, rate = 0.0,
         founders = integer(0), eta = 0.0),
    list(name = "noiseless qp=0 qn=0",
         obs = c(1L, 0L, 1L, 0L, 1L), p = c(0.3, 0.25, 0.2, 0.15, 0.1),
         qp = 0.0, qn = 0.0, base = 1L, trials = 4L, rate = 0.7,
         founders = integer(0), eta = 0.0),
    list(name = "noiseless impossible d < |y|",
         obs = c(1L, 1L, 1L, 0L), p = c(0.4, 0.3, 0.2, 0.1),
         qp = 0.0, qn = 0.0, base = 1L, trials = 1L, rate = 0.5,
         founders = integer(0), eta = 0.0),
    list(name = "rare allele p=1e-6",
         obs = c(0L, 0L, 0L, 1L), p = c(0.5, 0.3, 0.2 - 1e-6, 1e-6),
         qp = 1e-5, qn = 0.05, base = 1L, trials = 3L, rate = 0.4,
         founders = integer(0), eta = 0.0),
    list(name = "1 founder d=t=1",
         obs = c(1L, 0L, 0L, 1L, 0L), p = c(0.3, 0.25, 0.2, 0.15, 0.1),
         qp = 0.02, qn = 0.09, base = 1L, trials = 0L, rate = 0.0,
         founders = c(1L), eta = 0.05),
    list(name = "2 distinct founders with d=t=2 and t>d=1",
         obs = c(1L, 1L, 0L, 0L, 1L), p = c(0.3, 0.25, 0.2, 0.15, 0.1),
         qp = 0.015, qn = 0.06, base = 1L, trials = 3L, rate = 0.55,
         founders = c(1L, 3L), eta = 0.12),
    list(name = "2 repeated founders",
         obs = c(1L, 0L, 1L, 0L, 0L), p = c(0.35, 0.25, 0.2, 0.12, 0.08),
         qp = 0.02, qn = 0.08, base = 1L, trials = 4L, rate = 0.5,
         founders = c(2L, 2L), eta = 0.07),
    list(name = "3 founders with repeat",
         obs = c(1L, 1L, 0L, 1L, 0L, 0L), p = c(0.25, 0.2, 0.18, 0.15, 0.12, 0.1),
         qp = 0.01, qn = 0.05, base = 1L, trials = 4L, rate = 0.65,
         founders = c(1L, 1L, 4L), eta = 0.08),
    list(name = "2 founders at m=3 r=0.4",
         obs = c(1L, 0L, 1L, 0L, 0L), p = c(0.32, 0.24, 0.20, 0.14, 0.10),
         qp = 0.015, qn = 0.06, base = 1L, trials = 2L, rate = 0.6,
         founders = c(1L, 3L), eta = 0.10),
    list(name = "3 founders at m=3 boundary",
         obs = c(1L, 1L, 0L, 1L, 0L), p = c(0.32, 0.24, 0.20, 0.14, 0.10),
         qp = 0.015, qn = 0.06, base = 1L, trials = 2L, rate = 0.6,
         founders = c(1L, 2L, 4L), eta = 0.10),
    list(name = "3 founders at m=4 r=0.4",
         obs = c(1L, 1L, 0L, 1L, 0L), p = c(0.32, 0.24, 0.20, 0.14, 0.10),
         qp = 0.015, qn = 0.06, base = 1L, trials = 3L, rate = 0.6,
         founders = c(1L, 2L, 4L), eta = 0.10),
    list(name = "3 founders exceeding top=2",
         obs = c(1L, 1L, 0L, 1L, 0L), p = c(0.32, 0.24, 0.20, 0.14, 0.10),
         qp = 0.015, qn = 0.06, base = 1L, trials = 1L, rate = 0.6,
         founders = c(1L, 2L, 4L), eta = 0.10),
    list(name = "4 founders hitting d=t=4",
         obs = c(1L, 0L, 1L, 1L, 0L, 1L), p = c(0.25, 0.2, 0.18, 0.15, 0.12, 0.1),
         qp = 0.02, qn = 0.07, base = 1L, trials = 3L, rate = 0.7,
         founders = c(1L, 2L, 3L, 5L), eta = 0.15)
  )

  for (cs in cases) {
    max_coi <- max(cs$base + cs$trials + 2L, 6L)
    ref <- brute_force_double(cs$obs, cs$p, cs$qp, cs$qn,
                              cs$base, cs$trials, cs$rate,
                              cs$founders, cs$eta)
    got <- moire:::egf_marginal_probe(
      cs$obs, cs$p, cs$qp, cs$qn,
      cs$base, cs$trials, cs$rate, max_coi,
      founders = cs$founders, mismatch_rate = cs$eta
    )
    if (!is.finite(ref$log_likelihood)) {
      expect_true(is.infinite(got$log_likelihood_double) && got$log_likelihood_double < 0,
                  info = cs$name)
    } else {
      err <- abs(got$log_likelihood_double - ref$log_likelihood)
      expect_lt(err, 1e-11, label = paste(cs$name, "double err =", err))
      # Float-frequency overload matches within float32 rounding.
      expect_lt(abs(got$log_likelihood - ref$log_likelihood), 1e-5,
                label = cs$name)
    }

    # Check locus_factors at every admissible d = max(1, |F|)..max_coi.
    if (is.finite(ref$log_likelihood) && length(cs$founders) <= 2L) {
      d_lo <- max(1L, length(cs$founders))
      for (d in seq(d_lo, max_coi)) {
        expected_log_m <- brute_force_double(cs$obs, cs$p, cs$qp, cs$qn,
                                             d, 0L, 0.0, cs$founders, cs$eta)$log_likelihood
        got_log_m <- if (got$factors[d] > 0) got$offset + log(got$factors[d]) else -Inf
        if (is.finite(expected_log_m)) {
          expect_lt(abs(got_log_m - expected_log_m), 1e-5,
                    label = sprintf("%s factor d=%d", cs$name, d))
        }
      }
    }

    # Check direct brute-force parity against MOIRE's own TransmissionProcess
    # (brute_force_egf) for 0, 1, 2, 3 founders.
    if (length(cs$obs) <= 6L && length(cs$founders) <= 3L && is.finite(ref$log_likelihood)) {
      ref_tx <- brute_force_egf(cs$obs, cs$p, cs$qp, cs$qn,
                                cs$base, cs$trials, cs$rate, max_coi,
                                founders = cs$founders, mismatch_rate = cs$eta)
      expect_lt(abs(got$log_likelihood - ref_tx$log_likelihood), 1e-5,
                label = paste(cs$name, "vs brute_force_egf"))
    }

    # Check founder_row against direct calls for every allele a = 1..A.
    if (length(cs$founders) <= 3L && is.finite(ref$log_likelihood)) {
      expect_lt(abs(got$founder_base - got$log_likelihood), 1e-11,
                label = paste(cs$name, "founder_base"))
      for (a in seq_along(cs$obs)) {
        direct_a <- moire:::egf_marginal_probe(
          cs$obs, cs$p, cs$qp, cs$qn,
          cs$base, cs$trials, cs$rate, max_coi,
          founders = c(cs$founders, a), mismatch_rate = cs$eta
        )$log_likelihood
        if (!is.finite(direct_a)) {
          expect_true(is.infinite(got$founder_row[a]) && got$founder_row[a] < 0,
                      label = sprintf("%s founder_row[%d] -Inf", cs$name, a))
        } else {
          expect_lt(abs(got$founder_row[a] - direct_a), 1e-11,
                    label = sprintf("%s founder_row[%d]", cs$name, a))
        }
      }
    }
  }
})

test_that("EgfMarginal reverse-mode adjoints match central finite differences to <= 1e-7", {
  fd_cases <- list(
    list(name = "plain A=6 related",
         obs = c(1L, 0L, 1L, 0L, 1L, 0L),
         p = c(0.30, 0.22, 0.18, 0.14, 0.10, 0.06),
         qp = 0.015, qn = 0.07, base = 1L, trials = 5L, rate = 0.6,
         founders = integer(0), eta = 0.0),
    list(name = "plain A=15 all-zero",
         obs = rep(0L, 15L),
         p = seq(15, 1) / sum(1:15),
         qp = 0.02, qn = 0.08, base = 2L, trials = 3L, rate = 0.4,
         founders = integer(0), eta = 0.0),
    list(name = "1 founder",
         obs = c(1L, 0L, 1L, 0L, 0L),
         p = c(0.35, 0.25, 0.20, 0.12, 0.08),
         qp = 0.02, qn = 0.09, base = 1L, trials = 3L, rate = 0.5,
         founders = c(2L), eta = 0.08),
    list(name = "3 founders with repeat and d=t",
         obs = c(1L, 1L, 0L, 0L, 1L, 0L),
         p = c(0.28, 0.22, 0.18, 0.14, 0.11, 0.07),
         qp = 0.012, qn = 0.06, base = 1L, trials = 4L, rate = 0.65,
         founders = c(1L, 3L, 3L), eta = 0.12),
    list(name = "4 founders",
         obs = c(1L, 0L, 1L, 1L, 0L, 1L, 0L),
         p = c(0.24, 0.20, 0.16, 0.14, 0.11, 0.09, 0.06),
         qp = 0.018, qn = 0.05, base = 1L, trials = 5L, rate = 0.7,
         founders = c(1L, 2L, 4L, 6L), eta = 0.10)
  )

  eps <- 1e-6
  max_err_overall <- 0.0
  for (cs in fd_cases) {
    max_coi <- cs$base + cs$trials + 2L
    got <- moire:::egf_marginal_probe(
      cs$obs, cs$p, cs$qp, cs$qn,
      cs$base, cs$trials, cs$rate, max_coi,
      founders = cs$founders, mismatch_rate = cs$eta
    )
    eval_ll <- function(p, qp, qn) {
      moire:::egf_marginal_probe(
        cs$obs, p, qp, qn,
        cs$base, cs$trials, cs$rate, max_coi,
        founders = cs$founders, mismatch_rate = cs$eta
      )$log_likelihood_double
    }
    # Central finite differences for every p_a
    for (a in seq_along(cs$p)) {
      p_hi <- cs$p; p_hi[a] <- p_hi[a] + eps
      p_lo <- cs$p; p_lo[a] <- p_lo[a] - eps
      fd <- (eval_ll(p_hi, cs$qp, cs$qn) - eval_ll(p_lo, cs$qp, cs$qn)) / (2 * eps)
      err <- abs(got$grad_p[a] - fd)
      rel <- err / max(1.0, abs(fd))
      max_err_overall <- max(max_err_overall, rel)
      expect_lt(rel, 1e-7, label = sprintf("%s grad_p[%d]", cs$name, a))
    }
    # Central finite difference for q_pos
    fd_qp <- (eval_ll(cs$p, cs$qp + eps, cs$qn) - eval_ll(cs$p, cs$qp - eps, cs$qn)) / (2 * eps)
    rel_qp <- abs(got$grad_q_pos - fd_qp) / max(1.0, abs(fd_qp))
    max_err_overall <- max(max_err_overall, rel_qp)
    expect_lt(rel_qp, 1e-7, label = paste(cs$name, "grad_q_pos"))

    # Central finite difference for q_neg
    fd_qn <- (eval_ll(cs$p, cs$qp, cs$qn + eps) - eval_ll(cs$p, cs$qp, cs$qn - eps)) / (2 * eps)
    rel_qn <- abs(got$grad_q_neg - fd_qn) / max(1.0, abs(fd_qn))
    max_err_overall <- max(max_err_overall, rel_qn)
    expect_lt(rel_qn, 1e-7, label = paste(cs$name, "grad_q_neg"))
  }
  expect_lt(max_err_overall, 1e-7)
})

test_that("EgfMarginal backward-DP sampling matches exact conditional P(g | y, law, F)", {
  check_chi_sq <- function(obs, p, qp, qn, base, trials, rate,
                           founders = integer(0), eta = 0.0,
                           draws = 40000L, seed = 42L) {
    max_coi <- base + trials + 2L
    ref <- brute_force_egf(obs, p, qp, qn, base, trials, rate, max_coi,
                           founders = founders, mismatch_rate = eta)
    counts <- moire:::egf_sample_probe(
      obs, p, qp, qn, base, trials, rate, max_coi,
      num_draws = draws, seed = seed,
      founders = founders, mismatch_rate = eta
    )
    # Empty genotype (mask 0, R index 1) must never be drawn.
    expect_identical(counts[1L], 0L)
    obs_cnt <- counts[-1L]
    exp_cnt <- draws * ref$cond_probs
    # Group rare cells with expected count < 5 into one tail bin for chi-square.
    keep <- exp_cnt >= 5
    o_vec <- obs_cnt[keep]
    e_vec <- exp_cnt[keep]
    if (any(!keep)) {
      o_vec <- c(o_vec, sum(obs_cnt[!keep]))
      e_vec <- c(e_vec, sum(exp_cnt[!keep]))
    }
    stat <- sum((o_vec - e_vec)^2 / e_vec)
    df <- length(o_vec) - 1L
    pval <- pchisq(stat, df = df, lower.tail = FALSE)
    expect_gt(pval, 1e-3)
  }

  # Fixed d = 3 (plain)
  check_chi_sq(c(1L, 0L, 1L, 0L, 0L), c(0.35, 0.25, 0.20, 0.12, 0.08),
               0.05, 0.12, base = 3L, trials = 0L, rate = 0.0, seed = 101L)
  # Related strains law (plain)
  check_chi_sq(c(1L, 1L, 0L, 0L), c(0.40, 0.30, 0.20, 0.10),
               0.06, 0.15, base = 1L, trials = 3L, rate = 0.6, seed = 202L)
  # With 2 shared-clone founders (hitting d = t and t > d)
  check_chi_sq(c(1L, 0L, 1L, 0L), c(0.35, 0.30, 0.20, 0.15),
               0.05, 0.12, base = 1L, trials = 3L, rate = 0.5,
               founders = c(1L, 3L), eta = 0.15, seed = 303L)
})

test_that("Power-sum formal-exp matches exact positive-term DP across A_l, top=20, q_neg, and founders", {
  set.seed(2026)
  max_ll_err <- 0.0
  max_factor_err <- 0.0
  max_frow_err <- 0.0
  max_grad_err <- 0.0
  for (A in c(5L, 15L, 30L, 60L)) {
    p <- rexp(A)
    p <- p / sum(p)
    obs <- integer(A)
    obs[sample.int(A, min(3L, A))] <- 1L
    for (qn in c(0.005, 0.05, 0.15, 0.30)) {
      qp <- 0.01
      base <- 1L
      trials <- 19L # top = 20
      rate <- 0.45
      max_coi <- 20L
      founder_sets <- list(integer(0), c(1L), c(1L, min(2L, A), min(4L, A)))
      for (fset in founder_sets) {
        eta <- if (length(fset) > 0L) 0.08 else 0.0
        ps <- moire:::egf_marginal_probe(
          obs, p, qp, qn, base, trials, rate, max_coi,
          founders = fset, mismatch_rate = eta, force_direct = FALSE
        )
        ex <- moire:::egf_marginal_probe(
          obs, p, qp, qn, base, trials, rate, max_coi,
          founders = fset, mismatch_rate = eta, force_direct = TRUE
        )
        ll_err <- abs(ps$log_likelihood_double - ex$log_likelihood_double)
        max_ll_err <- max(max_ll_err, ll_err)
        expect_lt(ll_err, 1e-11,
                  label = sprintf("A=%d qn=%.3f f=%d ll", A, qn, length(fset)))

        f_ps <- ps$offset + log(pmax(ps$factors, .Machine$double.xmin))
        f_ex <- ex$offset + log(pmax(ex$factors, .Machine$double.xmin))
        ok_f <- ps$factors > 0 & ex$factors > 0
        if (any(ok_f)) {
          ferr <- max(abs(f_ps[ok_f] - f_ex[ok_f]))
          max_factor_err <- max(max_factor_err, ferr)
          expect_lt(ferr, 1e-11,
                    label = sprintf("A=%d qn=%.3f f=%d factors", A, qn, length(fset)))
        }

        frow_err <- max(abs(ps$founder_row - ex$founder_row))
        max_frow_err <- max(max_frow_err, frow_err)
        expect_lt(frow_err, 1e-11,
                  label = sprintf("A=%d qn=%.3f f=%d founder_row", A, qn, length(fset)))

        g_scale <- max(1.0, max(abs(ex$grad_p)), abs(ex$grad_q_pos), abs(ex$grad_q_neg))
        g_err <- max(
          max(abs(ps$grad_p - ex$grad_p)) / g_scale,
          abs(ps$grad_q_pos - ex$grad_q_pos) / g_scale,
          abs(ps$grad_q_neg - ex$grad_q_neg) / g_scale
        )
        max_grad_err <- max(max_grad_err, g_err)
        expect_lt(g_err, 1e-11,
                  label = sprintf("A=%d qn=%.3f f=%d grad", A, qn, length(fset)))
      }
    }
  }
  expect_lt(max_ll_err, 1e-11)
  expect_lt(max_factor_err, 1e-11)
  expect_lt(max_frow_err, 1e-11)
  expect_lt(max_grad_err, 1e-11)

  # High-r (r in [0.45, 0.50]) and high-degree (top in {32, 64}) stress test:
  # verifies exact agreement with direct DP across the guard/fallback boundary.
  for (A in c(10L, 30L)) {
    p <- rexp(A); p <- p / sum(p)
    obs <- integer(A); obs[c(1L, 3L)] <- 1L
    for (r_target in c(0.45, 0.49, 0.50)) {
      qp <- 0.02
      qn <- r_target * (1.0 - qp)
      for (top in c(32L, 64L)) {
        for (fset in list(integer(0), c(1L, 4L))) {
          eta <- if (length(fset) > 0L) 0.10 else 0.0
          ps <- moire:::egf_marginal_probe(
            obs, p, qp, qn, 1L, top - 1L, 0.4, top,
            founders = fset, mismatch_rate = eta, force_direct = FALSE
          )
          ex <- moire:::egf_marginal_probe(
            obs, p, qp, qn, 1L, top - 1L, 0.4, top,
            founders = fset, mismatch_rate = eta, force_direct = TRUE
          )
          expect_lt(abs(ps$log_likelihood_double - ex$log_likelihood_double), 1e-11,
                    label = sprintf("high-r A=%d r=%.2f top=%d f=%d ll", A, r_target, top, length(fset)))
          expect_lt(max(abs(ps$founder_row - ex$founder_row)), 1e-11,
                    label = sprintf("high-r A=%d r=%.2f top=%d f=%d frow", A, r_target, top, length(fset)))
          g_sc <- max(1.0, max(abs(ex$grad_p)), abs(ex$grad_q_pos), abs(ex$grad_q_neg))
          expect_lt(
            max(max(abs(ps$grad_p - ex$grad_p)),
                abs(ps$grad_q_pos - ex$grad_q_pos),
                abs(ps$grad_q_neg - ex$grad_q_neg)) / g_sc,
            1e-11,
            label = sprintf("high-r A=%d r=%.2f top=%d f=%d grad", A, r_target, top, length(fset))
          )
        }
      }
    }
    # PowerSumSalt at high r and high degree falls back cleanly when guarded.
    res_hi <- moire:::egf_power_sum_salt_probe(
      obs, p, q_pos = 0.02, q_neg = 0.48 * 0.98,
      base = 1L, trials = 39L, rate = 0.4, max_coi = 40L,
      alleles = c(1L, 2L, 5L, 8L), new_p_vals = c(0.15, 0.35, 0.05, 0.20),
      accept_flags = c(TRUE, FALSE, TRUE, TRUE)
    )
    expect_false(anyNA(res_hi$salt_ll))
    expect_lt(max(abs(res_hi$salt_ll - res_hi$direct_ll)), 1e-4)
  }

  # Central FD check directly on the power-sum gradient path at A = 30, top = 16.
  A <- 30L
  p <- rexp(A); p <- p / sum(p)
  obs <- integer(A); obs[c(2L, 9L, 21L)] <- 1L
  qp <- 0.015; qn <- 0.12; eps <- 1e-6
  for (fset in list(integer(0), c(1L, 14L))) {
    eta <- if (length(fset) > 0L) 0.10 else 0.0
    got <- moire:::egf_marginal_probe(
      obs, p, qp, qn, 1L, 15L, 0.4, 16L,
      founders = fset, mismatch_rate = eta, force_direct = FALSE
    )
    eval_ll <- function(pv, qpv, qnv) {
      moire:::egf_marginal_probe(
        obs, pv, qpv, qnv, 1L, 15L, 0.4, 16L,
        founders = fset, mismatch_rate = eta, force_direct = FALSE
      )$log_likelihood_double
    }
    for (a in c(1L, 2L, 9L, 14L, 25L, 30L)) {
      p_hi <- p; p_hi[a] <- p_hi[a] + eps
      p_lo <- p; p_lo[a] <- p_lo[a] - eps
      fd <- (eval_ll(p_hi, qp, qn) - eval_ll(p_lo, qp, qn)) / (2 * eps)
      rel <- abs(got$grad_p[a] - fd) / max(1.0, abs(fd))
      expect_lt(rel, 1e-7, label = sprintf("A=30 f=%d grad_p[%d]", length(fset), a))
    }
    fd_qp <- (eval_ll(p, qp + eps, qn) - eval_ll(p, qp - eps, qn)) / (2 * eps)
    fd_qn <- (eval_ll(p, qp, qn + eps) - eval_ll(p, qp, qn - eps)) / (2 * eps)
    expect_lt(abs(got$grad_q_pos - fd_qp) / max(1.0, abs(fd_qp)), 1e-7)
    expect_lt(abs(got$grad_q_neg - fd_qn) / max(1.0, abs(fd_qn)), 1e-7)
  }
})

test_that("EgfMarginal PowerSumSalt matches direct evaluation across SALT steps", {
  set.seed(7)
  for (A in c(5L, 15L, 30L, 60L)) {
    p <- rexp(A); p <- p / sum(p)
    obs <- as.integer(runif(A) < 0.2)
    if (sum(obs) == 0L) obs[1L] <- 1L
    if (sum(obs == 0L) < 4L) obs[tail(seq_len(A), 4L)] <- 0L
    for (top in c(1L, 2L, 8L, 16L)) {
      n_steps <- 30L
      alleles <- sample.int(A, n_steps, replace = TRUE)
      new_p <- runif(n_steps, 0.01, min(0.5, 2.0 / A + 0.1))
      acc <- runif(n_steps) < 0.3
      res <- moire:::egf_power_sum_salt_probe(
        obs, p, q_pos = 0.005, q_neg = 0.04,
        base = 1L, trials = top - 1L, rate = 0.6, max_coi = 20L,
        alleles = alleles, new_p_vals = new_p, accept_flags = acc
      )
      expect_false(anyNA(res$salt_ll))
      if (top <= 8L) {
        expect_true(all(res$used_cache), label = sprintf("A=%d top=%d", A, top))
      } else {
        expect_true(any(res$used_cache), label = sprintf("A=%d top=%d", A, top))
      }
      expect_lt(max(abs(res$salt_ll - res$direct_ll)), 1e-4,
                label = sprintf("A=%d top=%d", A, top))
    }
  }
  # Dominant unobserved allele triggers direct S_k recomputation cleanly.
  p_dom <- c(0.05, 0.90, rep(0.05 / 8, 8))
  obs_dom <- c(1L, rep(0L, 9L))
  res_dom <- moire:::egf_power_sum_salt_probe(
    obs_dom, p_dom, q_pos = 0.01, q_neg = 0.08,
    base = 1L, trials = 9L, rate = 0.5, max_coi = 12L,
    alleles = c(2L, 1L, 2L, 3L), new_p_vals = c(0.02, 0.25, 0.85, 0.10),
    accept_flags = c(TRUE, TRUE, FALSE, TRUE)
  )
  expect_true(res_dom$used_cache[1L])
  expect_true(res_dom$used_cache[2L])
  expect_true(res_dom$used_cache[4L])
  expect_lt(max(abs(res_dom$salt_ll - res_dom$direct_ll)), 1e-4)
})

test_that("marginalize_latents option validation refuses count_observation = TRUE", {
  set.seed(1)
  sim_counts <- moire::simulate_data(
    coi_rate = 2, num_samples = 10,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.05,
    within_host_evenness = 2
  )
  expect_error(
    moire::run_mcmc(sim_counts, marginalize_latents = TRUE,
                    burnin = 5, samples_per_chain = 5, verbose = FALSE),
    "cannot be combined with `count_observation = TRUE`"
  )
  # Explicitly disabling count_observation allows marginalize_latents on the binary calls.
  fit <- moire::run_mcmc(sim_counts, count_observation = FALSE,
                         marginalize_latents = TRUE,
                         max_initialization_tries = 0,
                         burnin = 10, samples_per_chain = 10,
                         pt_chains = 1, seed = 1L, verbose = FALSE)
  expect_s3_class(fit, "moire_fit")
  expect_true(all(is.finite(fit$chains[[1]]$llik_sample)))

  # Even when observed alleles exceed max_coi, marginalized start succeeds on
  # try 0 (zero ill-conditioned starts).
  hard <- sim_counts
  hard$data[[1]][[1]] <- rep(1L, length(hard$data[[1]][[1]]))
  fit_hard <- moire::run_mcmc(hard, count_observation = FALSE,
                              marginalize_latents = TRUE, max_coi = 2,
                              max_initialization_tries = 0,
                              burnin = 5, samples_per_chain = 5,
                              pt_chains = 1, seed = 1L, verbose = FALSE)
  expect_true(all(is.finite(fit_hard$chains[[1]]$llik_sample)))
})

test_that("every move leaves cached state current with marginalize_latents = TRUE", {
  set.seed(1)
  sim <- moire::simulate_data(
    coi_rate = 3, num_samples = 20,
    locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.1,
    co_transmission_fraction = 0.4, co_transmission_duplication = 1 / 3,
    clone_sharing_fraction = 0.6, clone_concentration = 2,
    clone_families = TRUE, group_drift = 0.6, family_joining_rate = 2 / 3
  )
  site_coords <- cbind(c(0, 10, 20), c(0, 0, 10))
  rownames(site_coords) <- c("a", "b", "c")
  configs <- list(
    independent = list(allow_relatedness = FALSE),
    related = list(),
    co_transmission = list(co_transmission = TRUE),
    populations = list(
      num_populations = 3, population_concentration = 1,
      population_coi = TRUE, sample_ancestral = TRUE, hierarchical_drift = TRUE
    ),
    site_field = list(
      population_labels = rep(c("a", "b", "c"), length.out = 20),
      site_field = TRUE, site_coordinates = site_coords,
      clone_sharing = TRUE, clone_families = TRUE, max_coi = 8,
      group_parents = 2L, free_origin = TRUE
    ),
    clone_sharing = list(clone_sharing = TRUE, max_coi = 8),
    clone_sharing_pops = list(
      clone_sharing = TRUE, max_coi = 8, num_populations = 3,
      population_concentration = 1, population_coi = TRUE
    ),
    clone_families_parents = list(
      clone_sharing = TRUE, clone_families = TRUE, max_coi = 8,
      group_parents = 2L, free_origin = TRUE, descent_share = TRUE,
      descent_share_beta = 1, outcross = TRUE, outcross_concentration = 0.3,
      population_labels = rep(c("a", "b", "c"), length.out = 20)
    )
  )
  for (nm in names(configs)) {
    opts <- c(list(sim, marginalize_latents = TRUE), configs[[nm]])
    args <- do.call(probe_args, opts)
    res <- moire:::sweep_state_probe(args, sweeps = 20)
    expect_false("latent_genotypes" %in% res$move, info = nm)
    expect_false("samples" %in% res$move, info = nm)
    bad <- res[res$fresh > 1e-3 | res$saved > 0 | res$total > 1e-3, ]
    expect(
      nrow(bad) == 0,
      sprintf("%s stale after %s: fresh %s %.3g, saved %s %.3g, total %.3g",
              nm, bad$move[1], bad$fresh_field[1], bad$fresh[1],
              bad$saved_field[1], bad$saved[1], bad$total[1])
    )
  }
})

test_that("label_kernel_probe passes with marginalize_latents = TRUE", {
  set.seed(3)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 18,
    locus_freq_alphas = replicate(4, rep(1, 5), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08,
    clone_sharing_fraction = 0.5, clone_concentration = 2
  )
  for (cs in c(FALSE, TRUE)) {
    args <- probe_args(sim, num_populations = 3, population_concentration = 1,
                       population_coi = TRUE, clone_sharing = cs, max_coi = 8,
                       marginalize_latents = TRUE)
    res <- moire:::label_kernel_probe(args, sweeps = 20, split_merge_attempts = 40)
    expect_lt(res$start_drift, 1e-3, label = paste("start_drift cs =", cs))
    expect_lt(res$mh_ratio, 1e-3, label = paste("mh_ratio cs =", cs))
    expect_lt(res$gibbs_membership, 1e-4, label = paste("gibbs cs =", cs))
    expect_lt(res$after_gibbs, 1e-3, label = paste("after_gibbs cs =", cs))
    expect_lt(res$after_mh, 1e-3, label = paste("after_mh cs =", cs))
    expect_lt(res$after_split_merge, 1e-3, label = paste("after_sm cs =", cs))
    if (cs) {
      expect_lt(res$group_membership, 1e-4)
      expect_lt(res$after_groups, 1e-3)
      expect_true(res$carriers_share_labels)
    }
  }
})

test_that("record_latent_genotypes and checkpoint reload work cleanly with marginalize_latents = TRUE", {
  set.seed(11)
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 12,
    locus_freq_alphas = replicate(4, rep(1, 6), simplify = FALSE),
    epsilon_pos = 0.01, epsilon_neg = 0.08
  )
  sim$is_missing[1, 1] <- TRUE
  fit_no_rec <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, marginalize_latents = TRUE,
    record_latent_genotypes = FALSE, burnin = 20, samples_per_chain = 20,
    pt_chains = 1, seed = 9L, verbose = FALSE
  )
  fit_rec <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, marginalize_latents = TRUE,
    record_latent_genotypes = TRUE, burnin = 20, samples_per_chain = 20,
    pt_chains = 1, seed = 9L, verbose = FALSE
  )
  # On-demand conditional recording must not perturb the MCMC trajectory.
  expect_identical(fit_rec$chains[[1]]$coi, fit_no_rec$chains[[1]]$coi)
  expect_identical(fit_rec$chains[[1]]$allele_freqs, fit_no_rec$chains[[1]]$allele_freqs)
  expect_identical(fit_rec$chains[[1]]$llik_sample, fit_no_rec$chains[[1]]$llik_sample)

  # Missing locus records empty genotypes; observed loci record non-empty sorted indices.
  lg <- fit_rec$chains[[1]]$latent_genotypes
  expect_true(all(lengths(lg[[1]][[1]]) == 0L))
  obs_draws <- lg[[2]][[1]]
  expect_length(obs_draws, 20L)
  expect_true(all(lengths(obs_draws) >= 1L))
  expect_true(all(vapply(obs_draws, function(g) !is.unsorted(g, strictly = TRUE), logical(1))))

  # Exact checkpoint trace parity across split/reload.
  for (cs in c(FALSE, TRUE)) {
    args <- probe_args(sim, is_missing = sim$is_missing,
                       num_populations = 2, clone_sharing = cs, max_coi = 8,
                       marginalize_latents = TRUE, record_latent_genotypes = TRUE,
                       burnin = 12, samples_per_chain = 12, seed = 13L)
    chk <- moire:::checkpoint_trace_probe(args, sweeps = 24L,
                                          checkpoint_every = 8L,
                                          resume_at = 8L)
    expect_identical(chk$in_place, chk$resumed)
  }

  # Parquet run store streaming with on-demand conditional latent recording
  # matches windowed in-memory run_mcmc bit-identically.
  fit_w <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, marginalize_latents = TRUE,
    record_latent_genotypes = TRUE, burnin = 20, samples_per_chain = 20,
    pt_chains = 1, seed = 9L, window = 10L, verbose = FALSE
  )
  store_dir <- tempfile("moire_egf_store_")
  on.exit(unlink(store_dir, recursive = TRUE), add = TRUE)
  st <- moire::run_mcmc(
    sim, is_missing = sim$is_missing, marginalize_latents = TRUE,
    record_latent_genotypes = TRUE, burnin = 20, samples_per_chain = 20,
    pt_chains = 1, seed = 9L, window = 10L, verbose = FALSE,
    output_dir = store_dir
  )
  expect_s3_class(st, "moire_store")
  v <- moire:::fit_view(st, c("coi", "latent_genotypes"))
  expect_identical(v$chains[[1]]$coi, fit_w$chains[[1]]$coi)
  expect_identical(v$chains[[1]]$latent_genotypes,
                   fit_w$chains[[1]]$latent_genotypes)
})

test_that("high-A_l clone groups fall back to fixed-founder Gibbs instead of freezing", {
  set.seed(19)
  # A_l = 25 so any 2-clone group has 25^2 = 625 > max_group_founder_classes (512).
  sim <- moire::simulate_data(
    coi_rate = 2.5, num_samples = 16,
    locus_freq_alphas = replicate(4, rep(1, 25), simplify = FALSE),
    epsilon_pos = 0.005, epsilon_neg = 0.05,
    clone_sharing_fraction = 0.75, clone_concentration = 1.5
  )
  # Force a multi-clone group by cloning two samples identically across all loci.
  for (l in seq_along(sim$data)) {
    sim$data[[l]][[2]] <- sim$data[[l]][[1]]
    sim$data[[l]][[3]] <- sim$data[[l]][[1]]
  }
  for (cf in c(FALSE, TRUE)) {
    common_opts <- list(
      sim, num_populations = 2, population_concentration = 10,
      clone_sharing = TRUE, clone_families = cf, max_coi = 8,
      marginalize_latents = TRUE, burnin = 40, samples_per_chain = 60,
      seed = 23L
    )
    if (cf) {
      common_opts$group_parents <- 0L
    }
    args <- do.call(probe_args, common_opts)
    # 1. Zero stale state after every move.
    st <- moire:::sweep_state_probe(args, sweeps = 30)
    bad <- st[st$fresh > 1e-3 | st$saved > 0 | st$total > 1e-3, ]
    expect(
      nrow(bad) == 0,
      sprintf("cf=%s stale after %s: fresh %.3g saved %.3g total %.3g",
              cf, bad$move[1], bad$fresh[1], bad$saved[1], bad$total[1])
    )
    # 2. Label kernel probe checks the exact fixed-founder conditional for BOTH
    #    non-family (move_clone_group_fixed_founders) and urn-family modes.
    lk <- moire:::label_kernel_probe(args, sweeps = 30, split_merge_attempts = 20)
    expect_lt(lk$after_groups, 1e-3, label = paste("after_groups cf =", cf))
    expect_true(lk$carriers_share_labels, label = paste("carriers cf =", cf))
    expect_gt(lk$groups_checked, 0L, label = paste("groups_checked cf =", cf))
    expect_lt(lk$group_membership, 1e-4,
              label = paste("fixed-founder conditional cf =", cf))
    # 3. Real MCMC run hits capped groups AND still moves them between populations.
    fit <- do.call(moire::run_mcmc,
                   c(common_opts, list(pt_chains = 1, verbose = FALSE)))
    rates <- fit$chains[[1]]$acceptance_rates[[1]]
    expect_gt(rates$clone_group_capped, 0, label = paste("capped cf =", cf))
    z_mat <- do.call(rbind, fit$chains[[1]]$population_labels)
    n_switches <- sum(apply(z_mat, 1, function(row) sum(diff(row) != 0)))
    expect_gt(n_switches, 0, label = paste("group label switches cf =", cf))
  }
})
