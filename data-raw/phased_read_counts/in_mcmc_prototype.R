# Stage 6B In-MCMC Phased Read-Count Prototype
#
# Demonstrates and times an actual within-sample HMC (fixed-m Helmert ILR using
# exact subset DP analytic gradients) + trans-dimensional Folded-IS independent
# MH proposal for (m_i, w_i), measuring acceptance rate, ESS/s, and sweep cost.
#
# Run against an optimized install:
#   TMP_LIB=$(mktemp -d)
#   R CMD INSTALL --preclean -l "$TMP_LIB" .
#   R_LIBS_USER="$TMP_LIB" Rscript data-raw/phased_read_counts/in_mcmc_prototype.R

suppressPackageStartupMessages({
  library(moire)
})

# Isometric Helmert ILR <-> simplex helpers in R (matching src/phased_folded_is.h)
helmert_fwd_r <- function(w, m) {
  if (m <= 1L) return(0.0)
  v <- numeric(m)
  suffix <- 0.0
  for (i in m:1L) {
    if (i > 1L) {
      ci <- 1.0 / sqrt((i - 1.0) * i)
      term <- ci * w[i - 1L]
      v[i] <- suffix - (i - 1.0) * term
      suffix <- suffix + term
    } else {
      v[1L] <- suffix
    }
  }
  v
}

helmert_adj_r <- function(v, m) {
  if (m <= 1L) return(numeric(0))
  w <- numeric(m - 1L)
  prefix <- v[1L]
  for (j in seq_len(m - 1L)) {
    cj <- 1.0 / sqrt(j * (j + 1.0))
    w[j] <- cj * (prefix - j * v[j + 1L])
    prefix <- prefix + v[j + 1L]
  }
  w
}

ilr_to_simplex_r <- function(w, m) {
  if (m <= 1L) return(1.0)
  v <- helmert_fwd_r(w, m)
  v <- v - max(v)
  e <- exp(v)
  e / sum(e)
}

simplex_to_ilr_r <- function(p) {
  m <- length(p)
  if (m <= 1L) return(numeric(0))
  helmert_adj_r(log(pmax(p, 1e-300)), m)
}

# One HMC step on unconstrained (w in R^{m-1}, u_eps) at fixed COI m using exact C++ DP VJP.
hmc_step_sample <- function(counts, lens, af_mat, m, state, kappa = 120.0,
                            sigma_w = 1.25, eps_max = 0.05,
                            eps_mu = -1.8718, eps_sd = 0.8118,
                            step_size = 0.08, n_leapfrog = 4L) {
  d_w <- max(0L, m - 1L)
  dim <- d_w + 1L

  eval_u_grad <- function(q) {
    if (m > 1L) {
      w <- q[seq_len(d_w)]
      p <- ilr_to_simplex_r(w, m)
      lp_w <- -0.5 * sum(w^2) / (sigma_w^2)
      gu_w <- w / (sigma_w^2)
    } else {
      p <- 1.0
      lp_w <- 0.0
      gu_w <- numeric(0)
    }
    u_e <- max(-25, min(25, q[dim]))
    sig_e <- 1.0 / (1.0 + exp(-u_e))
    eps <- max(1e-12, min(eps_max - 1e-12, eps_max * sig_e))
    lp_e <- -0.5 * ((u_e - eps_mu) / eps_sd)^2
    gu_e <- (u_e - eps_mu) / (eps_sd^2)

    dp <- moire:::phased_dp_eval_cpp(
      counts, lens, p, kappa, eps, allele_freqs = af_mat,
      dropout_enabled = FALSE, relatedness_enabled = FALSE, want_grad = TRUE
    )
    gu <- numeric(dim)
    if (m > 1L) {
      gp <- dp$grad_p
      dot_pg <- sum(p * gp)
      gv <- p * (gp - dot_pg)
      gu[seq_len(d_w)] <- gu_w - helmert_adj_r(gv, m)
    }
    gu[dim] <- gu_e - dp$grad_eps * eps_max * sig_e * (1.0 - sig_e)
    list(u = -(lp_w + lp_e + dp$log_lik), grad = gu, ll = dp$log_lik)
  }

  q_cur <- state$q
  cur <- eval_u_grad(q_cur)
  r_cur <- stats::rnorm(dim)
  kin_cur <- 0.5 * sum(r_cur^2)

  q_prop <- q_cur
  r_prop <- r_cur - 0.5 * step_size * cur$grad
  for (lf in seq_len(n_leapfrog)) {
    q_prop <- q_prop + step_size * r_prop
    prop <- eval_u_grad(q_prop)
    if (!is.finite(prop$u) || any(!is.finite(prop$grad))) {
      return(list(state = state, accepted = FALSE))
    }
    if (lf < n_leapfrog) {
      r_prop <- r_prop - step_size * prop$grad
    } else {
      r_prop <- r_prop - 0.5 * step_size * prop$grad
    }
  }
  kin_prop <- 0.5 * sum(r_prop^2)
  log_acc <- (cur$u + kin_cur) - (prop$u + kin_prop)
  if (is.finite(log_acc) && log(stats::runif(1L)) < log_acc) {
    # Canonicalize w into Weyl cone F_{S_m} (measure-preserving symmetry)
    if (m > 1L) {
      p_ord <- sort(ilr_to_simplex_r(q_prop[seq_len(d_w)], m))
      q_prop[seq_len(d_w)] <- simplex_to_ilr_r(p_ord)
    }
    list(state = list(q = q_prop, ll = prop$ll), accepted = TRUE)
  } else {
    list(state = list(q = q_cur, ll = cur$ll), accepted = FALSE)
  }
}

cat("=== Stage 6B In-MCMC Fixed-m HMC Mixing Probe (m = 3, L = 30, 8 alleles) ===\n")
set.seed(9090L)
n_loci <- 30L
n_alleles <- 8L
af_mat <- matrix(0.0, nrow = n_loci, ncol = n_alleles)
for (l in seq_len(n_loci)) {
  v <- stats::rgamma(n_alleles, 2.0, 1.0)
  af_mat[l, ] <- v / sum(v)
}
p_true <- c(0.10, 0.30, 0.60)
counts <- matrix(0L, nrow = n_loci, ncol = n_alleles)
for (l in seq_len(n_loci)) {
  asgn <- sample.int(n_alleles, 3L, replace = TRUE, prob = af_mat[l, ])
  y <- numeric(n_alleles)
  for (k in 1:3) y[asgn[k]] <- y[asgn[k]] + p_true[k]
  alpha <- 120 * (0.995 * y + 0.005 / n_alleles) + 1e-12
  q <- stats::rgamma(n_alleles, alpha, 1.0); q <- q / sum(q)
  counts[l, ] <- as.integer(stats::rmultinom(1L, 600L, q))
}
lens <- rep(n_alleles, n_loci)

# Compare 500 HMC steps vs Folded-IS oracle on the exact same target
t_hmc0 <- proc.time()[["elapsed"]]
n_hmc <- 500L
st <- list(q = c(simplex_to_ilr_r(c(0.15, 0.35, 0.50)), -1.87), ll = NA_real_)
p_trace <- matrix(0.0, nrow = n_hmc, ncol = 3L)
acc <- logical(n_hmc)
for (t in seq_len(n_hmc)) {
  step <- hmc_step_sample(counts, lens, af_mat, m = 3L, state = st, step_size = 0.045, n_leapfrog = 4L)
  st <- step$state
  acc[t] <- step$accepted
  p_trace[t, ] <- sort(ilr_to_simplex_r(st$q[1:2], 3L))
}
t_hmc_ms <- (proc.time()[["elapsed"]] - t_hmc0) * 1000.0

t_is0 <- proc.time()[["elapsed"]]
fis <- moire:::phased_folded_is_sample_cpp(
  counts, lens, coi = 3L, allele_freqs = af_mat, kappa = 120.0,
  is_samples = 2048L, is_max_samples = 4096L, num_draws = 500L,
  num_threads = 1L, seed = 42L
)
t_is_ms <- (proc.time()[["elapsed"]] - t_is0) * 1000.0

hmc_post <- colMeans(p_trace[101:n_hmc, , drop = FALSE])
is_post <- colMeans(fis$p_draws)
hmc_ess <- moire:::ess_draws(p_trace[101:n_hmc, 1L])

cat(sprintf("  True p:       (%.3f, %.3f, %.3f)\n", p_true[1], p_true[2], p_true[3]))
cat(sprintf("  HMC mean p:   (%.3f, %.3f, %.3f) | acc = %.1f%% | minor ESS = %.1f | time = %.1f ms (%.2f ms/step)\n",
            hmc_post[1], hmc_post[2], hmc_post[3], 100 * mean(acc[101:n_hmc]),
            hmc_ess, t_hmc_ms, t_hmc_ms / n_hmc))
cat(sprintf("  Folded-IS p:  (%.3f, %.3f, %.3f) | PSIS k_hat = %.3f | ESS = %.0f | time = %.1f ms\n",
            is_post[1], is_post[2], is_post[3], fis$psis_k_hat, fis$ess, t_is_ms))
cat(sprintf("  max |p_HMC - p_FoldedIS| = %.4f\n", max(abs(hmc_post - is_post))))
