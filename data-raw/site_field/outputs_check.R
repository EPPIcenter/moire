# Checks of three outputs read from site-table fits, against the planted-kin
# simulations' truth (data-raw/sampling_frame/planted_kin.R):
#
#   origins   each planted kin set's posterior origin site (free_origin's
#             clone_origin) against the deme its seed host was drawn from;
#   predict   the site field's allele frequencies at demes the uneven frame
#             never sampled, against their true tables, with the coverage of
#             the 90% intervals;
#   assign    fresh hosts drawn from the true landscape, scored against each
#             fit's site tables: where they come from, and whether a host
#             reported far from its deme is flagged as imported.
#
# Usage, from the package root:
#
#   Rscript data-raw/site_field/outputs_check.R <lib> <out.rds> <dir26> <dir150>
#
# <dir26> and <dir150> hold planted_kin.R's data sets, landscapes and fits
# (p2b100000os1, os1t, os1f, os2f) for replicate 1 at 26 and 150 loci. Fits
# are read one at a time; a 150-locus fit takes several GB in memory.

a <- commandArgs(trailingOnly = TRUE)
lib <- a[1]
out_file <- a[2]
dirs <- c("26" = a[3], "150" = a[4])
suppressMessages(library(moire, lib.loc = lib))

# planted_kin.R's definitions, without its dispatch.
script <- parse("data-raw/sampling_frame/planted_kin.R")
commandArgs <- function(trailingOnly = FALSE) c(lib, tempdir(), "none")
for (e in script[-length(script)]) eval(e, globalenv())
rm(commandArgs)

side <- 10L
spacing <- 10
deme_xy <- cbind(((1:100) - 1) %% side, ((1:100) - 1) %/% side) * spacing

# ---- planted kin homes: replay simulate_rep's draws up to plant() ----
kin_homes <- function(dir, rep, frame) {
  landscape <- readRDS(file.path(dir, sprintf("landscape_r%d.rds", rep)))
  set.seed(2000L + 10L * rep + (frame == "uneven") + 2L * TRUE)
  demes <- sample_demes(frame)
  xy <- deme_coordinates(side, spacing)[demes, , drop = FALSE]
  xy <- xy + matrix(stats::runif(2L * length(demes), -spacing / 2, spacing / 2), ncol = 2)
  n <- length(demes)
  cois <- simulate_sample_coi(n, coi_rate)
  for (i in seq_len(n)) replicate(cois[i], draw_strain(landscape, demes[i]))
  kin_set <- rep(NA_integer_, n)
  homes <- integer(nrow(kin_plan))
  for (k in seq_len(nrow(kin_plan))) {
    free <- which(is.na(kin_set))
    seed <- free[sample.int(length(free), 1L)]
    d <- sqrt(colSums((t(xy[free, , drop = FALSE]) - xy[seed, ])^2))
    members <- free[order(d, stats::runif(length(free)))][seq_len(kin_plan$size[k])]
    homes[k] <- demes[seed]
    if (kin_plan$kind[k] == "clone") {
      draw_strain(landscape, homes[k])
    } else {
      cbind(draw_strain(landscape, homes[k]), draw_strain(landscape, homes[k]))
      sample.int(2L, length(landscape) * length(members), replace = TRUE)
    }
    kin_set[members] <- k
  }
  sim <- readRDS(file.path(dir, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
  stopifnot(identical(kin_set, sim$kin_set))
  homes
}

read_fit <- function(dir, frame, kin, model) {
  f <- file.path(dir, sprintf("kinfit_r1_%s_%s_fp2b100000%s.rds", frame, kin, model))
  if (!file.exists(f)) return(NULL)
  readRDS(f)$fit
}

site_coords <- function(fit, sim) {
  lab <- fit$args$population_labels
  ids <- match(fit$args$data$sample_ids, sim$sample_ids)
  xy <- sim$coordinates[ids, ]
  cbind(tapply(xy[, 1], lab, mean), tapply(xy[, 2], lab, mean))
}

# The demes each site holds, weighted by hosts.
site_demes <- function(fit, sim) {
  lab <- fit$args$population_labels
  ids <- match(fit$args$data$sample_ids, sim$sample_ids)
  split(sim$demes[ids], lab)
}

# ---- 1. origins ----
origin_rows <- function(fit, sim, homes, meta) {
  ids <- match(fit$args$data$sample_ids, sim$sample_ids)
  ks <- sim$kin_set[ids]
  sxy <- site_coords(fit, sim)
  sdemes <- site_demes(fit, sim)
  K <- nrow(sxy)
  rows <- list()
  for (s in sort(unique(na.omit(ks)))) {
    members <- which(ks == s)
    counts <- numeric(K)
    found <- 0
    total <- 0
    for (ch in fit$chains) {
      steps <- length(ch$clone_family)
      for (t in seq_len(steps)) {
        total <- total + 1
        fam <- ch$clone_family[[t]]
        cl <- unlist(lapply(members, function(i) ch$carried_clones[[i]][[t]]))
        if (!length(cl)) next
        fams <- fam[cl]
        top <- as.integer(names(which.max(table(fams))))
        # The group must hold at least two of the set's members.
        holders <- sum(vapply(members, function(i) any(fam[ch$carried_clones[[i]][[t]]] == top), logical(1)))
        if (holders < 2) next
        found <- found + 1
        origin <- ch$clone_origin[[t]][cl[fams == top][1]]
        counts[origin] <- counts[origin] + 1
      }
    }
    home_xy <- deme_xy[homes[s], ]
    centroid <- colMeans(sim$coordinates[ids[members], , drop = FALSE])
    p <- if (found) counts / found else counts
    d_site <- sqrt(rowSums(sweep(sxy, 2, home_xy)^2))
    home_site <- which(vapply(sdemes, function(d) homes[s] %in% d, logical(1)))
    rows[[length(rows) + 1]] <- data.frame(meta, set = s, kind = kin_plan$kind[s],
      size = kin_plan$size[s], home = homes[s], held = found / total,
      p_home_site = if (length(home_site)) sum(p[home_site]) else 0,
      home_sampled = length(home_site) > 0,
      origin_km = if (found) sum(p * d_site) else NA,
      centroid_km = sqrt(sum((centroid - home_xy)^2)),
      top_site_x = sxy[which.max(p), 1], top_site_y = sxy[which.max(p), 2],
      top_p = max(p), home_x = home_xy[1], home_y = home_xy[2],
      centroid_x = centroid[1], centroid_y = centroid[2])
  }
  do.call(rbind, rows)
}

# ---- draws of the site tables ----
thin_steps <- function(fit, n) {
  steps <- do.call(rbind, lapply(seq_along(fit$chains), function(r)
    cbind(r, seq_along(fit$chains[[r]]$site_field_variance %||% fit$chains[[r]]$llik_sample))))
  steps[unique(round(seq(1, nrow(steps), length.out = n))), , drop = FALSE]
}
`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x

mean_tables <- function(fit) {
  K <- length(fit$chains[[1]]$allele_freqs)
  L <- length(fit$chains[[1]]$allele_freqs[[1]])
  lapply(seq_len(K), function(k) lapply(seq_len(L), function(l) {
    Reduce(`+`, lapply(fit$chains, function(ch) Reduce(`+`, ch$allele_freqs[[k]][[l]]) /
                         length(ch$allele_freqs[[k]][[l]]))) / length(fit$chains)
  }))
}

# ---- 2. prediction at unsampled demes ----
# Site d's table is softmax(log anc + g(d)). From a draw's tables,
# h = log p - log anc equals g up to a constant per site, which the
# prediction's softmax removes, so the conditional mean w' h with
# w = R^{-1} r gives the same table as w' g.
predict_field <- function(fit, sim, targets, n_draws = 200) {
  sxy <- cbind(fit$sampler_args$site_x, fit$sampler_args$site_y)
  K <- nrow(sxy)
  L <- length(fit$chains[[1]]$allele_freqs[[1]])
  D <- as.matrix(dist(sxy))
  steps <- thin_steps(fit, n_draws)
  txy <- deme_xy[targets, , drop = FALSE]
  Dt <- sqrt(outer(txy[, 1], sxy[, 1], "-")^2 + outer(txy[, 2], sxy[, 2], "-")^2)
  draws <- vector("list", nrow(steps))
  for (s in seq_len(nrow(steps))) {
    ch <- fit$chains[[steps[s, 1]]]
    t <- steps[s, 2]
    v <- ch$site_field_variance[t]
    len <- ch$site_field_length[t]
    nug <- ch$site_field_nugget[t]
    R <- (1 - nug) * exp(-D / len) + nug * diag(K) + 1e-8 * diag(K)
    r <- (1 - nug) * exp(-Dt / len)
    W <- r %*% solve(R)
    cond_var <- pmax(1 - rowSums(W * r), 0)
    draws[[s]] <- lapply(seq_len(L), function(l) {
      anc <- ch$ancestral_freqs[[l]][[t]]
      h <- t(vapply(seq_len(K), function(k) log(ch$allele_freqs[[k]][[l]][[t]]), numeric(length(anc))))
      h <- sweep(h, 2, log(anc))
      sc <- v * (1 - pmax(anc, 0.01)) / pmax(anc, 0.01)
      g <- W %*% h + sqrt(outer(cond_var, sc)) * matrix(stats::rnorm(length(targets) * length(anc)), length(targets))
      e <- exp(sweep(g, 2, log(anc), "+"))
      e / rowSums(e)
    })
  }
  draws
}

# ---- 3. assignment ----
# P(observed allele set at a locus | table p, m strains, errors), summing
# over true sets within one allele of the observed one. P(true set = T) is
# inclusion-exclusion over T's subsets: sum (-1)^(|T|-|U|) (sum_U p)^m.
locus_lik <- function(obs, P, m_values, eps_pos, eps_neg) {
  A <- ncol(P)
  cand <- list(obs)
  for (a in seq_len(A)) cand[[length(cand) + 1]] <- if (a %in% obs) setdiff(obs, a) else sort(c(obs, a))
  cand <- Filter(function(T) length(T) >= 1, cand)
  out <- matrix(0, nrow(P), length(m_values))
  for (T in cand) {
    err <- prod(ifelse(seq_len(A) %in% T,
                       ifelse(seq_len(A) %in% obs, 1 - eps_neg, eps_neg),
                       ifelse(seq_len(A) %in% obs, eps_pos, 1 - eps_pos)))
    nT <- length(T)
    for (u in 0:(2^nT - 1)) {
      U <- T[bitwAnd(u, 2^(seq_len(nT) - 1)) > 0]
      if (!length(U)) next
      sgn <- (-1)^(nT - length(U))
      su <- rowSums(P[, U, drop = FALSE])
      out <- out + sgn * err * outer(su, m_values, `^`)
    }
  }
  pmax(out, 1e-300)
}

host_site_loglik <- function(obs_sets, tables, m_prior) {
  m_values <- seq_along(m_prior)
  K <- length(tables)
  L <- length(obs_sets)
  acc <- matrix(0, K, length(m_values))
  for (l in seq_len(L)) {
    P <- t(vapply(tables, function(tb) pmax(tb[[l]], 1e-4), numeric(length(tables[[1]][[l]]))))
    P <- P / rowSums(P)
    acc <- acc + log(locus_lik(obs_sets[[l]], P, m_values, 0.01, 0.05))
  }
  mx <- max(acc)
  log(colSums(t(exp(acc - mx)) * m_prior)) + mx
}

simulate_tests <- function(landscape, n, seed) {
  set.seed(seed)
  demes <- sample.int(100L, n, replace = TRUE)
  cois <- simulate_sample_coi(n, coi_rate)
  lapply(seq_len(n), function(i) {
    strains <- matrix(replicate(cois[i], draw_strain(landscape, demes[i])), nrow = length(landscape))
    obs <- lapply(seq_along(landscape), function(l) {
      A <- ncol(landscape[[l]])
      present <- seq_len(A) %in% strains[l, ]
      seen <- ifelse(present, stats::runif(A) > 0.05, stats::runif(A) < 0.01)
      if (!any(seen)) seen[strains[l, 1]] <- TRUE
      which(seen)
    })
    list(deme = demes[i], coi = cois[i], obs = obs)
  })
}

assign_rows <- function(tests, tables, sxy, sdemes, meta, m_prior) {
  rows <- vector("list", length(tests))
  for (i in seq_along(tests)) {
    h <- tests[[i]]
    ll <- host_site_loglik(h$obs, tables, m_prior)
    post <- exp(ll - max(ll)); post <- post / sum(post)
    home <- deme_xy[h$deme, ]
    d_true <- sqrt(rowSums(sweep(sxy, 2, home)^2))
    # Local report: the site nearest the host's deme. Import reports: a site
    # 15 to 25, 25 to 40, or 40 or more km from it, the one the host's index
    # picks. The score is the posterior mass within 7 km of the report.
    local <- which.min(d_true)
    pick <- function(lo, hi) {
      s <- which(d_true >= lo & d_true < hi)
      if (length(s)) s[(i %% length(s)) + 1] else NA
    }
    near_mass <- function(site) {
      if (is.na(site)) return(NA)
      d <- sqrt(rowSums(sweep(sxy, 2, sxy[site, ])^2))
      sum(post[d <= 7])
    }
    rows[[i]] <- data.frame(meta, host = i, deme = h$deme, coi = h$coi,
      error_km = sum(post * d_true), top_km = d_true[which.max(post)],
      p_local = near_mass(local), p_import_15 = near_mass(pick(15, 25)),
      p_import_25 = near_mass(pick(25, 40)), p_import_40 = near_mass(pick(40, Inf)),
      home_sampled = any(vapply(sdemes, function(d) h$deme %in% d, logical(1))))
  }
  do.call(rbind, rows)
}

# ---- run ----
res <- list(origins = list(), predict = list(), predict_map = NULL, assign = list())
m_prior <- dpois(1:6, coi_rate) / (1 - exp(-coi_rate)); m_prior <- m_prior / sum(m_prior)

for (loci in names(dirs)) {
  dir <- dirs[[loci]]
  landscape <- readRDS(file.path(dir, "landscape_r1.rds"))
  tests <- simulate_tests(landscape, if (loci == "26") 300 else 150, 4000L + as.integer(loci))
  for (frame in c("even", "uneven")) {
    homes <- kin_homes(dir, 1L, frame)
    sim_p <- readRDS(file.path(dir, sprintf("kin_r1_%s_planted.rds", frame)))
    sim_n <- readRDS(file.path(dir, sprintf("kin_r1_%s_none.rds", frame)))
    for (model in c("os1t", "os1", "os1f", "os2f")) {
      meta <- data.frame(loci = as.integer(loci), frame = frame, model = model)
      fit <- read_fit(dir, frame, "planted", model)
      if (!is.null(fit)) {
        res$origins[[length(res$origins) + 1]] <- origin_rows(fit, sim_p, homes, meta)
        rm(fit); gc()
        cat("origins", loci, frame, model, "\n")
      }
      fit <- read_fit(dir, frame, "none", model)
      if (is.null(fit)) next
      sxy <- site_coords(fit, sim_n)
      sdemes <- site_demes(fit, sim_n)
      tables <- if (model == "os1t") {
        lapply(sdemes, function(d) lapply(landscape, function(p) colMeans(p[d, , drop = FALSE])))
      } else {
        mean_tables(fit)
      }
      res$assign[[length(res$assign) + 1]] <- assign_rows(tests, tables, sxy, sdemes, meta, m_prior)
      cat("assign", loci, frame, model, "\n")
      if (frame == "uneven" && model %in% c("os1f", "os2f")) {
        sampled <- unique(sim_n$demes)
        targets <- setdiff(1:100, sampled)
        draws <- predict_field(fit, sim_n, targets)
        L <- length(landscape)
        # Baselines: the nearest site's posterior mean table; the posterior
        # mean ancestral table.
        d_near <- sqrt(outer(deme_xy[targets, 1], sxy[, 1], "-")^2 + outer(deme_xy[targets, 2], sxy[, 2], "-")^2)
        nearest <- apply(d_near, 1, which.min)
        anc <- lapply(seq_len(L), function(l) Reduce(`+`, lapply(fit$chains, function(ch)
          Reduce(`+`, ch$ancestral_freqs[[l]]) / length(ch$ancestral_freqs[[l]]))) / length(fit$chains))
        for (j in seq_along(targets)) {
          err <- c(field = 0, nearest = 0, ancestral = 0); cover <- 0; n <- 0
          cz <- c(zero = 0, rare = 0, common = 0); nz <- cz
          for (l in seq_len(L)) {
            truth <- landscape[[l]][targets[j], ]
            dl <- t(vapply(draws, function(dr) dr[[l]][j, ], numeric(length(truth))))
            est <- colMeans(dl)
            lo <- apply(dl, 2, quantile, 0.05); hi <- apply(dl, 2, quantile, 0.95)
            err <- err + c(sum((est - truth)^2), sum((tables[[nearest[j]]][[l]] - truth)^2), sum((anc[[l]] - truth)^2))
            inside <- truth >= lo & truth <= hi
            cover <- cover + sum(inside)
            band <- ifelse(truth == 0, "zero", ifelse(truth < 0.05, "rare", "common"))
            for (b in names(cz)) { cz[[b]] <- cz[[b]] + sum(inside[band == b]); nz[[b]] <- nz[[b]] + sum(band == b) }
            n <- n + length(truth)
          }
          res$predict[[length(res$predict) + 1]] <- data.frame(meta, deme = targets[j],
            nearest_km = min(d_near[j, ]), rmse_field = sqrt(err[["field"]] / n),
            rmse_nearest = sqrt(err[["nearest"]] / n), rmse_ancestral = sqrt(err[["ancestral"]] / n),
            coverage90 = cover / n, cover_zero = cz[["zero"]], n_zero = nz[["zero"]],
            cover_rare = cz[["rare"]], n_rare = nz[["rare"]], cover_common = cz[["common"]], n_common = nz[["common"]])
        }
        if (loci == "26" && model == "os1f") {
          a_idx <- which.max(apply(landscape[[1]], 2, var))
          gx <- seq(-5, 95, length.out = 41)
          grid <- as.matrix(expand.grid(x = gx, y = gx))
          # Reuse predict_field on grid points by passing them as pseudo-demes.
          deme_xy_save <- deme_xy
          deme_xy <- grid
          gdraws <- predict_field(fit, sim_n, seq_len(nrow(grid)), n_draws = 150)
          deme_xy <- deme_xy_save
          gv <- t(vapply(gdraws, function(dr) dr[[1]][, a_idx], numeric(nrow(grid))))
          res$predict_map <- list(x = grid[, 1], y = grid[, 2], allele = a_idx,
            mean = round(colMeans(gv), 4), lo = round(apply(gv, 2, quantile, 0.05), 4),
            hi = round(apply(gv, 2, quantile, 0.95), 4),
            sites = data.frame(x = sxy[, 1], y = sxy[, 2], hosts = as.integer(table(fit$args$population_labels))),
            truth = round(landscape[[1]][, a_idx], 4), sampled = sort(sampled))
        }
        rm(draws); cat("predict", loci, frame, model, "\n")
      }
      rm(fit); gc()
    }
  }
}
res$origins <- do.call(rbind, res$origins)
res$predict <- do.call(rbind, res$predict)
res$assign <- do.call(rbind, res$assign)
saveRDS(res, out_file)
cat("done\n")
