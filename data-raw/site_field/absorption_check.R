# Where does a site-field fit put a planted family it does not call kin?
#
# Usage: Rscript data-raw/site_field/absorption_check.R <lib> <out.rds> <dir26> [<dir150>]
#
# Each <dir> holds planted_kin.R's data sets, field fits at deme sites
# (p2b100000os1f, planted data) and kin_sets_by_rep.rds from
# data-raw/site_field/replicates.R. Fits are read one at a time.
#
# For each planted family and posterior draw, at the sites holding its
# members, the field's deviation h = log p - log anc (row-centred over
# alleles, scaled by the prior sd sqrt(s_a), s_a = variance (1 - a) / a) is
# split three ways:
#   background: kriged from the sites with no family member;
#   nugget:     E[nugget | g] = nugget * (R^-1 g) at the family's sites;
#   shared:     the rest, the smooth part the family's sites share.
# Each is averaged over the family's alleles (present in at least half its
# members at a locus) and, as a reference, over the other alleles. A family
# absorbed into its site's table shows a large total on its own alleles;
# which part carries it says whether the nugget or the smooth field does.
# As a reference, the same split for each unrelated host at a site with no
# family member, on that host's own alleles, with the background kriged from
# every other site; grouped by the number of hosts at the site.

a <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(moire, lib.loc = a[1]))
out_file <- a[2]
dirs <- c("26" = a[3], "150" = if (length(a) > 3) a[4] else NA)
dirs <- dirs[!is.na(dirs)]
n_draws <- 60

thin_steps <- function(fit, n) {
  steps <- do.call(rbind, lapply(seq_along(fit$chains), function(r)
    cbind(r, seq_along(fit$chains[[r]]$site_field_variance))))
  steps[unique(round(seq(1, nrow(steps), length.out = n))), , drop = FALSE]
}

family_rows <- function(fit, sim, sets_lost, meta) {
  lab <- fit$args$population_labels
  ids <- match(fit$args$data$sample_ids, sim$sample_ids)
  ks <- sim$kin_set[ids]
  sxy <- cbind(fit$sampler_args$site_x, fit$sampler_args$site_y)
  K <- nrow(sxy)
  D <- as.matrix(dist(sxy))
  L <- length(fit$chains[[1]]$allele_freqs[[1]])
  fams <- sort(unique(na.omit(ks)))
  # family alleles per locus: present in at least half the members
  fam_alleles <- lapply(fams, function(f) {
    mm <- ids[which(ks == f)]
    lapply(seq_len(L), function(l) {
      obs <- do.call(rbind, lapply(mm, function(i) sim$data[[l]][[i]]))
      colMeans(obs) >= 0.5
    })
  })
  fam_sites <- lapply(fams, function(f) sort(unique(lab[which(ks == f)])))
  steps <- thin_steps(fit, n_draws)
  acc <- lapply(fams, function(f) matrix(0, 2, 4, dimnames = list(c("family", "other"),
                                                                  c("total", "background", "shared", "nugget"))))
  cnt <- lapply(fams, function(f) c(family = 0, other = 0))
  hyper <- matrix(NA, nrow(steps), 3)
  clean <- setdiff(seq_len(K), unlist(fam_sites))
  ctrl_hosts <- which(lab %in% clean & is.na(ks))
  ctrl <- matrix(0, length(ctrl_hosts), 4, dimnames = list(NULL, c("total", "background", "own", "nugget")))
  ctrl_n <- numeric(length(ctrl_hosts))
  for (s in seq_len(nrow(steps))) {
    ch <- fit$chains[[steps[s, 1]]]
    t <- steps[s, 2]
    v <- ch$site_field_variance[t]; len <- ch$site_field_length[t]; nug <- ch$site_field_nugget[t]
    hyper[s, ] <- c(v, len, nug)
    R <- (1 - nug) * exp(-D / len) + nug * diag(K) + 1e-8 * diag(K)
    Rinv <- solve(R)
    pre <- lapply(seq_along(fams), function(i) {
      S <- fam_sites[[i]]; O <- setdiff(seq_len(K), S)
      list(S = S, W = R[S, O, drop = FALSE] %*% solve(R[O, O]), O = O)
    })
    for (l in seq_len(L)) {
      anc <- ch$ancestral_freqs[[l]][[t]]
      h <- t(vapply(seq_len(K), function(k) log(ch$allele_freqs[[k]][[l]][[t]]), numeric(length(anc))))
      h <- sweep(h, 2, log(anc))
      h <- h - rowMeans(h)
      sc <- sqrt(v * (1 - pmax(anc, 0.01)) / pmax(anc, 0.01))
      h <- sweep(h, 2, sc, "/")
      nug_part <- nug * (Rinv %*% h)
      q <- Rinv %*% h
      loo <- q / diag(Rinv)             # h minus its prediction from every other site
      for (c in seq_along(ctrl_hosts)) {
        k <- lab[ctrl_hosts[c]]
        cols <- sim$data[[l]][[ids[ctrl_hosts[c]]]] > 0
        if (!any(cols)) next
        ctrl[c, ] <- ctrl[c, ] + c(sum(h[k, cols]), sum(h[k, cols] - loo[k, cols]),
                                   sum(loo[k, cols] - nug_part[k, cols]), sum(nug_part[k, cols]))
        ctrl_n[c] <- ctrl_n[c] + sum(cols)
      }
      for (i in seq_along(fams)) {
        p <- pre[[i]]
        tot <- h[p$S, , drop = FALSE]
        bg <- p$W %*% h[p$O, , drop = FALSE]
        ng <- nug_part[p$S, , drop = FALSE]
        sh <- tot - bg - ng
        fa <- fam_alleles[[i]][[l]]
        for (which in c("family", "other")) {
          cols <- if (which == "family") fa else !fa
          if (!any(cols)) next
          acc[[i]][which, ] <- acc[[i]][which, ] +
            c(sum(tot[, cols]), sum(bg[, cols]), sum(sh[, cols]), sum(ng[, cols]))
          cnt[[i]][[which]] <- cnt[[i]][[which]] + length(p$S) * sum(cols)
        }
      }
    }
  }
  rows <- do.call(rbind, lapply(seq_along(fams), function(i) {
    f <- fams[i]
    mm <- which(ks == f)
    m <- acc[[i]] / cnt[[i]]
    hosts <- sum(lab %in% fam_sites[[i]])
    data.frame(meta, set = f, kind = sim$kin_kind[ids[mm[1]]], size = length(mm),
               sites = length(fam_sites[[i]]), hosts = hosts, share = length(mm) / hosts,
               lost = f %in% sets_lost,
               fam_total = m["family", "total"], fam_background = m["family", "background"],
               fam_shared = m["family", "shared"], fam_nugget = m["family", "nugget"],
               other_total = m["other", "total"], other_nugget = m["other", "nugget"])
  }))
  site_n <- table(lab)
  cr <- data.frame(meta, host = ctrl_hosts, site_hosts = as.integer(site_n[as.character(lab[ctrl_hosts])]),
                   ctrl / ctrl_n)
  list(rows = rows, ctrl = cr, hyper = data.frame(meta, variance = hyper[, 1], length = hyper[, 2], nugget = hyper[, 3]))
}

rows <- list(); hyper <- list(); ctrl <- list()
for (loci in names(dirs)) {
  d <- dirs[[loci]]
  sets <- readRDS(file.path(d, "kin_sets_by_rep.rds"))
  for (f in list.files(d, "^kinfit_r\\d_(even|uneven)_planted_fp2b100000os1f\\.rds$")) {
    rep <- as.integer(sub("kinfit_r(\\d).*", "\\1", f))
    frame <- sub("kinfit_r\\d_([a-z]+)_.*", "\\1", f)
    fit <- readRDS(file.path(d, f))$fit
    sim <- readRDS(file.path(d, sprintf("kin_r%d_%s_planted.rds", rep, frame)))
    lost <- sets$set[sets$model == "os1f" & sets$rep == rep & sets$frame == frame & sets$post_related < 0.5]
    r <- family_rows(fit, sim, lost, data.frame(loci = as.integer(loci), rep = rep, frame = frame))
    key <- paste(loci, f)                # the same file names recur at each locus count
    rows[[key]] <- r$rows; hyper[[key]] <- r$hyper; ctrl[[key]] <- r$ctrl
    rm(fit); gc()
    cat(loci, f, "\n")
  }
}
rows <- do.call(rbind, rows); hyper <- do.call(rbind, hyper); ctrl <- do.call(rbind, ctrl)
saveRDS(list(rows = rows, ctrl = ctrl, hyper = hyper), out_file)
rownames(rows) <- NULL
cat("\nPer family (family-allele deviation in prior sd units, split three ways)\n")
print(rows[order(rows$loci, -rows$lost, rows$share), ], digits = 2, row.names = FALSE)
cat("\nMean by loci and lost/kept\n")
print(aggregate(cbind(share, fam_total, fam_background, fam_shared, fam_nugget, other_total) ~ loci + lost,
                rows, mean), digits = 2)
cat("\nReference: unrelated hosts at family-free sites, own alleles, by hosts at the site\n")
ctrl$site_hosts_bin <- cut(ctrl$site_hosts, c(0, 1, 2, 3, 6, 12, 30, Inf))
print(aggregate(cbind(total, background, own, nugget) ~ loci + site_hosts_bin, ctrl, mean), digits = 2)
cat("\nField hyperparameters (posterior median)\n")
print(aggregate(cbind(variance, length, nugget) ~ loci + rep + frame, hyper, median), digits = 3)
