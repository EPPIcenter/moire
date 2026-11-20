# Per-replicate kin gate from planted_kin.R's summary: false kin within 5 km,
# kin kept by kind, and which planted kin sets each fit loses (mean
# post_related below 0.5), by model, frame and replicate.
# Usage: Rscript data-raw/site_field/replicates.R <dir> [<dir> ...]
# Each <dir> holds kin_summary.rds (planted_kin.R summarize) and the data sets.
dirs <- commandArgs(trailingOnly = TRUE)
model_of <- c(p2 = "K1 (old fp2)", p2b100000 = "K1", p2b100000os1 = "os1",
              p2b100000os1t = "os1t", p2b100000os1f = "os1f", p2b100000os2f = "os2f",
              p2b100000os1fk = "os1f from kin", p2b100000os2fk = "os2f from kin",
              p2b100000os1fx = "os1f kin moves", p2b100000os2fx = "os2f kin moves",
              p2b100000os1fx0 = "os1f kin moves, no shift",
              p2b100000os1fn = "os1f no formation hold",
              p2b100000os1fx0n = "os1f kin moves, no shift, no hold")
for (d in dirs) {
  s <- readRDS(file.path(d, "kin_summary.rds"))
  p <- s$pairs[s$pairs$floor %in% names(model_of), ]
  p$model <- model_of[p$floor]
  cat("\n=====", d, "=====\n")
  cat("\nFalse kin: mean post_related within 5 km (not-kin pairs, both data sets)\n")
  nk <- p[!p$kin & p$bin == "0-5", ]
  print(round(with(nk, tapply(post_related, list(paste(model, frame), rep), mean)), 3))
  cat("\nFalse kin: share of not-kin pairs within 5 km over 0.5\n")
  print(round(with(nk, tapply(post_related > 0.5, list(paste(model, frame), rep), mean)), 3))
  k <- p[p$kin, ]
  cat("\nKin: mean post_related by kind\n")
  print(round(with(k, tapply(post_related, list(paste(model, frame, kind), rep), mean)), 2))
  # per kin set
  sets <- list()
  for (key in unique(paste(k$rep, k$frame))) {
    rr <- as.integer(strsplit(key, " ")[[1]][1]); fr <- strsplit(key, " ")[[1]][2]
    sim <- readRDS(file.path(d, sprintf("kin_r%d_%s_planted.rds", rr, fr)))
    kk <- k[k$rep == rr & k$frame == fr, ]
    kk$set <- sim$kin_set[kk$i]
    agg <- aggregate(post_related ~ model + set, kk, mean)
    info <- do.call(rbind, lapply(unique(agg$set), function(s) {
      mm <- which(sim$kin_set == s)
      dm <- sim$demes[mm]
      data.frame(set = s, kind = sim$kin_kind[mm[1]], size = length(mm),
                 demes = length(unique(dm)), hosts = sum(sim$demes %in% dm))
    }))
    sets[[key]] <- cbind(rep = rr, frame = fr, merge(agg, info))
  }
  sets <- do.call(rbind, sets)
  saveRDS(sets, file.path(d, "kin_sets_by_rep.rds"))
  cat("\nKin sets with mean post_related < 0.5 (model, rep, frame)\n")
  lost <- sets[sets$post_related < 0.5, ]
  print(lost[order(lost$model, lost$frame, lost$rep), ], row.names = FALSE, digits = 2)
  cat("\nKin sets lost (< 0.5) out of 8, by model x frame x rep\n")
  print(with(sets, tapply(post_related < 0.5, list(paste(model, frame), rep), sum)))
  cat("\nPer fit: minutes and COI MAE\n")
  r <- s$rows[s$rows$floor %in% names(model_of), ]
  r$model <- model_of[r$floor]
  print(aggregate(cbind(minutes, coi_mae) ~ model + frame + rep, r, mean), digits = 3)
}
