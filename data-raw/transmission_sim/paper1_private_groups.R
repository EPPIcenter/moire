#!/usr/bin/env Rscript
# How often a fit holds two clones of one related group in the same sample,
# and how often that group is carried by that sample alone (a private
# group): related strains there are the group's shared descent, which the
# reported relatedness of the sample does not yet count (ADR-0014, amended
# 2026-11-29). Reads whole fits (moire_fit, as paper1_rich.R saves them).
#
# Usage, from the package root:
#   Rscript data-raw/transmission_sim/paper1_private_groups.R <fit.rds>...

for (f in commandArgs(trailingOnly = TRUE)) {
  fit <- readRDS(f)
  multi <- same <- private <- draws <- 0
  for (ch in fit$chains) {
    cc <- ch$carried_clones
    fam <- ch$clone_family
    n_draws <- length(cc[[1]])
    for (t in seq_len(n_draws)) {
      carried <- lapply(cc, `[[`, t)
      fm <- fam[[t]]
      for (i in seq_along(carried)) {
        cl <- carried[[i]]
        if (length(cl) < 2) next
        multi <- multi + 1
        f_i <- fm[cl + 1]
        f_i <- f_i[!is.na(f_i) & f_i >= 0]
        if (!anyDuplicated(f_i)) next
        same <- same + 1
        g <- f_i[duplicated(f_i)][1]
        members <- which(fm == g) - 1
        elsewhere <- any(vapply(carried[-i], function(o) any(o %in% members), logical(1)))
        if (!elsewhere) private <- private + 1
      }
    }
    draws <- draws + n_draws
  }
  cat(sprintf("%s: %d draws; per draw %.1f samples carry 2+ clones, %.2f carry two of one group, %.2f in a group only they carry\n",
              basename(f), draws, multi / draws, same / draws, private / draws))
}
