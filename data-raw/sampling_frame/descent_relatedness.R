# Host pairs' relatedness from a chain's recorded steps, with descent
# shares (ADR-0017, step 6) or without. Sourced by half_relatives.R and
# descent_gate.R.
#
# At a step two hosts are linked if they carry clones of one related group
# (a shared clone included). Their relatedness there is 1 if they share a
# clone, and otherwise half the product of the descent shares of their
# clones of one group, the largest over their groups in common (a
# member's share is 1 - parent_mismatch_rate, every clone's without
# `descent_share`). A pair is close kin at a step if its relatedness is
# `close` or more: 0.3 keeps a member with a member (0.48) and with a
# three-quarter relative (0.37), and drops a half relative (0.25).
#
# Returns the means over the chain's recorded steps of, per pair of the n
# hosts: `linked`, `close` and `relatedness` (n x n, symmetric).
chain_relatedness <- function(chain, n, close = 0.3, member_share = 0.98) {
  linked <- matrix(0, n, n)
  near <- matrix(0, n, n)
  related <- matrix(0, n, n)
  steps <- length(chain$clone_family)
  for (t in seq_len(steps)) {
    fam <- chain$clone_family[[t]]
    share <- if (is.null(chain$clone_descent_share)) {
      rep(member_share, length(fam))
    } else {
      chain$clone_descent_share[[t]]
    }
    carried <- lapply(chain$carried_clones, `[[`, t)
    host <- rep(seq_len(n), lengths(carried))
    clone <- unlist(carried)
    r <- matrix(0, n, n)
    for (g in split(seq_along(clone), fam[clone])) {
      if (length(unique(host[g])) < 2) next
      h <- host[g]
      c <- clone[g]
      # Every pair of (host, clone) in the group: 1 for one clone, half
      # the shares' product for two.
      value <- outer(share[c], share[c]) / 2
      value[outer(c, c, "==")] <- 1
      pair <- cbind(rep(h, length(h)), rep(h, each = length(h)))
      keep <- pair[, 1] != pair[, 2]
      best <- tapply(as.vector(value)[keep], list(pair[keep, 1], pair[keep, 2]), max)
      idx <- which(!is.na(best), arr.ind = TRUE)
      rows <- as.integer(rownames(best))[idx[, 1]]
      cols <- as.integer(colnames(best))[idx[, 2]]
      r[cbind(rows, cols)] <- pmax(r[cbind(rows, cols)], best[idx])
    }
    linked <- linked + (r > 0)
    near <- near + (r >= close)
    related <- related + r
  }
  list(linked = linked / steps, close = near / steps, relatedness = related / steps)
}
