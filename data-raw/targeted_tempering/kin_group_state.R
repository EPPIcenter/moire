# The planted kin group's state at one recorded step of a chain (ticket
# 14): "group" when one family holds clones carried by at least half of
# `kin` and they are in the main population (the one with most samples);
# "group in a population" when such a family is in another; "population"
# when at least half of `kin` share another population and no family holds
# half of them; else "other". Recorded clone ids and families are 1-based
# (design/fit-object.md); under the urn a clone alone is in a family of
# its own, which holds one carrier.
kin_group_state <- function(chain, t, kin) {
  z <- vapply(chain$population_labels, function(v) v[t], 1L)
  main <- as.integer(names(which.max(table(z))))
  family <- chain$clone_family[[t]]
  held <- lapply(kin, function(i) unique(family[chain$carried_clones[[i]][[t]]]))
  counts <- table(unlist(held))
  top_family <- if (length(counts)) max(counts) else 0
  k <- as.integer(names(which.max(table(z[kin]))))
  if (top_family >= length(kin) / 2) {
    if (k == main) "group" else "group in a population"
  } else if (k != main && sum(z[kin] == k) >= length(kin) / 2) {
    "population"
  } else {
    "other"
  }
}
kin_group_states <- c("group", "group in a population", "population", "other")

# Per chain: the share of recorded steps in each state, and the switches
# between the three named states ("other" steps dropped).
kin_group_summary <- function(fit, kin) {
  per_chain <- lapply(fit$chains, function(chain) {
    steps <- length(chain$population_labels[[1]])
    s <- vapply(seq_len(steps), function(t) kin_group_state(chain, t, kin), "")
    named <- s[s != "other"]
    list(shares = table(factor(s, kin_group_states)) / steps,
         switches = sum(named[-1] != named[-length(named)]))
  })
  by_chain <- t(vapply(per_chain, function(x) as.numeric(x$shares), numeric(4)))
  colnames(by_chain) <- kin_group_states
  list(by_chain = by_chain, switches = vapply(per_chain, `[[`, 0, "switches"))
}
