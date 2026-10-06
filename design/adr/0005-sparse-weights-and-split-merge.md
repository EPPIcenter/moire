---
status: accepted
date: 2026-09-15
---

# Sparse mixing weights by default, and a split-merge label move

The count of occupied populations is a posterior quantity in MOIRE-PS
(ADR-0004), which only works if surplus populations actually empty. Two
changes make them do so. The concentration on \(\pi\) defaults to 0.01
rather than 1: a surplus population then costs about \(\log \alpha\) nats to
keep occupied, enough to beat the chance likelihood gain of a splinter group
at 20–50 samples per population. And labels are updated not only one sample
at a time by Gibbs but also by a split-merge move (Jain and Neal 2007) that
proposes a whole population's labels at once, together with new tables for
the populations involved, a fresh \((F_k, p_k)\) from the prior for a
population being emptied, and \(\pi\) from its conditional given the proposed
counts. Sequential allocation (Dahl 2003) builds the split; the allocation
order is an auxiliary variable shared by both directions so one random order
serves both. Table proposals are the near-conjugate
\(\mathrm{Dir}(\max(\theta_k p^{\mathrm{anc}} + c, 0.5))\) with \(c\) the
effective allele counts of the proposed members (effective COI spread over
the latent alleles), which is what centres them well enough to be accepted.
(Originally \(1 + \theta_k p + c\); the additive one cost small populations
30 to 50 nats per merge and left singletons stranded. Design doc, "Trapped
singletons".)

The investigation that produced this move found the bug that had been
shaping every earlier result: the allele-frequency update's logit-Jacobian
had the wrong sign in every MOIRE version through 3.7.0, rewarding moves
toward the simplex boundary. Verified against a pure-prior target and fixed.
It had driven unobserved alleles to the floor, let splinter populations fit
their few members "perfectly", and produced the merge trap and the floor
behaviour recorded under slices 1 and 2. With it fixed, and \(\alpha = 0.01\),
every acceptance test for the number of populations passes from random starts
across seeds, with or without the split-merge move.

## Considered options

- Keep \(\alpha = 1\) and rely on the F-model's Occam factor alone. The
  factor is real but the label prior at \(\alpha = 1\) charges almost
  nothing for a small extra population, and with \(3L\) free parameters per
  table there are many candidate splinters. Every population stayed occupied.
- A Gamma hyperprior on \(\alpha\), learned from the data (Malsiner-Walli et
  al. 2016). Deferred; a fixed 0.01 works across the simulated regimes, and
  the hyperprior is a small addition if real data disagree on the order of
  magnitude.
- Jain and Neal's restricted-Gibbs launch state with intermediate table
  updates instead of one-shot table proposals. Handles non-conjugate
  components without a good analytic proposal, at several times the cost per
  move. Not needed once the effective-count proposal was centred.
- Table proposals centred on the fitted tables (average for a merge, parent
  adjusted by count ratios for a split). Tried; worse for small groups
  because it ignored the prior's concentration, which dominates their
  posterior width.
- Drop the split-merge move, since the Gibbs sampler with a sparse
  concentration and the corrected table update already passes the tests. Kept
  at about 7% of a sweep: it is the move that lets a whole group change
  population at once, which matters more as \(K\) and the number of loci
  grow, and its balance was checked (the occupied-count posterior agrees with
  and without it).

## Consequences

- `population_concentration` defaults to 0.01. Users who want every
  population occupied regardless of support set it to 1.
- `split_merge_interval` (default 1; 0 disables) and five acceptance counters
  (`split_accept`, `split_attempt`, `split_blocked`, `merge_accept`,
  `merge_attempt`). The move's accepted rate is low by design; it fires when a group
  should move.
- \(K = 1\) is no longer bit-identical to 3.7.0. Draws differ through the
  Jacobian fix only. Rare-allele frequency estimates and summaries derived
  from them (heterozygosity) shift toward the flat-prior Bayesian values;
  common alleles, COI, error rates and relatedness barely move.
- The single-population regression test against master is retired in favour
  of a test that the allele-frequency update targets its prior with no data.
- The Metropolized single-sample label move for cost flat in \(K\) shipped
  as `label_gibbs_interval` (default `"auto"`; ADR-0003).
