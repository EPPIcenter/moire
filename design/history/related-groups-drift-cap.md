# Related groups, ticket 10: the low-drift population prior

Results for `max_drift` (2026-10-17, branch `rg-10-low-drift-prior`). They
belong in ADR-0016 once it lands on `related-groups`; until then they are
recorded here. Ticket 11 decides the default.

## The option

`max_drift` (default 0.99) is the upper end of the drift prior's support:
\(F_k \sim \mathrm{Beta}(a, b)\) truncated to \([10^{-6}, F_P^{\max}]\),
fixed or learned. The truncated Beta, its normaliser (the regularised
incomplete beta, `R::pbeta`) and inversion draws already existed for the
fixed bounds of ADR-0006; the option replaces the constant upper bound with
`Parameters::max_drift`. Every move that touches a drift reads it: the
drift random walk, the hyperprior updates, the empty-population draw and
the split-merge's fresh drift. A starting drift (the prior mean) at or
above the cap starts at half the cap.

## Checks

| Check | Result |
|---|---|
| Option off: chains bit-identical (`bit_identity.R`, 8 configurations) against `related-groups` at `c879b13` | 8 of 8 |
| Data-free, learned prior, 40,000 sweeps (`drift_cap_prior.R`) | mean of \(\mu\) 0.50, 0.49, 0.52 at caps 0.15, 0.25, 0.35 (prior 0.50), KS distance 0.01 to 0.03 for \(\mu\), \(\kappa\) and \(F\) |
| Same, normaliser left out of `log_drift_density` | mean of \(\mu\) 0.12, 0.16, 0.21; KS distance 0.51 to 0.66 for \(\mu\); goes red in `test-populations.R` |
| One population at K = 8 without clone sharing, 6 data seeds x 4 chains (`drift_cap_populations.R one`) | 0 of 24 chains at one population, at every cap and uncapped; every chain holds 5 to 8 |
| Same with clone families | 20, 20, 22, 17 of 24 at uncapped, 0.15, 0.25, 0.35 |
| Two populations (F = 0.1) from random labels, K = 2, 6 data seeds, 18 chains (`drift_cap_populations.R two`) | without clone sharing 17, 17, 18, 18 correct (ARI ≥ 0.9); with clone families 18, 17, 18, 18 |

Pass on one-population data means one occupied population at ≥ 89% of
steps (ADR-0015, 2026-10-15). Without the cap the spare populations of the
plain fit have drifts of 0.4 to 0.97; capped, they sit at the cap and stay
occupied. The one two-population failure with clone families is at 0.15,
where a chain merged the populations; uncapped, the largest drift a chain
draws for these populations is 0.12 to 0.33.

## Zambezi at K = 8 without clone sharing

`zambezi_drift_cap.R`: 4 chains, 2,000 + 500 sweeps, seed 1, about 3
minutes a fit on 2 cores. The reference is chain 1 of the uncapped fit,
which makes populations of 284, 45, 38, 26, 24, 22, 11 and 7 samples (as in
ADR-0015's plain fit) with posterior mean drifts of 0.03, 0.07, 0.14, 0.17,
0.20, 0.21, 0.22 and 0.19. Every population of the uncapped fit is already
below 0.25.

| Reference population | 284 | 45 | 38 | 26 | 24 | 22 | 11 | 7 |
|---|---|---|---|---|---|---|---|---|
| Kept, uncapped chains 2 to 4 | 2 | 1 | 0 | 0 | 3 | 2 | 0 | 0 |
| Kept, 0.15 (of 4) | 2 | 0 | 0 | 1 | 3 | 3 | 2 | 0 |
| Kept, 0.25 (of 4) | 3 | 0 | 0 | 1 | 0 | 2 | 1 | 1 |
| Kept, 0.35 (of 4) | 3 | 0 | 0 | 1 | 2 | 2 | 0 | 0 |

"Kept" is `zambezi_populations.R`'s rule: one population of the chain holds
≥ 80% of the reference population's samples and draws ≥ 80% of its own
from it. Every chain at every cap holds 7 or 8 occupied populations. The
cap dissolves no group: the 24-sample group (clone carriers, one family
carried by 23 of them, per ADR-0015), the 22 and the 11 stay together (88% to 100% of
their samples in one population) in every chain at every cap. Where they
are not "kept" they are merged with another small group, as in the
uncapped chains. The 45 and 38 split between chains, capped or not. At
0.15 the small populations' drifts sit at the cap.

## Reading for ticket 11

A cap between 0.15 and 0.35 does not, by itself, stop a group of related
infections from being a population. Without clone sharing a kin group
still fits far better as a population held at the cap than in the main
population, on simulated data and on Zambezi. The cap can only decide
where such a group goes once groups offer it another home. On the
population checks it costs nothing at 0.25 or 0.35. At 0.15 it is at the
drift of the simulated populations, and one chain in 18 merged them.
