---
status: accepted
date: 2026-11-07
---

# `max_coi` defaults to 20, and `check_fit()` flags a sample at the cap

`max_coi` bounds a sample's COI (under co-transmission, its strain count).
It defaulted to 40. Every eff-COI move sums the likelihood over each
candidate COI up to it, and each candidate's sum over lineage counts runs
up to it too, so the move's cost grows with it, roughly as its square; at
40 the eff-COI move was a third of a sweep on the full Namibia data.

## Decision

The default is 20. `check_fit()` flags a sample whose COI sits at
`max_coi` in more than `max_coi_share` (default 0.01) of the retained
draws, with the advice to refit with a larger `max_coi`; such a sample's
posterior is being cut off by the cap rather than by its data.

## Evidence

A fit of all 2585 Namibia samples at `max_coi = 40` (K = 1, 1000 + 1000
sweeps): the largest posterior mean COI is 15.0; no sample has a posterior
chance above 0.002 of a COI above 20; 7 in a million sample-draws exceed
20. The ZTPois prior at the learned mean COI (lambda about 5.3) puts a COI
above 20 more than 20 nats below its mode.

## Consequences

- A data set from a higher-transmission setting, or a wide panel whose
  samples show many alleles at a locus, can reach 20. The flag says so;
  the user raises `max_coi`.
- The mean COI hyperparameter and per-population means are truncated to
  `(1e-5, max_coi)` (ADR-0008), now to 20.
- Fits at the old default are unchanged when `max_coi = 40` is passed.
