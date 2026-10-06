---
status: accepted; implemented as `label_gibbs_interval` (f256a86, a808433)
date: 2026-09-15
---

# Population membership is an explicit label updated by Metropolis-Hastings, not marginalized

`multi-pop-inference` integrated membership out of the likelihood, so every
per-sample proposal evaluated the transmission likelihood under all \(K\)
frequency tables and every allele-frequency proposal touched every sample:
\(O(NLKT)\) per sweep, which is what capped \(K\) in practice. MOIRE-PS
carries a label \(z_i\) per sample. Per-sample updates evaluate only
\(p_{z_i}\); \(p_{kl}\) updates touch only samples in \(k\); \(\pi\) is a
conjugate Dirichlet Gibbs draw. The label move proposes one \(k'\) from an
informed proposal and accepts by MH, so the sweep is \(O(NLT)\) with no factor
of \(K\). A full Gibbs pass over \(z\) runs every \(M\) sweeps to guard mixing
and to produce Rao-Blackwellized membership probabilities for output.

## Considered options

- Marginalized membership (the branch). Better \(z\)-mixing per sweep, but
  linear in \(K\) everywhere and no natural home for per-population
  hierarchies.
- Explicit labels with Gibbs only. Removes \(K\) from every step except the
  label update, which stays \(O(NLKT)\). Several-fold better than the branch;
  not a change in scaling. This is slice 1 of the build order, then replaced.

## Consequences

- A uniform label proposal accepts at roughly \(1/K\) for well-separated
  populations; the informed proposal is not optional.
- Empty components cost nothing, which the overfitted-mixture approach to
  \(K\) (ADR-0004) relies on.
- Do not reintroduce ordering constraints on \(\pi\) or \(z\) inside the
  sampler; relabel post hoc.

## Amended 2026-10-06

The shipped label move proposes \(k' \sim \pi\), not an informed proposal,
and accepts by the likelihood ratio (`Chain::update_z_mh`). It relies on the
sparse \(\pi\) of ADR-0005; `label_gibbs_interval = "auto"` picks the Gibbs
interval (1 or 10) from the two kernels' velocities, falling back to Gibbs
every sweep on weakly separated data.
