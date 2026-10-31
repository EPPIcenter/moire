---
status: partly superseded by ADR-0006 (F-model formulation); the overfitted-mixture decision stands; frequencies-only assignment narrowed by ADR-0008 and ADR-0009; amended by ADR-0014 (proposed): on clone-sharing data the mixture holds only with shared clones modelled; amended by ADR-0016 (proposed): a population is broad structure at low drift, and a related subset at kin-level drift is a related group; amended by ADR-0017 (2026-10-22): on isolation by distance the mixture's populations follow the sampling frame, so they are not read as demes nor K as a count of them
date: 2026-09-15
---

# Correlated allele frequencies (F-model) and an overfitted mixture for the number of populations

Master puts a flat prior on allele frequencies and `multi-pop-inference` gave
each population its own flat prior, so populations were a priori unrelated and
small ones wandered freely. MOIRE-PS uses a correlated-frequencies prior in
the spirit of STRUCTURE 2's F-model:
\(p_{kl} \sim \mathrm{Dir}\big(1 + \theta_k\, p^{\mathrm{pool}}_l\big)\),
\(\theta_k = (1-F_k)/F_k\), with the shared table fixed at the pooled observed
allele frequencies and a per-population drift \(F_k \sim \mathrm{Beta}(1, 9)\).
Recently diverged parasite populations fit this; it regularizes small
components, lowers the cost of an extra table where populations are similar,
and yields a drift summary per population. \(F_k \to 1\) is master's flat
prior, so the model can switch the shrinkage off per population. For the
number of populations, \(K_{\max}\) is set generously and \(\pi\) gets a
symmetric Dirichlet whose concentration the user sets (\(\alpha_k \ll 1\) for
sparsity), so unsupported components empty and the count of occupied
components is a posterior quantity (Malsiner-Walli, Frühwirth-Schnatter & Grün
2016). The branch's `populations_prior` default of \(1/K\) did this by
accident while documented as a probability; PS names the parameter as a
concentration.

## Considered options

- Falush et al.'s form, \(\mathrm{Dir}(\theta_k p^{\mathrm{anc}})\) with a
  sampled ancestral table. Wherever \(\theta_k p^{\mathrm{anc}}_a < 1\) the
  density is unbounded at the table's floor. STRUCTURE draws tables from
  their conjugate conditional and never visits the floor; MOIRE's tables are
  updated by MH on the simplex (no conjugacy under the within-host
  likelihood) and do. Unobserved alleles sink, \(F_k\) is pulled to 1, and a
  degenerate table drags the ancestral one to a vertex. Rejected after
  observing it on simulated data with \(F_{ST} \approx 0.2\).
- \(\mathrm{Dir}(1 + \theta_k p^{\mathrm{anc}})\) with a sampled ancestral
  table. Bounded density, but the ancestral table's conditional is nearly
  linear when \(\theta_k\) is small and collapses to a vertex. Rejected.

  Postscript (ADR-0005, ADR-0006): the floor behaviour that sank both of
  these was caused by a sign error in the allele-frequency update's
  Jacobian, since fixed, not by the priors. Re-run after the fix, Falush et
  al.'s form with a sampled ancestral table is the best calibrated of the
  four combinations and is now the default; see ADR-0006.
- Fixed \(K\) with marginal-likelihood or WAIC comparison across runs.
  Multiplies runtime by the number of candidate \(K\) and is fragile for
  mixtures.
- Dirichlet process. Heavier machinery for the same effect at these sample
  sizes.

## Consequences

- Membership is informed by allele frequencies only in the first release; COI
  and relatedness hyperpriors are shared across populations so transmission
  intensity does not drive assignment. Per-population COI is a post-hoc
  summary over memberships. A per-population hierarchy is a later opt-in.
- With ~100 loci and low differentiation, the practical ceiling on resolvable
  populations is statistical, not computational; the sparse prior makes the
  model say so by emptying components.
- The shared table is pooled over the whole sample, so it is dominated by the
  largest population and a small population is shrunk toward the large one.
  A population whose frequencies match the pooled ones is explained with
  \(F_k \to 0\) and no free table parameters, so merging into one pooled
  population is cheap. That is the intended Occam behaviour.
- Beta(1, 9) on \(F_k\) charges roughly 16 nats per strongly differentiated
  population. Negligible with many loci; with very few loci and
  \(F_{ST} \gtrsim 0.2\), with `hierarchical_drift = FALSE`, `drift_beta` can
be set lower, though after the
  Jacobian fix the 8-locus, \(F_{ST} \approx 0.2\) simulation recovers both
  populations under the default.
- A population with no members has \((F_k, p_k)\) redrawn from the prior each
  sweep. Its tables then sit near the pooled ones, which is the state from
  which a sample can leave a merged population and start a split.
