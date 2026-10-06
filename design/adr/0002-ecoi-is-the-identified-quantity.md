---
status: accepted for the headline; narrowed by ADR-0007 (the fitted model keeps master's (m, r) with the m = 1 atom; e+ not pooled) and ADR-0011 (no P(m = 1) reported)
date: 2026-09-15
---

# Effective COI is the headline quantity; the COI / relatedness split is post hoc

The data identify the effective COI \(e = (m-1)(1-r)+1\) well. The
decomposition into a count \(m\) and a relatedness \(r\) is only weakly
identified: the likelihood depends on the distribution of independent draws
\(D = 1 + \mathrm{Binom}(m-1, 1-r)\), not just its mean, and the maximum
number of alleles observed at any locus bounds \(m\) below, so \((m, r)\) pairs
with the same \(e\) are distinguishable in principle. In practice a free
per-sample false-positive rate absorbs that evidence (an extra allele can be
called an error), so the split is confounded with the error model rather than
intrinsically unidentified. MOIRE-PS therefore reports \(e\) as the fitted
per-sample quantity, constrains \(\epsilon^+\) before trusting any \((m, r)\)
split, and recovers \(m\), \(r\), and the monoclonal fraction \(P(m=1)\) in a
post-hoc step under a stated COI law with a sensitivity sweep. No atom at
\(e=1\) in the fitted model.

The eCOI marginal reparameterization is a mixing improvement layered on this,
not the thing that makes the model honest; it is scheduled after the
population-structure baseline (design doc §2b).

## Considered options

- Sample \((m, r)\) directly, as master does. Mixes poorly along the \(e\)
  ridge and reports a monoclonal fraction that looks identified but is not.
- Fit \(e\) with a point mass at 1. Rejected on the eCOI branch: the mass is
  \(P(m=1)\), which depends on the assumed COI law, so it belongs downstream.

## Consequences

- When COI is marginalized, a free per-sample false-positive rate becomes
  weakly identified (polyclonals collapse to monoclonal by calling extra
  alleles errors). Pool \(\epsilon^+\) per locus with an informative prior.
- Summaries that report COI or relatedness must state the COI law they assumed.

Design notes (historical): `design/history/posthoc-coi-relatedness-recovery.md`,
`design/history/moire-ps-build-log.md` §2.

## Amended 2026-10-06

- The eCOI work shipped as a sampler change, not a marginal model (ADR-0007).
  The fitted model keeps the atom at \(m = 1\).
- \(\epsilon^+\) is constrained by an assay-centred prior (ADR-0009
  postscript) or by read counts (ADR-0010), not by per-locus pooling.
- ADR-0011 reports no monoclonal fraction.
