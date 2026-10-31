---
status: proposed; narrowed by ADR-0017 (2026-10-22): the one neutral score fits clines shared across loci, not neutral isolation by distance
date: 2026-09-26
---

# Coordinates can replace populations: a smooth allele-frequency surface, with a spatial prior on effective COI

The discrete mixture answers "which samples share a table". A cline or a
connectivity scale is a slow change in allele frequencies that is shared
across loci, and a mixture can only write it as a row of labels.
`run_mcmc(spatial = TRUE, coordinates = )` gives each sample a frequency
table at its own coordinate. `calc_transmission_process` already takes a
table, so the lineage-count sum, latent genotypes and observation model
are unchanged. The surface sits on the frequencies themselves. Smoothing
raw calls, or the effective allele counts, would paint the transmission
gradient onto the map: a high-COI clinic shows more alleles.

## Decision

- **One neutral score on knots.** \(p_l(x) = \mathrm{softmax}(\alpha_l + B_l f(x))\),
  with sum-to-zero baseline and loading per locus. \(f\) is a Gaussian
  process with exponential kernel \(\exp(-d/\ell)\), unit variance, held at
  knots (one per distinct coordinate, k-means centres past
  `max_spatial_knots = 40`) and kriged to samples. The knot values are
  whitened (\(u = L(\ell)w\), \(w \sim N(0, I)\)). The loadings carry the
  size of the cline, so variance and loading do not trade. \(B_l = 0\) is
  the \(K = 1\) table, and the chain starts there. \(\ell\) is log-uniform
  on `spatial_length_range`, which defaults to min(10 km, a fifth of the
  furthest knot distance) up to that distance. A length at the ceiling is
  the "no cline" answer. The sign of \(f\) is fixed after sampling, so
  that it increases with easting.
- **Resistance loci get their own field**, a biallelic logit with its own
  length and a half-normal scale floored at \(10^{-3}\), not a loading on
  \(f\). A second process with a similar kernel can imitate a multiple of
  \(f\), and the loading would be an arbitrary split. How closely
  resistance follows \(f\) is a correlation computed after sampling.
- **A spatial prior on effective COI, not on COI and relatedness.**
  \(\log\mu(x) = \alpha + h(x)\), on the same knots, with its own length and
  scale. A scale at the floor is one shared mean. With relatedness on (and
  co-transmission off, `Chain::spatial_ecoi()`), each sample's \(e\) gets an
  extra LogNormal(\(\log\mu(x_i)\), 1) factor; the ZTPois prior on \(m\) and
  the shared prior on \(r\) stay. Without relatedness, \(\mu(x)\) is the
  Poisson mean of \(m\). Under co-transmission it is the Poisson mean of
  inoculations. The surface moves only the prior and never recomputes
  genotype likelihoods.
- **Moves.** Crank-Nicolson for each set of whitened weights. A joint
  rescale of the weights against the loadings (or against the field
  scale), which leaves the likelihood alone. A length draw that is not a
  random walk: the length is drawn from the GP conditional of the current
  knot values on 32 log-spaced bins, the weights are re-tied so the knot
  values stay fixed, and an MH ratio adds back the likelihood. Per-locus
  random walks for baseline and loading.
- **`num_populations` must be 1.** Coordinates replace labels.
  `update_p` hands over to the field, the F-model does not run, and
  `allele_freqs` is the average of the per-sample tables.

## Rejected

- **Smoothing membership** (a GP on label logits). It is cheaper, but it
  cannot show a cline that lies within one population.
- **Separate surfaces for COI and relatedness, or for the co-transmission
  fraction.** The alleles pin \(e\). Two surfaces for one quantity trade
  against each other. On Namibia a Poisson-mean surface gave clinic means
  of 3 to 12. Facility relatedness was whatever reconciled those means
  with \(e\), and the clinic contrasts collapsed once \(e\) was mapped.
- **A random-walk length.** It froze. Three Namibia chains sat at 35, 56
  and 121 km, one in a 1.6 km band. Under the prior, the conditional draw
  raised the length ESS from about 20 to 262, and on the cline simulation
  from 12 to 151.
- **Surface plus discrete populations** (built, never committed, rolled
  back). Component 1 was pinned to the surface, and others saw
  \((1-F_k)p(x) + F_kq_k\). On simulation a large departure was
  identified (\(F \approx 0.77\)). A null component at \(F \approx 0.09\)
  (interval 0.01 to 0.19) could not be told from the surface, and the
  background samples flipped onto it. The Namibia satellites sit at drift
  0.05 to 0.12, inside that band. The cost was a pinned component, a
  split-merge path that must not touch its table, and labels that do not
  identify. The two models stay separate fits.

## Consequences

- Namibia (29 facilities, after the sampler change): the frequency length
  sits at the ceiling, 438 km (370 to 467), and the scores span about 0.1.
  These microsatellites show no cline. The earlier west-to-Zambezi story
  was a stuck chain. Effective COI does vary: about 1.5 in Zambezi and at
  Nyangana, about 2.1 in the Andara pocket. The length of the eCOI surface
  is not settled (15 to 467 km).
- PPC: the mean allele count and both regional means fall inside the
  predictive interval. Within-sample variance (0.72 against 0.47) misses,
  as it did without the surface. Between-facility frequency variance is
  0.0077 against 0.0046, and that excess is lumpy: a plane explains 12%.
  That lumpy excess is what the mixture's satellites absorb.
- Knot weights still mix slowly (ESS about 15 to 30 per 200 draws on
  simulation, about 2 on Namibia's nearly flat field). The length draw
  assumes samples sit on knots, so between-knot samples raise rejections.
- `population_coi = TRUE` is silently dropped under `spatial = TRUE`,
  because it is forced off when `num_populations` is 1.
- The spatial `Chain::` methods live in `src/spatial_field.cpp`, not
  `src/chain.cpp`; the eCOI prior hooks `spatial_ecoi_log_prior*` are in
  `chain.cpp`.

## Open questions

- Beta-binomial lineage count. The across-locus spread the PPC misses
  points at shared segregation inside a brood, or at host-specific
  microsatellite dropout, and these 26 loci cannot tell them apart.
  Partial linkage moves the check the wrong way. Does the 1.5 vs 2.1
  contrast survive a looser variance law?
- LogNormal(·, 1) is a fixed per-sample spread, and it multiplies the
  ZTPois prior on \(m\) rather than replacing it, so \(\mu(x)\) is the
  median of the extra factor, not of the whole prior on \(e\). Is that the
  right reading of the joint prior?
- A resistance map needs a panel with a SNP and coordinates. An
  unpublished amplicon panel is the candidate.
