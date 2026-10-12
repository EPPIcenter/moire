---
status: accepted for the seam and the sampler; omega_k exploratory pending a
  within-host model that reproduces the observed across-locus dispersion
  (postscript 2). Implemented 2026-09-17. Error-rate precondition and the
  read-count case continue in ADR-0010. Amended by ADR-0014 (proposed):
  clone sharing enters at the same seam, as founders next to the law.
date: 2026-09-17
---

# The per-locus lineage-count law is the seam; co-transmission goes behind it

ADR-0007 kept master's model and changed only the sampler's coordinate, on
the grounds that the mixing failure it was chasing was a sampler failure.
That still holds for what it decided. It also left the relatedness prior as
master had it, \(r_i \sim \mathrm{Beta}(a, b)\) with a flat default, and
flat is a statement we do not believe: it says \(r = 0.37\) is exactly as
plausible as \(r = 0.05\), so the only thing holding \(m\) down at a given
\(e\) is the ZTPois tail. At \(e = 4.8\), \(\lambda = 6\) the conditional
over the ridge has \(E[m \mid e] = 6.6\) and \(P(m \le 5) = 0.32\); under a
prior that decays it is 5.5 and 0.67. The vignette's COI panel has been
showing that nat-for-nat.

The question "what should the prior on \(r\) be" has no good answer in
\(r\)'s own units, because nobody has a prior belief about the per-locus
probability that a strain adds no new lineage. It has a good answer one
level down, in the units the biology comes in: how many times was this host
inoculated, and how many of those inoculations carried co-transmitted
siblings.

## What the data can actually say

The likelihood is not a function of \(e\) alone. Per locus the transmission
process draws \(d\) distinct lineages with \(d - 1 \sim \mathrm{Binom}
(m - 1, 1 - r)\) and evaluates \(f(d) = (1 - \mathrm{pam}(d))\,
(\sum_{a \in S} p_a)^d\); it consumes the whole law of \(d\), so
configurations that match \(e = E[d]\) still differ in
\(\mathrm{Var}[d] = (m - 1) r (1 - r)\). Superinfection (\(r \approx 0\),
every locus sees exactly \(m\) lineages, zero dispersion) and
co-transmission (\(r \approx 1/3\), the lineage count spread across loci)
are therefore distinguishable, and over-dispersion of per-locus
heterozygosity beyond what any single \(m\) can produce is the signal.

Quantified, with \(m\) summed out under its prior so that only evidence
surviving a free COI counts, using the per-locus distinct-allele count as
the data summary (a function of the observed set, so a conservative floor),
false negatives 0.10, false positives 0.01, 10 roughly even alleles,
\(\lambda = 3\), and the superinfection component given background
relatedness spread over 0 to 0.15 rather than exactly zero:

| loci | log-LR \(\mid\) co-transmission | \(\mid\) superinfection | accuracy | \(I(\omega)\) | sd\(\,(\omega)\), \(N = 200\) |
|---|---|---|---|---|---|
| 30 | +1.80 | −1.37 | 0.77 | 1.86 | 0.052 |
| 100 | +6.00 | −3.78 | 0.86 | 2.87 | 0.042 |

Marker diversity is the binding constraint, not sample size or COI. Four
alleles per locus is fine (sd 0.048 at \(N = 200\), 100 loci); biallelic is
the weak case (\(I = 0.81\), sd 0.078, wanting 300+ loci). Letting the two
components overlap (superinfection to 0.2, co-transmission from 0.25) costs
little: accuracy 0.77, sd 0.051. Higher COI does not hurt — \(\lambda = 5\)
and \(7\) are marginally better, since more strains means more duplication
to observe.

So a co-transmission fraction is a reportable quantity from the panels MOIRE
is built for, and per-population fractions are the interesting form of it:
that is the axis Zhu et al. (2019) found the mechanism varies along, from
whole genomes. Per-sample evidence is 0.77–0.86 accuracy, which is a
probability to report, never a call.

## Decision

1. The lineage-count law is the seam, and the models are instances of one
   family over it (design doc §2c). The per-locus count is
   \(d = \text{base} + \mathrm{Binom}(n, q)\): MOIRE without relatedness is
   \((m, 0, \cdot)\), a point mass; with relatedness, \((1, m-1, 1-r)\);
   the co-transmission model, \((J, B, \psi)\) below. `LineageLaw` names
   the instances and exposes the three functionals the rest of the sampler
   reads — the weights, the top of the support, the mean — so the claim
   that a model reaches the likelihood only through \(\nu\) is stated by
   the type rather than left to comments. One weight routine serves every
   instance, called once per weight set and not per term, so nothing
   virtual enters the inner loops.
   `calc_transmission_process` and `eff_coi_log_marginal` had been building
   the same law with different arithmetic (a coefficient table in linear
   space, and `lgamma` plus an `exp` per term); they now share the first,
   which is also where the eff-COI sum's remaining `exp` cost went.

2. Behind that seam, as an opt-in model choice in the manner of
   `population_coi` (ADR-0008): a host receives \(J \sim
   \mathrm{ZTPois}(\lambda_J)\) inoculations, of which \(B \sim
   \mathrm{Binom}(J, \omega_k)\) carry co-transmitted siblings; a
   co-transmitting inoculation contributes a second lineage at a locus with
   probability \(\psi\), a clonal or selfed one never does. Then
   \(d = J + \mathrm{Binom}(B, \psi)\) and \(e = J + B\psi\).
   \(\omega_k\) is the co-transmission fraction, per population, with a
   Beta prior, updated by a collapsed MH move with \((J, B)\) summed out
   and then a conjugate Gibbs draw from
   \(\mathrm{Beta}(a + \sum B_i,\ b + \sum (J_i - B_i))\) over the
   population's members. \(\psi\) is one shared scalar with an MH update.
   \((J_i, B_i)\) is a small discrete pair, so its update is an exact Gibbs
   draw over the enumerated grid \(J \ge 1\), \(0 \le B \le J\),
   \(J + B \le \texttt{max\_coi}\), reusing the per-locus \(f(d)\) the
   eff-COI move already builds for every \(d\).

   It is a generalisation, not an alternative: \(B = 0\) is MOIRE without
   relatedness (the inoculation count as the COI) and \(J = 1\) is MOIRE
   with relatedness exactly, at \(m = B + 1\) and \(r = 1 - \psi\). So
   master's \(r\) was describing within-brood duplication all along, for a
   host assumed to have been inoculated once; what the new model adds is
   letting \(J\) exceed one and giving the mechanism a population-level
   parameter. Both reductions are checked in `test-lineage-law.R`.

3. ADR-0007's "the model is master's, unchanged" is no longer a constraint
   on MOIRE-PS, only a description of the default. Its sampler decision
   stands and is what makes this cheap: because the move already sums over
   the lineage law at fixed per-locus factors, a different law is a
   different set of weights, not a different sampler.

## Consequences

- The default path is unchanged and stays the reference for every prior
  reproduction test. The seam alone is verified by digest against the
  previous build on the transmission side and to rounding on the eff-COI
  side, the standard §4 already uses for linear-space changes.
- With the option on, the sampler gets *simpler*, not harder: a discrete
  Gibbs draw on \((J, B)\) replaces the logit random walk on \(e\), its
  adaptive variance, the trans-dimensional jump to the \(m = 1\) atom and
  the \(1/(m-1)\) Jacobian, all of which exist to manage a continuous \(r\)
  next to an integer \(m\). Monoclonality becomes the ordinary grid point
  \((J, B) = (1, 0)\). \(\omega_k\) and \(\lambda_J\) are conjugate or
  near it.
- Cost goes up by roughly the ratio of grid sizes. The eff-COI sum spends
  \(\sum_{m} m \approx 324\) weight-terms per sample per locus; the
  \((J, B)\) grid spends about 910 under `max_coi = 25`, so about 3x a term
  that is 10% of the sweep, before pruning by the \(J\) prior. Acceptable,
  and the exp-per-weight removal pays part of it back.
- What the model reports changes, which is the real cost. The number of
  strains \(m\) is not a parameter of the co-transmission model: what the
  data see is lineages per locus, and a brood of siblings presents as one
  or two of them however many strains it contains. So with the option on,
  `coi` is \(J\), the number of inoculations, and `relatedness` is derived
  (\(e\) is reported as before). That is arguably the honest COI — it is the
  quantity epidemiology asks about — but it is not the same number 3.7.0
  returned, and the option's documentation has to say so.
- The confound to check before any \(\omega_k\) is published: drift and
  within-host relatedness both create allele sharing, so a badly estimated
  population table could leak dispersion into \(\omega_k\). Needs a
  simulation with known structure and known co-transmission. The F-model is
  what makes the separation possible at all, so this ties slice 2 to the
  claim.
- Not addressed here: the default relatedness prior. Under the co-transmission
  model there is no \(r\) to put a prior on, but users on the default path
  still have a flat Beta and the COI inflation above. Changing that default
  is a separate, smaller decision, worth taking on the empirical
  distribution (mean within-host relatedness 0.38 with range 0 to 0.90 in
  Thiès; single-bite dual infections near 1/3) rather than on flatness.

## Postscript summary (2026-09-17)

The full measurements are in `design/history/adr-0009-postscripts.md`.

- \(\omega_k\) recovers better than the estimate above (sd 0.018-0.027 at
  \(N = 200\), 100 eight-allele loci). \(\psi\) can be sampled; `fixed_psi`
  states an assumption, not a precision setting. Cost is 1.6x a sweep.
- Three preconditions for reporting \(\omega_k\): multiallelic markers
  (biallelic data bias it, both directions); `num_populations > 1` when the
  sample is structured (unmodelled drift inflates it roughly in proportion to
  \(F_{ST}\)); error-rate priors centred on the assay (`run_mcmc()` defaults,
  0.005 false positives and 0.1 false negatives per locus).
- A +0.03 baseline bias was two latent-genotype proposal defects plus two
  mixing ridges, found by simulation-based calibration and fixed (e94e31e).
- **Exploratory status.** On Namibia (\(\omega \approx 0.78\),
  \(\psi \approx 0.28\)) both within-host models match the mean allele
  count and miss every across-locus dispersion statistic by 30-40%
  (\(p = 0.00\)); the co-transmission model misses by more. \(\omega\) is
  precise, not validated, until a within-host model reproduces that
  dispersion. The check is `data-raw/co_transmission_checks/`.

## Amended 2026-10-06

Since e2c2e26, \(\omega_k\) enters the label conditional, so the label and
split-merge moves score it alongside the transmission term. Before that,
with more than one population, the label moves left it out and the label
conditional was wrong by up to 13 nats on small data. The two pieces of
evidence above that came from such fits were rerun (measurements in
`design/history/adr-0009-postscripts.md`, postscript 3):

- The drift confound stands, smaller: ignoring structure reads about
  +0.04 above the realised fraction, modelling it about +0.01. The fix
  moved no estimate by more than 0.03; labels were never in doubt there.
  The two populations' differing fractions at one shared truth follow the
  fractions each simulated population actually carried.
- The Namibia check still fails, by the same margin. Both models
  underpredict the within-sample variance (0.41 co-transmission, 0.49
  relatedness, against 0.72), and every dispersion statistic is at
  \(p = 0.00\). \(\omega_k\) stays exploratory.
