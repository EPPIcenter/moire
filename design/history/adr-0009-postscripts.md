# ADR-0009 postscripts, as written on 2026-09-17

Moved out of `design/adr/0009-lineage-count-law-and-co-transmission.md`,
which keeps their conclusions. The measurements are here.

## Postscript: what the implementation measured (2026-09-17)

Built as `run_mcmc(co_transmission = TRUE)`, with a simulator path
(`simulate_data(co_transmission_fraction = )`) and
`summarize_co_transmission()`. Four of the estimates above were wrong, in
both directions, and one consequence is worse than anticipated.

**\(\omega_k\) is recovered better than predicted.** Posterior sd 0.018 to
0.027 at \(N = 200\) and 100 eight-allele loci, against the 0.042 above,
and 0.027 to 0.040 at \(N = 100\) and 50 loci. The estimate above used the
per-locus distinct-allele count as the data summary and was called a
conservative floor; it was, by roughly a factor of two. Truths of 0.1, 0.35
and 0.7 all fell inside the 95% interval.

**\(\psi\) does not have to be fixed.** The concern that \(\psi\) and
\(\omega\) would trade off in \(E[d] = J(1 + \omega\psi)\) and inflate the
reported fraction is real but small: sampling \(\psi\) rather than fixing
it changes \(\omega\)'s posterior sd by less than 0.002 (0.027/0.040/0.042
against 0.028/0.040/0.040), and \(\psi\) itself comes back at 0.31 to 0.33
against a truth of 1/3. `fixed_psi` stays as a way to state the assumption,
not as the precision setting it was expected to be.

**The cost is 1.6x, not 3x.** 0.0299 to 0.0477 s per sweep at \(N = 200\),
100 loci. The grid is about 3x the weight-terms, but those were never the
whole sweep. \(\psi\)'s full-likelihood MH move costs 2% — one pass per
sweep against the ten or so the per-sample moves make.

**Biallelic data are worse than "the weak case".** Predicted above as
\(I = 0.81\), wanting 300+ loci. Measured, at \(N = 200\) and 100 biallelic
loci, \(\omega\) is *biased*, not merely wide: 0.35 read as 0.22 and 0.10 as
0.28, with the truth outside the 95% interval both times, and the strain
count low by 1.3. Fitting the same data with the relatedness model gives a
strain count off by +0.3, so this is not the usual biallelic COI problem —
it is specific to this model, and it follows from its structure.
\(B \le J\) bounds \(e\) inside \([J, J(1+\psi)]\), so the inoculation count
is nearly determined by the effective COI, where relatedness can put any
\(m\) against any \(e\) by moving \(r\). The model buys identifiability of
the mechanism by being rigid, and rigidity is what hurts when the markers
cannot pin \(e\). **Multiallelic markers are a precondition, not a
preference.** With eight alleles both models agree on the shared quantities
to within 0.04 and this one adds \(\omega\).

**The drift confound is real, and the F-model handles most of it.** Two
populations of 100, 60 eight-allele loci, one \(\omega = 0.4\) shared by
both, fitted with the structure and without. Read against a no-structure
control at the same size, which comes back at 0.434, so \(\omega\) carries
a baseline upward bias of about +0.03 that has nothing to do with drift:

| \(F_{ST}\) | ignoring structure | leak | modelling it (K = 2) | residual leak |
|---|---|---|---|---|
| 0.05 | 0.501 | +0.07 | 0.517 / 0.431 | +0.04 |
| 0.15 | 0.570 | +0.14 | 0.489 / 0.426 | +0.02 |

So unmodelled structure inflates the reported co-transmission fraction
roughly in proportion to \(F_{ST}\), which is the failure this ADR
anticipated: drift and within-host co-transmission both make alleles
co-occur, and with one table for a structured sample the only place the
sharing can go is \(\omega\). Fitting `num_populations > 1` removes most of
it — at \(F_{ST} = 0.15\), +0.14 down to +0.02 — and less at
\(F_{ST} = 0.05\), where the labels themselves are poorly resolved, which
is the same fact wearing a different hat. **\(\omega_k\) from a
single-population fit on structured data should not be published.** This
ties the claim to slice 2, as expected.

The separate baseline bias of about +0.03 showed up at every scale and
truth tried (0.10 read as 0.126 to 0.128, 0.35 as 0.391, 0.40 as 0.434).
Run down later the same day with pure simulation-based calibration, it was
two shared defects in the latent-genotype proposal (a misstated density and
a sign error that squared the proposal term) plus two mixing ridges
specific to this model, \(B \leftrightarrow L\) through the lineage bound
and \((\omega, \psi)\) along \(\omega\psi = \) const. Fixed with a direct
reverse density, a per-locus latent move, a restricted redraw in the joint
moves, and collapsed moves on \(\omega_k\) and along the ridge; the design
doc's slice 9 has the measurements. 128-replicate SBC afterwards:
\(\omega\) rank mean 0.543 (KS \(p = 0.08\)), \(\psi\) 0.493
(\(p = 0.99\)). The bias is gone.

**A third precondition: the error-rate range.** With the sampler
calibrated, the recovery test at \(\omega = 0.6\) (\(N = 120\), 60
eight-allele loci) reads 0.38 under the package defaults, which put
\(\mathrm{Beta}(1, 1)\) on the error rates over \([0, 2]\). The fit
settles at 0.34 false negatives and 0.2 false positives per locus (truths
0.1 and 0.01) and explains the extra alleles as noise rather than
lineages, losing half a strain per sample. Bounding the rates to a range
the assay could plausibly have (\([0, 0.1] \times [0, 0.5]\)) gives 0.59
with the truth inside the interval. An extra observed allele is either a
false positive or a lineage, and presence/absence data cannot say which;
the prior decides. **Set the error rate priors from what is known about
the assay before reporting \(\omega_k\)**, and treat this as the case for
a read-count observation model, which sees false positives as low-count
alleles.

Superseded in form, not in substance, 2026-09-17: bounding the range via
`max_eps_pos` / `max_eps_neg` was a blunt instrument for the right
problem. The rates turn out to be close to unidentified under both
observation models, so what matters is where the prior is centred rather
than where it is truncated. `run_mcmc()` now defaults to 0.005 expected
false positives and 0.1 expected false negatives per locus. Prefer to
understate dropout; see "Error rate priors" in `?run_mcmc` for the
measured tolerance.

## Postscript 2: the decomposition does not yet pass a predictive check (2026-09-17)

Fitted to the Namibia data (2585 samples, 26 microsatellites of 7–35
alleles, `\doi{10.7554/eLife.43510}`), the model reads \(\omega \approx
0.78\) with \(\psi \approx 0.28\) and \(\lambda = 1.29\): within-host
diversity almost entirely from co-transmission rather than superinfection.
That agrees with the prior expectation for the setting, reproduces the
source paper's 77% polyclonal (76.7% by its own naive definition) and its
district ordering, and is stable against the nuisance parameters — a 17x
range in the assumed dropout rate moves weight-averaged \(\omega\) only
0.770 to 0.804, and the co-transmission share of excess lineages 0.656 to
0.625.

None of which is evidence that \(\omega\) is right, and a posterior
predictive check says it is not. The decomposition rests on the
across-locus **variance** of the lineage count, not its mean: both
within-host models have two free parameters per sample and so can match
any mean, and they differ only in how the variance is constrained (a free
per-sample \(r\) against one shared \(\psi\) with \(B \le J\)). Replicating
the observed allele counts from each model's own draws, against the
within-sample across-locus variance:

| statistic | observed | co-transmission | relatedness |
|---|---|---|---|
| mean count per locus | 1.613 | 1.649 | 1.637 |
| mean within-sample variance | 0.721 | 0.435 | 0.502 |
| sd of that variance | 1.005 | 0.551 | 0.592 |
| variance-to-mean slope | 1.310 | 0.709 | 0.804 |
| loci with 1 allele | 0.626 | 0.569 | 0.587 |
| loci with \(\ge 5\) | 0.028 | 0.020 | 0.021 |

Both match the mean to within 2% and miss every dispersion statistic by
30–40%, at \(p = 0.00\). The data are more dispersed than either model can
produce, and bimodally so: more loci showing exactly one allele *and* more
showing five or more, fewer in between. Splitting the gap, the
between-locus component is 0.104 observed against 0.049, and the residual
within-sample component 0.629 against 0.39 (co-transmission) and 0.46
(relatedness), so both halves are short by about a factor of two and the
larger absolute deficit is the residual.

**The co-transmission model is the further of the two from the observed
variance**, which is what the more constrained model should do: one shared
\(\psi\) and \(B \le J\) cannot generate as much across-locus spread as a
free per-sample \(r\). So \(\omega \approx 0.8\) is most likely absorbing
dispersion the model cannot otherwise express. Its stability under the
nuisance sweep says it is estimated *precisely*, not *correctly*. The
corollary "superinfection explains only 1–2% of polyclonal infections" is
in any case largely arithmetic downstream of a high \(\omega\) — it needs
\(B = 0\) at all \(J\) bites, probability \(0.2^J\) — and should not be
quoted as an independent result.

Two candidate sources for the missing dispersion, both on the observation
side of the seam rather than the within-host side:

- **Unequal within-host strain proportions.** The transmission process
  spreads \(d\) exchangeable lineages multinomially, but real infections
  have dominant and minority strains, so minority alleles clear the
  detection threshold at some loci and not others. That produces exactly
  the "mostly one allele, occasionally many" shape, and it is the larger,
  residual half of the gap.
- **Per-locus assay efficiency.** One error rate per sample is shared
  across all 26 loci, so systematic differences in amplification cannot be
  expressed; this is the between-locus half.

Neither is reachable from presence/absence data, which is a stronger case
for the read-count seam than the error-range argument above: that one was
a prior-sensitivity, this is a demonstrated misfit. **Until a within-host
model reproduces the observed dispersion, \(\omega_k\) should be treated
as exploratory** — the mechanism it names is real and worth estimating,
but this model has not yet earned the number. \(\psi \approx 0.28\), which
implies sibling IBD of 0.72 against 0.5 for full siblings and so a high
selfing rate, is the same caveat's other side: a plausible and independently
checkable figure resting on the same unvalidated variance structure.

Caveats on the check: one \(K = 8\) fit per model rather than a marginal
over \(K\), and modest ESS — neither can account for a 40% variance gap.
An earlier run of it drew the lineage count once per sample rather than
once per locus, which understated both models' predicted variance; the
figures above are after the fix, and the model ordering only appeared once
it was fixed.

## Postscript 3: reruns after the label-move fix (2026-10-06)

With more than one population, the label moves (Metropolized, Gibbs and
split-merge) left \(\omega_k\) out of the label conditional, and a sample's
\(\mathrm{Binom}(B \mid J, \omega_k)\) term stayed at its old population's
fraction until the next \(\omega\) update. `label_kernel_probe()` found the
Metropolized ratio wrong by up to 13.6 nats on 30 samples. Fixed in e2c2e26.
Both runs below that came from fits with \(K > 1\) were redone with the
scripts in `data-raw/co_transmission_checks/`, against the build before the
fix (4523d10) and after it, at the current default priors.

**Drift confound** (`drift_confound.R`). Two populations of 100, 60
eight-allele loci, one \(\omega = 0.4\), drift \(F\) of 0.05 and 0.15, two
seeds, 2000 + 2000 sweeps, two chains. "Realised" is
\(\sum B / \sum J\) in each simulated population.

| cell | realised | K = 2, before | K = 2, after | K = 1, after |
|---|---|---|---|---|
| F 0.05, seed 1 | 0.447 / 0.361 | 0.506 / 0.352 | 0.504 / 0.346 | 0.461 |
| F 0.05, seed 2 | 0.443 / 0.455 | 0.462 / 0.439 | 0.441 / 0.471 | 0.455 |
| F 0.15, seed 1 | 0.448 / 0.459 | 0.415 / 0.484 | 0.412 / 0.484 | 0.461 |
| F 0.15, seed 2 | 0.373 / 0.398 | 0.458 / 0.341 | 0.459 / 0.337 | 0.476 |

The no-structure control (one population of 200) read 0.390 and 0.340
against realised 0.414 and 0.370. Partition purity was 1.00 in every K = 2
fit, and the K = 1 fit is identical under both builds.

- The fix moved no estimate by more than 0.03. Sixty eight-allele loci put
  hundreds of nats behind each label and the missing term was a few, so it
  never changed one; the stale slot was rewritten every sweep.
- The gap between two populations at one shared truth (0.517 / 0.431 in
  postscript 1) recurs, and follows the data: the populations' realised
  fractions differ. Against them, the K = 2 errors average +0.009 with an
  RMS of 0.045, about one posterior sd.
- Ignoring structure reads about +0.04 above the pooled realised fraction,
  modelling it about +0.01. The leak did not grow with \(F\) here as it did
  in postscript 1, which ran before the calibration fixes; two seeds cannot
  settle that.

**Namibia** (`namibia_predictive.R`). All of `namibia_data`, K = 8,
3000 + 2000 sweeps, two chains, 100 replicates per chain. The statistics
reproduce postscript 2's observed column.

| statistic | observed | co-transmission | relatedness |
|---|---|---|---|
| mean count per locus | 1.613 | 1.661 | 1.634 |
| mean within-sample variance | 0.721 | 0.407 | 0.491 |
| sd of that variance | 1.005 | 0.535 | 0.586 |
| variance-to-mean slope | 1.310 | 0.671 | 0.789 |
| loci with 1 allele | 0.626 | 0.557 | 0.589 |
| loci with \(\ge 5\) | 0.028 | 0.020 | 0.022 |
| between-locus component | 0.104 | 0.053 | 0.050 |
| residual component | 0.628 | 0.359 | 0.445 |

Every dispersion statistic is at \(p = 0.00\) for both models, and
co-transmission is again the further of the two. \(\omega_k\) reads 0.84 to
0.97 across the eight populations (0.87 weighted), \(\psi\) 0.23; all eight
populations stay occupied, so K = 8 saturates again. The run before the fix
is not a clean comparison: that build also predates reading `is_missing`
from the data, and the script did not pass it, so it fitted missing
observations as empty. It read a variance of 0.38 and \(\omega_k\) of 0.82
to 0.98. Isolating the label fix alone was not run; the conclusion does not
depend on it.
