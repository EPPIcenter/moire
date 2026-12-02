---
status: accepted; dropout threshold widened by da5df0d (`detection_reads`)
date: 2026-09-17
---

# Dropout is a consequence of unequal strain proportions, not a rate

## Context

The presence/absence observation model gives each sample a false-negative
rate \(\epsilon^-_i\), free on \([0, \mathtt{max\_eps\_neg}]\), and every
unreported allele is equally surprising under it. Nothing in the data
separates "this host carries a third lineage the assay missed" from "this
host carries two and the assay is noisy", so the rate absorbs real
lineages. ADR-0009 measured the damage: at the package defaults a
simulated \(\omega = 0.6\) read as 0.38, and the fit settled at 0.34
expected false negatives per locus against a truth of 0.1. Bounding the
prior to what the assay can actually do recovered it, which is why
the error-rate priors have to be set from the assay before \(\omega_k\)
is reported (ADR-0009 postscript). A precondition is not a fix.

Two separate findings then pointed at the same missing ingredient. The
Namibia predictive check (ADR-0009 postscript 2) showed both within-host
models underpredicting the across-locus variance of the allele count by
30-40%, with the residual half of the gap attributable to unequal
within-host strain proportions. And an unpublished amplicon panel that
carries read counts showed those proportions directly: the minor allele
at a polyallelic locus takes a median 13% of the reads, and a host's
minor fraction varies far less within the host (IQR 0.065) than across
hosts (IQR 0.204). Hosts are a few strains at fixed, unequal proportions,
and a minor strain at 2% is what an upstream 1% filter is on the edge of
removing.

That is a mechanism, and a mechanism can be modelled rather than
absorbed.

## Decision

Model the per-allele read counts. A host's strain proportions are
\(\mathrm{Dirichlet}(\kappa_i)\), one latent per sample, and an allele
goes unreported when its read fraction falls under the floor the upstream
filter applied (since da5df0d, the larger of that floor and the assay's
`detection_reads` threshold in expected reads). Dropout is then not a parameter but a function of how
uneven the host is, how many alleles the genotype carries, and how deep
the locus was sequenced.

The observation is the pair (which alleles were reported, their counts),
and the likelihood factors along it, which is what lets the existing seam
stand:

\[
P(S, y_S \mid A) \;=\;
\underbrace{\textstyle\prod_{j \notin S} \delta_j \prod_{j \in S} (1 - \delta_j)}_{\text{which alleles were reported}}
\;\times\;
\underbrace{\mathrm{DirMult}(y_S \mid D, \alpha_S)}_{\text{their counts}}
\]

with \(\alpha_j = \kappa_i\) for an allele the latent genotype carries and
\(\kappa_i \rho\) for one it does not. The first factor has the same four
terms the presence/absence model has; what changed is that a present
allele's \(\delta\) depends on the genotype's size \(a\) and the locus's
depth, being the probability that \(\mathrm{Beta}(\kappa, \kappa(a-1))\)
falls under the floor. The second factor is what separates a reported
allele at 40% of a locus from one at 1.2%. Both factors are proper, so
their product is a distribution over observations, and **the
presence/absence model is the case where \(\delta\) is a constant and the
second factor is dropped** -- the same relation slice 9 established
between the co-transmission and relatedness models, one level down.

Three commitments inside that, each of which we got wrong first:

**Dropout has two sources and they are not alike.** The floor is one. The
assay losing an allele outright is the other, at the presence/absence
model's rate. Keeping both is not decoration: a lone lineage takes every
read, so under a pure floor model its dropout probability is exactly
zero, which makes a single-allele genotype with an unreported allele an
impossible state rather than an unlikely one. \(\epsilon^-\) therefore
goes on meaning something here -- the half of dropout the reads cannot
see.

**Only the floor's half of the reporting factor cancels.** The counts are
censored below, so their density has to be conditioned on having cleared
the floor, and that normaliser is the same probability the first factor
charges. Leaving both in counts the floor twice; because the surviving
fractions then look more even than the host is, \(\kappa\) reads high
(0.73 against a truth of 0.3). Cancelling the whole factor instead fixes
\(\kappa\) and removes the only thing holding \(\epsilon^-\) down, which
then runs to 0.69 against 0.10 under presence/absence and takes the
lineage count with it (3.54 against a truth of 2.50). The assay's half is
a plain Bernoulli, not a truncation, and has to stay.

**The model is unphased.** Every allele of a genotype gets the same
concentration; the model does not track which lineage is the minor one
across loci. That is the deliberate limit of this slice: it keeps the
genotype-as-a-set representation that the lineage law, the latent-genotype
proposals and every collapsed move assume, and it captures the level of a
host's minor fraction, which is what the amplicon panel shows is
consistent. It does not capture the identity, which is what the phased
alternative would add and what the Namibia residual variance may yet
need.

Turned on by default when the data carry counts, off otherwise, with
`count_observation` to override either way.

## Consequences

The false-positive rate becomes well identified, which is the clearest
gain: 0.014 against a truth of 0.01 at 80 samples and 50 eight-allele
loci, where the presence/absence model says 0.042. A read fraction says
what a presence cannot. \(\kappa\) is recovered where the floor is not
biting hard -- [0.98, 1.13] at a truth of 1, 2.59 at a truth of 3 -- and
reads high where it is, 0.45 at a truth of 0.3, the residue of the
censoring the count term does not carry. It errs toward calling an uneven
host even, which is the conservative direction. Cost is 2.3x a
presence/absence sweep.

The seam widened: `ObservationModel` takes an `Observation` and a
`SampleErrorState` rather than four scalars, and the chain owns a
per-sample cache the per-locus terms point into, because the dropout
table and the count terms are per sample while the terms are per locus.
Restoring a rejected move recomputes that cache rather than copying it
back, since the terms hold raw pointers and a copy would leave them aimed
at a buffer the recompute may have moved. Presence/absence output is
bit-identical on five configurations.

**This does not yet settle the Namibia misfit, and should not be read as
doing so.** On 200 samples from the amplicon panel both models reproduce the
across-locus variance (observed 0.169; count 0.187, presence/absence
0.192), so the 30-40% shortfall does not appear -- but that panel averages
1.24 alleles per locus and barely exercises dispersion, so that is a fact
about the panel. What the counts do fix there is the single-allele tail,
missed at \(p = 0.00\) and matched at \(p = 0.57\). Testing the
hypothesis properly needs read counts on a panel of Namibia's diversity.
Until then \(\omega_k\) keeps the caveats ADR-0009 gave it.

## Amendment, 2026-11-18: the reads conditioned on clearing the floor

Model review A1 and A2 (`design/specs/model-review.md`). The term charged
each reported true allele the assay's half alone, (1 - q-), on the
argument that conditioning the reads on clearing the floor cancels the
floor's factor. That holds only when the floor hid no latent allele: the
reporting probability uses the latent genotype's size, the read density's
normaliser the reported set. Dropping both favoured one more latent allele
than reported by about 1.6 a locus at depth 100. And a spurious call, at
concentration kappa rho, paid e+ in the reporting factor and again, about
kappa e+, through its reads, so low-level spurious alleles above the floor
were read as strains.

The term now charges every reported true allele 1 - delta at the latent
genotype's size and divides the Dirichlet-multinomial over the reported
alleles by each one's chance of clearing the floor as a
Beta(alpha_a, alpha_0 - alpha_a) share among them
(`CountObservationModel::clear_probability`, the normaliser in the sample
cache). With no hidden allele and no spurious call it is the old term.
`tests/testthat/test-observation-model.R` recomputes it in R;
`data-raw/count_vs_binary/spurious_calls.R` compares effective COI under
the two terms on data with spurious calls that clear the floor.

Amended 2026-11-20 (model review, A5): the assay's per-allele dropout rate
in the dropout table is scaled by each locus's own allele count, as the
presence/absence model scales it. The sample's table holds one block per
allele count among its observed loci; it had used the count of the first
locus the sample observed at every locus.

## Amendment, 2026-12-01: discrete Beta-Binomial normalizer and unclamped dropout table

Dividing the discrete Dirichlet-multinomial numerator by the continuous
`Beta(alpha_a, alpha_0 - alpha_a)` tail `P(pi_a >= tau)` introduced a
singularity as `kappa -> +inf` whenever any reported allele had mean share
below `tau` (every spurious call, and even true alleles at low depth when
`tau > 1 / tp`): the discrete numerator converges to a positive multinomial
probability while the continuous Beta tail vanishes exponentially, driving the
count log-likelihood linearly to `+inf` in `kappa`. Using `detection_reads`
rather than the pipeline's hard filter (`floor_reads`, `floor_fraction`) as
the count truncation point also conditioned on an event (`y >= 20`) that
excluded valid observed calls (`10 <= y <= 19` in real amplicon data).

Two fixes resolve this:

1. **Discrete Beta-Binomial normalizer at the hard pipeline floor.** Each
   reported allele's truncation factor in the Dirichlet-multinomial count term
   is now the exact discrete marginal upper tail
   `P(Y >= y_min | Y ~ BetaBinomial(D, alpha_a, alpha_0 - alpha_a))`
   (`CountObservationModel::log_clear_count_probability` and
   `log_clear_count_probability_and_grad`, with exact analytical derivatives
   for within-host NUTS), where `y_min` is derived from the hard pipeline
   filter (`floor_reads` and `floor_fraction`, not `detection_reads`) and
   bounded above by `min(y_S)` so the conditioned event always contains the
   observed count vector. By negative association of the Multinomial, the
   truncated count log-likelihood stays bounded `<= 0` as `kappa -> +inf`
   while preserving the `O(rho)` spurious-call cancellation (A2).
   `reporting_floor(depth)` (including `detection_reads`) continues to govern
   the dropout curve `delta(s)`.
2. **Unclamped dropout table size.** `Chain::error_state()` now fills the
   per-size dropout table up to `params.max_coi` rather than clamping at
   `max_reported + 3` (keeping `proposal_latent = min(max_coi, max_reported + 3)`
   for the latent-genotype proposal). Clamping `delta(s)` at `s = 4` on
   low-depth monomorphic samples created a frozen dropout plateau and an
   artificial local likelihood maximum at high COI (`m ~ 10`).
3. **Reversible `(m, log(kappa), latents)` birth/death ridge step.**
   Under the read-count model (`obs_.has_evenness()`), `Chain::update_m()` now
   pairs `update_m_sample()` with `update_m_step_sample()`, which proposes a
   symmetric `±1` step on the lineage bound (`m` or `b`) together with
   per-locus 1-allele drop/add moves (preferring unreported alleles on drop and
   frequency-weighted / reported-boosted alleles on add so allele frequencies
   cancel against the transmission likelihood), followed by a joint
   `(m, log(kappa), interior latents)` ridge step with antisymmetric
   `log(kappa)` drift. Previously `redraw_locus()` skipped every locus with
   `observed_count < lo_bound`, trapping samples with hidden alleles in a
   3-way `(eCOI, latent, kappa)` Gibbs corridor hundreds of nats below the true
   posterior mode. Presence/absence mode is untouched and remains bit-identical.
