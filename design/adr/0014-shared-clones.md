---
status: proposed
date: 2026-10-12
---

# Samples can carry shared clones; populations stop absorbing them

Since 2026-10-14 clone sharing comes with clone families (ADR-0015,
"clone sharing means clones with families"): clone sharing alone is not
an option, and this ADR's checks 4 and 5 give way to ADR-0015's.

MOIRE models relatedness within a sample (ADR-0007, ADR-0009) but treats
samples as independent draws from their population. In low-transmission
settings they are not: a clone spreads to many hosts, and each of them is
sampled. The overfitted mixture (ADR-0004) then spends its spare
populations on those clones, and allele frequencies count a clone once per
sample that carries it.

## Evidence

Scripts in `data-raw/between_host_relatedness/`, `data-raw/population_mixing/`
and `data-raw/pt_necessity/`; the prototype and its verdict on the branch
`prototype/clonal-clusters` (`3004a82`).

- **Zambezi** (457 samples). Dcifer (Gerlovina et al. 2022), given MOIRE's
  COI and frequencies, finds a near-clonal partner (r ≥ 0.9) for 62% of
  samples; Kavango, at higher transmission, 31%. A K = 8 fit puts 322
  samples in one population and 13 to 26 in each of seven others, whose
  members are near-clonal (mean r 0.33 to 0.94, against 0.05 in the large
  one). Chains disagree on the partition (ARI 0.45 to 0.77) and every split
  is blocked: no population is ever empty.
- **The model prefers it.** On simulated data with one population and
  Zambezi-like clone sharing, chains that carved clones into populations
  sit 1,700 log units of posterior above chains held in one population
  (-26,855 to -27,095 against -28,255 to -28,809). The absorption is the
  model, not the sampler, and neither tempering nor better label moves
  remove it.
- **Allele frequencies.** Counting each clone once fixes a bias whose size
  depends on the clones' alleles: error 0.0067 to 0.0065 when founders are
  drawn from the frequencies, 0.0170 to 0.0086 when they carry rare alleles
  (as good as deduplicating by the true clones, without discarding
  samples). On Zambezi, deduplicating one allele moves its frequency by
  0.65.
- COI and effective COI are unaffected (error 0.19 to 0.20 either way).

## Decision

An opt-in layer of **shared clones** (`clone_sharing = TRUE`), settled in a
design review on 2026-10-12:

- **Slots.** A sample has min(m, `max_shared_clones`) slots, default 3.
  A slot is empty or holds a shared clone, so a sample can carry several,
  and a filled slot is one of its m strains: m is at least the number of
  clones it carries. Slots fill with the **clone fill rate** ρ ~ Beta(1, 1)
  and filled slots seat at shared clones by a Chinese restaurant process
  with **clone concentration** γ ~ Gamma(1, 0.01), so the number of shared
  clones is learned. Slots start empty.
- **Founders.** A shared clone belongs to a population: its founders (one
  allele per locus) are drawn from that population's table, and all its
  carriers carry that population's label. Founders are state, Gibbs-sampled
  given the clone's carriers, and count once as draws from the population's
  table when it is updated, so population frequencies count the clone once
  and a clone with many carriers weighs no more than one with few. Settled
  in a second review on 2026-10-13, replacing founders from the ancestral
  table with carriers anywhere (see "Considered options").
- **At a locus**, each founder a sample carries is in its latent genotype
  with probability 1 - η and then takes one of its d lineages; the rest are
  fresh draws, as now. η, the **founder mismatch rate** ~ Beta(1, 49), is
  one value per run and stands for a carrier whose strain differs at the
  locus (recombination); a missed call stays with the observation model. A
  sample with no clones has exactly today's likelihood. The prior's mean,
  0.02, makes a shared clone the same strain give or take rare
  differences; recombinant relatives are left to clone families
  (ADR-0015). The first default, Beta(1, 19), let a clone absorb relatives
  that differ at one locus in twenty.
- **The transmission term is divided by its mass** (amended 2026-11-18,
  `design/specs/model-review.md`, B2). A draw with more present founders
  than lineages gives no genotype, so summed over latent genotypes the term
  is Z = sum_d P(d) P(Binom(founders, 1 - η) <= d), not 1. Left undivided,
  Z multiplied the stated priors at every observed locus of a carrier:
  about (1 - r) a locus for a sample of COI 2 carrying two clones, pulling
  its relatedness to 0 and, at fixed r, its COI up. Z depends only on the
  law, η and how many clones the sample carries, so the term divides by
  it (`TransmissionProcess::founder_log_mass`), and each locus is drawn
  given that its present founders fit in its lineages. Under independent
  strains Z = 1 and nothing changes. The Geweke check missed it because it
  ran independent strains only; `geweke.R` now takes `RELATED=true`.
- **The sampler.** The transmission process takes the sample's founders at
  the locus as input (`TransmissionProcess`, `src/transmission_process.h`),
  so the transmission term, the eff-COI factors and the label conditional
  are founder-aware. Slots move by a Gibbs step over existing clone of the
  sample's population, new clone (in that population, its founders drawn
  from their conditional) or empty, every slot every sweep; no clone
  split-merge. The latent-genotype proposal keeps a sample's founder
  alleles, dropping each with probability η. The state probe (ADR-0013)
  covers the clone state and terms.
- **Labels at K > 1.** A **clone group** is the clones linked through
  samples carrying more than one, with their carriers; it is recomputed
  each sweep. The single-sample label moves (Gibbs and Metropolized) skip
  carriers. Each clone group moves by a Gibbs step over the K populations
  that scores every carrier (its fresh lineages and its founders) with the
  founders summed out under each population's table, then draws the
  founders under the population chosen. The sum runs over each clone's
  alleles in its carriers' latent genotypes plus one class for the rest,
  which every carrier sees as absent; a group with more than 512 joint
  classes at a locus stays put that sweep, which is still a valid step
  because the classes do not depend on what the move changes. Split-merge
  allocates units, a clone group or a sample carrying no clone, and its
  ratio includes the founders as draws from the proposed tables. The
  mixing weights still count samples. The label-kernel probe checks each
  group's conditional against the joint with the founders enumerated.
- **Clone formation in burn-in.** Slots start empty, so in the first sweeps
  the populations would carve up clones before the slots fill. With clone
  sharing on, the label, mixing-weight and split-merge moves are frozen for
  the first `clone_formation_fraction` of burn-in (default 0.25), so clones
  form first.
- **Options.** `clone_sharing`, `max_shared_clones`, `clone_fill_alpha`/
  `_beta`, `clone_concentration_shape`/`_rate`, `founder_mismatch_alpha`/
  `_beta`, `clone_formation_fraction`, one `option_layers` entry. With
  `co_transmission = TRUE` or `spatial = TRUE` it is an error for now. It
  works unchanged with read counts: evenness stays a property of the
  sample.
- **The fit** records each sample's slots and each clone's founders at
  every recorded step, and traces of ρ, γ and η. Clone ids switch like
  population labels, so R computes the summaries that do not depend on
  them: the posterior probability that two samples share a clone, the
  number of shared clones and their carriers, and posterior clones with
  their founders (`summarize_shared_clones()`).

The amendments: ADR-0009's seam stays the only place a within-host model
enters, and becomes the place clone sharing enters too, as founders next
to the lineage-count law. ADR-0004's overfitted mixture holds only once
clones have their own layer; on clone-sharing data without it, K > 1
reports clones as populations.

## Before it leaves "exploratory"

1. With `clone_sharing = FALSE`, chains bit-identical to the build before.
2. Simulation-based calibration of ρ, γ, η and the founders on small data,
   and a clean state probe with the clone moves.
3. On the Zambezi-like simulation, clones recovered with ARI >= 0.95, and
   allele-frequency error no worse than deduplicating by the true clones
   when founders carry rare alleles.
4. On one-population clonal data at K = 8, in every chain at least 95% of
   recorded steps have one occupied population. This is the reason for the
   layer. (A spare population briefly holding a few samples is ordinary
   behaviour of an overfitted mixture, so the check is on the share of
   steps, not on the last one.)
5. On Zambezi, K = 8 chains agreeing on the partition. (Until ADR-0015's
   2026-10-14 amendment also >= 90% of Dcifer's near-clonal pairs found;
   Dcifer is another model's estimate, not the truth, and its r >= 0.9
   admits relatives that clone families hold.)

## Results

Run on 2026-10-12 on `ticket-08-readiness-checks` (`clone-sharing` at
`e8e7c2b`; the review fixes merged after it leave clone-sharing chains
bit-identical, checked on a K = 1 and a K = 4 fit). Scripts in
`data-raw/shared_clone_checks/`. The machine was heavily oversubscribed
by other jobs (load 50 to 200 on 14 cores), so the run times are
inflated; their on/off ratios are the usable part.

Three pass, one is marginal, one fails, so the layer stays exploratory.

1. **Pass.** `bit_identity.R` against `1d0016b`: 8 of 8 configurations
   (default, independent, co-transmission, co-transmission at K = 3,
   K = 3, counts, counts at K = 3, spatial; tempering on) identical, on
   the build these checks used and on the `clone-sharing` tip.
2. **Marginal.** `calibration.R`: 2000 replicates, 30 samples, 10 loci of
   5 alleles, two slots, every parameter drawn from the fit's prior with
   the repeat restriction applied by rejection; 200 draws per fit. Rank
   means (uniform: 0.5) and KS p-values: ρ 0.484 (p = 0.09), γ 0.495
   (0.65), η 0.497 (0.95), COI rate 0.504 (0.50), mean frequency of the
   founders' alleles 0.500 (0.80), founders at allele 1 0.486 (KS 0.08,
   χ² 0.02), number of shared clones 0.481 (0.007), carriers 0.488
   (0.047). ρ, γ, η and the founders' alleles calibrate. The number of
   shared clones leans: the posterior sits above the truth by about 0.07
   of a posterior sd, in both halves of the replicates (0.481 at 1000
   too). Without data the sampler reproduces the restricted prior to
   about 1% (filled slots, clones, shared clones; the sign of the gap
   changed between two long runs), so the lean comes with data. Not run
   down here. The state probe with the clone moves is clean
   (`test-move-state.R`, `test-label-conditional.R`: 92 expectations).
   With observed data the slot and founder moves keep the exact
   posterior over the clone state (`test-clone-slot-conditional.R`:
   three samples, two loci, one or two populations, the posterior
   enumerated with COI, latent genotypes, ρ, γ and η fixed), so the
   lean is not in their conditionals.
3. **Pass, with one miss.** `zambezi_like.R`, three seeds, 457 samples,
   about 250 carriers of 41 to 48 clones each, 2000 + 2000 sweeps at
   K = 1. Founders drawn from the frequencies: ARI 0.995, 0.989, 0.981.
   Rare-allele founders: ARI 0.990, 0.995, 0.917. Rare-allele frequency
   error with clone sharing 0.0100, 0.0093, 0.0105, against 0.0124,
   0.0119, 0.0137 fitting one sample per true clone and 0.0285 to 0.0296
   without clone sharing (founders' alleles: 0.009 to 0.010, 0.011 to
   0.013, 0.030 to 0.031). The 0.917: 99.9% of true pairs found, but 14
   false pairs at co-carriage >= 0.5, all involving samples of COI 3 to 7,
   mostly non-carriers, several given two clones by the fit; the ARI takes
   connected components of the co-carriage graph, so two such links merge
   whole true clones.
4. **Pass.** `one_population_k8.R`, four chains: one occupied population
   at 97.7%, 99.3%, 98.7% and 99.3% of recorded steps (the fourth ends at
   two). Without clone sharing every chain holds 5 to 7. `two_populations.R`:
   ARI 1.0 against the two populations, on carriers too, both chains.
5. **Fails on Dcifer's pairs; chains agree.** `zambezi.R`, K = 8, four
   chains, 5000 + 5000 sweeps (96.5 minutes under load). Of Dcifer's 701
   near-clonal pairs, 585 (83.5%) are found at co-carriage >= 0.5
   (chains 83.5% to 85.7%), short of 90%. The chains' modal labels agree
   (pairwise ARI 1.00): every chain puts all 457 samples in one
   population, with one occupied population at 72.5% to 92.5% of steps.
   Of the 116 missed pairs, both samples carry a clone at nearly every
   step, but mostly different ones: at chain 1's last step 30 pairs share
   one and the other 86 carry clones whose founders differ at 4 to 10 of
   26 loci. Missed pairs run from 32% of those with Dcifer r < 0.95 down to
   9% of those at r >= 0.99; 62 of the 116 have co-carriage between 0.05
   and 0.5, not zero. η is 0.031 (0.024 to 0.038). The likely reading: a
   carrier whose strain differs from a clone's founders at more than a
   locus or two is better explained by a different clone, while Dcifer's
   r >= 0.9 admits strains that differ at a few loci. 189 pairs Dcifer does not call near-clonal are found
   (Dcifer r median 0.82). The prototype's 91% came from a different
   model (one clone per strain, conditioned on MOIRE's COI); closing the
   gap needs a decision on what a shared clone is, or a clone
   split-merge move if the partial co-carriage is mixing.

Run time (`run_time.R`, one chain, same sweeps, seconds per sweep, off
then on): Zambezi K = 1, 0.059 and 0.207 (3.5x); Zambezi K = 8, 0.062
and 0.366 (5.9x); Kavango, all 2128 samples, K = 1, 0.223 and 0.917
(4.1x).

### Rerun under η ~ Beta(1, 49) (ticket 06 of the families work, 2026-10-13)

ADR-0015 made η's default prior Beta(1, 49). The checks were rerun on
`clone-families` at `75c4d23`, after the speed-ups (clone sharing about
1.4x to 1.9x faster per sweep; see `design/status.md`). Two pass, two
fail, and calibration passes.

1. **Pass.** `bit_identity.R` against `1d0016b`: 8 of 8 identical.
2. **Pass.** `calibration.R`, 6000 replicates (η's prior there is set
   explicitly, Beta(2, 8), so the default does not enter). Rank means:
   ρ 0.492 (KS p 0.22, χ² 0.03), γ 0.499, η 0.498, COI rate 0.498,
   founders at allele 1 0.496, founder frequency 0.500, shared clones
   0.494 (0.18), carriers 0.497. The lean above is dismissed: replicates
   1 to 2000 use the same seeds as before and reproduce it (0.481, KS p
   0.002); 2001 to 4000 give 0.496 and 4001 to 6000 0.504.
3. **Pass.** `zambezi_like.R`: clone ARI 0.994, 0.992, 0.961 (founders
   from the frequencies) and 0.983, 0.985, 0.964 (rare-allele founders),
   the 0.917 above gone. Rare-allele frequency error with clone sharing
   0.0097, 0.0093, 0.0101, against 0.0124, 0.0119, 0.0137 for one sample
   per true clone and 0.0285 to 0.0296 without clone sharing.
4. **Fails.** `one_population_k8.R`: one chain of four holds two
   populations at every step (log posterior -3785 against -2034 to
   -3272 for the others). The same data and seeds with η ~ Beta(1, 19)
   pass in all four chains (one population at 97.7% to 99.3% of steps).
   The tighter η makes a carrier whose strain differs from its clone at a
   locus costlier, and a spare population table explains the pair
   instead: ticket 04b's trap, here in clone sharing alone.
   `two_populations.R`: ARI 1.0, both chains.
5. **Fails, as before.** `zambezi.R`, 5000 + 5000 sweeps, 29.7 minutes:
   586 of Dcifer's 701 near-clonal pairs (83.6%) at co-carriage >= 0.5
   (chains 83.5% to 84.3%); chains' modal labels agree, one population.
   ADR-0015's families cover the rest (99.7% same-clone or same-family).

The one-population failure bears on the default: ADR-0015 tightened η so
that relatives go to families. Without families, Beta(1, 19) passes this
check and Beta(1, 49) does not, so the default may belong with the mode
(Beta(1, 49) with families, Beta(1, 19) without). Decided 2026-10-13
(ADR-0015, third amendment): Beta(1, 19) for clone sharing alone.

## Considered options

- **Dcifer after the fit.** Measures clone sharing without a model change,
  but leaves K > 1 and the frequencies wrong.
- **Clusters of samples**, one clone per sample. The first prototype: it
  recovers simulated clusters (ARI 0.98) but on Zambezi keeps only 52% of
  Dcifer's near-clonal pairs, because a sample carrying two shared clones
  cannot sit in two clusters. Slots per strain keep 91%, and the pairs they
  add are ones Dcifer calls related (median r 0.80).
- **Deduplicating before fitting.** Needs the clones known and discards the
  carriers' other strains.
- **Founders from the ancestral table, carriers in any population**
  (ticket 05's build, the first decision of the 2026-10-12 review). The
  label moves stay per sample, and a clone gives no population a reason to
  form around it. It fails on simulation: at K = 8 on one-population
  clonal data, chains ended with 4 to 6 occupied populations (6 to 7
  without clone sharing), because the populations take the clones in the
  first sweeps, before the slots fill; with two real populations the
  adjusted Rand index on carriers was 0.40 to 0.64, since a carrier whose
  strains are all clones has nothing that places it, and a single-carrier
  clone still leaks its carrier's population evidence into the ancestral
  table.
- **Parallel tempering** to move between partitions. Its cost grows with
  the data while these modes are in the partition; see the tempering
  checks.

## Future work

- Clone sharing under the co-transmission model, where a shared clone
  would be one of the J inoculations and a co-transmitted sibling and a
  shared clone both add a lineage.
- Clone sharing on the spatial surface, founders drawn from its baseline.
- A clone split-merge move, if the checks show clones stuck on real data.
- Seeding slots from near-identical observed allele sets, if burn-in finds
  clones slowly.
