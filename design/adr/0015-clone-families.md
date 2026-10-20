---
status: proposed; superseded in part by ADR-0016 (2026-10-19, ticket 12): the star founder law and the rule that only clones of two or more carriers join families gave way to related groups; the partition prior, joining rate, clone formation and checks stand
date: 2026-10-12
---

# Shared clones form families of relatives

ADR-0014 lets samples carry shared clones: strains that recent transmission
spread to several sampled hosts, near-identical up to a founder mismatch
rate η. Its Zambezi check found 83.5% of Dcifer's near-clonal pairs
(r ≥ 0.9). In the pairs it missed, both samples carry a clone, but
different clones whose founders differ at 4 to 10 of 26 loci: relatives,
such as recombinant siblings, which a clone of near-identical strains does
not describe and which the clone layer counts as unrelated.

## Evidence

The prototype on the branch `prototype/clone-families` (`f9ddc18`; R over
the strain-level prototype, COI taken from a MOIRE fit):

- **Zambezi.** Same-clone covers 90.0% of Dcifer's near-clonal pairs;
  same-clone-or-same-family 99.7%. Pairs carrying different clones 4 to 10
  loci apart share a family in 99.8% of draws. φ = 0.75 (90% interval
  0.61 to 0.83), with 3 to 5 families of two or more clones. Families link
  254 further pairs, which Dcifer calls related (median r 0.74, 84%
  significant).
- **Simulation.** At φ = 0.6 families are recovered (pair recall 0.92
  against 0.50 without them), φ is estimated at 0.54, and clone recovery is
  unchanged. At φ = 0.85 relatives differ at 1 to 9 loci and, with η's
  prior then at Beta(1, 19), the clone layer merges a family into one clone.
- **Identifiability.** φ is well defined when families are real (0.848 for
  0.85; 0.55 for 0.6). With no real families (φ ≤ 0.3) it drifts towards 0
  and about 13 spurious families appear, since grouping clones costs nothing
  at φ = 0.

## Decision

An opt-in layer of **clone families** over shared clones
(`clone_families = TRUE`, which needs `clone_sharing = TRUE`), settled in
review on 2026-10-12:

- **Families.** Shared clones join clone families by a Chinese restaurant
  process with **family concentration** δ ~ Gamma(20, 1) (corrected from Gamma(1, 1); see the second amendment), so a clone stands
  alone unless the data link it. A family has a **family founder** at each
  locus, drawn from its population's frequencies; a clone's founder copies
  it with the **family copying rate** φ ~ Beta(4, 2) on [0, 0.95] (see the amendment below) and otherwise is a
  fresh draw. A clone alone in its family has exactly ADR-0014's founder.
  A family, its clones and their carriers share one population.
- **What a clone is.** η's default prior becomes Beta(1, 49) (mean 0.02,
  about half a locus in 26) for all clone sharing, families or not
  (with families only, since the third amendment): a
  shared clone is near-identical strains, and recombinant relatives belong
  to families. η and φ leave different marks (a clone's carriers mismatch
  independently; a family's clones each carry their own founder), so they
  separate when clones have two or more carriers.
- **Moves.** A Gibbs step for each clone over the families of its
  population, family founders summed out; the slot move's new clone sums
  exactly over joining an existing family or a new one and draws its family
  with it; founder updates carry the family term; φ and δ are updated each
  sweep. Population moves and split-merge act on **family groups**
  (families linked through shared carriers) where ADR-0014 had clone groups;
  how often the group cap (512 founder classes) binds is measured, and the
  cap raised if it does. The clone formation phase holds these moves too.
- **Reported.** The posterior probability that two samples carry clones of
  one family (co-family), next to co-carriage; φ with its interval; the
  number of families with two or more clones; posterior families with their
  clones and carriers. φ joins the parameter table, and `check_fit()` flags
  the family summaries when φ's interval reaches below about 0.3.
- **Options.** `clone_families`, `family_copy_alpha`/`_beta`,
  `family_concentration_shape`/`_rate`, in their own option-layer entry.

## Amended after ticket 04 (2026-10-12)

At K > 1 the first build fell into states the sampler could not leave: on
two-population data some chains packed about 60 small clones into a few
large families that stood in for the populations (300 to 450 log units
below the chains that found them), and at K = 8 one chain sat at φ ≈ 1
with a family of clones carried once each, which is a clone by another
name. Each layer could stand in for its neighbour. Settled in review:

- **Only shared clones join families.** The family process seats clones
  with two or more carriers; a clone carried by one sample is alone in its
  family and has ADR-0014's founder, leaving its family if it drops to one
  carrier. On Zambezi this costs nothing: none of the 68 Dcifer pairs
  families add, and 1 of all 254 pairs they add, link through a clone
  with one carrier.
- **φ stays below the clone layer.** φ's prior is Beta(4, 2) rescaled onto
  [0, `family_copy_max`], default 0.95: copying above that is a clone's
  (η's prior sits at the other side of the same line).
- **Populations start from random labels, as before.** Review proposed
  starting labels from a short run without clone sharing, which finds the
  two simulated populations exactly, on the expectation that the clone
  layer would drain any population that run carved out for a clone.
  Ticket 04b found it does not: on one-population data at K = 8 the plain
  start puts the two carriers of a two-carrier clone with a few other
  samples, the clone layer drains the others, and the two keep a spare
  population whose table explains them without a shared clone (two of
  four chains with simulated families, one of four without). From
  uniformly random labels, with the two amendments above, both checks
  pass in every chain, at higher log-likelihood than the plain start's
  failing chains. So `initial_population_labels` stays `NULL`, random
  labels, by default (decided 2026-10-12; evidence in `design/status.md`).
- **Clone formation stays one stage**, to be staged (clones, then families,
  then populations) only if the checks still fail. They pass from random
  labels; staging, tried in a temporary build from the plain start, left
  one K = 8 chain of four failing.

## Amended after the split diagnosis (2026-10-12)

On data with no families, clone-family fits split true clones: at K = 8
from random labels only 10% of true clone-mates were co-carried, with the
pieces kept in one family at φ at its cap, since a duplicate clone's
founder costs about 1.5 nats there against about 60 for a fresh one; the
split outlasted 2,500 burn-in sweeps. Clone sharing alone does not split;
η's prior and a lower cap did not help (φ sits at whatever cap it is
given). Separately, at K = 1 (φ ≈ 0.27) families grouped unrelated clones,
427 sample pairs sharing a family but no clone: the family concentration
prior was backwards. Under Gamma(1, 1) two clones share a family with
prior probability about 0.5; a clone stands alone only when δ is large.
Settled in review:

- **δ ~ Gamma(20, 1)** (mean 20; two clones share a family with prior
  probability about 1/21). In the diagnosis it took the K = 1 family-only
  pairs from 427 to 49 and 0.
- **A clone split-merge move**, every sweep, with as many attempts as there
  are shared clones (at most 20). It picks two clones, preferring pairs of
  one family or one population; a merge sends both clones' carriers to one
  clone, its founders drawn from their conditional and summed out in the
  acceptance ratio, and is impossible when a sample carries both; a split
  divides a clone's carriers by sequential allocation, as the population
  split-merge does. It lets split pieces drain and gives the clone layer
  the move it lacked.
- **Population labels start random**, as before; the plain-fit start of the
  first amendment is dropped (its spare populations of two-carrier clones
  were not drained).

Checks for these changes: on data with no families, family-only pairs near
0 at K = 1 and, at K = 8 from random labels, ≥ 95% of true clone-mates
co-carried in every chain with φ off its cap; simulated families at φ = 0.6
and 0.85 still recovered (family ARI ≥ 0.9); on Zambezi ≥ 95% of Dcifer's
r ≥ 0.9 pairs same-clone or same-family; the exact probe covers the clone
split-merge and goes red on a planted error; the population checks keep
passing from random labels.

## Amended after the readiness checks (2026-10-13)

Ticket 06's checks and ticket 07's diagnosis (see "Results") found that
fresh fits leave true clones as pieces of one family, cheap there, which
the clone merge cannot join when they share a carrier; that a tight η
costs clone sharing alone its one-population check; and that chance
look-alike clones form families at δ's default. Settled in review:

- **Families wait for clones.** Through clone formation the family layer
  is held: no family moves run, and a clone that becomes shared joins no
  family. Clones form under clone sharing alone, where a duplicate piece
  costs its founders' full prior and is merged away; families start when
  formation ends. A merge that takes clones with a common carrier is the
  fallback if pieces remain after this.
- **η's default depends on the mode.** Beta(1, 49) with clone families,
  where relatives belong to families; Beta(1, 19) with clone sharing
  alone, where a clone must hold close relatives and the tighter prior
  brought back the spare-population trap. An explicit value wins.
- **δ and φ wait.** δ's default stays Gamma(20, 1) and φ's prior Beta(4,
  2) on [0, 0.95] until the checks are rerun with the two changes above:
  chance families may be split clones in part, and φ at its cap goes with
  split pieces. If chance families remain, δ's default scales with the
  number of samples (a mean of about c N², set from the no-families,
  family-recovery and Zambezi checks), not with the number of shared
  clones, which the slot move changes.

## Amended: what the checks measure (2026-10-14)

Settled in review:

- **Clones plus families is the model.** Clone sharing alone stays an
  option, but the layer leaves "exploratory" with families. A clone stays
  strict (η ~ Beta(1, 49) with families): near-identical strains, with
  relatives in families.
- **Dcifer is not a check.** Its near-clonal pairs were check 5 here and in
  ADR-0014, as if they were the truth on Zambezi. They are another model's
  estimate: a pairwise IBD between one strain of each sample, with no
  transitivity, no genotyping error, and allele frequencies and COI from a
  fit without clone sharing, which counts a clone once per carrier and so
  lowers r for the pairs in question. Its r ≥ 0.9 admits strains two or
  three loci apart, which this ADR assigns to families, and nothing in
  Dcifer corresponds to φ. Zambezi's check keeps only agreement between
  chains.
- **Recovery is checked on data the model did not generate.** Checks 3 and
  4 simulate from the model's own families. A new check simulates
  relatedness by meiosis: a family is the offspring of a cross between two
  unrelated strains, each taking each locus from either parent with
  probability 1/2, loci unlinked; a clone is one offspring carried exactly
  by several hosts; a host's other strains are unrelated. Half-siblings,
  within-host siblings and linkage are later scenarios. Small data first
  (about 100 samples), larger panels later.
- **Calibration's lean is taken as slow convergence** from the empty
  start (ticket 07), not a wrong target: the code has been probed exactly
  and the lean is small. Check 2 passes on that diagnosis once the
  fresh-versus-continued comparison shows the near-duplicate excess gone
  under families waiting for clones.
- **No comparison study.** The merge into `moire-ps` waits on this ADR's
  checks as amended, the meiosis check among them (see "Process").

## Amended: the family joining rate replaces δ's prior (2026-10-14)

Under the Chinese restaurant process two shared clones share a family with
prior probability 1/(1 + δ) whatever their number n, so linked pairs grow
as n² and the prior's expectation of families grows with the data: at
δ = 20 it puts 0.86 on some family among 10 shared clones and expects 19.5
families of two or more among 100, Zambezi's count, where the fits report
20 per step. With δ ~ Gamma(20, 1) the data cannot move it far. The
pairwise Bayes factor (`family_bayes_factor.R`) puts about 7 chance links
among 100 shared clones on Zambezi's 26 loci at δ = 20.

A family is the sampled progeny of a cross, so a clone has a bounded
number of relatives and related pairs should grow as n, the setting of
microclustering priors (Zanella et al. 2016; Betancourt, Zanella and
Steorts 2022). Settled in review:

- **δ = c (n - 1) with c = (1 - ξ) / ξ**, n the shared clones in the
  family process. Then a shared clone joins one of the other clones'
  families with probability exactly ξ, the **family joining rate**,
  whatever n. Given n the partition is the Ewens partition at δ(n); for
  n ≤ 1 it is the one partition, with probability 1.
- **ξ is learned**, ξ ~ Beta(1, 1) by default (`family_join_alpha`,
  `family_join_beta`), as Scott and Berger (2010) learn an inclusion
  probability so that the prior adjusts for multiplicity. There is no
  prior knowledge of how many shared clones have sampled relatives.
- **Moves that change n carry the whole partition's prior.** The prior is
  not projective: adding a clone changes δ for the clones already placed.
  A clone entering the family process (the slot move, the clone
  split-merge) is weighted by the ratio of the Ewens probabilities at
  δ(n + 1) and δ(n), not by the predictive at a fixed δ. The family Gibbs
  step keeps n and uses δ(n). ξ moves by a random walk on its logit
  against the partition's prior.
- **The fit records ξ**, `family_joining_rate`, in place of
  `family_concentration`.

Supersedes δ ~ Gamma(20, 1) and the second amendment's N²-scaled
fallback. (ξ, since ψ is co-transmission's duplication probability.)

## Amended: clone sharing means clones with families (2026-10-14)

Clone sharing alone (ADR-0014 without this layer) works at K = 1 and not
at K > 1, where no setting of clone formation gets both checks: without
formation a third of K = 8 chains on one-population data keep a spare
population holding clones (4 of 24 chains at 2,000 burn-in sweeps), and
with it two-population data collapse to one population (25 of 36 chains
at 2,000 burn-in sweeps; 0 of 18 without clone sharing). Formation holds
the labels at their random start, so the two populations converge on the
same mixed frequencies and, freed, one drains into the other; the longer
the hold the more chains collapse (1 of 48 at 100 burn-in sweeps). With
families and no formation, neither happens: 0 of 18 two-population
chains collapse, and 22 of 24 K = 8 chains hold one population in 95% of
steps (the other two 85%), none for long at two. Fits from fit seeds s
and s + 1 share chains (chain k is seeded s + k), so about half these
chains are repeats; the rates stand. Clones with families contain clone
sharing alone: with no relatives in the data ξ goes towards 0 and every
family is a single clone. Settled in review:

- **`clone_sharing = TRUE` means shared clones with clone families.**
  `clone_families` goes as an option; η's default is Beta(1, 49), the
  families' (ADR-0014's Beta(1, 19) default for clone sharing alone
  goes). ADR-0014's decisions stand where they describe the clone layer;
  its checks 4 and 5 give way to this ADR's.
- **Clone formation off by default** (`clone_formation_fraction = 0`),
  once the checks it protected pass without it: the fresh-versus-
  continued comparison (ticket 09's near-duplicate excess, which families
  waiting for clones removed), family recovery over data seeds, and
  Zambezi. If they fail, a formation that does not hold the labels comes
  first. The option stays.

## Amended: formation holds families only; Zambezi has structure (2026-10-15)

Formation off, Zambezi failed: chains kept 3 to 8 populations and
disagreed. Four findings changed the reading (ticket 13; scripts
`prior_decomposition.R` and `zambezi_populations.R` in
`data-raw/shared_clone_checks/`):

- **Formation's one population on Zambezi was a trap, not the posterior.**
  Every start ended where it began: random labels with formation off
  stayed carved, chains started in one population stayed there, and the
  population split-merge accepted 0 of about 120,000 splits and at most
  one merge per chain across the runs. The carved states score 3,000 to
  4,000 higher in log posterior density, but almost all of it is the
  allele tables' Dirichlet density, which rewards sharply pinned tables
  and does not compare posterior mass. The terms that are probabilities
  (likelihood, founders, partitions) favour the carved states by 600 to
  1,300.
- **The split-merge's table proposal ignored clones.** It counted a
  clone's strain in every carrier, where the model draws it once, at the
  founders; a true split on two-population data showed +110 of
  likelihood instead of +280 and was never accepted. Counted once
  (`ce7ff23`), a chain started in one population splits: 18 of 18 chains
  over three data sets, against 16 of 18. Zambezi's splits stay at zero:
  splitting off 21 particular samples of 457 needs both random anchors
  among them.
- **Zambezi has groups that are not clones.** A plain fit at K = 8
  (no clone sharing, 4 chains, 2,500 sweeps) makes 8 populations of 284,
  45, 38, 26, 24, 22, 11 and 7 samples. Clone sharing absorbs the ones
  made of carriers (24, 26 and 38 samples, 97% to 100% carrying a shared
  clone, one family carried by 23 of the 24) in every chain. A group of
  22, mostly carrying no shared clone and found by every plain chain,
  costs about 1,000 of likelihood to merge into the main population. It
  and a group of 11 are kept as populations in some chains and made
  clone carriers and absorbed in others, which is where the chains
  disagree. Zambezi borders Zambia, Botswana and Zimbabwe; imported
  infections would look like this.
- **Formation's family hold does work at K = 1.** With it removed
  outright, co-family calibration (check 4) fails in the middle bins
  (co-family 0.3 to 0.5: 76% of pairs of one family, interval 49% to
  93%, against 39% with the hold).

Settled:

- **Clone formation holds the family layer only.** The labels, weights,
  population split-merge and clone split-merge run from the first sweep;
  families and the family moves wait for the first
  `clone_formation_fraction` (0.25) of burn-in, as before. Fits at K = 1
  are bit-identical to the old formation, so K = 1's results stand.
- **Check 5 is ADR-0014's question asked against the plain model:** on
  Zambezi at K = 8, every plain-fit population made of carriers (80% of
  its samples carrying a shared clone at most steps) is absorbed in every
  chain (`zambezi_populations.R`). Chain agreement on the groups that are
  not clones is not required while the sampler cannot move between them.
- **Open:** mixing between "small population" and "clone carriers" for
  those groups. Parallel tempering or a move that turns one into the
  other would settle which the posterior prefers.
  2026-10-17: such a move, the population-family exchange, was built and
  is parked on `park/population-family-exchange` (`23f00aa`, on top of
  `35c0793`), not merged. A small population at drift F and a family at
  copying rate φ predict the same pairwise allele sharing at F = φ², so
  which of the two holds a related group is not identified on its own
  (ADR-0016). ADR-0016 proposes making them one state, a related group,
  and reporting relatedness whichever layer holds it; the move resumes
  this item only if related groups are dropped.

Results with this build (2026-10-15, seeds as in the scripts):

| Check | Result |
|---|---|
| Two populations from random labels, 18 chains over data seeds 31 to 33 | 18 correct (ARI 1 and 0.967); formation holding the labels: 30 of 36 collapsed |
| K = 8 on one-population data, 24 chains over data seeds 21 to 23 | 22 at one population in ≥ 89% of steps, one at 88%, one at 22% (up to three populations) |
| Zambezi at K = 8, 4 chains, 5,000 + 5,000 sweeps | Every population made of carriers absorbed in every chain: PASS. Main population 404 to 432 samples; the 22- and 11-sample groups kept or absorbed by chain |
| K = 1 checks (recovery, co-family calibration, fresh versus continued) | Unchanged: the fits are bit-identical to the old formation's |

## Before it leaves "exploratory"

1. With `clone_families = FALSE`, chains bit-identical to clone sharing
   alone.
2. Simulation-based calibration of φ and ξ (δ until 2026-10-14), and the
   exact clone-slot test (`clone_slot_probe`) extended to families.
3. Simulated families at φ = 0.6 and 0.85: family recovery with ARI ≥ 0.9,
   φ inside its 90% interval, clone recovery no worse than without families.
4. Co-family probabilities calibrated (since 2026-10-14; ticket 12): on
   data sets drawn with ξ and φ from their priors, among pairs of carriers
   of different clones, the share whose clones are of one family matches
   the co-family probability within binomial error in each bin. Until
   then: with no real families (φ = 0 in simulation), no family of two or
   more clones in the posterior majority, and `check_fit()` flagging the
   family summaries.
5. Zambezi at K = 8: every population a plain fit makes of clone
   carriers is absorbed in every chain (since 2026-10-15; until then
   every chain agrees, and until 2026-10-14 also ≥ 95% of Dcifer's
   r ≥ 0.9 pairs same-clone or same-family).
6. Relatedness simulated by meiosis (2026-10-14 amendment): clone ARI
   ≥ 0.95, family ARI ≥ 0.9, allele-frequency error no worse than
   deduplicating by the true clones, and with no crosses no family of two
   or more clones in the posterior majority.

ADR-0014's checks are rerun under the new η default, with 4,000 more
calibration replicates for the lean it recorded.

Since 2026-10-14 the checks on simulated data (3, 4, 6, and the one- and
two-population checks) run over several data seeds and are judged on rates
over chains: one data set has passed or failed a check by luck in both
directions. Check 3 passes when, over data seeds 24 to 28 at each φ, the
median chain's family ARI is at least 0.9, the median clone ARI at least
0.95, and φ inside its 90% interval in at least 90% of chains.

## Results (ticket 06, 2026-10-13)

On `clone-families` at `75c4d23`: clone families run 4.5x faster per sweep
than at ticket 04c (726 to 160 ms on Zambezi at K = 8), with the clone
split-merge kept at 20 attempts (5 fail ticket 04c's checks). Three pass,
two fail, so the layer stays exploratory.

1. **Pass.** `families_off_identity.R`: with families off, chains are
   bit-identical to `clone-sharing` carrying the same speed-ups, at K = 1
   and K = 3 (fixed and automatic label schedules), once the group-label
   move's cap counters, which this branch added as reports (`bb9da65`),
   are left out of the comparison.
2. **Fails.** `family_calibration.R` (K = 1, 30 samples, 10 loci of 5
   alleles, δ ~ Gamma(2, 2), φ / 0.95 ~ Beta(2, 2) so that families
   form; the prior simulator matches the sampler run without data to 1%
   on every summary). 2000 replicates, rank means (0.5 uniform): shared
   clones 0.465 (KS p 2e-5), clones in families of two or more 0.465,
   families of two or more 0.474, ρ 0.475, founders at allele 1 0.471,
   φ 0.482 (χ² 1e-4); δ 0.493, η 0.509, COI rate 0.498 calibrate. The
   posterior holds more shared clones than the truth. With the clone
   split-merge off nothing changes; with φ and δ pinned by tight priors
   the clone counts mostly calibrate (shared clones 0.482, p 0.22) but
   founders at allele 1 (index 0) stays at 0.468 (p 0.005). Without
   families the same simulator calibrates (ADR-0014).
   Diagnosis (ticket 07): the sampler targets the right joint (a Geweke
   test, 8 chains of 200,000 sweeps, matches the prior on every summary,
   |z| < 1.3), and chains continued from exact draws calibrate (shared
   clones 0.511); fresh fits of the same data (480 data sets) hold more
   shared clones (+0.090), families (+0.038) and near-duplicate pairs of
   one family (founders differing at one locus or none; +0.138), the
   excess shrinking by half to three quarters over 4x longer chains. A
   fresh fit builds a true clone as pieces of one family, cheap there,
   and about half the pieces share a carrier, which the clone merge
   refuses, so they drain only by slot moves. The founder lean is the
   clone count's: founders are raised at every allele index. Ruled out:
   the sparse family mass, the founder likelihood, the family bookkeeping
   (φ near 0 matches no families), the generator. Found on the way: the
   founder move scanned clones in id order, which does not keep the
   posterior since new clones take the lowest free id; it now visits them
   in random order, and the exact probe gained fixed-id draws that fail
   without that (p 3e-31). The calibration did not change with it.
3. **Pass.** `family_recovery.R`, 1000 + 300 sweeps: family ARI 0.943 to
   0.957 at φ = 0.6 and 0.967 to 0.999 at 0.85, φ inside its 90%
   interval in every chain, clone ARI 0.973 to 0.995.
4. **Fails.** `no_families.R` on ten data sets with no families at K = 1
   and three at K = 8. True clone-mates are co-carried (93.5% to 100%
   per chain), but on three of thirteen a family of two or more clones
   holds in the posterior majority, and on two of those (data seed 22,
   at K = 1 and K = 8) `check_fit()` stays silent, since φ's interval
   (about 0.36 to 0.73) does not reach below 0.3. The families join
   unrelated clones whose founders agree by chance at 13 or 14 of 30
   loci, where the frequencies predict about 7: about a 1% event for one
   pair, met about once in two data sets among 55 to 66 pairs, and what
   half-siblings look like (identity by state r about 0.28). φ also
   sticks near its cap in some chains (9 of 40 at K = 1; split-R-hat
   1.02 to 2.6).
5. **Pass.** `zambezi.R` with families, 5000 + 5000 sweeps, 49.5
   minutes: 699 of 701 near-clonal pairs (99.7%) same-clone or
   same-family, every chain 99.7% to 99.9%; φ 0.62 to 0.67 by chain
   with overlapping intervals (the slow mixing ticket 04c saw at 2500
   sweeps is gone); 20 families of two or more per step, adding 353
   pairs at Dcifer r median 0.57.

### Rerun after families wait for clones (ticket 09, 2026-10-13 and 14)

On `families-wait-for-clones` at `720e70f` (scripts in
`data-raw/shared_clone_checks/`, outputs in `/tmp/t09/`), against the
checks as amended on 2026-10-14.

1. **Pass.** With families off, chains bit-identical to `8ba8f3b` in the
   six configurations without clone sharing or with η's prior set (K = 1
   and 3, fixed and automatic label schedules); clone sharing at its
   default η matches the explicit Beta(1, 19).
2. **Pass, on ticket 07's diagnosis.** `fresh_vs_continued.R`, 240 pairs:
   fresh minus continued, near duplicates +0.052 ± 0.034 (before:
   +0.138 ± 0.037), shared clones +0.025 ± 0.020 (+0.090 ± 0.022),
   families of two or more +0.006 ± 0.006 (+0.038 ± 0.010).
   `family_calibration.R`, 1000 replicates: the lean is smaller (shared
   clones 0.474, KS p 0.11, against 0.465 and 2e-5) and remains in ρ
   (0.472) and founders at allele 1 (0.467). Two `geweke.R` runs of 6
   chains x 200,000 sweeps disagree by about 2.6 standard errors with
   each other (clones z +3.3, then -0.7), so 6 chains understate the
   error, the COI rate mixing slowly; neither shows a consistent gap.
3. **Pass.** `family_recovery.R`: family ARI 0.941 to 0.967 at φ = 0.6
   and 0.953 to 1 at 0.85, φ inside its 90% interval in every chain,
   clone ARI 0.968 to 1.
4. **Fails.** `no_families.R`: a family of two or more clones holds in
   the posterior majority on 5 of 13 data sets (seeds 22, 25, 26, 30 at
   K = 1; 22 at K = 8), against 3 before. True clone-mates co-carried
   (0.957 to 1 per chain); φ no longer sits at its cap (chain means 0.37
   to 0.75).
5. **Pass.** `zambezi.R`, 5000 + 5000 sweeps: modal labels agree
   (pairwise ARI 1.00), one occupied population at 89% to 97% of steps,
   φ 0.63 to 0.66 by chain, 20 families of two or more per step.

`one_population_k8.R` passes (one population at 95% to 100% of steps,
clone sharing alone under Beta(1, 19) and with families);
`two_populations.R` with families collapses one chain of twelve (fit
seed 3, ARI 0, 200 log units below its partner), against none of twelve
before; not yet told apart from chance.

### Rerun with the family joining rate (ticket 11, 2026-10-14)

On `family-joining-rate` at `4e7322b` and `815400a`, outputs in
`/tmp/fjr/`. The joining rate draws different simulated data for a seed
(`sample.int` sorts its probabilities, and the concentration moves by a
rounding error), so where data are simulated with families both builds
were fitted to the same saved data.

- **Identity and the prior.** With families off, chains bit-identical to
  `clone-families` in seven configurations. Without data, the sampler
  matches the prior simulator to 0.6% on every summary
  (`family_calibration.R --prior`, 30,000 draws, 6 chains).
- **Exact probe.** A scenario with three shared clones (8% of the
  posterior) goes red on a fixed δ(n + 1) in the slot move (p about
  1e-22) and on δ(n + 1) in the family step; the existing scenarios, at
  most two shared clones, could not tell.
- **Check 3.** `family_recovery.R` over data seeds 24 to 28 (families of
  two to four clones, joining rate 0.6): at φ = 0.6, family ARI ≥ 0.9 in
  12 of 20 chains, median 0.992, clone ARI median 0.998, φ inside its
  interval in 19 of 20; at φ = 0.85, 17 of 20, median 1.000, clone ARI
  median 1.000, 20 of 20. The misses are two-clone families at φ = 0.6
  (seeds 24 and 25, family ARI 0.74 to 0.88; δ = 20 gave 0.74 to 0.80 on
  seed 24) and at φ = 0.85 clones of one family merged (seed 24, both
  builds) or one chain 85 log units below the others (seed 25). Passes
  on the rates above.
- **Check 4 (as it was).** 4 of 13 no-families data sets hold a chance
  family (seeds 22, 25, 26 at K = 1; 22 at K = 8), against 5 under δ =
  20, on the same data. Replaced by co-family calibration, below.
- **Check 5.** Zambezi, 5000 + 5000 sweeps: modal labels agree (pairwise
  ARI 1.00), ξ 0.28 to 0.33 by chain (90% intervals 0.19 to 0.43), φ 0.76
  to 0.78, 10 families of two or more per step (20 under δ = 20, where
  the prior alone expected 19.5), 99.7% of near-clonal pairs same-clone or
  same-family.
- **Populations, same data, both builds.** Two populations with families
  (three data sets, three fit seeds, two chains): 3 of 18 chains merge the
  populations, against 4 of 18 under δ = 20, so the collapse is the
  family layer's at K = 2, not the joining rate's. One population at
  K = 8 with families (three data sets, two fit seeds, four chains): one
  population in at least 95% of steps in 19 of 24 chains (lowest 0.84),
  against 24 of 24; no chain keeps a spare population for long.

### Chance families are chance look-alikes (2026-10-14)

On the three K = 1 no-families data sets that hold a chance family under
the joining rate (seeds 22, 25, 26; fits kept, `/tmp/fjr/flex/`), every
pair of true clones a family joins agrees at as many loci in its fitted
founders as in its true ones: 14 of 30 (seeds 22 and 25) and 13 (26),
against 7 to 8 expected. The sampler does not choose founders in
polyclonal carriers to agree; the data hold pairs of unrelated clones
that look like half-siblings, about a 1% event per pair, which 30 loci
cannot tell from relatives. The joining rate does not remove them on
small data: with about 10 shared clones ξ stays near its prior mean, and
at ξ = 0.5 a pair's prior link probability is 1/10, against 1/21 under
δ = 20. Pairs that agree at chance level (7 to 9 loci) are co-family in
10% to 46% of steps on seed 22, below the majority.

So check 4, no family in the posterior majority on data without
families, asks for something the data cannot give. Settled in review: it
becomes a calibration check on pairs (ticket 12). On data drawn from the
prior, a pair's co-family probability is the probability that its clones
are relatives, so among pairs of carriers of different clones with
co-family near q, about a share q should carry clones of one family.

### Co-family calibration (ticket 12, 2026-10-14)

`co_family_calibration.R` on `clone-families` at `736e9d2`, 60 data sets
(ξ drawn from 0.01 to 0.98, φ from 0.18 to 0.94), two chains each,
pairs of carriers of different true clones binned by co-family:

| co-family | pairs | data sets | mean co-family | share related (90% over data sets) |
|---|---|---|---|---|
| 0 to 0.02 | 76,512 | 60 | 0.002 | 0.009 (0.004 to 0.014) |
| 0.02 to 0.1 | 9,763 | 30 | 0.050 | 0.039 (0.016 to 0.068) |
| 0.1 to 0.3 | 3,460 | 22 | 0.152 | 0.144 (0.017 to 0.328) |
| 0.3 to 0.5 | 1,216 | 18 | 0.410 | 0.391 (0.256 to 0.540) |
| 0.5 to 0.7 | 218 | 5 | 0.587 | 0.491 (too few data sets) |
| 0.7 to 0.9 | 530 | 8 | 0.793 | 0.991 (too few data sets) |
| 0.9 to 1 | 15,286 | 47 | 0.996 | 0.994 (0.986 to 1) |

**Passes, with a miss at the bottom.** Every bin seen in ten or more data
sets is calibrated but the lowest, where the fits put 0.2% on pairs of
which 0.9% are relatives: about 650 related pairs of 76,500 called
unrelated, mostly families whose clones share little at low φ. Co-carriage
(the control) misses the same way, 0.0003 of pairs one clone against a
predicted 2e-6, so the clone layer shares it; the design holds the
non-family parameters fixed and simulates clones by a process the fit's
slots do not share, either of which can do this. Families called with
co-family above 0.9 are relatives 99.4% of the time: chance look-alikes
do not show as confident families.

### Relatedness simulated by meiosis (ticket 10, 2026-10-15)

`meiosis_recovery.R` on `clone-families` at `e62a332` plus the simulator
(`simulate_meiotic_data()`, which observes its strains through
`simulate_data(strains = )`). 100 samples, 30 loci of 8 alleles, COI rate
1.5, 15 clones of 2 to 5 carriers each (46 to 55 carriers). "Crosses":
4 crosses of 3 offspring, each offspring a clone, plus 3 unrelated clones;
"clones": 15 unrelated clones. Data seeds 24 to 28, fit seeds 11 and 31,
4 chains, 1,000 + 500 sweeps, K = 1, default priors: 40 chains a
scenario. Frequency error is the mean absolute error of the medoid
frequencies, against the hosts' distinct strains (each clone counted
once) and against the population's frequencies; "dedup" fits without
clone sharing on one carrier per true clone. Outputs in `/tmp/t10/`.

| | crosses | clones |
|---|---|---|
| clone ARI, median (≥ 0.95) | 1.000 (39 of 40; lowest 0.911) | 1.000 (40 of 40; lowest 0.955) |
| family ARI, median (≥ 0.9) | 1.000 (40 of 40; lowest 0.922) | 1.000 (40 of 40) |
| frequency error, each clone once: fit / dedup | 0.0102 / 0.0142; fit lower in 10 of 10 fits | 0.0094 / 0.0140; 10 of 10 |
| frequency error, population: fit / dedup | 0.0192 / 0.0219; 10 of 10 | 0.0201 / 0.0222; 10 of 10 |
| chains with a posterior-majority family of two or more clones | 40 of 40, each the 4 true families | 0 of 40 |
| φ by chain | 0.70 to 0.76 (90% intervals within 0.64 to 0.81) | 0.45 to 0.65, one chain 0.91 |
| ξ by chain | 0.66 to 0.76 | 0.12 to 0.27 |

**Passes** every criterion of check 6. With crosses, φ about 0.73 is
what a cross's offspring look like to the family layer: two siblings
match at a locus with probability 1/2 + Σp²/2 (about 0.61 here), and
two clones copying one family founder at φ = 0.73 match at about φ² +
(1 - φ²)Σp², 0.64. With no crosses, φ is barely identified (90% intervals
from about 0.1 to 0.35 up to 0.72 to 0.94) and ξ goes towards 0 as the 2026-10-14
amendment expected. One chain (data seed 24, fit seed 31, chain 4) sits
at φ 0.91, near the cap, with a family of two or more clones in at
least half its steps, but no one family in the majority of them, so it
reports none. The one crosses chain under 0.95 (seed 24, fit seed 11,
0.911) and a chain at 0.965 on the same fit sit about 20 to 40 log units
below the fit's other two chains. Not yet run: half-siblings, siblings
within a host, linkage, larger panels.

### Family concentration and chance relatives

Under the Chinese restaurant process two clones share a family with prior
probability 1/(1 + δ) whatever their number, so the prior expects C(n,
2)/(1 + δ) linked pairs among n shared clones, and chance look-alikes grow
with n². With δ pinned (tight Gamma priors) on the same data:

| δ | no-family data sets with a family | true families at φ = 0.6 (ARI; found of 4) | at φ = 0.85 | Zambezi: near-clonal covered; families per step; φ |
|---|---|---|---|---|
| 20 | 3 of 10 | 0.950 to 0.992; 3 to 4 | 0.967 to 1.0 | 99.7%; 20; 0.62 to 0.67 |
| 100 | 1 of 10 | 0.895 to 0.901; 3 | 0.967 to 0.999 | 99.9%; 12; 0.76 to 0.78 |
| 500 | 0 of 10 | 0.899 to 0.938; 2 | 0.965 to 1.0 | not run |
| 1000 | not run | not run | not run | 99.9%; 8; 0.79 to 0.81 |

(Zambezi at δ 100 and 1000: 2500 + 2500 sweeps.) A larger δ removes
chance families and keeps every near-clonal pair on Zambezi, where the
surviving families are the more strongly related (φ rises, the pairs
families add go from Dcifer r median 0.57 to 0.62). Its cost falls on
two-clone families at φ about 0.6, which at 30 loci match about as often
as chance look-alikes do (about 15 loci against 14), so no δ separates
them; a δ that grows with the number of shared clones (about n²) would
hold the chance-family rate per data set fixed. Not decided.

## Considered options

- **Looser η instead of families.** A clone wide enough to hold relatives
  loses the meaning "the same strain", and carriers of one clone would no
  longer share their differences.
- **φ ~ Beta(1, 1) with a reporting rule only.** The prior must say that a
  family with no shared alleles is not a family; the flag alone leaves the
  spurious families in the posterior.
- **A spike-and-slab prior on φ.** More machinery than the question needs.
- **Family founders from the ancestral table, families across
  populations.** The founder source ADR-0014 rejected for clones: carriers
  float free of their population.

## Process

Built on the branch `clone-families` off `clone-sharing`. It merges into
`moire-ps` when the checks above pass, with check 2 on ticket 07's
diagnosis. Until the 2026-10-14 amendment the merge waited on a comparison
study of no clone sharing, clone sharing, and clone sharing with families;
that study is dropped.
