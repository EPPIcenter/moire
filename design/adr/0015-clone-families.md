---
status: proposed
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
  about half a locus in 26) for all clone sharing, families or not: a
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

## Before it leaves "exploratory"

1. With `clone_families = FALSE`, chains bit-identical to clone sharing
   alone.
2. Simulation-based calibration of φ and δ, and the exact clone-slot test
   (`clone_slot_probe`) extended to families.
3. Simulated families at φ = 0.6 and 0.85: family recovery with ARI ≥ 0.9,
   φ inside its 90% interval, clone recovery no worse than without families.
4. With no real families (φ = 0 in simulation): no family of two or more
   clones holds in the posterior majority, and `check_fit()` flags the
   family summaries. This guards against what the prototype showed.
5. Zambezi: ≥ 95% of Dcifer's r ≥ 0.9 pairs same-clone or same-family, and
   every chain agrees.

ADR-0014's checks are rerun under the new η default, with 4,000 more
calibration replicates for the lean it recorded.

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

Built on the branch `clone-families` off `clone-sharing`. Neither merges
into `moire-ps` before a comparison study of no clone sharing, clone
sharing, and clone sharing with families across the metrics MOIRE reports.
