---
status: accepted for K = 1 (2026-10-19, ticket 12): related groups are what clone_families = TRUE fits; resolving ADR-0015's open item at K > 1 is open: targeted tempering (tickets 14, 15) crosses but does not make chains agree, and the exchange move (ticket 16) does not cross; the K > 1 work is parked and related groups' uptake of background drift is open, ADR-0017 (2026-10-22)
date: 2026-10-17
---

# Related groups: a small population and a clone family are one structure

Extends ADR-0015 and amends ADR-0004's reading of a population. The model
this ADR aims at, and the current one beside it, are written out in
[`../specs/related-groups.tex`](../specs/related-groups.tex).

ADR-0015 left one item open (2026-10-15): on Zambezi at K = 8, a group of
22 samples and one of 11, mostly carrying no shared clone, are kept as
populations of their own in some chains and made clone carriers in a
family in others, and no move connects the two. The question was which of
the two the posterior prefers. The answer is that the data barely say: a
small population and a clone family predict nearly the same thing about a
related subset of samples, and the model has two homes for one structure.
That the subset is related is identified; which layer holds it is not.

## Evidence

- **Pairs cannot tell them apart.** Two strains drawn from one Dirichlet
  table of drift F match at a locus with probability F + (1 - F) Σp²; two
  clones of one star family (ADR-0015) match with probability
  φ² + (1 - φ²) Σp². At F = φ² they agree for every allele frequency.
  Zambezi's φ ≈ 0.75 is a population with F ≈ 0.56, which the learned
  drift prior (ADR-0006) allows. Three members agree at a locus with
  probability 0.422 under the star and 0.405 under the urn (F = φ² =
  0.5625, Σp², Σp³ → 0): the forms separate only from three members up,
  and most in how many distinct alleles a group holds at a locus (the
  star one, the urn any number). Derivations in the spec, "Why the
  current model has two homes".
- **How much the data can see.** `data-raw/shared_clone_checks/family_vs_population_bf.R`
  (rerun 2026-10-17, about a minute): log Bayes factor of the star over the
  urn, each with its parameter marginalised on a grid; 26 loci of 10
  alleles, members monoclonal, no genotyping error, frequencies known (a
  ceiling, not a real-data figure). Median over 400 replicates, 10% to 90%
  in brackets, then the share of replicates with |log BF| > log 10 in the
  truth's favour (for crosses, the urn's):

  | members | truth: star, φ = 0.75 | truth: urn, F = 0.5625 | truth: offspring of one cross |
  |---|---|---|---|
  | 3 | -0.3 (-0.8 to 0.3); 0% | -0.4 (-0.9 to 0.1); 0% | -1.2 (-1.5 to -0.9); 0% |
  | 6 | +7.1 (3.2 to 10.5); 93% | -11.1 (-17.0 to -3.9); 96% | -29.1 (-35.0 to -22.7); 100% |
  | 11 | +22.8 (15.0 to 28.8); 100% | -38.3 (-51.5 to -24.4); 100% | -98.0 (-111.3 to -83.5); 100% |
  | 22 | +52.2 (42.2 to 61.1); 100% | -122.1 (-153.7 to -96.8); 100% | -268.8 (-304.4 to -238.4); 100% |

  Offspring of a cross carry either parent's allele at each locus, two
  group alleles per locus, which the urn holds and the star does not. From
  about six members, real siblings look like a high-drift population, not
  like the star's family; at three or fewer nothing separates the forms.
  ADR-0015's meiosis check (check 6) agrees from the other side: crosses
  of three offspring are recovered as families at φ 0.70 to 0.76, where
  siblings' pairwise match (0.61) and the star's at φ = 0.73 (0.64) meet.
- **The exchange move.** A Metropolis-Hastings move between the two
  explanations (a small population, or a clone family inside the
  population beside it) was built after ADR-0015's open item and is on the
  branch `park/population-family-exchange` (`23f00aa`, on top of
  `35c0793`; `src/population_family_exchange.cpp`, with a reversibility
  probe in `test-label-conditional.R`). Its header records that redrawing
  the larger population's table cost Zambezi's absorbs 150 to 300 of
  likelihood, so the larger population keeps its table. It was not run
  through the population checks or Zambezi to a result.

## Decision

Proposed in the design discussion of 2026-10-17. Each stage is gated by
its own checks (see "Stages"); tickets 02 to 06 and 10 are built, with
results below.

- **What is identified.** Whether a related subset of samples is held by a
  population or by a clone family is not identified on its own; that the
  subset is related is. Reported quantities do not depend on the route: a
  pairwise posterior probability of shared recent ancestry by any route
  (one shared clone, clones of one family, or one population other than
  the main one), with the route's share broken out and documented as not
  identified (ticket 02). As ADR-0002 did for effective COI against its
  split into COI and relatedness, the identified quantity is the headline
  and the split is reported with a warning. This holds for the current
  model too and needs no sampler change.
- **The target model: related groups.** Clone families become **related
  groups**. A group has a **group table** q_G at each locus,
  q_G ~ Dir(θ_G p_k) with θ_G = (1 - F_G) / F_G, and each of its clones
  draws its founders from q_G: a Pólya urn over the population's table,
  in place of ADR-0015's star (one family founder, copied with probability
  φ). The urn holds a cross's two parental alleles at a locus; the star
  holds one. A group of one clone has ADR-0014's founder. Clones carried
  by one sample may join groups, so a group can hold relatives that are
  not clones of one another, as the plain fit's small populations do. The
  partition prior stays ADR-0015's Ewens partition at δ(n) with the family
  joining rate ξ. A group, its clones and their carriers share one
  population.
- **Populations are held to low drift.** F_k's prior, fixed or
  hierarchical, is truncated to [0, F_P^max], so that a population means
  broad structure and kin-level drift is a group's. Group drift is capped
  below the clone layer at F_G^max ≈ (φ^max)² ≈ 0.9, as φ is now. With
  both, the drift priors are one boundary on one continuous scale with a
  genealogical reading (population, then group, then clone through η's
  prior), rather than a rule about which layer may hold what.
- **Implementation decisions** (2026-10-17):
  - **q_G is held only by the group-label move** (amended 2026-10-18,
    after ticket 04). That move sums founders out under each candidate
    population; summed out, the urn couples every clone of a group, and
    the joint founder classes outgrow the 512 cap ADR-0014 set for it. So
    the move draws each family's q_G from its exact conditional,
    Dir(θ_G p_k + founder counts), takes its Metropolis-Hastings step
    given them, under which founders are independent and the sum
    factorises as under the star, and drops them. Every other move,
    including the population table update, the split-merge and the
    founders' Gibbs step, sums q_G out (the Dirichlet-multinomial, with
    predictive (θ_G p_ka + n_a) / (θ_G + n)). As first decided, q_G was
    state held across moves and the table update scored its Dirichlet
    density; that froze the tables, since where p_a is near zero so is
    q_a and the density pins p_a (two populations from random labels: 10
    of 18 chains; see "Results (ticket 04)").
  - **The urn is kept, provisionally** (2026-10-18, on ticket 06's
    results). It carries on into ticket 09; the star stays the default
    until ticket 12 sets it. If Zambezi says no-go at ticket 11, the urn
    can still ship as an opt-in founder law.
  - **Split verdict at ticket 11** (2026-10-19). Go at K = 1: the urn with
    clones carried once in groups becomes the clone-family model (ticket
    12). No-go on related groups resolving ADR-0015's open item at K > 1
    as built: at K = 8 each chain settles on one of three homes for a kin
    group and keeps it, as the current model's chains do. That is a mixing
    barrier among a few dozen samples, so it goes to **targeted parallel
    tempering** (ticket 14): only those samples' likelihood is heated, so
    the ladder grows with them rather than with the whole data set. Global
    tempering is not tried; it needs many rungs at small temperature steps
    on data this size.
  - **One shared drift F first.** Every group draws from its table at one
    learned F on [0, 0.9], in place of φ. A drift per group, F_G under a
    learned hyperprior, comes only if crosses of different sizes in one
    data set recover drifts that differ beyond their intervals (tickets 06
    and 08).
  - **Groups are held through clone formation**, as families are now
    (ADR-0015, 2026-10-15): no group moves during the first
    `clone_formation_fraction` of burn-in, and clones carried once stay
    outside groups through it.
  - **A merge of pieces that share a carrier only if near-duplicates
    remain.** ADR-0015's fallback (2026-10-13) for pieces of one true clone
    kept in one family is built only if the urn, or clones carried once in
    groups, brings the fresh-against-continued near-duplicate excess back
    above the star's, or the shared drift sits at its cap on data with no
    families (ticket 07).
- **The exchange move, ported and opt-in** (amended 2026-10-20, ticket
  16). First parked on `park/population-family-exchange`, on the grounds
  that under related groups a small population of related samples and a
  group inside a larger population are one state. Ticket 11 showed they
  are two (each chain keeps the home it found first), and its option (b)
  is this move: ported onto related groups as `group_exchange` (founders
  from the urn with the group tables summed out, group drift F in place
  of φ, clones carried once allowed), exact and off by default. As built
  it does not cross on Zambezi (no absorb accepted in 35,000 attempts), so
  it is not on whenever families and K > 1, as it would have been had the
  gate passed. See "Ticket 16".

The amendments: ADR-0004's overfitted mixture stands, but a population is
read as broad structure at between-population drift; a related subset at
kin-level drift is a related group, not a population (in force once the
low-drift prior is on, ticket 10). ADR-0015's families, partition prior,
joining rate and clone formation stand; its star founder law and the rule
that only clones of two or more carriers join families give way to the
above if ticket 12 makes related groups the model.

## Stages

Each stage is an opt-in build checked before the next; tickets in
`.scratch/related-groups/issues/`.

| Ticket | Stage | Gate |
|---|---|---|
| 02 | Route-invariant relatedness summary on the current model | On Zambezi at K = 8, chains agree on it (within 0.1 per pair) for the samples every chain places in the 22- and 11-sample groups, where their labels disagree (amended 2026-10-17) |
| 03 | The star behind one founder-law interface | Chains bit-identical; probes clean |
| 04 | Urn families: q_G held in the group-label move, one shared F, membership as now | Probes; identity with the option off |
| 05 | Prior simulator and data-free check for the urn | Sampler without data within 1% of the simulator; calibration of F and ξ |
| 06 | Crosses of 3, 6, 11 and 20 offspring, star against urn | The urn is kept if it recovers crosses of 6 or more at least as well as the star and better at 11 and 20 |
| 07 | Merge of pieces sharing a carrier (conditional) | Opened only on near-duplicate excess, as above |
| 08 | Drift per group (conditional) | Opened only if drift differs between groups of one data set |
| 09 | Clones carried once join groups; group share reported | Fresh against continued, co-family calibration, population checks no worse than ticket 04 |
| 10 | Low-drift population prior (option, default off) | Population checks at F_P^max of 0.15, 0.25, 0.35 |
| 11 | Zambezi with related groups | Go or no-go: whether the 22- and 11-sample groups come out as groups, in every chain |
| 12 | Readiness checks; the default founder law | ADR-0015's checks 1 to 6 rerun under related groups |
| 13 | The COI and clone-count lean | Geweke and exact co-family calibration within 2 se |
| 14 | Targeted parallel tempering | On Zambezi at K = 8, chains agree on where the 22- and 11-sample groups go |
| 16 | The population-group exchange move | The same agreement, each fit within about 1.5x ticket 11's 30 minutes |

## Open, for review

Not decided here:

- **F_P^max and the group drift hyperprior.** The spec's 0.25 is a
  placeholder; ticket 10 tries 0.15, 0.25 and 0.35. Whether the low-drift
  prior becomes the default waits on ticket 11.
- **Whether the star goes.** Settled at ticket 12: removed; no check
  needed it.
- **A clone carried once, alone in its group,** has nearly the likelihood
  of a background strain (they differ only through η). The spec leaves
  this redundancy, as the slot move's new clone already has it, rather
  than add a constraint whose normaliser depends on ρ, γ and ξ.
- **Groups across populations.** Here a group's carriers share its
  population, so an imported group is a high-drift group inside the local
  population. Whether that reads right on Zambezi's border groups is for
  ticket 11 to show.
- **The slot cap.** `max_shared_clones` (default 3) limits how many of a
  host's strains can be in groups, which bounds a group's share in
  polyclonal hosts.
- **The name of the sampler unit.** Ticket 12 proposes **Linked group**
  (related groups and clones linked through samples carrying clones of
  more than one) in place of **Family group**; the code keeps
  `FamilyGroup*` until a rename the user approves.

## Proposed glossary entries

Added to `GLOSSARY.md` at ticket 12, with **Posterior group** and **Linked
group**; **Clone family** stays as the option's and the code's name for a
related group.

**Related group**:
Shared clones whose founders are drawn from one group table, with their
carriers: a sibship, or a small imported population, inside one population.
Replaces **Clone family** if related groups become the model.
_Avoid_: family (the star's), small population, cluster

**Group table** (\(q_G\)):
A related group's frequencies over the alleles at one locus, drawn towards
its population's frequencies.
_Avoid_: family founder (the star's single allele)

**Group drift** (\(F_G\)):
How far a related group's table sits from its population's frequencies, on
the same scale as **Drift**. One value for every group in the first stage.
_Avoid_: family copying rate (φ, the star's), relatedness (within a sample)

**Group share** (\(v_G\)):
The share of its carriers' strains that a related group holds, averaged over
its carriers. Near 1 with monoclonal carriers reads as a small population;
well below 1 as a family inside polyclonal hosts. Fit field `group_share`.
_Avoid_: coverage (that is sequencing depth), prevalence

Named 2026-10-18.

## Considered options

- **Accept and report only.** Keep the current model, add the
  route-invariant summary, and stop. Cheapest, and ticket 02 is its first
  step in any case. But the chains still land in different states for one
  structure, and whatever depends on the state (the main population's
  frequencies, which absorb the group's strains in one state and not the
  other; ticket 11 measures it) differs by chain. And past about six
  members real siblings fit a high-drift population better than the star's
  family (the table above), so the current model holds large sibships as
  populations at kin-level drift.
- **A fully general tree.** Nested Dirichlet tables of any depth, from the
  ancestral table through populations and groups of groups down to
  clones, drift composing along each path
  (1 - F_path = Π(1 - F) over its levels). It contains related groups as a
  three-level truncation. On unlinked loci with one observation per host
  the intermediate levels are barely identified (pairs see only the
  path's drift), the moves on a tree topology are a sampler of their own,
  and three levels already hold the readings asked of the data:
  population, kin, clone.
- **Strain-level groups now.** Put every strain of every sample in the
  group process, not only those in clone slots, which removes the slot
  cap from group share. The model tracks lineage counts and founders, not
  each strain's alleles in a polyclonal host, and one observation per host
  does not phase them (the parked phased-strain-proportions work); slots
  are how the model holds a strain's alleles across hosts. Left until the
  slot cap shows on real data.

## Process

Built on branches off `related-groups`, one per ticket, each merged there
when its gate passes. Results are recorded here, by ticket.

## Results (ticket 04, 2026-10-17)

On `rg-04-urn-families`: `family_founder_law = "urn"` (default `"star"`)
with F / `family_drift_max` ~ Beta(2, 2) on [0, 0.9], recorded as
`family_drift` (name provisional, ticket 12). Two departures from the
implementation decisions above, both forced by the checks:

- **q_G lives only inside the group-label move.** The move draws every
  family's q_G from Dir(θ p_k + founder counts), takes its
  Metropolis-Hastings step on (population, q_G, founders) given them, and
  drops them; every other move sums q_G out (Dirichlet-multinomial, the
  urn predictive). Drawing an auxiliary from its conditional, moving the
  joint and discarding it keeps the marginal, so this is a valid kernel
  whatever the other moves do. The first build held q_G from the end of
  each sweep through the population table update and the population
  split-merge, as decided above. Where p_a is near zero so is q_a (log q_a
  down to −10¹²), and log Dir(q | θ p) then pins p_a: two populations
  from random labels got 10 of 18 chains right and K = 8 held 19 of 24,
  with recorded log posteriors of 10³ to 10¹³.
- **Founders' Gibbs, the family Gibbs and slot entry sum q_G out** rather
  than condition on it, as the clone split-merge and F's move do.

Checks (scripts in `data-raw/shared_clone_checks/`; population checks by
`population_checks.sh`):

1. **Pass.** `families_off_identity.R --families` against ticket 03's
   build: bit-identical with the star, six configurations.
2. **Pass.** Probes, each red on a planted error: the clone-slot probe
   (urn predictive ignoring the family, p ≈ 0); the group-label probe,
   with q_G drawn inside the move from exact (population, founders)
   draws, so q_G is conditioned on per move and summed out in the
   enumerated target (ratio without the table proposal terms, p 10⁻¹⁹⁹;
   reverse weight from the old founders, p 7·10⁻⁵; tables drawn without
   founder counts, p ≈ 0; unnormalised tables, table mean off by > 4 se);
   the state probe (tables left held after the move; F's Jacobian dropped
   shows in the data-free prior, mean 0.606 against 0.54).
3. **Pass.** Fresh against continued, 240 pairs: near-duplicate excess
   +0.034 ± 0.018 (star on the same build +0.060 ± 0.026; ADR-0015's
   +0.052 ± 0.034). Fresh urn fits hold fewer clones than continued ones
   (shared clones −0.20 ± 0.05, clones −0.51 ± 0.09, fill −0.017 ±
   0.004; star +0.022, +0.041, 0.000): burn-in, not the target, since
   with three times the burn-in and samples (120 pairs) every difference
   is within one se (shared −0.013 ± 0.056, clones +0.004 ± 0.097).
4. **Pass.** No-families data at K = 1 (seeds 21 to 25, two chains each):
   F's chain means 0.16 to 0.44, off the 0.9 cap; true mates co-carried in
   ≥ 0.995 of steps; no posterior-majority family of two or more clones.
5. **Pass, against the star on the same build and script.** Two
   populations from random labels (data seeds 31 to 33): 17 of 18 chains
   right (ARI ≥ 0.93), star 17 of 18, the same chain collapsing to one
   population under both. One population at K = 8 (data seeds 21 to 23,
   five fit seeds, 60 chains): 42 hold one population in ≥ 89% of steps,
   star 44. The script reproduces neither of ADR-0015's star rates (18 of
   18, 22 of 24) on this build; the comparison is like for like.
6. **Pass.** `make test-slow` (with the suite) after merging
   `related-groups`: 7649 passed, none skipped.

For ticket 05: the data-free check needs an urn draw in the simulator
(q_G ~ Dir(θ p), founders ~ q_G); `geweke_probe` already runs the urn. For
ticket 06 and later: the urn's fresh fits need about three times the
burn-in the star's do before clone counts settle.

## Results

### Ticket 02: route-invariant relatedness (2026-10-17)

`summarize_shared_clones()$pairs` gains `post_related`, the share of
steps at which two samples carry one shared clone, carry clones of one
family, or share a population other than the **Main population** (the
occupied population with the most samples at that step; ties are all
main), and, with K > 1, `post_co_population`, that last route alone. No
clone, family or population id enters it; its documentation says only the
total is identified.

**Passes, on the gate as amended in review (2026-10-17).**
`data-raw/shared_clone_checks/zambezi_related.R` on the check-5 fit
(`zambezi.R`'s call with families, 4 chains, 5,000 + 5,000 sweeps, seed
2026; 32.3 minutes) against the plain fit `zambezi_populations.R` makes
(chain 1: populations of 284, 45, 38, 26, 24, 22, 11 and 7 samples, as on
2026-10-15):

| Plain group | Max spread of `post_related` across chains | Route by chain (mean co-family / co-population inside the group) |
|---|---|---|
| 11 samples | 0.000 (every pair 1.000 in every chain) | population, family, population, both (1: 0.01 / 1.00; 2: 1.00 / 0.00; 3: 0.01 / 1.00; 4: 1.00 / 1.00) |
| 22 samples | 1.000; 0.000 over the 19 samples every chain holds | population in chains 1, 2 and 4 (co-population 1.00, 0.82, 0.91), family in chain 3 (co-family 1.00) |

Where the chains hold the 11-sample group in different layers, the
summary agrees exactly, which is what it is for. The 22-sample group's
spread comes from three samples, not from the route: in chain 2, samples
355 and 444 are related to the group at 0.048 (0.95 to 1 in the other
chains), and in chain 4, sample 253 is at 0.000. Each chain is confident
either way, so this is stuck membership of single samples, which no
route-invariant summary removes. 59 of the group's 231 pairs differ by
more than 0.1, all of them with one of those three samples. Settled in
review: the gate reads "for the samples every chain places in the group",
since the summary answers the route question and not stuck membership;
samples 253, 355 and 444 go to ticket 11, which reruns Zambezi under
related groups (fits kept at `/tmp/rg-02/`).

### Ticket 10: low-drift population prior (2026-10-17)

`max_population_drift` (default 0.99) is the upper end of the drift prior's support:
\(F_k \sim \mathrm{Beta}(a, b)\) truncated to \([10^{-6}, F_P^{\max}]\),
fixed or learned. The truncated Beta, its normaliser (the regularised
incomplete beta, `R::pbeta`) and inversion draws already existed for the
fixed bounds of ADR-0006; the option replaces the constant upper bound with
`Parameters::max_population_drift`. Every move that touches a drift reads it: the
drift random walk, the hyperprior updates, the empty-population draw and
the split-merge's fresh drift. A starting drift (the prior mean) at or
above the cap starts at half the cap.

**Checks.**

| Check | Result |
|---|---|
| Option off: chains bit-identical (`bit_identity.R`, 8 configurations) against `related-groups` at `c879b13` | 8 of 8 |
| Data-free, learned prior, 40,000 sweeps (`drift_cap_prior.R`) | mean of \(\mu\) 0.50, 0.49, 0.52 at caps 0.15, 0.25, 0.35 (prior 0.50), KS distance 0.01 to 0.03 for \(\mu\), \(\kappa\) and \(F\) |
| Same, normaliser left out of `log_drift_density` | mean of \(\mu\) 0.12, 0.16, 0.21; KS distance 0.51 to 0.66 for \(\mu\); goes red in `test-populations.R` |
| One population at K = 8 without clone sharing, 6 data seeds x 4 chains (`drift_cap_populations.R one`) | 0 of 24 chains at one population, at every cap and uncapped; every chain holds 5 to 8 |
| Same with clone families | 20, 20, 22, 17 of 24 at uncapped, 0.15, 0.25, 0.35 |
| Two populations (F = 0.1) from random labels, K = 2, 6 data seeds, 18 chains (`drift_cap_populations.R two`) | without clone sharing 17, 17, 18, 18 correct (ARI ≥ 0.9); with clone families 18, 17, 18, 18 |

Pass on one-population data means one occupied population at ≥ 89% of
steps (ADR-0015, 2026-10-15). Without the cap the spare populations of the
plain fit have drifts of 0.4 to 0.97; capped, they sit at the cap and stay
occupied. The one two-population failure with clone families is at 0.15,
where a chain merged the populations; uncapped, the largest drift a chain
draws for these populations is 0.12 to 0.33.

**Zambezi at K = 8 without clone sharing.**

`zambezi_drift_cap.R`: 4 chains, 2,000 + 500 sweeps, seed 1, about 3
minutes a fit on 2 cores. The reference is chain 1 of the uncapped fit,
which makes populations of 284, 45, 38, 26, 24, 22, 11 and 7 samples (as in
ADR-0015's plain fit) with posterior mean drifts of 0.03, 0.07, 0.14, 0.17,
0.20, 0.21, 0.22 and 0.19. Every population of the uncapped fit is already
below 0.25.

| Reference population | 284 | 45 | 38 | 26 | 24 | 22 | 11 | 7 |
|---|---|---|---|---|---|---|---|---|
| Kept, uncapped chains 2 to 4 | 2 | 1 | 0 | 0 | 3 | 2 | 0 | 0 |
| Kept, 0.15 (of 4) | 2 | 0 | 0 | 1 | 3 | 3 | 2 | 0 |
| Kept, 0.25 (of 4) | 3 | 0 | 0 | 1 | 0 | 2 | 1 | 1 |
| Kept, 0.35 (of 4) | 3 | 0 | 0 | 1 | 2 | 2 | 0 | 0 |

"Kept" is `zambezi_populations.R`'s rule: one population of the chain holds
≥ 80% of the reference population's samples and draws ≥ 80% of its own
from it. Every chain at every cap holds 7 or 8 occupied populations. The
cap dissolves no group: the 24-sample group (clone carriers, one family
carried by 23 of them, per ADR-0015), the 22 and the 11 stay together (88% to 100% of
their samples in one population) in every chain at every cap. Where they
are not "kept" they are merged with another small group, as in the
uncapped chains. The 45 and 38 split between chains, capped or not. At
0.15 the small populations' drifts sit at the cap.

**Reading for ticket 11.**

A cap between 0.15 and 0.35 does not, by itself, stop a group of related
infections from being a population. Without clone sharing a kin group
still fits far better as a population held at the cap than in the main
population, on simulated data and on Zambezi. The cap can only decide
where such a group goes once groups offer it another home. On the
population checks it costs nothing at 0.25 or 0.35. At 0.15 it is at the
drift of the simulated populations, and one chain in 18 merged them.

### Ticket 05: urn prior simulator and data-free check (2026-10-17)

`simulate_data()` takes `family_founder_law = "urn"` with `family_drift`
(F) and `family_sizes` (the shared clones, in order of first carrier, fill
families of these sizes; the rest are alone), and returns each family's
group tables in `family_tables`; the star stays the default and its draws
for a seed are unchanged. `family_calibration.R`, `geweke.R` and
`fresh_vs_continued.R` take `FAMILY_LAW=urn`: the prior is
F / 0.9 ~ Beta(2, 2), and a family of two or more clones draws
q ~ Dir(θ p) per locus with its clones' founders from q (a family of one
has a table draw). The calibration's fits under the urn run three times
the star's burn-in (ticket 04); `BURNIN_FACTOR` overrides it.

1. **Pass.** Data-free check (`family_calibration.R --prior 200000`, 4
   chains of 200,000 steps, 3,000 of burn-in): every summary within 0.6%
   of the simulator. Shared clones −0.12%, clones in families of two or
   more +0.58%, families of two or more +0.34%, F / 0.9 −0.33%, ξ +0.53%,
   founders at allele 1 −0.31%, same-family founder agreement −0.09%. A
   planted error in the simulator (θ = 1 / F) moves same-family agreement
   by 18.7% and nothing else beyond 1.4%.
2. **Pass on F and ξ.** Simulation-based calibration, 2000 replicates at
   6,000 + 5,000 sweeps, thinned to 200 draws. Rank means (0.5 uniform,
   se 0.0065), KS and χ² p-values:

   | Quantity | Rank mean | KS p | χ² p |
   |---|---|---|---|
   | F / 0.9 | 0.505 | 0.30 | 0.16 |
   | ξ | 0.500 | 0.60 | 0.07 |
   | η | 0.497 | 0.88 | 0.27 |
   | γ | 0.493 | 0.37 | 0.44 |
   | COI rate | 0.509 | 0.11 | 0.24 |
   | ρ | 0.481 | 0.03 | 0.05 |
   | Shared clones | 0.482 | 0.02 | 0.002 |
   | Founders at allele 1 | 0.486 | 0.21 | 0.004 |
   | Families of two or more | 0.490 | 0.10 | 0.14 |
   | Clones in families of two or more | 0.491 | 0.52 | 0.66 |
   | Carriers | 0.491 | 0.28 | 0.51 |

   The clone counts lean as ADR-0015's check 2 found for the star: the
   posterior holds slightly more shared clones than the truth (the lowest
   rank bin has 263 of 2000 replicates). Diagnosis:
   - not burn-in: replicates 1 to 600 rerun at 18,000 burn-in sweeps
     (nine times the star's) move by less than 1.2 se, paired
     (shared clones 0.482 to 0.486, ρ 0.482 to 0.479, founders at allele
     1 0.477 to 0.478);
   - not the target: the urn's Geweke test (`geweke.R`, 16 chains of
     200,000 sweeps) matches the prior with every |z| ≤ 2.1 (clones +0.9%,
     z 2.1; F z −0.1; ξ z 0.8). The first 8 chains alone gave clones and
     shared clones z 3.3 and 3.4. The second 8 gave 0.8 and 0.3. The COI
     rate mixes slowly in these chains (chain means 1.35 to 3.38 against
     1.84), so 8 chains do not settle a z near 3. The star on the same
     build, 8 chains, gave |z| ≤ 2.4;
   - not the urn: the star on the same replicates 1 to 1000 at the same
     burn-in leans the same way (shared clones 0.477, ρ 0.481, founders
     at allele 1 0.474, φ 0.505, ξ 0.500). The star and the urn draw the
     same clone state for a replicate, and urn minus star is within
     1.3 se on every clone summary, paired (shared clones +0.003 ± 0.007).

   The lean is the one ADR-0015 left open, under either law, and more
   burn-in does not remove it. Ticket 07's merge of pieces sharing a
   carrier is its candidate, since fresh fits build a true clone as pieces
   that the clone merge refuses.

Scripts: `data-raw/shared_clone_checks/family_calibration.R` (with
`FAMILY_LAW=urn`, `--prior`, `BURNIN_FACTOR`) and `geweke.R`. Outputs are
in `/tmp/rg-05/`.

### Ticket 06: crosses of 3 to 20 offspring, star against urn (2026-10-18)

ADR-0015's check 6 (relatedness simulated by meiosis), at larger crosses,
fitted under each founder law on the same data. Built at `124780d`
(`related-groups` at `862eef7` plus `simulate_meiotic_data()` taking one
number of offspring per cross). 30 loci of 8 alleles, COI rate 1.5, each
offspring a clone carried by 2 to 5 hosts, K = 1, default priors. Data seeds
24 to 28, fit seeds 11 and 31, 4 chains: 40 chains per scenario and law.
**Burn-in: the star 1,000 sweeps, the urn 3,000 (three times, as ticket 04
found its fresh fits need), both then 500 samples.** "Dedup" fits without
clone sharing on one carrier per true clone, at 1,000 + 500.

| Scenario | Samples | Crosses | Unrelated clones |
|---|---|---|---|
| cross3 | 120 | 4 of 3 | 3 |
| cross6 | 120 | 2 of 6 | 3 |
| cross11 | 120 | 1 of 11 | 3 |
| cross20 | 120 | 1 of 20 | 3 |
| mixed | 220 | one each of 3, 6, 11 and 20 | 3 |
| clones | 100 | none | 15 (ADR-0015's) |

Recovery, chains pooled: clone and family ARI as medians, with the count of
chains at ≥ 0.95 and ≥ 0.9 and the lowest chain; the shared drift is φ under
the star and F under the urn, as the median of chain means, their range, and
the span of the chains' 90% intervals.

| Scenario | Law | Clone ARI | Family ARI | Shared drift | ξ |
|---|---|---|---|---|---|
| cross3 | star | 0.994 (38; 0.857) | 0.998 (39; 0.889) | φ 0.73 (0.69 to 0.78; 0.64 to 0.82) | 0.72 |
| cross3 | urn | 0.997 (40; 0.969) | 0.999 (40; 0.957) | F 0.52 (0.48 to 0.60; 0.41 to 0.67) | 0.72 |
| cross6 | star | 1.000 (37; 0.833) | 1.000 (38; 0.609) | φ 0.65 (0.62 to 0.71; 0.57 to 0.76) | 0.82 |
| cross6 | urn | 1.000 (34; 0.833) | 1.000 (40; 0.979) | F 0.60 (0.55 to 0.63; 0.48 to 0.71) | 0.82 |
| cross11 | star | 1.000 (39; 0.948) | 0.726 (6; 0.646) | φ 0.71 (0.60 to 0.75; 0.55 to 0.79) | 0.81 |
| cross11 | urn | 1.000 (40; 0.953) | 1.000 (40; 0.973) | F 0.67 (0.65 to 0.71; 0.56 to 0.79) | 0.85 |
| cross20 | star | 0.987 (34; 0.754) | 0.573 (15; 0.398) | φ 0.69 (0.62 to 0.75; 0.59 to 0.78) | 0.90 |
| cross20 | urn | 1.000 (40; 0.980) | 1.000 (40; 0.956) | F 0.71 (0.69 to 0.74; 0.61 to 0.82) | 0.93 |
| mixed | star | 0.989 (40; 0.952) | 0.643 (3; 0.501) | φ 0.70 (0.66 to 0.73; 0.63 to 0.76) | 0.90 |
| mixed | urn | 0.992 (40; 0.950) | 1.000 (40; 0.965) | F 0.65 (0.62 to 0.67; 0.57 to 0.72) | 0.94 |
| clones | star | 1.000 (40; 0.955) | 1.000 (40; 0.955) | φ 0.55 (0.45 to 0.91; 0.10 to 0.94) | 0.17 |
| clones | urn | 1.000 (39; 0.889) | 1.000 (39; 0.889) | F 0.36 (0.29 to 0.83; 0.01 to 0.89) | 0.16 |

Sibling recall: the mean co-family probability over pairs of carriers of
different offspring of one cross, median over chains (chains below 0.9 in
brackets). Pairs between a cross's carriers and other clones' carriers sit
at a median co-family probability of 0 in every row.

| Offspring | Alone: star | Alone: urn | In mixed: star | In mixed: urn |
|---|---|---|---|---|
| 3 | 1.000 (14 of 160) | 1.000 (9 of 160) | 1.000 (2 of 40) | 1.000 (3 of 40) |
| 6 | 1.000 (7 of 80) | 1.000 (5 of 80) | 0.918 (20 of 40) | 1.000 (9 of 40) |
| 11 | 0.560 (36 of 40) | 1.000 (0 of 40) | 0.489 (40 of 40) | 1.000 (0 of 40) |
| 20 | 0.469 (40 of 40) | 1.000 (0 of 40) | 0.323 (40 of 40) | 1.000 (0 of 40) |

The star holds a cross of 11 or 20 offspring as two or three families. A
star family copies one founder allele per locus, and a large sibship holds
both parents' alleles. That is what the Bayes factors in "Evidence"
predicted, and what the urn's table removes: it never splits a cross of 11
or 20.

Allele-frequency error (mean absolute, medoid frequencies; median over 10
fits; dedup 5 fits) against two references. "Each clone once" is the hosts'
distinct strains, so a cross of 20 counts its 20 offspring. "Population" is
the frequencies the strains were drawn from.

| Scenario | Each clone once: star / urn / dedup | Population: star / urn / dedup |
|---|---|---|
| cross3 | 0.0086 / 0.0089 / 0.0111 | 0.0173 / 0.0174 / 0.0190 |
| cross6 | 0.0098 / 0.0102 / 0.0112 | 0.0163 / 0.0165 / 0.0197 |
| cross11 | 0.0104 / 0.0117 / 0.0110 | 0.0178 / 0.0176 / 0.0215 |
| cross20 | 0.0144 / 0.0209 / 0.0165 | 0.0207 / 0.0186 / 0.0325 |
| mixed | 0.0099 / 0.0137 / 0.0120 | 0.0151 / 0.0144 / 0.0258 |
| clones | 0.0094 / 0.0096 / 0.0140 | 0.0201 / 0.0202 / 0.0222 |

Against the population every fit of either law beats dedup (10 of 10 in
every row). Against each clone once, the urn is worse than dedup in every
fit at cross11 and cross20 and in 8 of 10 mixed fits. The urn discounts a
sibship towards its two parents' alleles, which moves it away from a
reference that counts every sibling and towards the population. ADR-0015's
check 6 criterion ("no worse than deduplicating by the true clones") was
written for crosses of 3, where the two references agree. With large
sibships it fails the urn for doing what the urn is for. Ticket 12's rerun
of check 6 has to choose its reference; the population is the one that
matches what the fit estimates.

**No crosses (criterion 2): pass under both laws.** No chain under either
law has a family of two or more clones in the posterior majority. One urn
chain (data seed 26, fit seed 11, chain 4) has clone ARI 0.889, with a log
posterior 50 to 95 below its fit's other chains: a chain stuck in a worse
state, like the low chains ADR-0015 recorded for check 6. Its other chains
are at 0.988 to 0.994. As in ADR-0015, a chain on no-cross data can sit
near the drift cap (data seed 24, fit seed 31, chain 4: φ 0.91, and F 0.83
under the urn, on the same data and fit seed).

**Drift between crosses of one data set (criterion 3, for ticket 08).** The
fit has one shared F, so the per-cross figure is a group drift F_G computed
after the fit. At each step, take the family holding most of the cross's
clones. Score its founders' Dirichlet-multinomial likelihood under
Dir((1 − F_G) / F_G · p) at that step's frequencies, with F_G / 0.9 ~
Beta(2, 2) on a grid of 0.01. Average the posteriors over steps. The same
calculation on the true offspring at the true frequencies is the data's own
figure. Mixed scenario, median over chains of the posterior mean and of the
90% interval:

| Cross | Urn fit | Star fit | True offspring |
|---|---|---|---|
| 3 | 0.51 (0.39 to 0.64) | 0.51 (0.39 to 0.64) | 0.52 (0.40 to 0.64) |
| 6 | 0.58 (0.48 to 0.68) | 0.56 (0.45 to 0.67) | 0.58 (0.48 to 0.68) |
| 11 | 0.63 (0.55 to 0.71) | 0.60 (0.51 to 0.70) | 0.65 (0.57 to 0.72) |
| 20 | 0.70 (0.62 to 0.78) | 0.62 (0.54 to 0.71) | 0.70 (0.62 to 0.78) |

Group drift rises with cross size, by the same amount on the true
offspring, so the rise is in the data and not in the sampler. A sibship's
table at a locus is two alleles at one half each, not a Dirichlet draw. A
Dirichlet table puts most of its weight on one or two alleles only at high
drift, so the more siblings show only their parents' two alleles, the higher
the drift that fits them. Pairs alone give about 0.5 at any size (siblings
match at 1/2 + Σp²/2). The difference does not clear the intervals: the 90%
intervals of the crosses of 3 and 20 are disjoint in 8 of 40 urn chains,
all 8 at data seed 27, by one or two grid steps (upper end 0.635 against
lower ends 0.645 to 0.655). On the true offspring they are disjoint at the
same data seed only (0.635 against 0.655). No other pair of crosses is
disjoint in any chain, and none in any star chain. The single-size
scenarios show the same rise in the shared F (0.52, 0.60, 0.67, 0.71 at 3, 6,
11, 20). With one shared F the mixed fit sits at 0.65, between them. The
star's figure at 20 is lower (0.62) because it holds the cross as two
families.

For ticket 08: the drifts differ by cross size consistently but not
beyond their intervals at these sizes and 30 loci. A drift per group would
track cross size, through the urn's misfit to a sibship, rather than
separate groups of different relatedness. Under ticket 08's gate
("opened only if drift differs between groups of one data set") this is not
yet a reason to open it.

**Verdict rule (from "Stages"): the urn is kept if it recovers crosses of 6
or more at least as well as the star and better at 11 and 20.** Read on
family ARI, the mean over a data set's 8 chains, paired by data set (urn
minus star). "At least as well" means a mean paired difference no lower
than −0.01, and no smaller share of chains at family ARI ≥ 0.9. "Better"
means a mean paired difference above +0.01, with the urn ahead in at least
4 of 5 data sets. Clone ARI and frequency error are reported beside the
rule, not in it.

| Scenario | Star | Urn | Urn − star | Urn ahead / behind | Chains ≥ 0.9, star / urn | At least as well | Better |
|---|---|---|---|---|---|---|---|
| cross3 | 0.985 | 0.992 | +0.007 | 4 / 1 | 39 / 40 | yes | no (not required) |
| cross6 | 0.981 | 0.996 | +0.015 | 3 / 0 | 38 / 40 | yes | no (not required) |
| cross11 | 0.754 | 0.999 | +0.245 | 5 / 0 | 6 / 40 | yes | yes |
| cross20 | 0.708 | 0.997 | +0.289 | 5 / 0 | 15 / 40 | yes | yes |

**The rule falls on the side of keeping the urn.** The decision is the
user's. Against it: clone ARI is slightly lower under the urn at cross6
(34 of 40 chains at ≥ 0.95, star 37; paired −0.009). Its frequency error
against each clone once is worse at 11 and 20 offspring, as explained
above. Fresh urn fits need three times the burn-in, which here means twice
the run time (cross20: 17.7 against 8.7 minutes on 4 cores; mixed: 33.0
against 16.2). The calibration lean in shared clones (tickets 04 and 05) is
not measured by this check; with clone ARI at or near 1 it does not show.

Scripts: `data-raw/shared_clone_checks/cross_recovery.R` (one law per run,
`FAMILY_LAW=star|urn`, `BURNIN_FACTOR`, `DEDUP=0`), `cross_recovery.sh`
(every scenario, both laws, 4 cores, 2.8 hours) and
`cross_recovery_summary.R` (these tables and the rule). Outputs are in
`/tmp/rg-06/runs/`, the summary in `/tmp/rg-06/summary.txt`.

### Ticket 09: clones carried once join groups (2026-10-18)

Under the urn, every clone with a carrier is in the family process once
families start (`Chain::clone_joins_families`: one carrier or more under the
urn, two or more under the star). Clone formation still holds families, so
clones carried once stay outside them until then. No option is added: the
rule goes with `family_founder_law = "urn"`, and the star is unchanged.

- **Slot move.** A new clone is drawn with its family: joining family g
  weighs log n_g plus the ratio of Ewens probabilities and the family's
  predictive (θ p_a + n_a) / (θ + n) summed against the carrier's row at
  each locus; a new family weighs δ(n + 1)'s term and the table. The sum
  over families is in closed form, O(clones × loci) per slot. A clone leaves
  its family when its last carrier leaves.
- **Clone split-merge.** Every piece, carried once or more, is placed over
  the families of its population and a new one.
- **Family Gibbs, group-label move, population moves.** Unchanged in code:
  they act on whatever the family process holds, so family groups now take
  in clones carried once.
- **Group share** (`group_share`): `summarize_shared_clones()` gains
  `groups` and `group_carriers`. Posterior groups are built as posterior
  clones are, from the co-family matrix and each family's carriers at each
  step, so a group can hold samples that share no clone. At each step a
  group's share is the mean over its family's carriers of the family's slots
  over the carrier's strain count; `group_share` is its mean over the steps
  at which the group is present. `steps$families` counts families of two or
  more clones of any carriers (the same as before under the star).
- `simulate_data(family_clones_carried_once = TRUE)`, urn only: a sample
  alone at its clone carries a clone of its own, which joins the families
  with the shared clones.

Checks (scripts in `data-raw/shared_clone_checks/`, built at `5a8df21` and
later commits that change only R scripts and tests):

1. **Pass.** `families_off_identity.R --families` against `related-groups`
   at `1f29c55`: the star bit-identical in all six configurations.
2. **Pass.** Probes, each red on a planted error. The urn slot probe now has
   64% of its mass on groups holding a clone carried once (32% on groups of
   clones carried once only). It goes red (p ≈ 0) on a predictive that
   ignores the family's founders, on a join weight without the Ewens ratio
   and on founders drawn from the table; the split-merge placing a piece
   carried once in no family puts 34% of draws outside the support. At ten
   times the test's draws every move is clean (COI 1: family Gibbs p 0.19,
   split-merge 0.26, all 0.64; a scenario with COI 2 samples, 5.3 million
   states, 200,000 draws: slots 0.59, family Gibbs 0.15, split-merge 0.84,
   all 0.34). The urn group-label probe has a scenario in which a fifth
   sample joins the group through a clone carried once. The population
   split-merge on against off now runs under the urn too.
3. **Pass.** Data-free check (`family_calibration.R --prior 200000`, 4
   chains of 200,000 steps after 3,000 of burn-in) on the new prior, clones carried once in
   families: every summary within 0.52% of the simulator. Families of two or
   more per draw are 0.88 (0.53 before), clones in them 2.52 (1.37).
4. **The known lean shows, slightly larger.** Geweke (`geweke.R`, 32 chains
   of 200,000 sweeps): F, ξ and η match (|z| ≤ 1.6), but the COI rate sits
   27% above the prior (z 5.2), shared clones 3.5% (z 4.0) and clones 3.2%
   (z 3.1). The COI rate mixes slowly (chain means 1.30 to 3.68; a chain is
   worth two or three independent draws of it). The build before this ticket
   leans the same way: ticket 04's build at the same 16 seeds and ticket 05's
   16 chains pooled give a COI rate of 2.02 (prior 1.84), clones +1% to +2%.
   This branch's chain means are higher (COI 2.34 against 2.02, Wilcoxon p
   0.03; clones p 0.07; shared clones p 0.12). Every clone move is exact
   given COI and latent genotypes (check 2), so the lean is in the parts the
   probes hold fixed, which this ticket does not change. This is ticket 05's
   shared-clone lean, deferred.
5. **Pass.** Fresh against continued (`fresh_vs_continued.R`,
   `FAMILY_LAW=urn`, 240 pairs, three times the length: 6,000 burn-in
   sweeps and 15,000 samples, 40 minutes on 4 cores): near-duplicate excess +0.016 ± 0.013, against ticket 04's
   +0.034 ± 0.018 at 1x and +0.018 ± 0.023 at 3x. Near duplicates are now
   counted over every clone of a family, clones carried once included
   (fresh 0.372, continued 0.356). Every other difference is within two
   se (shared clones +0.018 ± 0.011, clones +0.026 ± 0.019). No pair has a
   stuck fresh fit; ticket 04's 3x run had pairs at −3.0 and +4.8 shared
   clones. Ticket 07 is not opened.
6. **Recovery design: pass over all carrier pairs; pairs with a clone
   carried once low, from the check's selection.** (`co_family_calibration.R`,
   `FAMILY_LAW=urn`, 60 data sets, F from 0.08 to 0.82, ξ from 0.01 to
   0.98, two chains of 3,000 + 300 sweeps, 150 minutes). Over all pairs of
   carriers of different true clones, every bin is calibrated, the lowest
   too (0.0018 predicted, 0.0029 related, interval 0.0013 to 0.0052; the
   star missed it in ADR-0015). Pairs with a carrier of a clone carried once
   are called low: co-family 0.02 to 0.1 holds 34% relatives, 0.1 to 0.3
   holds 72%, and the related ones average 0.23 at F ≤ 0.3, 0.79 at 0.3 to
   0.5 and 0.98 above. No unrelated pair is called: above 0.9, all are
   relatives. This simulator is not the fit's slot process (every sample
   alone at its clone carries a clone carried once; the fit fills slots at
   ρ), and a relative carried once differs from a background strain only
   through its founders and η, so its posterior leans on the prior.
   Most of it is the selection: these pairs are chosen by the truth (true
   carriers, sharing no true clone), and a posterior is not calibrated
   given part of the state it is uncertain about. A sample whose strain the
   fit cannot tell from a background strain is, given that it truly carries
   a clone, more often related than the fit says. Check 7 avoids the
   selection.
7. **Pass on pairs; clones carried once in groups lean high.**
   `co_family_exact.R` (`FAMILY_LAW=urn`): data from the fit's own prior
   (`family_calibration.R`'s setting and simulator), 1,000 replicates,
   6,000 + 5,000 sweeps, every pair of samples binned (435,000 pairs),
   related meaning clones of one family or one clone:

   | co-family | pairs | mean co-family | share related (90% over data sets) |
   |---|---|---|---|
   | 0 to 0.02 | 168,934 | 0.0081 | 0.0117 (0.0101 to 0.0134) |
   | 0.02 to 0.1 | 161,417 | 0.053 | 0.056 (0.051 to 0.061) |
   | 0.1 to 0.3 | 62,619 | 0.168 | 0.165 (0.153 to 0.178) |
   | 0.3 to 0.5 | 14,006 | 0.390 | 0.382 (0.354 to 0.409) |
   | 0.5 to 0.7 | 7,799 | 0.596 | 0.595 (0.560 to 0.628) |
   | 0.7 to 0.9 | 7,948 | 0.811 | 0.792 (0.763 to 0.822) |
   | 0.9 to 1 | 12,277 | 0.974 | 0.971 (0.964 to 0.978) |

   Every bin but the lowest is calibrated, and the lowest misses as the
   star's did in ADR-0015. Posterior means against the truth, paired over
   replicates: relatives that share no clone 17.73 against 17.53 (+0.21 ±
   0.84); clones carried once in families of two or more 1.09 against 0.96
   (+0.135 ± 0.040). The fit does not miss relatives carried once on its
   own prior; it holds slightly more of them than the truth, the direction
   of ticket 05's shared-clone lean and of check 4. It is not burn-in:
   replicates 1 to 300 again at nine times the burn-in (18,000 sweeps, 35
   minutes) move it by +0.001 ± 0.010 (paired with the same replicates at
   3x), and every bin, the lowest included, is inside at that size.
8. **Pass.** Population checks (`population_checks.sh`, the urn, 1x burn-in
   as ticket 04 ran them, read by the same parser, which gives ticket 04's
   counts on its logs): one population at K = 8, 48 of 60 chains at one
   population in ≥ 89% of steps (ticket 04: 42, star 44); two populations
   from random labels, 17 of 18 chains with ARI ≥ 0.9 (ticket 04: 17). The
   group-label move left 0.10% of its K = 8 group visits in place for the
   512-class cap (ticket 04: 0.07%) and 0.37% of its two-population visits
   (0.11%). At three times the burn-in (1,500 and 900 sweeps): 54 of 60
   and 18 of 18 (lowest ARI 0.902); the cap left 0.18% and 0.05% in place.
9. **The cap binds more on Zambezi.** `zambezi_group_cap.R`: the urn at
   K = 8, 4 chains, 1,500 + 500 sweeps, seed 1, 5.3 minutes. The cap left
   0.51%, 0.28%, 1.31% and 1.30% of each chain's group visits in place.
   Every chain holds 24 to 28 families of two or more clones per step (the
   median), and the posterior groups of five or more carriers agree across
   chains: one of 23 carriers in every chain (group share 0.38 to 0.40),
   one of 16 (0.32), one of 12 to 15 (0.45 to 0.48), then groups of 5 to
   11; chain 3 also holds one of 19 (0.56). This is a short fit for the cap
   count, not ticket 11's run.

### Ticket 13: the COI and clone lean (2026-10-18)

No move is biased. Ticket 09's Geweke lean (check 4) comes from where its
chains start, and `co_family_exact.R`'s lean on clones carried once in
families comes from its replicates' truth. No sampler code changed, and the
default model's chains are unchanged: the sweep now sends each move through
one hook so the probe can leave moves out, which is bit-identical with
nothing left out.

- **The COI move and the latent-genotype move are exact with clone
  sharing.** `coi_slot_probe` (`src/chain_probe.cpp`) enumerates COI with
  the latent genotypes and the clone state: 2 samples, one locus, COI from
  1 to 3, two slots, with the COI prior, the slot prior, the founder-aware
  transmission terms and the observation terms. Exact draws go through the
  COI move, the latent move, or those with the clone moves. On a locus of 3
  alleles at 200,000 draws, the COI rate at the chain's start (148,153
  states under the urn): under the urn, the COI move p 0.20, latent 0.81, both 0.88, with the slot
  and founder moves 0.82, all moves 0.41; under the star 0.037, 0.22, 0.72,
  0.81, 0.98; without families similar. Three samples at COI up to 2 under
  the urn, rate 2.5 (21 million states): COI move 0.49, latent 0.24. The
  test (`test-clone-slot-conditional.R`, a locus of 2 alleles, rate 2) goes
  red on the COI move leaving the slot term at the old COI (p below 1e-16)
  and on the latent move dropping its proposal ratio (p below 1e-250).
- **The Geweke lean is the chains' start.** `geweke.R` starts every chain
  from the initialiser on one data set (its truth has a COI rate of 2.10
  under the urn, 2.02 under the star) and burns in; the initialiser sets
  COI above each sample's observed allele count. In these chains the data
  are drawn from the chain's own latent genotypes, so nothing pulls COI
  back, and the COI rate's autocorrelation stays above 0.05 for 50,000
  sweeps. Ticket 09's 32 urn chains start at a COI rate of 3.09 and fall
  over the run (by eighths: 2.93, 2.64, 2.30, 2.25, 2.07, 2.05, 2.20,
  2.25; prior 1.84). `START=exact` starts each chain at its own simulator
  draw and the data drawn from it, without burn-in or adaptation. Chains
  of 50,000 sweeps, 18 to 23 minutes per 64 on 4 cores; under the urn two
  batches of 64 (`SEED_OFF` 100 and 200) pooled, under the star one:

  | summary | urn, 128 chains: prior, chains, z | star, 64 chains: prior, chains, z |
  |---|---|---|
  | COI rate | 1.829, 1.860 ± 0.064, +0.49 | 1.833, 1.837 ± 0.096, +0.04 |
  | mean COI | 2.204, 2.234 ± 0.056, +0.54 | 2.208, 2.217 ± 0.086, +0.10 |
  | clones | 5.094, 5.040 ± 0.021, −1.81 | 5.110, 5.099 ± 0.029, −0.33 |
  | shared clones | 2.916, 2.894 ± 0.017, −1.03 | 2.948, 2.946 ± 0.024, −0.09 |
  | carried once in families of 2+ | 1.084, 1.070 ± 0.003, −1.30 | 0 (star) |

  Under the star every summary is within |z| 1.75. Under the urn the
  founder mismatch rate η is at z +2.16 (1.5% high; +2.66 in the first
  batch, +0.85 in the second), the rest within 1.81. The COI rate's
  chain-mean standard error in one batch of 64 (0.09) is that of ticket
  09's 32 chains of 200,000 sweeps (0.10), whose lean was 0.50. Planted
  errors: the latent move dropping its proposal ratio is red at once (COI
  rate z −27, η z −149, 32 chains of 20,000 sweeps); a stale slot term in
  both COI moves is not (every |z| below 2.2), since the slot move
  recomputes the term every sweep and the shift is below what the COI
  rate's standard error resolves. The exact probe covers it.
- **The co-family lean is the replicates' truth.** The data hardly
  inform the count of clones carried once in families of two or more: over
  ticket 09's 1,000 replicates the posterior mean's slope on the truth is
  0.02, and the posterior mean is 1.091, the prior's 1.084 (z +0.5). The
  replicates' truth is 0.956, 3.1 standard errors below the prior mean: the
  same draw at the next 3,000 seeds gives 1.086 ± 0.026 and the 6,000 after
  1.059 ± 0.018. With the posterior at the prior, the paired difference
  measures the truth's draw. On fresh replicates (1,001 to 2,000,
  `FAMILY_LAW=urn`, 3x burn-in, 58 minutes on 4 cores) the count is 1.092
  against a truth of 1.103 (−0.011 ± 0.045), and relatives that share no
  clone 18.52 against 17.46 (+1.07 ± 0.74). Over both runs (2,000
  replicates) the posterior is 1.092 against the prior's 1.084; the paired
  difference is +0.062 ± 0.030, all of it from the first run's truth. In
  the pooled bins, the lowest misses as before (0.0082 predicted, 0.0117
  related, 0.0103 to 0.0134), and 0.1 to 0.3 is just above its interval
  (0.168 predicted, 0.158 related, 0.150 to 0.166); every other bin is
  inside. The fresh run alone puts 0.02 to 0.1 and 0.1 to 0.3 outside too
  (0.053 against 0.048, upper 0.052; 0.168 against 0.151, upper 0.162),
  where ticket 09's run had them inside: the mid-low bins overcall slightly
  under the urn, a calibration question for a later ticket.
- `seat_chinese_restaurant()` seats every customer at one table at
  concentration 0, so `simulate_data()` takes a family joining rate of 1;
  draws at other rates are unchanged.

Not changed, for review: `update_p` ends a locus's repetitions after a
proposal below 1e-12 (`sub_threshold_flag`), a stopping rule that depends on
the state. Not measured; at that threshold it should be negligible.

### Ticket 11: Zambezi with related groups (2026-10-19)

**At K = 1, go. At K = 8, no-go as built.** At K = 1 every chain holds
the plain fit's 22- and 11-sample groups as related groups, agrees on
samples 253, 355 and 444, and agrees on the main population's
frequencies three times more closely than the current model's chains.
At K = 8 the chains still disagree on where these groups go, with or
without the population drift cap. The cap at 0.15 moves more chains to a
group in the main population, but over eight chains the 22-sample group
still ends in three different states. The recommendation, for the user
to decide, is under "Reading".

**Runs.** `data-raw/shared_clone_checks/zambezi_groups_fit.R` makes each
urn fit as `zambezi.R` makes the check-5 fit: Zambezi (457 samples),
clone sharing with families, `family_founder_law = "urn"` (clones carried
once in groups, one shared F), 4 chains, 5,000 + 5,000 sweeps thinned by
5, 4 cores. Seed 2026 is `zambezi.R`'s; the K = 8 fits were rerun at seed
3026 for four more fresh chains (chain seeds are `seed + i − 1`, so seed
2027 would have repeated three of them). `zambezi_groups.R` reads them
beside the current model's fits and prints every table below except the
log posterior split (`/tmp/rg-11/off.txt`, `cap_k1.txt`,
`cap_seed3026.txt`, `off_seed3026.txt`).

| Fit | Model | Minutes (4 cores) |
|---|---|---|
| Current, K = 8 (`/tmp/rg-02/zambezi_clone_k8.rds`, ticket 02) | star families, `zambezi.R`'s call, 5,000 + 5,000, seed 2026 | 32.3 |
| Plain, K = 8 (`/tmp/rg-02/zambezi_plain_k8.rds`) | no clone sharing, 2,000 + 500, seed 1 | about 3 |
| Urn, K = 8, uncapped (`max_population_drift = 0.99`), seeds 2026 and 3026 | related groups | 29.3, 27.8 |
| Urn, K = 8, `max_population_drift = 0.15`, seeds 2026 and 3026 | related groups | 30.4, 29.6 |
| Urn, K = 1, seed 2026 | related groups | 27.0 |
| Early read (`/tmp/rg-09/zambezi-urn.rds`, ticket 09) | related groups, K = 8, 1,500 + 500, seed 2026 | 5.3 |

Other jobs shared the machine (load average 5 to 120), so the times
compare only roughly: at equal sweeps the urn costs no more than the
star here. Ticket 04's three times the burn-in was not used; see
"Convergence".

**The plain groups.** Reference: chain 1 of the plain fit, populations of
284, 45, 38, 26, 24, 22, 11 and 7 samples. Each plain group's state by
chain: *population*, its samples share a population other than the main
one and no group (with the population's posterior mean drift); *group*, a
related group of the main population (carriers and `group_share`);
*group in a population*, a group inside a population other than the main
one (that population's drift, size where it holds more than the group).

22-sample group:

| Fit | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---|---|---|---|
| Current | population | population | group (star family) | population |
| Uncapped, 2026 | population (F 0.24) | population (0.23) | group of 18 (share 0.50) | population (0.22) |
| Uncapped, 3026 | group of 20 in a population of 39 (0.11) | population of 17 (0.24), 5 elsewhere | group of 20 in a population of 45 (0.09) | population (0.25) |
| Cap 0.15, 2026 | population (0.15) | population (0.15) | group of 23 (0.58) | population (0.15) |
| Cap 0.15, 3026 | group of 22 in a population of 39 (0.10) | group of 23 (0.58) | group of 22 in a population of 46 (0.08) | group of 24 (0.61) |
| K = 1 | group of 24 (0.58) | group of 24 (0.55) | group of 24 (0.57) | group of 24 (0.59) |

11-sample group:

| Fit | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---|---|---|---|
| Current | population | group (star family) | population | group in a population |
| Uncapped, 2026 | population (0.26) | population (0.25) | population (0.23) | group in a population (0.13) |
| Uncapped, 3026 | group in a population (0.09) | group of 12 (0.30) | group in the population of 45 (0.09) | population (0.26) |
| Cap 0.15, 2026 | group of 12 (0.31) | group of 12 (0.33) | population (0.15) | group in a population (0.12) |
| Cap 0.15, 3026 | group of 12 (0.33) | group of 12 (0.32) | group in the population of 46 (0.08) | population (0.14) |
| K = 1 | group of 12 (0.33) | group of 12 (0.35) | group of 12 (0.35) | group of 12 (0.34) |

Over the eight K = 8 chains of each setting:

| | Group | Group in a population | Population |
|---|---|---|---|
| 22-sample group, uncapped | 1 | 2 | 5 |
| 22-sample group, cap 0.15 | 3 | 2 | 3 |
| 11-sample group, uncapped | 1 | 3 | 4 |
| 11-sample group, cap 0.15 | 4 | 2 | 2 |

The populations of 39 to 46 at drift 0.08 to 0.11 that hold a group
inside them join the 22-sample group with parts of the plain 26- and
45-sample populations (seed 3026, chain 1) or with the 11- and 7-sample
groups and 8 main-population samples (chain 3): broad low-drift
structure, with each kin group a group inside it. Chain seeds pair the
two settings: the two chains of seed 3026 in that state are in it
uncapped and capped, and its other two move from population to group
under the cap; seed 2026's chains are in the same state for the
22-sample group under both. In every fit and chain the 11 samples are
related among themselves in every step and the 22 at 0.63 to 1.00 (the
lower figures where samples 253, 355 or 444 are out); only the layer
differs. At K = 1 the 22-sample group's 24 carriers are its 22 samples
and one sample each of the plain 45- and 26-sample populations, and the
11-sample group's 12 are its 11 and one main-population sample.

**The early read's groups are not these.** Ticket 09's short fit (and
every later fit) has a 23-carrier group in every chain (share 0.37 to
0.41) and a 16-carrier group (0.32). By membership overlap the 23 are 23
of the plain 24-sample group, the clone carriers the current model
already absorbs (ADR-0015: one family carried by 23 of them), and the 16
are 14 of the plain 26-sample group and 2 of the main population. The
22- and 11-sample groups were in the early read where the seed-2026 rows
put them, and the full runs at that seed end chain by chain where it
did.

**Samples 253, 355 and 444.** Mean `post_related` to the rest of the
plain 22-sample group, chains 1 to 4:

| Sample | Current | Uncapped, 2026 | Uncapped, 3026 | Cap 0.15, 2026 | Cap 0.15, 3026 | K = 1 |
|---|---|---|---|---|---|---|
| 253 | 1.00, 0.91, 1.00, 0.00 | 1.00, 1.00, 0.40, 0.00 | 1.00, 0.19, 1.00, 0.00 | 1.00, 0.00, 1.00, 0.00 | 1.00 in each | 1.00 in each |
| 355 | 1.00, 0.05, 1.00, 0.95 | 1.00, 1.00, 0.40, 0.95 | 1.00, 0.76, 1.00, 0.95 | 1.00, 0.95, 1.00, 0.95 | 1.00 in each | 1.00 in each |
| 444 | 1.00, 0.05, 1.00, 0.95 | 1.00, 1.00, 0.87, 0.95 | 1.00, 0.19, 1.00, 0.95 | 1.00, 0.95, 1.00, 0.95 | 1.00 in each | 1.00 in each |

Where every chain holds the 22-sample group as a group (K = 1, and the
capped seed-3026 fit), every chain holds all three in it. Where a chain
holds it as a population, sample 253 (and in some chains 355 and 444) is
in or out by chain, as under the current model.

**ADR-0015 check 5** (`zambezi_populations.R`'s rule: every plain
population made of carriers absorbed in every chain): **pass** at K = 1
(no population to keep them), at the 0.15 cap (both seeds) and uncapped
at seed 3026; **fail** uncapped at seed 2026, where chain 3 keeps the
plain 24-sample carrier group as a population of 23 at F 0.12 with its
21-carrier group inside it. The 22- and 11-sample groups count as made
of carriers only in chains that hold them as groups, where their samples
carry clones of two or more carriers, so check 5 never fails on them.

**The route-invariant summary against the current model's**
(`post_related` averaged over a fit's chains, related at ≥ 0.5; 104,196
pairs):

| Urn fit | Related under both | Urn only | Current only | Pairs whose chains spread > 0.1: urn / current |
|---|---|---|---|---|
| Uncapped, 2026 | 1,043 | 20 | 41 | 1,136 / 383 |
| Uncapped, 3026 | 1,040 | 26 | 44 | 2,070 / 383 |
| Cap 0.15, 2026 | 1,043 | 37 | 41 | 440 / 383 |
| Cap 0.15, 3026 | 1,046 | 64 | 38 | 1,806 / 383 |
| K = 1 | 1,082 | 130 | 2 | 121 / 383 |

The models call the same core of related pairs. The urn at K = 1 adds
130 (median `post_related` 0.84 against the current model's 0.15), almost
all of them groups taking in one or two samples of a neighbouring plain
population, and its chains disagree on a third as many pairs as the
current model's. At K = 8 the urn's chains disagree on more pairs than
the current model's, most of them from the broad populations: a
population of 39 to 46 makes 740 to 1,035 pairs related in the chains
that hold it and not in the others.

**Main population allele frequencies** (per step the occupied population
with the most samples; mean absolute difference over every locus and
allele, mean over pairs of chains):

| Pair | Uncapped, 2026 | Uncapped, 3026 | Cap 0.15, 2026 | Cap 0.15, 3026 | K = 1 |
|---|---|---|---|---|---|
| Urn chains with each other | 0.0023 | 0.0024 | 0.0020 | 0.0022 | 0.0007 |
| Urn against current | 0.0022 | 0.0022 | 0.0021 | 0.0022 | 0.0026 |
| Urn against plain | 0.0076 | 0.0078 | 0.0080 | 0.0078 | 0.0081 |

The current model's chains differ by 0.0021 among themselves and by
0.0078 from the plain fit. At K = 8 the urn's main population is the
current model's to within the chains' own disagreement, capped or not. At
K = 1 the chains agree three times more closely; the shift against the
current model is about the current model's chain-to-chain spread.

**Uncapped against 0.15.** The cap moves the 22-sample group from a
population to a group of the main population in two of eight chains
(both at seed 3026), and the 11-sample group into one in three (two from
a population, one from a group inside a population); no chain moves the
other way. Chains holding a kin group inside a broad low-drift population
are unchanged by it, since such a population is already below 0.15.
What it costs the other populations: the small populations sit at the
cap (0.11 to 0.15, from 0.09 to 0.26 uncapped), the main population grows
(seed 2026: 410 to 416 samples uncapped, 410 to 438 capped), check 5
passes at both seeds, and the main population's frequencies do not move.
The plain 45 and 38 stay absorbed. Ticket 10 found on simulated data
that 0.15 starts to merge real populations (one chain in 18); Zambezi
has no populations the data separate at that drift to show it.

**Convergence.** At K = 1 the chains agree on everything: log posterior
within 45 of one another, F 0.60 to 0.62, the same groups of five or more
carriers with group shares within 0.04. 5,000 burn-in sweeps were
enough. At K = 8 every chain's likelihood is flat from about sweep 3,000,
and each plain group's state is the same in both halves of sampling in
every chain of every fit. The early read, with a burn-in of 1,500
sweeps, reached the state of each seed-2026 chain. So the disagreement is
not a short burn-in: each chain settles early into one state per group
and stays. Ticket 04's three-times burn-in is for clone counts, which
settle here (shared clones and families agree between halves); it would
not move a chain between states, and was not run.

*The log posterior gap.* Chains of one fit differ in recorded log
posterior by up to 2,600 (uncapped, seed 2026: −7,350, −7,570, −9,000,
−9,960 for chains 2, 1, 4, 3). `prior_decomposition.R`, which now takes
the urn, splits it (all 1,000 recorded steps;
`/tmp/rg-11/prior_decomposition.txt`). The per-sample terms are within 9
of one another across chains, and almost all of the gap is the allele
tables' Dirichlet density: occupied populations' (6,210 to 8,540) and
empty ones' redrawn from the prior every sweep (4,630 to 7,180). Within
one chain the recorded prior has a standard deviation of 1,600 to 2,400,
as large as the gap. As ADR-0015 found, that density rewards pinned
tables and does not compare posterior mass. The terms that are
probabilities (likelihood, founders, clone and family partitions,
weights) separate the chains by up to 370:

| Fit, chain | 22 / 11 held as | Likelihood | Founders + partitions + weights | Sum | Clones |
|---|---|---|---|---|---|
| Uncapped 2026, 2 | population / population (and populations of 6 and 5) | −16,743 | −6,652 | −23,395 | 142 |
| Uncapped 2026, 1 | population / population | −16,864 | −6,675 | −23,539 | 142 |
| Uncapped 2026, 4 | population / group in a population (and a population of 17 at F 0.13) | −16,837 | −6,819 | −23,656 | 148 |
| Uncapped 2026, 3 | group / population (and the plain 24 as a population at F 0.12) | −16,747 | −7,021 | −23,768 | 147 |
| Cap 2026, 4 | population / group in a population | −16,811 | −6,853 | −23,664 | 151 |
| Cap 2026, 1 | population / group | −16,875 | −6,807 | −23,682 | 145 |
| Cap 2026, 2 | population / group | −16,907 | −6,891 | −23,798 | 143 |
| Cap 2026, 3 | group / population | −16,805 | −7,026 | −23,831 | 151 |
| Cap 3026, 3 | both groups in a population of 46 | −16,945 | −6,767 | −23,712 | 145 |
| Cap 3026, 1 | group in a population of 39 / group | −16,929 | −6,804 | −23,733 | 143 |
| Cap 3026, 2 | group / group | −16,732 | −7,109 | −23,841 | 154 |
| Cap 3026, 4 | group / population | −16,710 | −7,153 | −23,863 | 156 |

Among the capped chains, those holding the 22-sample group as a group of
the main population have the best likelihood (−16,710, −16,732, and
−16,805 against −16,811 to −16,945), and they hold 5 to 13 more clones,
whose founders and partition terms cost more than the likelihood gains.
These sums are densities over states with different numbers of clones,
not posterior masses, so they do not say which state the posterior
prefers. That a fit's chains sit 150 to 370 apart on them, top to bottom, and
never cross says the sampler does not mix between the states.

*More chains.* The second seed is the more-chains test: eight fresh
chains per setting in place of four. It did not bring agreement. It
showed a third state (a kin group inside a broad low-drift population)
that seed 2026 did not reach, and it changed the read of the cap: from
seed 2026 alone the cap changed nothing for the 22-sample group, and over
eight chains it moves two of five from population to group. More chains
estimate how often a start falls into each state; they do not turn that
into the posterior's weights, since no chain moves between states.

**The group-label cap** (`clone_group_capped`, group visits left in place
because a locus has more than 512 joint founder classes), by chain:
uncapped seed 2026 0.52%, 0.36%, 1.43%, 1.43%; seed 3026 0.20%, 0.79%,
0.23%, 1.85%; capped seed 2026 0.29%, 1.25%, 1.60%, 1.53%; seed 3026
0.98%, 1.36%, 0.16%, 1.71%; early read 0.51%, 0.28%, 1.31%, 1.30%. At
K = 1 the move does not run (no other population to move a group to). The
four chains holding the 22-sample group as a group of the main
population are at 1.36% to 1.71%; the others range from 0.16% to 1.85%.
There is no sign it decides which state a chain takes: that is settled within the early
read's 2,000 sweeps, and the cap leaves at most 1.9% of visits in place.

**Founder mismatch rate.** η by chain: urn 0.013 to 0.018 (K = 8) and
0.018 (K = 1), against the star's 0.022 to 0.025 on the same data (prior
mean 0.02). Ticket 13's urn lean (+1.5% at z +2.2) does not show here.

**Reading (recommendation; the decision is the user's).** The gate asked
whether the 22- and 11-sample groups come out as related groups in every
chain. At K = 1 they do, and every other item improves on the current
model: samples 253, 355 and 444 settle, chains disagree on a third as
many pairs and on the main population's frequencies a third as much, and
check 5 passes. At K = 8 they do not, capped at 0.15 or not. Related
groups give these samples another home beside the two the current model
had, and the cap pushes some chains towards it, but populations stay
available (at the cap, or broad and below it with the kin group inside),
and with no move between a population of related samples and a group, a
chain keeps whichever it found first. Ticket 10 found the same of the
cap alone: "the cap can only decide where such a group goes once groups
offer it another home". Offering the home is not enough when no move
takes the samples to it.

Recommended: **go for related groups as the clone-family model** (the urn
with clones carried once, on to ticket 12). At K = 1 it does what this
ADR set out to do, and at K = 8 it is no worse than the star on any item
here but chain spread on pairs. **No-go on the claim that related groups
resolve ADR-0015's open item at K > 1** as built, with or without the
low-drift cap (keep `max_population_drift` an option at its default). For
K > 1 the options are: (a) fit structure like Zambezi's at K = 1 and read
kin groups as groups, keeping K > 1 for broad structure the data separate
at low drift; (b) a move that turns a population of related samples into
a group of the main population and back, the parked exchange move's job,
which under related groups has a target state; (c) parallel tempering
across the states. None was tried here. (b) is the one that would let
the posterior, not the start, choose.

Scripts: `data-raw/shared_clone_checks/zambezi_groups_fit.R` (the fits;
chains and seed optional), `zambezi_groups.R` (the tables but the log
posterior split), `prior_decomposition.R` (now under the urn too). Fits
and outputs in `/tmp/rg-11/`.

### Ticket 14: targeted parallel tempering (2026-10-19)

**Built.** `targeted_tempering = TRUE` (or `tempered_samples`, sample IDs)
turns the chain temperature into a per-sample weight: a chain at β
targets p(x) L_S(x)^β L_rest(x), and adjacent rungs swap on ℓ_S alone.
The likelihood is a sum of (sample, locus) terms, so the genotyping total
keeps its parts over S and the rest (`Chain::LikelihoodTotal`), and every
whole-likelihood MH step reads their changes (`tempered_llik_change`).
S is given, or chosen from the chain at temperature 1 at
`tempering_freeze_fraction` (0.4) of burn-in and frozen: samples outside
the main population and the carriers of related groups (families; clones
while families are held) of at least `tempering_min_group` (10) carriers.
Until then every rung samples the posterior; the swap barriers restart at
the freeze. The fit records `tempered_samples` and `tempering_frozen_at`
(`design/fit-object.md`).

*Where the temperature entered, and how each place reads it.* Every use
of `temp` in `src/` was replaced (the list with lines is in the ticket's
notes, `/tmp/related-groups-notes/14-targeted-tempering.md`):

- One sample's term, at that sample's weight: the latent-genotype move,
  the effective-COI move (its sum over m and the atom), the (J, B) grid,
  the label MH ratio and Gibbs conditional, the clone slot move and the
  founders of its new clone (`clone_with_temp_`, set where `clone_with_`
  is filled), the founders' Gibbs step (per holder), the clone
  split-merge's carrier rows, and the urn group-label move's carrier
  terms.
- Sums over samples, each sample's part at its weight
  (`summand_temp(i)` inside, `sum_temp()` outside, which is `temp`
  outside and 1 inside without targeting, so that the arithmetic is
  today's): the group-label conditionals' carrier terms per joint founder
  class (`group_locus_log_weights`, `score_family_group`), the population
  split-merge's allocation of a unit's samples, and psi's likelihood over
  every sample (cold and tempered parts).
- The total: every MH step that scored `(new_llik - llik) * temp` or
  `new_llik * temp`, including the spatial moves, the error rates, κ, the
  mean COI, the tables, split-merge, η and the clone split-merge; φ and F
  move only the prior.
- The star's φ move (`update_family_copying`, which ticket 12 removes)
  reads the accepted tempered likelihood, unchanged by it.
- At β = 0 a −∞ term gives 0 × −∞ = NaN, rejected, as before.

**Off, bit-identical.** `data-raw/profiling/bit_identity.R` against
`related-groups` (now with an urn configuration): every configuration
identical, with `pt_chains = 3`, so the tempered rungs of global
tempering are unchanged too.

**Exact probes on a tempered chain** (`test-targeted-tempering.R`; β =
0.3, S a strict subset), against the joint rescored from scratch with
each sample at its weight: the clone moves one by one under the urn and
the star's split-merge (`clone_slot_probe`), the group-label move under
the star and the urn (`group_label_probe`), the COI and latent moves
(`coi_slot_probe`), the label moves (`label_kernel_probe`), and new
probes: `tempered_target_probe` (m given e and e's marginal; (J, B); psi's
target; errors below 1e-6), `swap_probe` (two rungs at 1 and 0.3, each
started from exact draws of its clone posterior and swapped once: each
rung's states stay exact draws, accepted in 38% of rounds), and
`tempered_choice_probe` (the rule for S). Planted errors, one move reading
the chain temperature where it should read the sample's: the slot move,
the founders, the latent move, both group-label moves and the swap on the
full likelihood each go to p = 0; the effective-COI conditional is off by
0.11 and its marginal by 2.5 nats, (J, B) by 0.21, psi by 0.93 nats, the
Gibbs label conditional by 0.08. The clone split-merge's carrier rows and
the population split-merge's allocation stay clean when planted, as they
should: they are proposals, corrected by the MH ratio.

**How many rungs S needs.** The heat goes into each tempered sample's own
variables, not the labels. On `kin_group.R`'s data (below), with S the
11 planted samples, ℓ_S's mean is −248, −330, −346 and −370 at β = 1,
0.95, 0.9 and 0.8 (`energy.R`): a swap between 1 and 0.95 costs about 4
nats. Its latent genotypes, COI and observation terms over 26 loci loosen
at once, so the rungs needed grow with |S| × loci, as ADR-0014 found for
global tempering, with S in place of every sample. On Zambezi, S by the
rule at the end of ticket 11's K = 8 fits (`data_llik` per sample) is 134
to 150 samples at a minimum group of 5 (8 to 13 groups of five or more
carriers per chain), 94 to 124 at 10 and 64 to 86 at 20, with sd(ℓ_S) at
β = 1 of 47 to 76, 42 to 69 and 32 to 53 nats against 182 to 192 for the
whole likelihood. The default minimum is 10.

**Simulation** (`data-raw/targeted_tempering/kin_group.R`: 200 samples,
26 loci of 8 alleles, COI rate 1.5, K = 8, urn, 4 chains, 2,000 + 1,000
sweeps thinned by 5, 4 cores). A cross of 11, 20 or 30 offspring (each
clone carried twice) was a related group in every untempered chain, and a
small population of 22 samples at drift 0.15, 0.25 or 0.5, with or
without clones shared inside it, a population in every chain. Eleven
samples at drift 0.35 sharing clones (fraction 0.6) split: the planted
group, by chain, share of recorded steps and switches between states over
the 200 records:

| Run | Chain 1 | Chain 2 | Chain 3 | Chain 4 | Swap acceptance per pair | Minutes |
|---|---|---|---|---|---|---|
| Untempered, seed 7100 | population (0 switches) | group (0) | population (0) | population (0) | | 3.3 |
| Targeted, 8 rungs 1 to 0.3, seed 9100 | group 0.88, population 0.11 (3) | population (0) | population (0) | population (0) | 0 to 0.005 | 21.9 |
| Targeted, 8 rungs 1 to 0.9, seed 9200 | group 0.28, population 0.72 (75) | population (0) | group 0.65, population 0.34 (93) | group 0.60, population 0.41 (81) | 0.30 to 0.44 | 21.2 |

(`kin_group_state.R`: "group" when one family holds clones of at least
half the planted samples in the main population, "population" when half
of them share another; `kin_group_resummarise.R` recomputes it from the
saved fits.) S was 23 to 26 samples (10 or 11 of the planted ones). A
ladder to 0.3 does not swap at all. A ladder to 0.9, at steps of 0.01 to
0.03, swaps at 0.3 to 0.44 on every pair, and the cold chain then moves
between population and group 75 to 93 times over 200 records in three
chains of four, where no untempered chain moves; one chain stays a
population throughout. The three that move agree roughly (group 0.28 to
0.65); with the fourth, 2,000 + 1,000 sweeps at this ladder do not yet
give the posterior's weights.

**Zambezi** (K = 8, urn, `zambezi_groups_fit.R` with `PT_RUNGS`, 3,000 +
2,000 sweeps thinned by 5, 4 chains, 4 cores; fresh chain seeds, seed +
(i − 1) × 8; states per recorded step by `zambezi_switches.R`, which
reproduces ticket 11's per-chain states on its fits with 0 to 22
switches per chain).

*S given: the plain 22- and 11-sample groups (33 samples,
`zambezi_kin_ids.R`), 8 rungs 1 to 0.9, cap 0.15, seed 5026.* 248
minutes, of which about 100 paused (the machine at load 40 to 180;
ticket 11's untempered fits took 30 for twice the sweeps). Adapted
ladders 1, 0.98 to 0.99, 0.96 to 0.98, 0.94 to 0.95, ... 0.9; swap
acceptance 0.19 to 0.46 on every pair. By chain (share of recorded
steps; switches between states over 400 records):

| Group | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---|---|---|---|
| 22 | group 0.96 (32) | group 0.40, population 0.60 (131) | population 0.66, group in a population 0.34 (168) | population 0.99 (6) |
| 11 | population 0.76, group in a population 0.24 (124) | population 0.74, group in a population 0.20, group 0.06 (147) | group in a population 0.66, population 0.34 (170) | population 0.81, group in a population 0.18 (107) |

Ticket 11's untempered chains at the same cap (seeds 2026 and 3026) are
each in one state for each group (0 to 22 switches). Here every chain
moves for the 11-sample group, between population and group inside a
population, and all four agree it is not a group of the main population
(where untempered it was in four chains of eight). For the 22-sample
group, chain 2 crosses between group and population 131 times, but the
chains still disagree: chain 1 holds it as a group 96% of the time and
chain 4 as a population 99%.

*S chosen by the rule (`tempering_min_group` 10), 8 rungs 1 to 0.95, cap
0.15, seed 6026.* 146 minutes (load 10 to 40). S was frozen at sweep
1,200 with 97 to 117 samples, 32 or 33 of the 33 plain-group samples
among them in every chain. Swap acceptance 0.23 to 0.41 on every pair.

| Group | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---|---|---|---|
| 22 | group 0.96 (34) | group 0.45, population 0.56 (163) | group 0.31, group in a population 0.51, population 0.14 (189) | group 0.33, population 0.67 (137) |
| 11 | population 0.76, group in a population 0.22, group 0.02 (139) | population 0.96, group 0.04 (34) | group in a population 0.54, population 0.46 (162) | population 0.60, other 0.33, group in a population 0.05 (45) |

Three chains of four move the 22-sample group between a group of the
main population and a population 137 to 189 times in 400 records, with a
group share of 0.31 to 0.45; the fourth holds it as a group 96% of the
time and moves 34 times. Every chain holds the 11-sample group as a
population or as a group inside one, a group of the main population at
most 4% of the time.

*Uncapped (S given, ladder 1 to 0.9, seed 7026)*: under "Ticket 15".

**Cost.** 8 rungs cost 8 sweeps of the chain per sweep: 146 to 148
running minutes for 5,000 sweeps against ticket 11's 28 to 30 for 10,000
untempered, so about 10 times per sweep at the load these ran under.

**Reading (recommendation; the decision is the user's).** Targeted
tempering moves the kin groups where nothing else did: on the planted
group and on Zambezi the cold chain crosses between a population and a
group of the main population tens to hundreds of times, where ticket
11's chains never did. But only with mild heat. A tempered sample's own
latent genotypes, COI and observation terms take up the heat, so ℓ_S
falls fast as β drops below 1 and the ladder needs steps of 0.01 to 0.02
per rung; 8 rungs reach 0.9 to 0.95, and a ladder to 0.3 does not swap
at all. At that heat the chains mix but do not yet agree in 2,000
sampled sweeps: on Zambezi with the rule's S, three chains give the
22-sample group a group share of 0.31 to 0.45 and the fourth 0.96. The
gate (chains agree on where the two groups go) passes for the 11-sample
group (a population, or a group inside one, in all eight tempered
chains) and not yet for the 22-sample one.

Recommended: keep targeted tempering as an option (off by default), with
8 rungs from 1 to 0.95 and the rule's S, and run it longer before reading
the 22-sample group's weights; ADR-0015's open item is not resolved at
K > 1 yet, but it is no longer a mixing barrier the sampler cannot cross.
To cut the rungs, a follow-up could heat only the tempered samples'
transmission terms (the part that ties a sample to its population or
group) and leave their observation terms at 1, so that their latent
genotypes stay pinned to the data; that changes the tempered target, and
the probes here would carry over. Not built or measured.

Scripts: `data-raw/targeted_tempering/` (`kin_group.R`,
`kin_group_state.R`, `kin_group_resummarise.R`, `energy.R`,
`zambezi_kin_ids.R`, `zambezi_switches.R`, `ladder_summary.R`), and
`zambezi_groups_fit.R` with `PT_RUNGS`, `PT_MIN_TEMP`, `TEMPERED_IDS`.
Fits and outputs in `/tmp/rg-14/`.

### Ticket 12: readiness checks; related groups become the model (2026-10-19)

`clone_families = TRUE` now fits related groups: the urn, with every clone
that has a carrier in the group process. The star goes, with
`family_founder_law`, `family_copy_*`, `family_copying_rate` and
`check_fit()`'s `family_copying_min`; no check needed it. Renamed for the
glossary: the options `family_drift_*` to `group_drift_*`, the fit field
`family_drift` to `group_drift` (with `group_drift_accept`,
`group_drift_var` and the parameter table's row), and `simulate_data()`'s
`family_drift` and `family_tables` to `group_drift` and `group_tables`
(its `family_copying_rate`, `family_founder_law` and `family_founders`
go). `clone_families`, `clone_family`, `family_joining_rate`,
`family_join_*`, `family_sizes` and `family_clones_carried_once` keep
their names; **Clone family** is the option's and the code's name for a
related group. The slot move's entry of a clone carried once into the
group process, with its caches, was dead under the urn (every clone with
a carrier is in a group once groups start) and goes too.

ADR-0015's checks, as amended, on the new build (`rg-12-readiness-default-law-r2`).
Fresh fits run three times the burn-in, as ticket 04 found the urn needs;
each check says what it got. Scripts in `data-raw/shared_clone_checks/`,
outputs in `/tmp/rg-12/runs/`.

1. **Pass.** With families off, chains bit-identical to `related-groups`
   at `9bd4b29` (`families_off_identity.R`, 3 of 3), and the urn's chains
   bit-identical to that build's `family_founder_law = "urn"`
   (`urn_identity.R`, 7 of 7: clone sharing alone, groups at K = 1 and
   K = 3 under fixed and automatic label schedules, on data with and
   without groups). So tickets 09, 11 and 13's urn results stand for this
   build.
2. **Pass on F and ξ; the shared-clone lean remains; a Geweke lean in F
   and ξ is open.** Simulation-based calibration (`family_calibration.R`,
   2000 replicates, 6,000 burn-in sweeps (3x) and 5,000 sampled, clones
   carried once in groups): rank means (0.5 uniform, se 0.0065), KS p:
   F / 0.9 0.503 (0.52), ξ 0.492 (0.51), η 0.504, γ 0.497, COI rate 0.504,
   ρ 0.485 (0.10), shared clones 0.485 (0.011), groups of two or more
   0.490, clones in them 0.487, founders at allele 1 0.488. The clone
   counts lean as ADR-0015 and ticket 05 found. The exact probes pass in
   `make test` and `make test-slow`. `geweke.R` with `START=exact`, 128
   chains of 50,000 sweeps (seed offsets 300 and 400, 22 and 29 minutes
   on 4 cores): every summary within |z| 2.3 of the simulator but the
   group drift, and against the exact prior means F is 0.4521 ± 0.0006
   (0.45; z +3.4) and ξ 0.5054 ± 0.0013 (0.5; z +4.2), about 1% high;
   near duplicates z +2.3, the COI rate z −0.1, clones z −0.5. Without
   data the sampler matches the simulator to 0.11% on F and 0.32% on ξ
   (`--prior 400000`, 4 chains), so the group moves keep the prior on
   their own; the lean shows only with data, and is in the urn as tickets
   09 to 13 ran it (bit identity). Not diagnosed here; `SKIP` by move is
   the next step.
3. **Pass at F = 0.72; at F = 0.36 on recovery, not on F's interval.**
   `family_recovery.R` (simulated groups at a group drift F, the analogue
   of ADR-0015's φ = 0.6 and 0.85 at F = φ²; data seeds 24 to 28, 4 chains,
   3,000 burn-in sweeps (3x) and 300 sampled): at F = 0.72 family ARI
   ≥ 0.9 in 20 of 20 chains, median family and clone ARI 1.000, F inside
   its 90% interval in 20 of 20; at F = 0.36 the same recovery (20 of 20,
   medians 1.000) but F inside its interval in 14 of 20, against the 90%
   the check asks. The misses are all four chains of data seed 27 (lower
   ends 0.34 to 0.38) and two of seed 26: data sets with two to five true
   groups of two clones or more, where F's posterior sits towards its
   prior mean (0.45), as calibration expects (check 2).
4. **The lowest bin and two mid-low bins miss.** `co_family_exact.R` on
   fresh replicates 2001 to 3000 (6,000 burn-in sweeps, 73 minutes): every
   pair of samples binned by co-family, the share related within its 90%
   interval over data sets in 4 of 7 bins. The lowest under-calls as
   before (0.0083 predicted, 0.0135 related, 0.0108 to 0.0167); 0.1 to 0.3
   (0.168, 0.146, upper 0.157) and 0.3 to 0.5 (0.390, 0.362, upper 0.386)
   over-call, the lean ticket 13 saw in its fresh replicates. Paired over
   replicates, relatives sharing no clone +1.2 ± 0.8 and clones carried
   once in groups of two or more +0.022 ± 0.044.
5. **Ticket 11's runs stand** (bit identity): pass at K = 1, at the 0.15
   cap and uncapped at seed 3026; fail uncapped at seed 2026 (chain 3
   keeps the plain 24-sample carrier group as a population). 7 of 8
   uncapped chains and 8 of 8 capped absorb every population made of
   carriers.
6. **Pass.** `cross_recovery.R` (ADR-0015's check 6 at 120 samples:
   `cross3`, four crosses of 3 offspring and 3 unrelated clones, and
   `clones`, 15 unrelated clones; data seeds 24 to 28, fit seeds 11 and 31,
   4 chains, 3,000 burn-in sweeps (3x) and 500 sampled; 20 minutes a
   scenario on 4 cores). Frequency error is measured against the
   population's frequencies (decided 2026-10-18).

   | Scenario | Clone ARI, median (chains ≥ 0.95; lowest) | Family ARI (≥ 0.9; lowest) | Frequency error against the population: fit / dedup (fits no worse) | F by chain | Chains with a majority group of two or more |
   |---|---|---|---|---|---|
   | cross3 | 0.994 (38 of 40; 0.871) | 0.998 (39 of 40; 0.892) | 0.0173 / 0.0190 (10 of 10) | 0.48 to 0.60 | 40 (the true groups) |
   | clones | 1.000 (40 of 40; 0.971) | 1.000 (40 of 40; 0.971) | 0.0202 / 0.0222 (10 of 10) | 0.25 to 0.85 | 0 |

   Against each clone once the fit also beats dedup in 10 of 10 fits at
   these crosses.

The population checks (`population_checks.sh`, 3x burn-in: 1,500 and 900
sweeps): one population at K = 8 (data seeds 21 to 23, fit seeds 5 and
105) 23 of 24 chains at one population in ≥ 89% of steps (ADR-0015's
star: 22 of 24; the one failure 0% at data seed 21, fit seed 105); two
populations from random labels 18 of 18 chains at ARI ≥ 0.9 (lowest
0.902); the cap left 0.04% to 0.37% of K = 8 group visits in place. No
families at K = 1 (data seeds 21 to 25): F's chain means 0.23 to 0.46,
off the cap; one data set of five (22) holds a posterior-majority group
of two clones, ADR-0015's chance look-alike, which check 4 replaced.

`make test`: the clone probes' state spaces grew with clones carried once
in groups, and enumeration set the suite's time. The two-population
family scenario (756,028 states), the five-sample split-merge (772,819),
the split-merge's pairs and the shared-clone entry scenario run under
`make test-slow`; `make test` runs smaller scenarios that stay red on
the planted errors they guard (a group of the other population offered
by the slot move, p 2·10⁻⁵, or the family step, 9·10⁻¹⁴²; the split's
allocation or the merge's anchors left out, p ≈ 0). `coi_slot_probe`'s
test takes 20 seconds.

### Ticket 15: transmission tempering; long Zambezi runs (2026-10-20)

**Built.** `tempering_terms = "transmission"` (default `"likelihood"`,
ticket 14's) heats only the tempered samples' transmission terms T_i, the
part of each (sample, locus) term that ties a sample's latent genotypes to
its population's table, its group and its clones' founders; their
observation terms O_i stay at 1. A chain at β targets

  π_β(x) ∝ p(x) ∏_{i∈S} T_i(x)^β O_i(x) ∏_{i∉S} T_i(x) O_i(x),

and adjacent rungs swap on ℓ_T,S = Σ_{i∈S} log T_i. The cold chain targets
the posterior. `Chain::LikelihoodTotal` keeps each term's transmission
part (`genotyping_tx_new`, only in this mode): the hot total is the
tempered samples' transmission parts, which the swap reads
(`swap_llik`), the cold total everything else. The fit records
`model$tempering_terms` and, in this mode, `data_tx_llik`, each sample's
transmission log likelihood (`design/fit-object.md`).

*Which sites read which part.* Of ticket 14's audit, only two places
weight a sample's observation terms: the latent-genotype move, whose
proposal changes both parts and now weights only the transmission change
by β_i (`tempered_term`), and `get_posterior(sample)`. Every other
per-sample site already reads transmission factors alone, the latent
genotypes held fixed so that the observation term is constant and
cancels: the effective-COI move and (J, B) grid (`eff_coi_locus_factors`
builds transmission factors), the label MH ratio and Gibbs conditional,
the clone slot move and new clone's founders (`clone_with_`), the
founders' Gibbs step, the clone split-merge's carrier rows, the
group-label conditionals and the urn's carrier terms, the population
split-merge's allocation and psi's likelihood. The whole-likelihood MH
steps read the totals through `tempered_llik*`, and the error-rate moves,
which change only observation terms, are then untempered for S as they
should be. Likelihood mode keeps the code path it had (the transmission
array is empty).

*π_β is proper for β in (0, 1].* The discrete state (latent genotypes,
COI up to `max_coi`, labels, clone slots, founders, groups) is finite, and
the continuous parameters have proper priors. Each T_i is a probability
mass (of the latent genotype given the table, the COI and the founders)
and each O_i a probability mass of the observation (binary calls, or read
counts), so T_i^β ≤ 1 for β > 0 and the unnormalised density is bounded
by p(x): its integral is at most 1. It is positive wherever the
posterior is.

**Off and likelihood mode, bit-identical.** `data-raw/profiling/bit_identity.R`
(fixed for ticket 12: the urn is the only law) against `related-groups`
at 17b12fd: 8 of 8 configurations identical, among them two targeted
ones, S chosen by the rule (frozen at sweep 30 with 21 samples) and S
given, on a ladder 1, 0.97, 0.94 so that swaps are accepted after the
freeze and the tempered rungs reach the recorded chain.

**Probes on a hot chain** (`test-targeted-tempering.R`, β = 0.3, S a
strict subset). `ChainProbe::fresh` now sums the tempered likelihood term
by term from scratch (β_i T_i plus O_i at β_i or 1), not through the
totals the moves keep. Every ticket 14 probe reruns in transmission mode
and passes: the within-host targets (m given e, e's marginal, (J, B), psi),
the COI and latent moves, the clone moves one by one, the group-label
move, the label moves. Ticket 14's `swap_probe` holds the latent
genotypes fixed, so the tempered samples' observation terms are the same
in every state and a swap that read them would pass; the new
`coi_swap_probe` swaps between rungs over the exact joint of COI, latent
genotypes and clones, and runs in both modes. Planted errors
(`data-raw/targeted_tempering/planted_transmission.R`, each switched on by
`MOIRE_PLANT` in a patched build): clean, the latent move p = 0.36, m
0.65, the swap 0.08 and 0.78; the latent move heating its whole term,
p = 0; the swap on the full ℓ_S, p = 10⁻²³⁶ and 10⁻³¹⁸ (ticket 14's
`swap_probe` gives the same counts with and without it); the totals
heating the observation terms, m p = 2·10⁻²⁴ and the joint 3.8 nats off.

**Energy: the heat is in the transmission terms.** `energy.R` on the
planted 11 (one chain per β, 1,000 + 1,000 sweeps):

| β | 1 | 0.95 | 0.9 | 0.8 | 0.6 | 0.45 | 0.3 | 0.15 |
|---|---|---|---|---|---|---|---|---|
| ℓ_T,S (sd) | −229 (32) | −311 (13) | −311 (16) | −400 (25) | −700 (9) | −711 (9) | −730 (13) | −764 (20) |
| ℓ_S, this mode | −248 | −329 | −327 | −419 | −730 | −747 | −775 | −826 |
| ℓ_S, ticket 14's mode | −248 | −330 | −346 | −370 | | | | |

ℓ_T,S falls 81 nats from β = 1 to 0.95, as ℓ_S did under ticket 14 (82):
the observation part stays at −18 to −45 nats, so it was not what took
the heat. With the observations at 1 the latents stay pinned, and what
loosens is the tempered samples' own transmission. Which part: `energy.R`
also prints S's mean COI, the share of S in its modal population and the
share of S carrying a clone, averaged over steps (same data and seed, one
chain per β, 2026-10-20):

| β | 1 | 0.95 | 0.9 | 0.8 |
|---|---|---|---|---|
| transmission mode: ℓ_T,S | −229 | −310 | −310 | −400 |
| carrying a clone | 1.00 | 0.65 | 0.82 | 0.11 |
| mean COI | 2.24 | 2.51 | 2.42 | 2.55 |
| likelihood mode: ℓ_S | −248 | −330 | −346 | −370 |
| carrying a clone | 1.00 | 0.65 | 0.82 | 0.63 |
| mean COI | 2.24 | 2.50 | 2.42 | 2.53 |

In both modes all 11 sit in one population at every β (the share in the
modal population is 1). What changes is clone carriage: at β = 1 every
tempered sample carries a shared clone; at 0.95 a third of them drop it
for a strain of their own and the mean COI rises by a quarter. A strain
drawn from the population's table explains a sample's latent genotype
worse than its clone's founders do, and that is the 80-nat fall. So the
heat goes into whether a sample carries its clone, not into which home
its group has, and that degree of freedom is a transmission one:
heating only transmission cannot make the rungs cheaper. One chain per β,
so the middle values are noisy (0.82 at 0.9 against 0.65 at 0.95).

**Simulation** (`kin_group.R`, KIN=population 11 at drift 0.35 sharing
clones, 8 rungs, 2,000 + 1,000 sweeps thinned by 5, 4 chains; the planted
group's share of recorded steps by chain, the rest population; switches
over 200 records):

| Mode, ladder, seed | Chain 1 | Chain 2 | Chain 3 | Chain 4 | Swap acceptance per pair | Minutes |
|---|---|---|---|---|---|---|
| likelihood, 1 to 0.3, 9100 (ticket 14) | 0.88 (3) | 0 (0) | 0 (0) | 0 (0) | 0 to 0.005 | 21.9 |
| transmission, 1 to 0.3, 9300 | 0.96 (8) | 0 (2) | 0 (0) | 0.86 (44) | 0.002 to 0.14 | 16.2 |
| likelihood, 1 to 0.8, 9600 | 0.68 (84) | 0.86 (38) | 0 (0) | 0.81 (57) | 0.19 to 0.37 | 16.7 |
| transmission, 1 to 0.8, 9500 | 0.79 (62) | 0.47 (105) | 0.96 (18) | 0.98 (6) | 0.30 to 0.41, two pairs 0.07 and 0.11 | 18.5 |
| likelihood, 1 to 0.9, 9200 (ticket 14) | 0.28 (75) | 0 (0) | 0.65 (93) | 0.60 (81) | 0.30 to 0.44 | 21.2 |
| transmission, 1 to 0.9, 9400 | 0.78 (66) | 0.80 (72) | 0.32 (89) | 0 (2) | 0.35 to 0.47 | 15.4 |

S was 23 to 32 samples, all 11 planted ones in every chain but one (10).
With 8 rungs both modes reach β = 0.8 at a swap acceptance of 0.2 or more
(ticket 14 had tried 0.9 and 0.3 only); transmission tempering swaps
somewhat better deep in the ladder (to 0.3: up to 0.14 against 0.005) but
not enough to move the cold chain there. At equal sweeps neither mode
gets the four chains to agree: at 0.8 the group share runs 0 to 0.86
(likelihood) and 0.47 to 0.98 (transmission).

**Zambezi** (K = 8, urn, `zambezi_groups_fit.R` with `PT_RUNGS`, 8 rungs,
4 chains, 4 cores, thinned by 5; states per recorded step by
`zambezi_switches.R`). The ticket asked for both modes, capped at 0.15
and uncapped, run until the four chains' shares for the 22-sample group
agree within their Monte Carlo error. `zambezi_agreement.R` tests that:
per state, χ² = Σ_c (share_c − pooled)² / se_c² over the chains on 3
degrees of freedom, with batch-means errors (20 batches; a chain stuck in
one state has its error floored at one record).

*Transmission mode, S by the rule (minimum group 10), ladder 1 to 0.95,
cap 0.15, 3,000 + 12,000 sweeps, seed 8026.* 365 minutes. S was frozen at
sweep 1,200 with 97 to 124 samples; swap acceptance 0.22 to 0.45 on every
pair. Share of the 2,400 records by chain (batch-means error), switches
between states:

| Group | State | Chain 1 | Chain 2 | Chain 3 | Chain 4 | χ² p |
|---|---|---|---|---|---|---|
| 22 | group | 0.49 (0.06) | 0 | 0.71 (0.03) | 0 | 10⁻¹⁵⁰ |
| | group in a population | 0.17 (0.03) | 0 | 0.08 (0.01) | 0.07 (0.01) | 10⁻⁴⁴ |
| | population | 0.34 (0.04) | 1.00 | 0.20 (0.03) | 0.93 (0.01) | 10⁻²⁵⁶ |
| | switches | 1,175 | 0 | 917 | 312 | |
| 11 | group | 0.15 (0.03) | 0.02 | 0 | 0.12 (0.03) | 10⁻¹⁸ |
| | group in a population | 0.12 (0.04) | 0.37 (0.05) | 0.81 (0.03) | 0.10 (0.03) | 10⁻⁷⁷ |
| | population | 0.73 (0.04) | 0.61 (0.05) | 0.19 (0.03) | 0.62 (0.05) | 10⁻³¹ |
| | switches | 782 | 829 | 628 | 689 | |

(Chain 4 holds the 11-sample group in some other state 16% of the time.)
Chains 1 and 3 cross between group and population about a thousand
times; chain 2 never leaves "population" for the 22-sample group in
12,000 sampled sweeps, and chain 4 crosses 312 times but rarely reaches
"group". Every chain moves the 11-sample group, hundreds of times, but
they weigh its states differently. Six times ticket 14's sampled sweeps
did not bring the chains together.

*Ticket 14's fits, read the same way* (2,000 sampled sweeps, 400
records). Uncapped, S the plain 33 given, ladder 1 to 0.9, seed 7026:
132 minutes, swap acceptance 0.24 to 0.44 on every pair.

| Group | Chain 1 | Chain 2 | Chain 3 | Chain 4 |
|---|---|---|---|---|
| 22 | group 0.31, group in a population 0.15, population 0.53 (194) | group in a population 0.19, population 0.81 (112) | group 0.74, population 0.24 (147) | population 1.00 (0) |
| 11 | population 1.00 (0) | population 0.89, other 0.08, group in a population 0.03 (19) | population 0.89, group in a population 0.11 (75) | population 1.00 (0) |

The 22-sample group's group share by chain is 0.31, 0, 0.74, 0
(p = 10⁻¹⁷⁸); ticket 11's uncapped untempered chains each sat in one
state. Ticket 14's rule-S fit at the cap (`auto_0.15`, above) fails too:
0.96, 0.44, 0.31, 0.33 (p = 10⁻¹⁴²), and the 11-sample group's
population share 0.76, 0.96, 0.46, 0.60 (p = 10⁻⁴⁰). No tempered Zambezi
fit, in either mode, at either cap, passes for either group.

*Stopped.* The likelihood-mode run at the cap (seed 9026, 3,000 +
12,000) was stopped at about 9,400 sweeps after 286 minutes, and the
uncapped runs of both modes (seeds 10026 and 11026) were not started:
at 6 to 8 hours a run, with the transmission-mode run at the same length
still far from agreement, they would not have answered the question at a
cost the user would use. No result is reported from the stopped run.

**Cost.** 8 rungs cost 8 sweeps of the chain per sweep, 8 to 10 times
an untempered sweep at the load these ran under: 24 running minutes per
1,000 sweeps (365 for 15,000) against ticket 11's 3 (30 for 10,000).
Where an untempered Zambezi fit takes 30 minutes, a tempered one of
15,000 sweeps takes 6 to 12 hours, depending on load (the stopped run
was on course for 8), and still does not agree.

**Reading (decided with the user, 2026-10-20).** Targeted tempering, in
either mode, does what ADR-0015's open item lacked: the cold chain
crosses between a population and a group of the main population hundreds
to a thousand times, where untempered chains never cross. But it does not
make the chains agree at a practical cost. The barrier is not only the
one between the two homes: a chain can sit in one home for 12,000
sweeps (chain 2, the 22-sample group) with every swap pair accepting,
and the tempered rungs reach only β = 0.95 to 0.9, too little heat to
free it, though why chain 2 stays is not established. Transmission mode
does not let the ladder go deeper, since the heat goes into the tempered
samples' clone carriage (above), itself a transmission term: on the simulation it swaps slightly
better far down a ladder, not enough to move the cold chain, and on
Zambezi both modes ran 1 to 0.95.

- Both modes stay, opt-in and off by default (`targeted_tempering`,
  `tempering_terms`); `design/status.md` lists them as exploratory.
  Neither is a recommended setting.
- ADR-0015's open item stays open at K > 1: where the 22- and 11-sample
  groups go is not read from these fits. At K = 1 it is settled (ticket
  12).
- Proposed next, not built: a dedicated move that proposes, in one step,
  to move a whole set of carriers between a population of their own and
  a related group in the main population (their labels, their group and
  its table together), and scores the swap exactly. It costs one move
  per sweep, not 8 sweeps per sweep, and targets the barrier these runs
  cross only by heating. The parked population-family exchange
  (`park/population-family-exchange`, written for the star) is the
  nearest earlier work; whether any of it carries over is for the
  design.

Scripts: `data-raw/targeted_tempering/` (`energy.R`, `kin_group.R`,
`planted_transmission.R`, `zambezi_switches.R`, `zambezi_agreement.R`,
`ladder_summary.R`), `data-raw/profiling/bit_identity.R`, and
`zambezi_groups_fit.R` with `TEMPERING_TERMS`. Fits in `/tmp/rg-15/`.

### Ticket 16: the population-group exchange move (2026-10-20)

**Built.** `group_exchange = TRUE` (with `clone_families = TRUE` and
K > 1) adds the **Group exchange move**, ported from the parked
population-family exchange (`23f00aa`) onto related groups
(`src/population_family_exchange.cpp`; the code keeps
`update_population_family_exchange` and `Family*` names). One attempt per
sweep, after the clone split-merge, once groups have started; an absorb
or a release with probability one half each.

- *Absorb.* An ordered pair (k, m) of occupied populations with
  n_k < n_m, uniformly over such pairs. Every sample of k moves to m and
  takes one new clone; every moved sample needs a free slot, else the
  attempt stays. The samples, in sample order, are allocated to the new
  clones sequentially: a clone so far by its carriers, a new clone by the
  clone concentration γ (the clone partition's Chinese restaurant
  weights), each times the clone's founders summed out under m's table
  against its carriers' tempered transmission terms (with their other
  clones' founders). A sample that shares no clone with the others gets a
  clone of its own, which is in the new group (ticket 09). Each new
  clone's founders are then drawn in turn from the urn's predictive given
  the new clones before it, (θ_G p_m + counts) / (θ_G + j), times its
  carriers' terms: the group table summed out, as every move but the
  group-label move sums it. The new clones form one new group. k's drift
  is drawn from its prior (truncated at `max_population_drift`), its table
  from Dir(offset + θ_k p_anc), its population parameters from their
  prior, the weights from the counts; m keeps its table.
- *Release.* A group uniformly over the groups, an empty population
  uniformly. Its linked group moves there and the group's clones are
  dropped. The new population's drift is drawn from its prior, its table
  from its members (the population split's proposal), its parameters from
  their conditional, the weights from the counts; m keeps its table.
- *Reversibility, re-derived for clones carried once.* An absorb leaves
  every moved sample carrying exactly one clone of the new group, the
  group's linked group equal to the moved samples (their other clones and
  groups came from k, and a clone's carriers and a group's clones share a
  population), and the moved samples fewer than those left in m (n_k <
  n_m). So a release is an absorb's reverse exactly when its linked group's
  samples each carry exactly one clone of the group and number fewer than
  half of m; any other release stays where it is. A clone carried once
  needs no condition of its own: it is dropped like any other, and the
  reverse absorb's allocation reaches it with positive probability. A
  release always leaves each moved sample a free slot, so its reverse
  absorb is never blocked by the slot cap.
- The acceptance ratio is the population split-merge's
  (`accept_split_merge`, which now takes the clone state and rescores the
  slot terms, the clone and group partitions and the founders, and
  restores them on rejection) with the proposal densities above. With the
  move off nothing draws, and `fit$model$group_exchange` records it.

**Probes.** `test-group-exchange.R` (scenarios in `helper-exchange.R`):

- *Exact* (`exchange_probe`). A move that redraws a population's table,
  drift and weights cannot be checked against an enumeration of every
  variable, so the probe enumerates the discrete state and sums the
  continuous one out. Anchors stay in population `home` carrying no clone;
  movables are in `home` (each with at most one clone, one slot) or in a
  population of their own. Kept are the states where `home` is strictly
  the largest and no two other populations are occupied at different
  sizes: the move never leaves that set and never changes `home`'s table,
  so it must keep the target given that table on it. Outside `home` each
  sample's transmission term is a monomial in its population's table (COI
  1, or COI equal to the latent genotype's size, or one allele), so the
  tables, drifts and weights integrate out: a state's probability is the
  chain's fresh joint at any value of them over their conditional density
  there (Dirichlet for the tables and weights; the drift's by quadrature).
  Each draw puts an exact draw of the discrete state, with the continuous
  state from its conditional, in the chain, runs the move three times and
  counts the discrete state it leaves. Five scenarios, 40,000 draws:
  two populations (absorbs of up to three samples, which may share clones
  or each take one carried once), three populations (choices among pairs
  and empty populations), the drift cap at 0.05, the slot cap binding
  (two strains, one slot), and the "fewer than left" boundary (a release
  of both movables of four samples is no absorb's reverse). All pass
  (p 0.08 to 0.76), no state leaves the set, `home`'s table never moves,
  and the running totals stay within 2·10⁻⁶ of a fresh rescore.
- *Round trip* (`exchange_round_trip_probe`, the parked probe ported): on
  polyclonal data at K = 3 with groups holding clones carried once and
  samples carrying several clones, a forced absorb then the forced release
  that undoes it (and the reverse) sum to a log ratio of 1.5·10⁻⁵ and
  restore the target, with and without `population_coi` (the parked probe
  read the population parameters to force back after the first move had
  redrawn them, and failed with `population_coi`).
- *Planted errors* (`data-raw/exchange_move/planted.R`, each a patched
  build): the absorb's choice of pair left out of its ratio, p = 10⁻¹⁵²
  (three populations; round trip off by log 3); the release's choice of
  empty population, p = 10⁻⁴⁵ (round trip log 2); the allocation drawn with
  γ and scored without it, p 10⁻²² to 10⁻⁴⁰ in four scenarios (round trip
  11 to 13); a clone carried once whose founders go unscored in both
  directions alike, p 10⁻³⁵ to 10⁻¹³⁶ in all five scenarios, which the
  round trip cannot see (2·10⁻⁵); a clone carried once left out of the new
  group, 1,117 to 11,006 draws leaving the set and p below 10⁻¹⁹⁰ (the
  round trip crashes); m's table redrawn and not scored, p = 0 everywhere
  and `home`'s table moving by 0.69 to 0.84; a released population's drift
  drawn past the cap and scored under it, p = 3·10⁻¹² in the cap scenario.
  The clean build passes every scenario (p 0.08 to 0.76;
  `/tmp/rg-16/planted_final.txt`).

`make test` 7,840 pass, 0 fail, 112 seconds (7,787 before); `make
test-slow` 7,937 pass, 0 fail, 9.2 minutes.

**Bit identity with the move off.** `data-raw/profiling/bit_identity.R`
(which now runs a build that has the move with `group_exchange = FALSE`)
against `related-groups` at `5cfe03e`: 8 of 8 identical, the two targeted
tempering configurations among them.

**Geweke with the move on** (`geweke.R` with `NUM_POPULATIONS=2
START=exact`, new here: the K = 1 setting with mixing weights Dir(1),
labels, a fixed drift prior Beta(1, 9), a flat sampled ancestral table and
population tables Dir(θ_k p_anc); a clone's carriers and a group's clones
share a population, which the simulator enforces by rejection, as it
rejects a repeated clone. 96 chains of 30,000 sweeps, seed offset 700,
66 minutes on 3 to 4 cores; then the same seeds with `SKIP=group_exchange`;
`/tmp/rg-16/geweke/`). At K = 1 the move never runs, so ticket 12's lean
of about 1% in F and ξ there is unchanged by it.

| Summary | Prior | Move on (z) | Move off (z) |
|---|---|---|---|
| F | 0.4501 | 0.4511 (+0.6) | 0.4505 (+0.2) |
| ξ | 0.4766 | 0.4853 (+3.6) | 0.4852 (+3.7) |
| ρ | 0.2232 | 0.2390 (+3.4) | 0.2326 (+2.3) |
| filled slots | 9.52 | 10.25 (+3.8) | 9.88 (+2.3) |
| shared clones | 1.93 | 2.05 (+3.8) | 2.00 (+2.7) |
| groups of two or more clones | 0.625 | 0.660 (+4.1) | 0.654 (+4.0) |
| occupied populations | 1.720 | 1.682 (−5.5) | 1.692 (−4.7) |
| largest population | 26.51 | 26.87 (+4.4) | 26.81 (+5.0) |

Every other summary is within |z| 2.9 in both runs. F shows no lean at
K = 2 (against its exact mean 0.45, z +1.7 with the move). The leans in ξ,
the clone counts and the population sizes are there with the move off
too, so they are the K = 2 sampler's (or this new simulator's), not the
move's: paired by seed, on against off differ by less than two standard
errors in every summary (occupied populations −0.009, z −1.2; filled
slots +0.37, z +1.5). The move does not change ticket 12's lean in F and
ξ: at K = 2 F does not lean in either run, and ξ leans alike in both. The
K = 2 leans themselves are not diagnosed here; ξ's and the clone counts'
are ticket 12's and ticket 05's in sign, and the population-size lean
(fewer occupied populations than the prior) is new and open.

**Simulation** (`kin_group.R`, KIN=population, the planted 11 at drift
0.35 sharing clones, fraction 0.6, untempered, K = 8, 2,000 + 1,000 sweeps
thinned by 5, fit seed 1 as ticket 14's untempered run, `GROUP_EXCHANGE=TRUE`;
`/tmp/rg-16/kin/`). The planted group's state by chain, its share of the
200 records and the switches between states:

| Run | Chain 1 | Chain 2 | Chain 3 | Chain 4 | Minutes |
|---|---|---|---|---|---|
| Untempered, ticket 14 | population 1.00 (0) | group 0.56, other 0.44 | population 1.00 (0) | population 1.00 (0) | 3.3 |
| Untempered with the move | population 1.00 (0) | population 1.00 (0) | population 1.00 (2) | group 1.00 (0) | 3.7 |
| Targeted, likelihood, 1 to 0.9 (ticket 14) | group 0.28 (75) | 0 (0) | 0.65 (93) | 0.60 (81) | 21.2 |
| Targeted, transmission, 1 to 0.8 (ticket 15) | group 0.79 (62) | 0.47 (105) | 0.96 (18) | 0.98 (6) | 18.5 |

The move costs 12% here and changes nothing: absorbs accepted 5, 0, 0
and 9 of about 1,250 attempts a chain (the fourth chain's 9 of 50, its
small populations few), releases 1, 1, 0 and 5. In every recorded state
of the chains holding the 11 as a population, 2 to 4 of its samples have
no free slot (they carry the population's own clones up to
`min(m, max_shared_clones)`), so an absorb of that population is blocked
outright; 3,679 absorbs of five or more samples were blocked in a debug
build of the same run.

**Zambezi** (the gate: K = 8, urn, `zambezi_groups_fit.R` with
`GROUP_EXCHANGE=TRUE`, 4 chains, 5,000 + 5,000 sweeps thinned by 5, 4
cores, fresh chain seeds 12026; `/tmp/rg-16/zambezi/`).

| Fit | Minutes | Absorbs accepted / attempted, by chain | Releases accepted / attempted, by chain |
|---|---|---|---|
| Cap 0.15, seed 12026 | 27.9 | 0/4,370, 0/4,360, 0/4,310, 0/4,430 | 0/4,380, 1/4,400, 0/4,440, 0/4,320 |
| Uncapped, seed 12026 | 29.3 | 0/4,350, 0/4,380, 0/4,310, 0/4,330 | 1/4,400, 1/4,360, 0/4,440, 1/4,420 |

Both fits run within ticket 11's 30 minutes (the move's cost is lost in
the load). `zambezi_agreement.R`, share of the 1,000 records by chain:

| Fit | 22-sample group | 11-sample group | χ² p |
|---|---|---|---|
| Cap 0.15 | population, population, group in a population, population (each 1.00) | population 0.99, group, group in a population, group (each 1.00) | 0 for every state |
| Uncapped | population, group, population, population (each 1.00) | population, group, group 0.79 / group in a population 0.21, group | 0, but the 11's "group in a population" (p 0.17) |

**The gate fails**: every chain holds each kin group in one state, as
ticket 11's untempered chains did. The seed-13026 fits were stopped once
the first fit had failed, since the gate cannot then pass.

*Why it does not cross.* A debug build (`/tmp/rg-16/zpilot/`, a short
uncapped fit, 3 chains of 1,500 + 500 sweeps: no acceptance in about
4,900 attempts) printed the parts of each ratio. For absorbs of 10 to 25
samples the log ratio was −430 to −1,000: the likelihood −90 to −560, the
new clones' founder prior −100 to −430, the clone and group partitions
−50 to −120, the table terms net −115 to −200 (how well the reverse
release's proposal from the members scores the population's own table),
the weights +20 to +125. The state an absorb proposes is far from the
group state the chains hold. In ticket 11's capped seed-3026 chain 2,
which holds the 22-sample group as a group of 24 carriers, the carriers
hold 1.6 to 1.9 of its clones on average, about half hold two or more,
and their mean COI is 3.3 (six recorded states). An absorb gives each
sample exactly one clone, at the COI and latent genotypes it had as a
population, and draws its other strains from the main population's
table; and a release needs each carrier to hold exactly one clone of the
group, so it never fires from that state. The barrier ticket 15 found in
clone carriage is not crossed by one clone per sample.

**Reading (recommendation; the decision is the user's).**

- The move is correct (exact probes, round trip, planted errors, bit
  identity off) and cheap, but as built it does not move kin groups on
  Zambezi or on the simulation, so it stays opt-in and off by default
  (`group_exchange = FALSE`), listed as exploratory. The ticket's default
  (on whenever `clone_families = TRUE` and K > 1) applied only if the gate
  passed.
- ADR-0015's open item stays open at K > 1. Targeted tempering keeps its
  role as the only thing that has moved these groups between homes on
  Zambezi; the move does not replace it, and the two were not combined.
- What would let the move reach the group state, none built (each changes
  a decision of 2026-10-20, so for the user): (a) an absorb that gives
  each moved sample from one clone up to its free slots, and a release
  whose condition is "every moved sample carries at least one clone of
  the group", which matches the state the chains hold; (b) the small
  population's own clones and groups merged into the new group, so that
  full slots no longer block an absorb; (c) the released population's
  drift proposed near the moved samples' rather than from the prior. The
  likelihood loss above says (a) is the first to try; with the COI and
  latent genotypes fixed by the move, even (a) may need the within-host
  moves to follow before the state is competitive, which would argue for
  pairing it with targeted tempering rather than replacing it.
