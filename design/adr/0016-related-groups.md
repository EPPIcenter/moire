---
status: proposed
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

Proposed in the design discussion of 2026-10-17. Nothing below is built
yet; each stage is gated by its own checks (see "Stages").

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
  - **q_G is explicit state**, not summed out. The population label move
    on a family group sums founders out under each candidate population;
    under the star, given the one family founder, the clones' founders
    are independent, so the sum factorises over clones. Summed out, the
    urn couples every clone of a group, and the joint founder classes
    outgrow the 512 cap ADR-0014 set for the group label move. With q_G
    held, founders are independent given it and the move factorises as it
    does under the star: it draws each group's q_G under the target
    population inside the proposal. q_G moves by its exact conditional,
    Dir(θ_G p_k + founder counts), and the population table update scores
    q_G's Dirichlet density.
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
- **The exchange move is parked, not merged.** It stays on
  `park/population-family-exchange`. Under related groups a small
  population of related samples and a family inside a larger population
  are one state, a group, so a move between them has nothing to move
  between. If related groups are dropped at the go or no-go (ticket 11),
  the move is where ADR-0015's open item resumes.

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
| 04 | Urn families: explicit q_G, one shared F, membership as now | Probes; identity with the option off |
| 05 | Prior simulator and data-free check for the urn | Sampler without data within 1% of the simulator; calibration of F and ξ |
| 06 | Crosses of 3, 6, 11 and 20 offspring, star against urn | The urn is kept if it recovers crosses of 6 or more at least as well as the star and better at 11 and 20 |
| 07 | Merge of pieces sharing a carrier (conditional) | Opened only on near-duplicate excess, as above |
| 08 | Drift per group (conditional) | Opened only if drift differs between groups of one data set |
| 09 | Clones carried once join groups; coverage reported | Fresh against continued, co-family calibration, population checks no worse than ticket 04 |
| 10 | Low-drift population prior (option, default off) | Population checks at F_P^max of 0.15, 0.25, 0.35 |
| 11 | Zambezi with related groups | Go or no-go: whether the 22- and 11-sample groups come out as groups, in every chain |
| 12 | Readiness checks; the default founder law | ADR-0015's checks 1 to 6 rerun under related groups |

## Open, for review

Not decided here:

- **F_P^max and the group drift hyperprior.** The spec's 0.25 is a
  placeholder; ticket 10 tries 0.15, 0.25 and 0.35. Whether the low-drift
  prior becomes the default waits on ticket 11.
- **Whether the star goes.** Ticket 12 removes it if the urn is kept and
  Zambezi says go, or keeps it behind an option if a check needs it.
- **A clone carried once, alone in its group,** has nearly the likelihood
  of a background strain (they differ only through η). The spec leaves
  this redundancy, as the slot move's new clone already has it, rather
  than add a constraint whose normaliser depends on ρ, γ and ξ.
- **Groups across populations.** Here a group's carriers share its
  population, so an imported group is a high-drift group inside the local
  population. Whether that reads right on Zambezi's border groups is for
  ticket 11 to show.
- **The slot cap.** `max_shared_clones` (default 3) limits how many of a
  host's strains can be in groups, which bounds a group's coverage in
  polyclonal hosts.
- **The names.** "Coverage" is on GLOSSARY's avoid list (under **Recovered
  mass**, as sequencing depth); "related group" sits beside **Clone
  group** and **Family group**, which name sampler units linked through
  carriers. See "Proposed glossary entries".

## Proposed glossary entries

For `GLOSSARY.md` when ticket 12 lands, under "Clone sharing"; not added
before the model is.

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

**Coverage** (\(v_G\)):
The share of its carriers' strains that a related group holds, averaged over
its carriers. Near 1 with monoclonal carriers reads as a small population;
well below 1 as a family inside polyclonal hosts.
_Avoid_: share, prevalence

Open: "coverage" collides with the avoided sense in **Recovered mass**.
Either that avoid line changes to "coverage (that is sequencing depth, or a
related group's coverage)", or this quantity takes another name, such as
**group share** of its carriers' strains. Also open: whether the sampler
unit linked through carriers keeps the name **Family group** beside
"related group", or is renamed (for instance, **linked group**) so the two
"groups" are not read as one.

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
  cap from coverage. The model tracks lineage counts and founders, not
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
