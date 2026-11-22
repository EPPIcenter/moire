---
status: accepted (2026-10-22) for what it records and parks; "Goals and estimands" decided; "Next" steps 1, 1b, 2 and 3 built (steps 1 and 1b fail their gate); step 4 built; step 6 built (its gate passes on false kin and kept kin; half relatives found, chains not yet agreeing on all); step 5 proposed
date: 2026-10-22
---

# Inferred structure follows the sampling frame

Amends [ADR-0004](0004-f-model-and-overfitted-mixture.md) (what a
population is read as), [ADR-0012](0012-spatial-frequency-surface-and-ecoi-prior.md)
(what the frequency surface can stand in for) and
[ADR-0016](0016-related-groups.md) (what related groups take in). Parks the K > 1 work of ADR-0016's tickets 14 to 17.

ADR-0016 found that a small population and a related group are two homes
for one structure, and spent tickets 14 to 16 on moving chains between
them at K > 1. Stepping back (design discussion, 2026-10-22): kinship and
drift are one scale of shared ancestry, and the populations, groups and
clones of the model are cuts along it. The practical question is
structure that does not depend on where samples were taken. So we tested
whether inferred structure follows the **Sampling frame** on a landscape
with no discrete populations. It does, at either layer that can hold it:
populations at K = 8 and related groups at K = 1. On such data neither
reports structure or kinship, and which home a chain picks is a question
about the sampling frame, not one worth a sampler move.

## Evidence

**Landscape.** `data-raw/sampling_frame/stepping_stone.R`: forward
Wright-Fisher on a 10 x 10 lattice of demes 10 km apart, 100 haploid
parasites a deme, migration 0.05 to the lattice neighbours, K-allele
mutation at 10⁻³, 26 loci of 10 alleles, 4,000 generations. Isolation by
distance only: F_ST 0.05 between neighbours rising to 0.10 at 90 km or
more (the range of the Namibia satellites' drift, 0.05 to 0.12), He
0.72, in a tuning run of 8 loci. On the true deme frequencies the first principal component holds 11
to 15% of the variance, and half needs 8 to 9 components.

**Data.** `data-raw/sampling_frame/sampling_frame.R`: 300 hosts from each
of three replicate landscapes, COI zero-truncated Poisson at rate 1.5, ε⁺
0.01, ε⁻ 0.05, no within-host relatedness, no shared clones. Two frames of
one landscape: *even*, three hosts a deme; *uneven*, 150 hosts from one
deme and its four neighbours (the dense site) and 150 spread over the
other 95 demes.

**Fits.** 3 chains each: K = 1, K = 8 and `spatial = TRUE` at 2,000 +
1,000 sweeps thinned by 2 (1 to 3.5 minutes); related groups at K = 1
(`clone_sharing = TRUE, clone_families = TRUE`) at 6,000 + 2,000 thinned by
5 (17 to 22 minutes, at a load of about 19 on 14 cores). `run.sh` and
`groups.sh` run them; fits in `/tmp/sf/out/`. Tables pool the three
replicates; every replicate shows each pattern.

**K = 8 populations tile the landscape, at a scale set by sampling
density.** Populations of 5 or more samples by modal label over each
chain's second half, sorted by their share of dense-site samples:

| Frame | Kind | Count | Samples | Demes | Spread (km from centroid) |
|---|---|---|---|---|---|
| even | under 10% dense site | 56 | 37 | 15 | 14 |
| even | mixed | 16 | 41 | 18 | 15 |
| uneven | over 90% dense site | 30 | 36 | 2.2 | 1.3 |
| uneven | mixed | 8 | 48 | 9.6 | 7.3 |
| uneven | under 10% dense site | 34 | 36 | 21 | 20 |

Every chain fills all eight populations in both frames. Co-population
probability by distance:

| Pairs | Same deme | 10 km | 51 to 80 km |
|---|---|---|---|
| dense site, even | 0.65 | 0.49 | |
| dense site, uneven | 0.98 | 0.06 | |
| sparse part, even | 0.84 | 0.71 | 0.009 |
| sparse part, uneven | 0.84 | 0.78 | 0.11 |

Where the sampling is dense, neighbouring demes go to different
populations; where it is sparse, demes 50 to 80 km apart share one.

**Related groups take in background drift, and follow the frame the same
way.** With no kin in the data, every related-groups fit holds about 10 to 15
groups that between them cover nearly every sample (230 to 306 carrier
places per 300 samples over groups of 5 or more carriers, at posterior
carriage 0.5), each holding 60 to 77% of its carriers' strains. Group
drift F is 0.18 to 0.22 in all 18 chains (0.58 on Zambezi, ADR-0016
ticket 11). Groups of 5 or more carriers:

| Frame | Kind | Count | Carriers | Demes | Spread (km) |
|---|---|---|---|---|---|
| even | under 10% dense site | 29 | 27 | 12 | 13 |
| even | mixed | 5 | 22 | 12 | 13 |
| uneven | over 90% dense site | 8 | 35 | 2.3 | 1.0 |
| uneven | mixed | 7 | 30 | 5.0 | 3.9 |
| uneven | under 10% dense site | 15 | 19 | 11 | 14 |

`post_related` (ADR-0016, ticket 02) by distance:

| Pairs | Same deme | 10 km | 11 to 25 km |
|---|---|---|---|
| dense site, even | 0.34 | 0.21 | 0.09 |
| dense site, uneven | 0.96 | 0.04 | 0.01 |
| sparse part, even | 0.72 | 0.60 | 0.41 |
| sparse part, uneven | 0.63 | 0.50 | 0.34 |

The route-invariant summary is as frame-dependent as the labels, since it
is read off the same partition.

**The frequency surface does not represent neutral isolation by distance.**
Mean frequency error (half the L1 distance to the sample's true deme
table, averaged over loci; the related-groups fits' group tables are
summed out, so their row reads only the population table):

| Model | even: dense site / rest | uneven: dense site / rest | COI, mean absolute error (even / uneven) |
|---|---|---|---|
| K = 1 | 0.41 / 0.44 | 0.33 / 0.45 | 0.13 / 0.15 |
| K = 8 | 0.36 / 0.35 | 0.14 / 0.38 | 0.14 / 0.17 |
| spatial | 0.38 / 0.40 | 0.27 / 0.42 | 0.13 / 0.15 |
| related groups | 0.40 / 0.44 | 0.36 / 0.45 | 0.08 / 0.09 |

The surface's correlation length sits at 105 to 112 km (the lattice is
127 km corner to corner), its "no cline" answer. One **Neutral score**
fits one axis shared by every locus; under neutral drift each locus makes
its own pattern, and the largest shared axis holds 11 to 15% of the
variance.

COI barely depends on the structure model. Related groups improve it, by
giving each sample local frequencies, while being wrong as kinship.

## Decision

- **An inferred partition is not reported as structure.** On continuous
  structure, populations at K > 1 report the sampling frame: their number,
  sizes and boundaries follow where samples were taken, at even sampling
  too. ADR-0004's overfitted mixture stands as a model for broad
  structure the data separate, and as a nuisance model for local
  frequencies (at the dense site it gives the best tables, 0.14). Its
  populations are not read as demes, and its K is not read as a count of
  them.
- **The K > 1 homes question is parked.** Which home a kin group takes at
  K > 1 depends on a partition that follows the sampling frame. Ticket 16
  is done and its move stays opt-in (`group_exchange = FALSE`). Ticket 17
  is not built. Targeted tempering stays opt-in. None is worked on until a
  background model exists (below) that leaves populations only the broad
  structure the data separate.
- **Related groups' false positives are open**, and block `clone_families`
  leaving "exploratory" (ADR-0016). Under background isolation by
  distance, related groups at group drift about 0.2 hold nearly every
  sample. Until this is resolved, `post_related` on real data is not read
  as kinship without a check that the groups' drift is at kin level.
- **ADR-0012's surface replaces populations only for clines shared across
  loci**, such as admixture between sources. It does not stand in for
  neutral isolation by distance.

## Goals and estimands

Decided with the user on 2026-10-22 and 2026-10-23.

Studies come in two designs:

- **Cross-sectional surveys**: infections in the community, many
  asymptomatic, usually with household coordinates, at one time.
- **Passive case detection at health facilities**: symptomatic cases over
  time, located by facility.

They ask about transmission intensity and its trend, foci, importation
and connectivity. The summaries usually reported (clusters, the share of
pairs that are related, the share of cases with a relative in the sample)
depend on the sampling frame, on how deep the sampling was, or on allele
frequencies estimated from the same samples. So MOIRE's outputs are:

- **COI per host.**
- **Close kin per pair**, with frequencies estimated jointly, so the kin
  aren't absorbed into the reference they're measured against.
- **Kin rates conditioned on pair covariates**: the probability that two
  infections are close kin, given their distance, time apart, site, or any
  covariate the user gives. These don't depend on how many pairs there are
  at each value, and need no sampling fraction. The Ewens prior is
  consistent with this: its prior probability that two samples share a
  group is 1 / (1 + ξ) at any sample size.
- **Background drift by site**, when sites are known.

Case-level quantities (the number of kin a case has, the share of cases
that are imported) need the number of infections by place and time.
Surveys give that through prevalence, facilities through reported
incidence, and studies know the sampling fraction only sometimes and
imprecisely. So these quantities are computed after the fit, from the kin
rates and epidemiological counts the analyst supplies with their
uncertainty. They are not part of the genetic model.

Relatedness from unlinked markers is always measured against some allele
frequencies, and the choice sets its time depth. Close kin (r about 0.5
or more) stay high under any reasonable reference, which only moves r by
about the background drift (0.05 to 0.1 here). Middling relatedness
doesn't. With known sites, the ancestral table is a mean over sites, not
over samples, so a densely sampled site counts once.

Further decisions:

- **Kin means clones and full siblings.** Two full siblings from one cross
  share a parent at each locus with probability one half, so a sibship's
  group drift is about 0.5 or more. Half-siblings (about 0.25) are not kin
  here; they overlap background drift.
- **Data sets sometimes carry site labels or coordinates.** The model has
  three tiers: no locations (K = 1 and kin); site labels (known sites and
  kin); coordinates (known sites, a spatial kernel and kin). The first
  tier has to stand on its own.
- **A logistic-normal field is acceptable** for the spatial background, if
  it's needed for the model to be feasible. The Dirichlet stays wherever
  drift is read off (sites and groups).
- **Time enters as a pair covariate** in the kin rates, which facility
  data need from the start. A kernel on time for the background is a
  later extension; nothing here should rule it out.
- **Gates are on simulations only.** Real data (Zambezi, Namibia) have no
  ground truth: their fits are interpreted, not held to earlier answers.

## Next

Steps 1 to 3 are built (2026-10-31) and step 1b (2026-11-01); steps 1 and 1b fail their gate. Step 4 is built, and step 6, whose gate passes but for chain agreement on half relatives; step 5 is proposed.

1. **A floor of 0.4 on group drift** (`group_drift_min`), so that a
   related group means kin, not local drift. This is ticket 10's cap
   applied to groups from below. Gate, on simulations: on this landscape
   with no kin, the groups go and `post_related` is near zero at every
   distance, in both frames; with clones and full sibships planted, the
   planted pairs are recovered at a rate that doesn't depend on the
   frame; COI is no worse than now. **Built (2026-10-31), and fails the
   gate.** `data-raw/sampling_frame/planted_kin.R`: the three landscapes,
   both frames, with no kin and with 35 hosts of 300 planted as clones
   (sets of 2 to 4) and full sibships (3 to 8), each set the nearest
   hosts to a seed host; K = 1 with related groups, 6,000 + 2,000 sweeps
   thinned by 5, 3 chains (13 to 25 minutes). The Geweke test passes
   (group drift z = 1.25). Over all 12 floored fits:

   | Pairs | 0 to 5 km | 5 to 15 km | 15 to 30 km | 30 km or more |
   |---|---|---|---|---|
   | not kin, no kin planted | 0.44 to 0.68 | 0.20 to 0.39 | 0.01 to 0.20 | 0.03 or less |
   | not kin, kin planted | 0.20 to 0.63 | 0.13 to 0.32 | 0.01 to 0.15 | 0.02 or less |
   | planted clones | 1.00 | | | |
   | planted full sibships | 0.97 to 1.00 | | | |

   (mean `post_related`; ranges over frame and dense site or rest).
   Group drift sits on the floor, 0.40 to 0.41, in every fit; the
   unfloored fit of replicate 1 puts it at 0.26 with the same pattern.
   COI improves (mean absolute error 0.06 to 0.10, against 0.13 to 0.15
   without groups). Kin are found; so is background drift, in groups of
   15 to 35 carriers. The floor cannot work: a higher group drift makes
   a group's table freer, not tighter. The group table is a Dirichlet
   draw summed out, a Pólya urn in which a founder starts a fresh line
   with chance θ / (θ + n); that is a Dirichlet process, infinitely many
   parents, and a large group follows its own counts at any F. Zambezi at
   K = 1 (interpreted, not gated): group drift 0.60 to 0.62 with the floor
   and without, the floor never binding; the same groups (24, 23, 17, 16
   and 12 carriers) and 1,210 pairs above 0.5 either way.
1b. **Kin as a few parents (proposed, 2026-10-31).** A related group has
   M parent genomes, each drawn from its population's (or site's) table;
   each clone of the group takes, at each locus, one parent's allele,
   chosen uniformly, and the founder mismatch (rate η) replaces it with a
   fresh draw. M = 2 is a full sibship, and also an inbred lineage, since
   crosses within a lineage keep its two founders' alleles; each outcross
   adds a parent, so M = 3 holds half-sibships, and two members share a
   parent's allele at a locus with chance 1 / M. A group then carries at
   most M alleles a locus, however large, which background drift cannot
   meet without a mismatch for every extra allele. The parents and M are
   summed out exactly: only the alleles a group's founders show, and one
   "other" class, need enumerating (about k^M terms a locus, k the
   alleles shown). This replaces the urn, group drift F and the group
   tables; the posterior of M per group is reported as kin depth.
   Evidence, in R with known founders and no observation error
   (`data-raw/kin_parents/`):

   - `separation.R`: groups drawn on the three landscapes as kin or as
     unrelated strains, scored against the members being unrelated, with
     the landscape's mean table. Under M = 2, every full sibship and
     inbred lineage of 2 to 32 is favoured (median log ratio 9 to 40 a
     member), and no background group of 8 or more from one deme or from
     a deme and its neighbours is (median −11 to −28 a member); 28% of
     unrelated pairs within one deme are favoured, but their total log
     ratio's 95th centile, 3.9, is below the full-sib pairs' 5th, 9.4.
     Under M = 3, 30 to 60% of single-deme background groups are
     favoured; with the deme's own table (a known site) none are. The
     urn at F = 0.2 favours every single-deme background group of 4 or
     more.
   - `group_alleles.R`: distinct founder alleles a locus inside the
     fitted groups. Background groups show more as they grow: 1.5 for two
     clones, 3.9 to 4.3 for 17 or more (6.2 to 6.7 at the worst locus).
     Groups wholly of planted kin show 1.3 to 2.3. Zambezi's groups show
     1.3 to 2.1 at every size up to 17 or more clones (4.7 at the worst
     locus), as kin of two or so founders would (interpreted, not gated).

   Open: M = 3 needs known sites to keep background out; parent-offspring
   pairs (a sampled parent is not a draw of the law); unequal parental
   shares in old inbred lineages; linked loci. Gate as step 1's.

   **Built (2026-11-01, `group_parents`), and fails the gate, as does
   every variant tried on it (2026-11-01 to 2026-11-05).** All on
   replicate 1 of `planted_kin.R`, both frames, with no kin and with kin
   planted, as step 1's fits but run on CoreHPC (`planted_kin_slurm.sh`;
   the floor argument's suffixes select each setting). Mean
   `post_related`, ranges over frame and dense site or rest; η is the
   posterior founder mismatch rate:

   | Setting | not kin, 0 to 5 km, no kin planted | not kin, 5 to 15 km | planted clones | planted full sibships | COI, mean absolute error | η |
   |---|---|---|---|---|---|---|
   | urn, floor 0.4 (step 1) | 0.46 to 0.70 | 0.07 to 0.44 | 1.00 | 0.98 to 1.00 | 0.06 to 0.10 | |
   | two parents | 0.47 to 0.53 | 0.11 to 0.35 | 1.00 | 0.99 | 0.06 to 0.10 | 0.21 to 0.36 |
   | two parents, η ~ Beta(1, 500) | 0.35 to 0.44 | 0.06 to 0.24 | 1.00 | 0.98 to 0.99 | 0.07 to 0.10 | 0.09 to 0.26 |
   | two parents, η ~ Beta(1, 10⁵) | 0.11 to 0.27 | 0.03 to 0.07 | 1.00 | 0.98 to 0.99 | 0.09 to 0.12 | 10⁻⁵ |
   | two parents, `single_carrier_exact` | 0.52 to 0.54 | 0.08 to 0.36 | 1.00 | 0.99 | 0.06 to 0.10 | 0.40 to 0.46 |
   | two parents, η ~ Beta(1, 10⁵), ξ ~ Beta(1, 99) | 0.10 to 0.24 | 0.02 to 0.07 | 1.00 | 0.98 | 0.09 to 0.12 | |
   | two parents, η ~ Beta(1, 10⁵), ξ ~ Beta(1, 999) | 0.07 to 0.19 | 0.02 to 0.05 | 1.00 | 0.97 to 0.98 | 0.10 to 0.13 | |

   - **The founder mismatch was the first leak.** At η 0.2 to 0.4 a
     clone of a group may differ from both parents at a fifth of its loci
     or more, so two parents no longer bound what a group shows. Holding
     η near zero (Beta(1, 10⁵)) halves the false kin and keeps the kin;
     every later setting but `single_carrier_exact` holds η so, and it
     is the default with `group_parents` since 2026-11-05.
   - **`single_carrier_exact`** (a clone carried by one host is that
     host's strain, with no mismatch; the shared-clone moves pass the
     exact-enumeration probe and Geweke with it) moves the leak into false
     shared clones: η rises to 0.40 to 0.46 and dozens of clones are
     carried by 2 to 11 hosts. Not kept; the code is on the branch
     `single-carrier-exact` (65f39df).
   - **The joining rate ξ** falls from 0.86 (Beta(1, 1)) to 0.57
     (Beta(1, 99)) and 0.09 (Beta(1, 999)), and false kin by about a
     quarter. The false pairs are joined by groups, not by shared clones
     (0 to 5 km, even frame, no kin: 0.19 to 0.25 by any route, 0.004 to
     0.015 by a shared clone), and at ξ 0.09 a landscape with no kin still
     holds about 38 groups of 2 or more clones, median 3. The prior is
     not the bottleneck: the data pay for each join.
   - **Known sites** (`population_labels`, sites of b x b demes; two
     parents, η ~ Beta(1, 10⁵), ξ ~ Beta(1, 1)):

     | Sites | Hosts a site | not kin, 0 to 5 km, no kin planted | planted clones | planted full sibships | COI |
     |---|---|---|---|---|---|
     | none (K = 1) | 300 | 0.11 to 0.27 | 1.00 | 0.98 to 0.99 | 0.09 to 0.12 |
     | 5 x 5 (4 sites) | about 75 | 0.07 to 0.14 | 0.6 to 1.0 | 0.92 to 0.98 | 0.10 to 0.14 |
     | 2 x 2 (25) | about 12 | 0.00 to 0.03 | 0.8 to 1.0 | 0.58 to 0.66 | 0.12 to 0.16 |
     | the deme (100) | about 3 | 0.00 | 0.4 to 0.5 | 0.00 to 0.02 | 0.17 to 0.24 |

     Small sites take out the false kin and the kin with them: the
     planted kin are neighbours, and a site's table fitted to its few
     hosts explains the alleles they share.
   - **150 loci** (`NUM_LOCI=150`; the landscape's first 26 loci are the
     26 above). With known founders (`separation.R` on the 150-locus
     landscape, pooled table, M = 2), full-sib pairs' 5th centile rises
     from 9.4 to 89 and unrelated same-deme pairs' 95th from 3.9 to 11
     (maximum 23); half-sib pairs' 5th centile is 22. The fits:

     | Setting, 150 loci | not kin, 0 to 5 km, no kin planted | planted clones | planted full sibships | COI |
     |---|---|---|---|---|
     | K = 1 | 0.05 to 0.32 | 1.00 | 1.00 | 0.03 |
     | K = 1, ξ ~ Beta(1, 99) or Beta(1, 999) | 0.05 to 0.33 | 1.00 | 1.00 | 0.02 to 0.03 |
     | 2 x 2 sites | 0.03 to 0.19 | 0.6 to 1.0 | 0.52 to 0.87 | 0.03 to 0.05 |
     | the deme | 0.00 | 0.5 to 0.6 | 0.19 to 0.79 | 0.06 to 0.09 |

     COI is three to four times better and kin are sharper, but the
     false kin stay. Joining costs a few log units whatever the gap
     between kin and background, and the background's own pair evidence
     grows with the loci too.

   **Reading.** The false kin are structure finer than the model's
   frequency tables. At K = 1 local drift has no table and groups take
   it. With a table a site, drift within a site goes the same way, and
   more loci make it visible: 2 x 2 sites hold false kin to 0.00 to 0.03
   at 26 loci and 0.03 to 0.19 at 150, where the drift among a block's
   four demes is resolved. With a table for every few hosts the tables
   take the kin. No prior on the groups fixes this; the background has
   to resolve drift at the scale it happens without a free table for each
   handful of hosts. That is step 4. Half-siblings and M = 3 wait on it.
2. **A kin-rate summary**: `post_related` by distance, time lag, site, or
   a user covariate. Built (2026-10-31): `summarize_kin_rates()`
   (`R/kin_rates.R`) bins pairs by `coordinates` (kilometres), `dates`,
   `sites` (same site, or the site pair) and `pair_covariates` (a data
   frame of pairs or a function of the pair), crossed. Each bin's rate is
   taken at every recorded step from the per-step relatedness that
   `post_related` averages (`related_at_step()`), and its interval is
   quantiles over the steps, pooling chains. Pairs with a missing
   covariate or one outside the breaks are dropped and listed. Until step
   1 lands, its rates carry the groups' false positives.
3. **Known sampling units as populations** (`population_labels`): labels
   fixed to sites or clinics, with no label moves or split-merge, so there
   is no partition prior to tile with. Dense sampling at a site then
   sharpens its drift estimate rather than adding populations. **Built
   (2026-10-31).** A `fixed_labels` sampler flag stops every move that
   changes a label (the label pass, split-merge, the clone-group label
   move, the group exchange). The mixing weights are not sampled: they
   and their Dirichlet prior leave the target, and the fit records each
   site's share of the samples in their place. Groups and clones stay
   within a site, as within a population, and `post_related` drops the
   population route, since sharing a site is not kinship. Recovery
   (`data-raw/site_labels/`, 5 seeds; sites of 100, 10, 10 and 10 samples
   at drift 0.25, 0.05, 0.10, 0.05; 24 loci of 6 alleles): 19 of 20 drift
   intervals hold the truth, all 5 for the large site; the ancestral
   table's error (half L1) is 0.12, against 0.28 for the sample-weighted
   mean of the true site tables and 0.27 for a K = 1 fit, on every seed.
   With an ancestral table more peaked than the flat Dirichlet prior
   (one drawn at drift 0.5 from it), four sites do not outweigh the
   prior: the ancestral table shrinks towards uniform, every site's
   drift is inflated (0.05 read as 0.11 to 0.22), and the K = 1 table
   is nearer the truth. A prior on the ancestral table matters with few
   sites; it stays parked (status, "Parked").
4. **Covariance among sites decaying with distance**: an independent
   logistic-normal field for each locus and allele, all sharing one kernel
   whose variance and length give the isolation-by-distance curve, in
   place of one neutral score. Each allele's field variance is scaled by
   1 / (p(1 − p)) at its ancestral frequency, so that the field's drift
   doesn't depend on frequency, as in the F-model, and the kernel reads
   as F by distance. **Next (2026-11-05)**: step 1b's results make it
   the background kin need, ahead of any survey data set (the coordinates
   tier, and the first tier's only route to kin without false kin on
   isolation by distance). It needs `spatial` and `clone_sharing` to run
   together, which they don't yet. Gate as step 1's, on the 26- and
   150-locus landscapes.

   Built in two stages (decided with the user, 2026-11-05). Stage 1, the
   upper bound: per-site tables for related groups, then a fit with the
   true deme tables fixed, which shows whether kin come out clean when the
   background is right; if they don't, no fitted background can help and
   the kin law is the next suspect. Stage 2: the field itself, only if
   stage 1 passes.

   **Origins (built 2026-11-05, `free_origin`).** With known sites and the
   parent law, each related group has an origin, a site drawn uniformly
   (prior 1 / D for each group, and for each clone outside the group
   process while groups are held), and its parents come from the origin's
   table whatever sites its carriers are at. An origin among the group's
   carriers' sites was the first plan; its prior depends on the carriers,
   so every join and leave would change it and the slot move would rescore
   every candidate group under the joining host's table. A free origin
   leaves the slot move as it was: a candidate clone may be any clone, and
   a new clone's or new group's weight sums over the origins, one of which
   is then drawn. A Gibbs step on each group's origin runs each sweep;
   the clone split-merge stays within one origin. `clone_population` holds
   the origin, and fits record it as `clone_origin`. `site_freqs` fixes the
   sites' tables, for the upper bound. The exact-enumeration probe, its
   states carrying their origins, passes for every clone move with groups
   held and active (test-free-origin.R); with distinct site tables, a
   uniform origin draw in place of the conditional fails every move that
   draws one at p near 0.

   **Stage 1 results (2026-11-06, replicate 1).** The upper bound passes.
   With the true deme tables fixed and free origins (`p2b100000os1t`), no
   pair that is not planted kin has a mean `post_related` above 0.001 at
   any distance, in either frame, at 26 or 150 loci, where K = 1 gives
   0.23 to 0.30 within 5 km at 26 loci and 0.25 to 0.32 at 150. Planted kin
   are kept: at 150 loci clones 0.90 to 1.00 and siblings 0.97 to 1.00; at
   26 loci clones 0.97 to 1.00 and siblings 0.94 (even) and 0.74 (uneven).
   So kin come out clean when the background is right, and the false kin
   at K = 1 are the background's, not the kin law's. Two further fits
   separate the pieces:
   - **Origin tied to the carriers' site** (true tables, `p2b100000s1t`):
     no false kin, but kin are lost (clones 0.40 to 0.56, siblings 0.07
     to 0.21). Planted kin sit a median 5 to 7 km apart, mostly in
     neighbouring demes, and a group tied to one site can't hold them.
     The free origin is what keeps them.
   - **Free origin, deme tables fitted** (`p2b100000os1`, 26 loci): false
     kin within 5 km at most 0.013, clones 1.00, siblings 0.86 (even) and
     0.57 (uneven). With three hosts a deme, 100 fitted tables are noisy
     and siblings pay for it, the uneven frame's thin demes most.
   COI is worse with site tables, the true ones included: mean absolute
   error 0.14 to 0.18 against 0.09 to 0.12 at K = 1 (26 loci), 0.04 to
   0.05 against 0.03 (150 loci). Not yet explained; check it in stage 2.
   Free origins cost 20 to 30 minutes a fit with fixed tables, 54 to 108
   with fitted ones (26 loci; K = 1 takes about 140). Stage 2, the field,
   goes ahead: it should give the fitted-table fit's clean background
   without needing the demes known, and pool the thin sites' tables.

   **The field (built 2026-11-06, `site_field`).** Built on known sites
   rather than on each sample's coordinates: the sites are the sampled
   locations (any grouping the user has), the free origins and the parent
   law already run on them, and only the prior on the sites' tables
   changes. Site d's table is softmax(log anc + g(d)), each locus and
   allele's g an independent Gaussian process across the sites with
   covariance s R, R = (1 − nugget) exp(−dist / length) + nugget I. The
   scale is s = variance / a at the allele's ancestral frequency a, the
   delta method's match through the softmax to the F-model's
   Var p = F p (1 − p), so the variance reads as F at distance 0 (amended
   2026-11-18, model review D1: it was variance (1 − a) / a, the delta
   method on log p without the softmax's renormalisation, which gave half
   the F-model's variance at two equal alleles); a is floored at 0.01 in the scale,
   since at a = 1e-4 the delta method gives a log-scale s.d. of 100
   √variance and leaves a rare allele's site frequencies free. Variance and
   nugget are uniform, length log-uniform from half the shortest site
   distance to twice the longest, the ancestral table flat Dirichlet.
   (Step 4 above named 1 / (p (1 − p)), the logit scale's factor; on the
   log scale the factor is (1 − p) / p.) The nugget is a site's own drift:
   with three hosts a deme, local drift is real and an exponential kernel
   alone would have to shorten its length to carry it. Moves: a random
   walk on g at one site, rescored in O(sites) from cached R⁻¹g; a
   Crank-Nicolson step on each locus and allele's whole field; each
   hyperparameter twice, with g held (prior only) and with the whitened
   field held (the tables move); the ancestral table twice, with the
   tables held and with g held. The sweep-state probe is clean after every
   move, alone and with clone sharing and free origins
   (`test-site-field.R`). The Geweke check (`data-raw/site_field/geweke.R`,
   four chains of 100,000 steps, 4 sites, 3 loci) keeps the prior of the
   variance, length, nugget, an ancestral entry, two sites' entries and
   their squared gap, with and without clone sharing: every |z| < 2 on
   the spread of the chains' means. Gate fits (`planted_kin.R` suffix f:
   p2b100000os1f, deme sites at their hosts' mean coordinates, at 26 and
   150 loci; p2b100000os2f, 2 × 2 blocks, at 26) follow.

   **Stage 2 results (2026-11-07, replicate 1).** The background passes;
   kin pass at 150 loci and with 2 × 2 blocks, and not at deme sites with
   26 loci in the uneven frame.
   - False kin. With deme sites (os1f) the mean `post_related` of pairs
     that are not planted kin is at most 0.001 within 5 km (0.006 at any
     distance) at 26 loci and at most 0.021 at 150, against 0.23 to 0.32 at K = 1. With 2 × 2
     blocks (os2f, 26 loci) it is at most 0.023 within 5 km and at most
     0.011 beyond.
   - Kin. At 150 loci (os1f) clones are 0.96 and 1.00 and siblings 0.98 and
     1.00, as with the true tables. At 26 loci clones are 0.91 and 0.87 and
     siblings 0.88 (even, against 0.94 with the true tables) and 0.33
     (uneven, against 0.74). With 2 × 2 blocks clones are 0.99 and 1.00
     and siblings 0.86 and 0.95, above the true deme tables in the uneven
     frame.
   - Which kin are lost (uneven, planted, 26 loci; the three chains
     agree). One sibship of eight sits in five neighbouring thin demes
     that hold nine hosts in all; it is kept with the true tables (1.00)
     and with the F-model's fitted tables (0.83), and lost under the field
     (0.07): with length near 35 km the field reads the group as a local
     frequency patch over those sites. Two sibships (three and five) in the
     dense deme of 25 hosts are lost at deme sites with every table, the
     true ones included (0.00 to 0.05), and kept with 2 × 2 blocks (1.00);
     why the true tables lose them is not yet explained. Clones of three in
     the dense deme 34 drop to 0.56 under the field alone.
   - The field's posterior. Variance 0.22 to 0.26 at deme sites (0.16 to
     0.18 with blocks), length 32 to 39 km (35 to 49 with blocks), nugget
     0.003 to 0.07 at 26 loci and 0.02 to 0.13 at 150 (higher in the uneven
     frame); the three chains agree in every fit.
   - COI stays worse with site tables: mean absolute error 0.16 to 0.22 at
     deme sites and 0.12 to 0.16 with blocks, against 0.09 to 0.12 at
     K = 1 (26 loci); 0.04 to 0.06 against 0.03 at 150 loci. Still open.
   - Cost: 31 to 65 minutes a fit at deme sites and 28 to 78 with blocks
     (26 loci), 226 to 447 at 150 loci, against about 140 and 1,100 to
     1,400 for K = 1.
   So the field removes the background's false kin without the true
   tables. At 26 loci, sites as fine as the demes let it absorb a sibship
   that fills a few thin neighbouring sites; coarser sites (blocks) keep
   it.

   **Stage 2, replicates 2 and 3 and the 150-locus F-model and blocks
   (2026-11-08).** Replicates 2 and 3 at 26 loci (os1, os1f, os2f; their
   K = 1 baseline is the older `fp2` fit, without the mismatch prior, so
   its false kin run higher than replicate 1's), and os1 and os2f on
   replicate 1 at 150 loci. A kin set counts as lost when its pairs' mean
   `post_related` is below 0.5; there are eight per fit.
   - False kin within 5 km, replicates 1 to 3: os1f 0.000 in every fit,
     os1 at most 0.006, os2f 0.001 to 0.029, against 0.11 to 0.24
     (`p2b100000`) and 0.40 to 0.49 (`fp2`) at K = 1. At 150 loci os1f and
     os1 are at most 0.002, and os2f is 0.107 in the even frame and 0.012
     in the uneven one.
   - Kin sets lost at 26 loci, by replicate (even / uneven): os1f 3/3,
     3/2, 3/3; os1 2/3, 4/2, 5/2; os2f 2/0, 1/1, 1/0; K = 1 none. At 150
     loci os1f loses none, os2f none, and os1 and the true tables one per
     frame (a sibship of three or a clone of two alone in a deme of three
     hosts).
   - Which kin are lost at deme sites. Most fill their deme: a clone of two
     or three, or a sibship of three, that is all or nearly all of a deme
     of three hosts. The site's table then fits their alleles and nothing
     is left for relatedness. The true tables keep these at 26 loci, so
     the fitted tables absorb them. The rest are sibships of three to five
     in the dense deme (25 hosts), lost under every deme-site table,
     including the true ones; still not explained.
   - Site size against loci. Blocks at 150 loci leave false kin in the
     even frame (0.107), where deme sites have none: with that many loci
     the drift between demes inside a block is resolved, and the block's
     table cannot carry it, so deme-mates read as kin. At 26 loci blocks
     are clean enough and keep kin. So sites must be fine enough for the
     drift the loci resolve, and hold many more hosts than a kin set.
   - Origins (replicate 1): at 150 loci the field's origin is 1.7 to
     2.7 km from the true home and the F-model's 1.8 to 2.5, against 3.3 to
     4.0 for the carriers' centroid; blocks 5.2 to 7.8. At 26 loci origins
     are 6.1 to 7.1 km off with fitted tables, worse than the centroid
     (4.2 to 4.8), and 1.8 to 2.5 with the true tables.
   - Prediction at the 21 demes the uneven frame never samples
     (replicate 1): root mean square error 0.101 to 0.103 for the field at
     deme sites and 0.104 to 0.107 with blocks, against 0.113 to 0.117 for
     the nearest site's table and 0.126 to 0.129 for the ancestral table.
     The 90% intervals cover 0.87 to 0.92 of alleles present in the deme
     (0.83 to 0.85 with blocks) and none of those absent from it, about a
     third of entries, since the field is on the log scale.
   - Import scores (replicate 1; held-out hosts scored against the
     posterior mean tables, flagged as imported below 0.05 of mass within
     7 km of the reported site). At 26 loci with the field, hosts moved
     25 km or more are flagged 99 to 100% of the time and locals 2% (even)
     and 16% (uneven); with the F-model's tables locals are flagged 15% and
     27%. At 150 loci locals are flagged 7 to 34% under every fitted table
     and 3 to 17% under the true tables: plugging in the mean tables is
     overconfident at that many loci.
   - Cost at 150 loci: os1 222 to 234 minutes, os1f 271 to 424, os2f 566
     to 611, against 1,233 to 1,353 at K = 1.
   So with free origins and fitted site tables the background's false kin
   are gone in every replicate, and kin are kept when the sites hold many
   more hosts than a kin set and are as fine as the drift the loci
   resolve: blocks at 26 loci, deme sites at 150. Deme sites at 26 loci
   lose two to five kin sets a fit. Next: the dense-deme sibships, the COI
   error, and averaging import scores over table draws.

   **Stage 2, why deme sites lose kin at 26 loci (2026-11-09).** Two
   checks on os1f at deme sites, 26 loci, replicates 1 to 3.
   - Where the lost families sit in the field
     (`data-raw/site_field/absorption_check.R`). At each family's sites
     the field's deviation on the family's alleles is split into a part
     kriged from the other sites, a shared smooth part and the nugget. The
     nugget part is at most 0.06 prior sd. A lost family's total is about
     1.1 sd, against about 1.0 for an unrelated host's own alleles at a
     family-free site of the same size: the field gives a lost family no
     more than it gives any host. What does differ is the chains: one
     keeps a family that another drops.
   - Fits started from the planted kin (`initial_clones`,
     `initial_families`; floor suffix `k` in `planted_kin.R`) against
     fresh fits, same data, three chains each. Fresh fits lose 18 of 48
     kin sets, fits started from kin 11. The lost sets split in two:
     - Seven sets are kept, in all three chains at about 1, when started
       from kin, and lost or held by one chain of three when fresh: four
       clones of three, a sibship of five and two others. The sampler does
       not find these from a fresh start; started there, it keeps them.
       This is mixing.
     - Eleven sets are dropped by every chain from both starts: mostly
       sibships of three or four, set 4 (a sibship of three) in all six
       data sets, and the families spread over two or three demes in
       replicate 1's even frame. Started from the truth, the chains leave
       it. K = 1 and 150 loci keep these sets, so at 26 loci with deme-site
       tables the posterior prefers the site table to a family for them.
       This looked like the model, not the sampler; the review and
       ablation below weaken that (chains sit at 0 or 1 from either start,
       and a kin start can drop a set in burn-in and not re-form it).
   So of the kin deme sites lose at 26 loci, about two fifths is mixing,
   which a joint family/table move or more chains could recover, and
   three fifths the posterior: deme-site tables with few loci leave too
   little for a small sibship to explain. The field's false-kin result
   does not change (0.000 to 0.001 within 5 km from both starts).
   - What holds the mixing sets apart
     (`data-raw/site_field/kin_table_states.R`). The site tables. On the
     family's alleles, the centred log(p / anc) at its sites is, for the
     sibship of five in replicate 2's even frame, 1.61 in fresh draws
     where the family is dropped, 1.26 in fresh draws where it is formed,
     and 1.10 to 1.16 from the kin start; for the clone of three in
     replicate 3's uneven frame, 2.26 to 2.42 fresh (never formed) and
     1.67 to 1.71 from the kin start. Fresh chains form the sibship about
     half the time and drop it again (12 to 17 switches a chain); from
     the kin start no chain drops it. A fresh chain forms the family under
     a table that has taken in its alleles, which leaves the family little
     to explain, and the table moves back only slowly; started from kin,
     the table never takes them in. Founders, COI and the clone rates do
     not differ enough to matter (the fill rate is 0.03 to 0.05 fresh and
     0.05 to 0.06 from kin, as it follows the clone count). The absorption
     check above missed this because it compared lost families with
     unrelated hosts, not with the same family held.
   - Coarser sites and the posterior share. Of the eleven sets every
     deme-site chain drops, the 2 × 2 blocks (os2f) keep seven, every
     uneven-frame one among them; the four they drop too are sibships of
     three or four filling demes of three hosts in the even frame, which
     K = 1 keeps.
   - The move (`kin_table_moves`, `src/kin_tables.cpp`). Metropolis-Hastings
     moves that add or remove a clone's carriers and, at each such
     carrier's site, shift the field at the clone's founder alleles by
     -delta / n_d (added) or +delta / n_d (removed), delta ~ U(0, 2), n_d
     the samples at the site: a carrier joins or leaves a clone; a sample
     gains or drops its own clone in a related group; two samples form a
     clone of their own, or one with two carriers dissolves. The cached
     terms match a fresh rescore (`test-site-field.R`), and the Geweke
     check (`data-raw/site_field/geweke.R ... kin`) keeps the field's
     prior (|z| at most 1.1) and the clone summaries of the run without
     the moves (|z| at most 1.5).
   - Fresh fits with the moves (floor `p2b100000os1fx`, same data and
     seeds). They lose 12 of 48 kin sets, against 18 fresh without the
     moves and 11 from the kin start; false kin within 5 km stay at 0.000
     to 0.001, COI error and minutes are unchanged (36 to 49). Of the
     seven mixing sets, 14 of 21 chain-sets hold them (post_related near
     1), against 3 of 21 without the moves and 21 of 21 from kin; the
     eleven posterior sets stay dropped. The chains still disagree, each
     holding a set at 0 or 1: the moves find more of the kin state but
     rarely, accepting about 1 attempt in 10,000 (carrier 0 to 3e-5,
     member 1e-4 to 2e-4, pair 0 to 2e-4), since partners and clones are
     drawn uniformly and nearly all such pairs are not kin. Next: draw
     partners and clones by the samples' allele sharing in the data, a
     fixed proposal that keeps the move exact.
   - Review and ablation (2026-11-09). A review (Claude Fable 5.2) found
     the moves reversible as written, and pointed out that a kin start
     also skips clone formation (`clone_formation_fraction = 0`): fresh
     fits hold families for the first quarter of burn-in while the field
     runs, so only the tables can take in sibling sharing then. Two more
     sets of six fits: fresh without the formation hold (floor
     `p2b100000os1fn`), and the moves with no table shift
     (`p2b100000os1fx0`, `kin_table_shift = 0`). Kin sets lost of 48:
     fresh 18, kin start 11, moves 12, moves without the shift 12, no
     formation hold 12. Chain-sets holding the seven mixing sets, of 21:
     fresh 3, kin start 21, moves 14, no shift 13, no hold 16; holding
     the other eleven, of 33: fresh 1, kin start 0, moves 2, no shift 2,
     no hold 4. False kin, COI error and minutes do not change. So the
     table shift adds nothing measurable, and dropping the formation hold
     alone does as well as the moves: the hold is most of what kept fresh
     chains from the kin. The gap that is left (16 of 21 against 21 of
     21) is still mixing, chains holding a set at 0 or 1. And the eleven
     sets are not all the posterior's: without the hold some chains keep
     them (set 1 of replicate 1's even frame in two of three).
     Next: no formation hold by default with known sites; with it, the
     moves without the shift and with partners drawn by allele sharing,
     and a move that forms a sibship's group at once.
   - No hold with known sites (2026-11-09). ADR-0014's hold froze free
     labels; ADR-0015 kept it on families alone because without it
     co-family calibration failed at K = 1 (pairs called 0.3 to 0.5 were
     76% one family). With known sites the labels never move, and on the
     planted-kin fits pairs binned by posterior related probability
     (`data-raw/site_field/kin_calibration.R`) show no such lean without
     the hold: every pair called above 0.95 is planted kin in every arm,
     and the middle bins hold few pairs (0.2 to 0.4: 13 pairs, 31% kin
     without the hold; 32 pairs, 81% kin with it, which leans the other
     way). So `clone_formation_fraction` now defaults to 0 with
     `population_labels` and stays 0.25 otherwise, and
     `kin_table_shift` defaults to 0, where the moves rescore only the
     samples whose clones change.
   - Oracle evidence (2026-11-09). A second review (Claude Fable 5.2)
     asked whether the eleven sets lost from the kin start are simply
     beyond the data's power. `data-raw/site_field/oracle_kin_bf.R` takes
     each planted set's log likelihood ratio, kin against unrelated, under
     the true deme tables with no genotyping error, from the members'
     true allele sets (their other strains drawn from their demes). It
     ranges from 2.5 to 239 nats. Every set above 36 nats is kept by every
     kin-start chain; all eleven lost are at or below 36, but so are eight
     kept, and the lost include sibships of three to five at 20 to 35
     nats. Seven of the eleven lie in one deme. Under the true tables
     that is ample evidence; the model does not know the tables, and a
     deme's table is estimated from its three or so hosts, kin included,
     so a one-deme sibship is nearly confounded with its deme's table.
     That fits coarser sites keeping seven of the eleven: the oracle
     bounds the evidence, the model's is less by what the table can take
     in. It does not settle that the eleven are the posterior; Fable's
     cheaper checks for that are fixed true tables (`site_freqs`) from the
     kin start against fresh, and, once a group move exists, the ratio of
     its birth and death acceptance on the planted sets.
   - The sib kind with no hold (2026-11-09). Fable also pointed out that
     no kin move could start a sibship: a pair birth makes one shared
     clone, which a founder mismatch rate held near 0 cannot stretch over
     siblings, and a member birth only adds to a group that exists. The
     sib kind gives two hosts a clone each, the two a new related group of
     their own, each locus's two founders drawn jointly from the group's
     founder mass times both hosts' rows (partners drawn as for the pair
     kind, uniformly). Six fits with the moves, no table shift and no hold
     (floor `p2b100000os1fx0n`, built after the perf merge, run locally):
     11 of 48 sets lost, as from the kin start; chain-sets holding the
     seven mixing sets 20 of 21 (kin start 21, no hold alone 16); the
     other eleven 1 of 33; chain-sets held in all 111 of 144 (kin start
     110). The sib kind accepts 85 to 274 times a chain, the pair kind 5
     to 120, the carrier kind never. Planted-pair calibration is as
     before: pairs called above 0.95 are all kin, pairs under 0.05 are
     0.01% kin, the lowest of the arms. So fresh chains now reach the kin
     state's answer; what is left lost is the same eleven sets the kin
     start drops. Each fit took 10 to 17 minutes on four local cores
     against 37 to 54 on the cluster; the no-hold fit rerun on the new
     build is bit-identical to the cluster's.
   - True tables (2026-11-09). Fits with each deme's table fixed at the
     truth (`site_freqs`), no hold, fresh (`p2b100000os1tn`) and from the
     kin (`p2b100000os1tk`), six of each, 4 minutes a fit. Sets held by a
     majority of chains, of 48: field kin start 37, true-table kin start
     39. Of the eleven sets the field loses from the kin, eight are lost
     from the kin under the true tables too (no more than one chain of
     three holds any): the five weakest (2.5 to 14 nats under the oracle,
     mostly sibships of three in one deme) and three sibships of four and
     five at 23 to 36 nats. They are beyond 26 loci, whatever the tables.
     Three are the field's cost, kept from the kin under the true tables:
     a clone pair across two demes, a sibship across three, and (two
     chains of three) a sibship of five in one deme. True-table fits from
     a fresh start hold 32, losing one-deme clones the true-table kin
     start keeps (three chains against none), because `kin_table_moves`,
     and the sib kind with it, needed the site field.
     `kin_table_moves` now needs only clone sharing; without the site
     field it shifts no table and scores on the tables as they stand
     (`kin_table_shift` still needs the field). Its state probe at K = 1,
     at K = 3 with free labels, and at known sites with free origins is
     clean, and a 12-chain Geweke check at K = 1 with families has every
     |z| below 1.5. True-table fits from a fresh start with the moves and
     no hold (p2b100000os1tx0n) hold 41 of 48 sets, against 32 without
     the moves and 39 from the kin, in about 5 minutes a fit against 4.
     Every set the kin start holds they hold, bar a sibship of four in one
     deme (22.7 nats, one chain of three from the kin). They lose the
     five weakest (2.5 to 14 nats) and, unlike the fresh fits without the
     moves (two chains of three), a sibship of three in one deme at 20.7
     nats. So under true tables the sampler finds what the data hold from
     a fresh start; the field's three losses are its own. The moves are
     now on by default with clone sharing (`kin_table_moves = TRUE`).
   - Partner lists (2026-11-15, `kin_neighbours`, `src/kin_neighbours.cpp`).
     Uniform draws propose kin about once in the sample count, so on the
     2,585 Namibia samples the chains split on 1,840 kin pairs. Each
     sample now has a fixed list of its likeliest kin by an allele-sharing
     score of the data alone, and the kin moves draw half their partners,
     clones and groups through it; the lists depend only on the data, so
     the moves stay exact (Geweke at K = 1 and K = 3 clean, a planted
     error caught). A list of 20 holds a kin partner about one draw in
     three on Namibia, and on Zambezi it raised kin acceptance 2 to 8
     times, but four chains there agreed less within 4,000 sweeps (clone
     count R-hat 1.29 against 1.05). On planted kin under the field
     (p2b100000os1fx0n) lists of 20 held 35 of 48 sets against 38
     uniformly, with 6 false kin pairs against 3; every set that changed
     went against the lists. The lists stay as an option, off by default
     (`kin_neighbours = 0`), until a fit at Namibia's scale shows a gain.
     On continuous measures (`data-raw/sampling_frame/kin_neighbours_scale.R`:
     mean post_related over planted pairs, expected false kin pairs, chain
     spread), the arms are level at 300 hosts and again at 1,000 (24
     planted sets, six data sets, field and true tables): paired
     differences in planted-pair post_related within 0.005 and in expected
     false kin pairs within 0.04, for 1.2 to 1.7 a fit. Chains agree on the
     planted pairs to within 0.03 in both arms, so at 1,000 hosts uniform
     draws already mix; the lists only add kin-move acceptances (1.4 to 1.8
     times) and, under the field, an eighth more run time. Sibships are
     recovered less at 1,000 hosts than at 300 in both arms and under true
     tables too (mean post_related 0.76 against 0.89), so that loss is
     the posterior's or the loci's, not the proposal's.
5. **Groups centred on the background** at their carriers' locations, so
   that kin pairs by distance give a recent-connectivity curve alongside
   the background one.
6. **A descent share for each clone of a related group (proposed,
   2026-11-16).** Two clones are now the same clone, clones of one group
   (two shared parents) or unrelated, and a group's clones are all in or
   all out. A relative in between has no description, and chains take
   either side and keep it.

   - **The case (Namibia, interpreted, not gated).** Four chains of the
     known-sites fit of all 2,585 samples agree on COI by district, on
     kin by distance and on F_ST (`data-raw/real_data/chain_interpretation.R`),
     and split on one related group
     (`data-raw/real_data/kin_trace.R`). Every chain holds a group of 26
     hosts centred on Zambezi (21 there, 5 at Andara) and a cluster of 16
     centred on Nyangana, 14 of them carrying one clone. Three chains
     hold the two as one group of 42 hosts and one chain as two groups,
     at every one of 800 recorded steps, with the partner lists and
     without; kin pairs between Nyangana and Zambezi are 456 to 678 a
     step in the three and 218 to 390 in the one. The Nyangana clone's
     founders are among the Zambezi group's parents' alleles at 19 of 26
     loci, against 9 to 10 expected of an unrelated strain and 26 of a
     member. Given those parents, that pattern has log-likelihood about
     −30 unrelated, −30 as a member (at the parent mismatch rate, 0.02)
     and −15 at a descent share of 0.59 (95% interval 0.33 to 0.79): the
     two readings the model has are level, and both are 15 below the
     one it lacks.
   - **The proposal.** Each clone of a related group has a descent share
     κ: at each locus it takes one of its group's parents' alleles with
     probability κ, and otherwise an allele drawn from the table of an
     origin of its own. κ = 1 is a member as now; κ near 1/2 is the
     offspring of a member and an outsider; κ = 0 is a clone outside the
     group, so leaving a group is the limit of a continuous change. Two
     clones of one group are related by κ₁κ₂ / 2. κ is one less the
     parent mismatch rate (`parent_mismatch_rate`, 0.02 for every clone
     now), made each clone's own, so the sum over the parents is the
     size it is now.
   - **κ is summed out where membership is scored, not floored.** The
     chance of a clone's founder at a locus is linear in κ, so a grid
     sums κ out as the parents are summed out, and joining or leaving
     compares the summed evidence. With κ uniform on (0, 1), what a
     panel can resolve then sets the weakest relative the model calls,
     with no floor computed from the panel. One clone against two known
     parents, 100 to 1 prior odds against
     (`data-raw/sampling_frame/descent_share_evidence.R`):

     | Panel | Unrelated | κ = 0.5 | Smallest κ called half the time |
     |---|---|---|---|
     | 12 loci like Namibia's | 4 to 1 against | 7 to 1 for | 0.75 |
     | 26 | 5 to 1 against | 45 to 1 for | 0.55 |
     | 100 | 9 to 1 against | 10⁷ to 1 for | 0.30 |
     | 26 SNPs, minor allele 0.3 | 2 to 1 against | even | none, even at κ = 1 |

     The thresholds match three standard deviations of κ from the
     Fisher information (0.75, 0.45 and 0.26), which itself matches the
     100 polyallelic or 200 biallelic markers Taylor et al. (2019,
     doi:10.1534/genetics.119.302120) give for an error under 0.1. So
     "kin means clones and full siblings" stays what is reported as
     close kin, a threshold on relatedness applied after the fit, and
     what the model may call a relative follows the panel.
   - **Learned, not fixed:** the share of a group's clones with κ below
     1 and κ's distribution among them, as the family joining rate is.
     **Open:** κ's prior (uniform, or weighted to 1/2 and 1/4 as
     outcrosses, with or without a point mass at 1); how `post_related`
     reports a pair related by κ₁κ₂ / 2.
   - **The risk is step 1b's.** There η was learned, rose to 0.1 to
     0.36 and let groups hold background drift. A learned share of
     partial members can do the same wherever the site field misses
     structure, and nothing but the gate guards it.
   - **Gate, on simulations.** (a) No kin planted
     (`planted_kin.R`, both frames): no more false close kin than now.
     (b) Planted clones and full sibships: recovered as now. (c)
     Lineage pairs planted with a known descent share
     (`data-raw/sampling_frame/half_relatives.R`: a lineage of 20
     hosts and 6 clones from two parents, and 100 km away a cluster of
     12 hosts whose clone takes the lineage's parents' alleles at a
     share of its loci, 0 to 1): chains agree at every share and κ's
     interval holds the truth. (b) and (c) at 26 loci and at 100. The
     state probe and a Geweke check, as for any move. First, (c) on
     the model as it stands, to see whether the split reproduces.
   - **The model as it stands, on (c) (2026-11-16).** 15 fits (3
     replicates, shares 0, 0.25, 0.5, 0.75 and 1; 4 chains, 6,000 +
     2,000 sweeps, 22 to 28 minutes), each with two lineage pairs. Mean
     `post_related` between the cluster's hosts and the lineage's, by
     chain (24 chains a share):

     | Share | Loci in the parents' alleles | Above 0.5 | 0.1 to 0.5 | Below 0.1 | Chains that move |
     |---|---|---|---|---|---|
     | 0 | 3.8 | 0 | 0 | 24 | 0 |
     | 0.25 | 9.5 | 0 | 0 | 24 | 0 |
     | 0.5 | 15 | 0 | 0 | 24 | 0 |
     | 0.75 | 20 | 11 | 10 | 3 | 7 |
     | 1 | 26 | 24 | 0 | 0 | 0 |

     (a chain moves if quarters of its run differ by 0.3 or more).
     Within the lineage and within the cluster it is 1.00 in every
     chain, and false kin pairs are 0.3 to 1.9 a fit. So a half relative
     is called unrelated in every chain, at 0.000, with nothing to show
     the doubt; at 0.75 the chains scatter from 0.00 to 1.00, and one
     lineage pair repeats Namibia's split, three chains at 0.98 to 1.00
     and one at 0.00 through the whole run. The split and the missing
     description are one fault: the model has no reading between the
     two.
   - **Built (2026-11-16, `descent_share`). On by default with the parent
     law from the same day, decided with the user on the gate below
     (`descent_share = FALSE` holds every clone at a member's share, and
     the chains are then bit-identical in all 18 configurations of
     `data-raw/profiling/bit_identity.R`). The summaries read the shares
     (below).** Each clone has a level: a
     member (share 1 − `parent_mismatch_rate`) or one of
     `descent_share_levels` shares (9 by default, 0.1 to 0.9; 19 as first
     built). A clone in a group is a member with chance 1 − ω and at
     each share with ω over their number; ω, the partial members' share of the clones
     in groups, has a Beta prior (1, 9 by default) and a Gibbs step. The
     parents' sum takes each founder's share
     (`UrnFounderLaw::collapsed_log_mass`, checked against the sum over
     every tuple of parents' alleles). The level is summed out wherever a
     clone's group is drawn (the family Gibbs step and the slot move's new
     clone) and drawn after it; the founders' step reads it. The kin
     moves and the clone split-merge make and remove members only, and
     leave partial members to those two steps. Needs
     `kin_table_shift = 0`.
   - **A partial member's other alleles are the mean table's.** Drawn
     from its group's origin's table, as a member's rare mismatch is, a
     planted share of 0.5 read as 0.35 to 0.40 on (c)'s data (0.28 in a
     fit): the parents' own alleles are common at their origin, so chance
     matches eat the share. Against the cluster's own deme's table it
     reads 0.46 to 0.54, and against the mean of the sites' tables 0.44
     to 0.51. So with free origins a partial member's other alleles are
     drawn from the mean over the sites of their tables: the outsider
     may be from anywhere, and no clone needs a second origin. A group
     with a partial member then reads every site's table, which the
     table moves' founder terms now allow for. Without free origins the
     group's table serves.
   - **Checks.** The state probe is clean at K = 1, at sites with free
     origins and under the site field. Geweke (12 chains of 20,000 sweeps
     from exact starts, K = 1, two parents, ω ~ Beta(2, 3)): every |z| at
     or below 1.66, the partial members' number, shares and rate among
     them; a 10% error planted in a partial level's weight gives |z| up
     to 36. At nine levels, runs of 12 to 48 chains put the clones and
     the partial members 2% under the prior at z = −2.6 to −2.9 with all
     the kin moves or their carrier kind alone, and within 1 with any
     one of four other moves left out, which no one move's fault would
     do; 192 chains from one set of starts settle it (300,000 prior
     draws): with descent shares every count is within 0.3% and |z| 0.9
     (clones −0.2, partial members −0.5), as without them (within 1.7).
     The partial members' rate alone sits at 0.3991 in every run against
     its prior mean of 0.4 (z = −2.2 at 192 chains): open, 0.2%. With free origins, where the mean table enters, the field's
     own check (`data-raw/site_field/geweke.R descent`, partial members
     common): two sets of 64 chains of 100,000 sweeps against 400,000
     prior draws, seven field summaries each. The first set's field
     variance was at z = +2.6, and the same seeds without descent shares
     at −2.9; with fresh seeds they are −0.1 and −0.4, and pooled +1.6
     and −2.0, every other summary within 2 in both. So neither offset
     repeats, and the two modes do not differ; the check's 20,000 prior
     draws are too few to read it at this size (`SEED_OFF` pools runs).
   - **A share matters only among two or more clones (2026-11-16).** As
     first built, a partial member alone in its group drew from its
     origin's table at its share and the mean table otherwise, so a new
     group's weight summed its level with its origin: 20 levels at every
     site for every clone the slot move considered, most of that move's
     time. Now a clone alone in its group draws from its origin's table at
     any level, and a new group costs what it does without descent shares.
     The parents' sum for one founder with a share is then not its table
     mass, so wherever groups are weighed against each other (the family
     step, the slot move's new clone, the split-merge's placing) joining a
     group of one partial member takes the ratio of the two
     (`lone_partial_log_ratio`).
   - **Cost (2026-11-16).** A sweep of one chain on (c)'s data (300 hosts,
     100 sites, the field): 192 ms without descent shares, 355 ms as
     first built, 195 ms now. The rest came from the table moves, which
     rescored every group with a partial member at each of their 26,000
     proposals a sweep: such a group's sum over its parents is now kept
     with the partial members' mean-table masses left open
     (`UrnFounderLaw::open_fresh`), and a proposal at one site moves each
     mean by that site's change. Members are counted by allele in the
     sum, as without shares, and the mean table is taken once a move.
     On Zambezi (457 samples, about 95 related groups, 173 clones) that
     left 41% more a sweep, in the slot move and the family step, which
     weigh a clone against every group at every level: the levels'
     products now run together in linear space with one log for their
     sum, and the slot move takes each site's row mass once, which leaves
     19%. The shares are now 0.1 to 0.9 (`descent_share_levels = 9`), not
     0.05 to 0.95: 26 loci resolve a share to about 0.15, and each level
     is a product over the loci for every clone and group.
   - **The exact probe (`test-descent-share.R`).** `clone_slot_probe`
     enumerates every clone state with every clone's level and every
     group's origin, scored from the model's definition, at two sites
     with distinct tables: the chain's joint agrees with it over 88,873
     states (and 1.45 million at a larger setting) to 1e-6, and the slot
     move, the founders' step, the family step, the split-merge and all
     four together each leave it (chi-squared p 0.34 to 0.83). It caught
     the founders' step still mixing in the mean table for a partial
     member alone (p 0.016 before the fix).
   - **The gate (2026-11-16, 8bbf767: nine levels; the fits of 7c2555d,
     19 levels, read the same).** Close kin is relatedness 0.3 or more at
     a step (`data-raw/sampling_frame/descent_relatedness.R`): a member
     with a member is 0.48, with a half relative 0.25.

     (a) No kin planted, and (b) clones and full sibships planted
     (`descent_gate.R`; six fits each, means a fit):

     | | no kin, without | no kin, with | kin, without | kin, with |
     |---|---|---|---|---|
     | false close kin pairs | 0.08 | 0.10 | 1.38 | 1.39 |
     | false pairs in one group | 0.08 | 0.11 | 1.38 | 3.37 |
     | planted clone pairs, close | | | 0.958 | 0.937 |
     | planted sibship pairs, close | | | 0.874 | 0.881 |
     | partial members a step | 0 | 0.07 | 0 | 0.43 |
     | COI mean absolute error | 0.189 | 0.186 | 0.169 | 0.168 |
     | minutes | 15.7 | 17.3 | 18.9 | 20.5 |

     Both pass: no more false close kin, the planted kin kept (the
     clones' 0.02 is within six fits' spread; 7c2555d's were 0.968).

     (c) Lineage pairs at a planted share (`half_relatives.R`; 24 chains
     a share; relatedness between the cluster's hosts and the lineage's):

     | Share | True | Linked, without | Linked, with | Read | Share when linked | Lineage pairs split, of 6 |
     |---|---|---|---|---|---|---|
     | 0 | 0 | 0 | 4 | 0.009 | 0.12 | 0 |
     | 0.25 | 0.12 | 0 | 8 | 0.044 | 0.22 | 0 |
     | 0.5 | 0.24 | 0 | 18 | 0.173 | 0.43 | 2 |
     | 0.75 | 0.37 | 11 | 23 | 0.323 | 0.69 | 1 |
     | 1 | 0.49 | 24 | 24 | 0.480 | 0.98 | 0 |

     (linked: in one related group at more than half a chain's steps).
     A half relative is found by 18 chains of 24 where none found it, at
     a share of 0.43, and a three-quarter one by 23; a quarter is not
     resolved at 26 loci, and an unrelated cluster is linked at a share
     near 0.1 in 4 chains, never as close kin. False close kin pairs are
     0.9 to 1.9 a fit, as without descent shares; false pairs in one
     group are 20 to 72 at shares 0 to 0.5 (one weak partial member of a
     lineage of 20 hosts is 20 pairs) and 4 to 9 above. Fits took 24 to
     25 minutes against 22 to 28. Not passed: chains don't all agree at
     0.5 and 0.75 (three and one of 24 keep the clusters apart all
     run), so the relatedness read is under the truth; a chain that
     starts with two groups apart needs a move that joins whole groups.
   - **The summaries read the shares (2026-11-16).**
     `summarize_shared_clones()` gives each pair its shared descent
     (`post_shared_descent`): 1 for a shared clone; for clones of one
     group, the product of their shares times the chance that the
     parents' alleles they take are one. `post_related` is shared descent
     of `min_shared_descent` (0.3) or more, so a weak partial member no
     longer counts; `summarize_kin_rates()` follows. The gate above took
     that chance as a half (unrelated parents). The summary adds the
     group's parent likeness h, (1 + h) / 2: the fit sums the parents out
     as unrelated, so h is read afterwards, per group and step, as the
     mixture weight that best fits the group's founders over the loci
     (parents one genome, or two). An inbred lineage's members then share
     more than a half, which the half rule could not say.

     Checked on two planted-kin data sets fitted on 32505c9
     (`data-raw/sampling_frame/summary_gate.R`), with Dcifer on the same
     data (`dcifer_on_planted.R`; COI and frequencies from a
     one-population fit, as on the real data):

     | | half rule | with parent likeness | Dcifer |
     |---|---|---|---|
     | false related pairs a fit | 1.00 | 1.02 | 363 significant |
     | planted clone pairs, related | 0.954 | 0.954 | 1.00 |
     | planted sibship pairs, related | 0.912 | 0.912 | 0.952 |
     | sibship pairs' shared descent, when held (truth 0.5) | 0.48 | 0.50, 0.54 | 0.66 |

     So the likeness adds no false related pairs and keeps the same kin.
     It reads a little high in a small group (h is bounded below at 0):
     0.52 on average for 0.5. Dcifer reads the same siblings at 0.66,
     and calls 317 and 409 pairs that aren't planted kin significant,
     nearly all of them neighbours: 9% and 3.5% of pairs within 15 km
     against 0.02% and 0.07% beyond 30 km, at an estimate near 0.6. Its
     frequencies are the pooled population's, so the landscape's drift
     reads as relatedness, the false kin this ADR began with.

     On Zambezi (interpreted, not a gate; `data-raw/real_data/
     descent_plots.R`, `descent_vs_dcifer.R`): the fit with descent
     shares has 4 pairs the chains split on, against 46 without, 19 to
     28 partial members among 175 clones, and a log-likelihood R-hat of
     1.02; the site field's variance still has 1.47. Pairs related
     without a shared clone (583) have shared descent 0.61 (0.49 under
     the half rule) where Dcifer's median is 0.85; of Dcifer's
     significant pairs at 0.5 to 0.9, 79% are related (68% under the
     half rule); over the 1,282 pairs either flags the two correlate at
     0.80 (0.74). Dcifer's higher reading there is in the direction and
     about the size of its excess on the simulated siblings. What
     remains different in kind: every pair of members of one group has
     the group's one value, where Dcifer's estimates of the same pairs
     run from 0.3 to 1.
   - **A first look (one replicate, 1,500 + 500 sweeps, 4 chains).**
     Planted share 0.75: the cluster's clone is in the lineage's group at
     0.99 of steps or more in every chain, at a share of 0.67 to 0.72.
     Planted share 0.5: in six of eight chains and lineage pairs, at 0.41
     to 0.49. Without descent shares no chain of 24 linked a half
     relative. The gate is not run yet.
   - **Precedents.** Pv3Rs (the model of Taylor et al. 2019,
     doi:10.1038/s41467-019-13412-x) takes parasites as clones, siblings
     or strangers, and the package's README notes that half siblings are
     then misclassified. conStruct (Bradburd et al. 2018,
     doi:10.1534/genetics.118.301333) and SpaceMix (Bradburd et al.
     2016, doi:10.1371/journal.pgen.1005703) put continuous shares on
     discrete layers, one level up. MalKinID (Wong et al. 2024,
     doi:10.1093/genetics/iyae197) tells eleven genealogical classes
     apart, from segment lengths that 26 unlinked loci don't have.
7. **Unlabelled discrete populations keep `num_populations > 1`
   (2026-11-17).** The tiers above are no locations, site labels and
   coordinates; none covers a minority of infections from elsewhere with
   nothing to say which. Asked with the user whether inferred populations
   still have a use. `data-raw/sampling_frame/unlabelled_populations.R`:
   300 hosts, 26 loci of 10 alleles, a minority of 10% or 30% from a
   second population at F_ST 0.05 or 0.17, clones and sibships planted
   in each; fitted as one population (two parents, descent shares), with
   the true labels (the same, free origins), and with two populations
   inferred (the urn, which they need). Means of three data sets, 8bbf767:

   | Minority, F_ST | | one | labels | K = 2 |
   |---|---|---|---|---|
   | 10%, 0.05 | false close kin pairs in the minority | 16 | 0.11 | 0.08 |
   | | in the majority | 15 | 9.5 | 9.6 |
   | | pairs the chains split on | 1.3 | 0 | 0 |
   | | minutes | 11 | 7 | 7 |
   | 10%, 0.17 | false close kin pairs in the minority | 116 | 0.03 | 0.04 |
   | | in the majority | 49 | 11 | 12 |
   | | pairs the chains split on | 78 | 2.7 | 0 |
   | | minutes | 16 | 6 | 7 |
   | 30%, 0.05 | false close kin pairs in the minority | 112 | 0.25 | 0.29 |
   | | in the majority | 23 | 3.4 | 3.7 |
   | | pairs the chains split on | 30 | 0 | 0 |
   | | minutes | 45 | 8 | 7 |
   | 30%, 0.17 | false close kin pairs in the minority | 535 | 1.2 | 0.93 |
   | | in the majority | 428 | 8.3 | 6.6 |
   | | pairs the chains split on | 778 | 0 | 0.3 |
   | | minutes | 109 | 7 | 8 |

   (the last setting's one-population column is two fits; the third ran
   out its four hours). One population reads the minority's shared
   alleles, rare in the pool, as kin: 3% to 27% of its pairs that aren't
   kin are close kin, the chains split, and the fit takes up to 15 times
   as long. Two inferred populations remove that as well as the true
   labels do, so `num_populations > 1` without labels stays, for
   populations the data separate, as the Decision has it; on isolation
   by distance its partition is still the sampling frame. COI is no
   worse as one population (mean absolute error 0.11 to 0.18, against
   0.12 to 0.21; every arm reads COI high by 0.1 to 0.2). A minority of
   30 hosts loses its kin with its own table, by labels or inferred:
   sibship pairs kept at 0.00 to 0.16 and clone pairs at 0.66 to 0.73
   (0.32 to 0.65 and 1.00 as one population), the small site of step 4;
   at 90 hosts they are kept as well as in one population. Not tested:
   a number of populations other than the true one, populations
   inferred on a landscape that also drifts with distance, and the
   parent law and descent shares with inferred populations, which they
   don't yet allow. The 3 to 12 false close kin pairs in the majority in
   every arm, against about 1.4 with deme sites (step 6's gate), are not
   explained.
8. **Two related groups that share a parent (explored 2026-11-17, branch
   `explore/nested-kin`; not built).** The model has one level of
   kinship: a group's parents are strangers. A member m of sibship A that
   recombines with a stranger gives a sibship B whose clones are siblings
   of each other (0.5) and half relatives of A (0.25 with its members, 0.5
   with m). B is then a group of its own, which loses A, or partial
   members of A, which loses B's own sharing: their other alleles are
   drawn one clone at a time.
   - **What the model does with it** (`data-raw/nested_kin/planted.R`,
     half_relatives.R's landscape and fit, B of three clones, two data
     sets of two lineage pairs, four chains): 11 of 16 chains and lineage
     pairs hold B as its own group (B to A 0.00) and 5 as partial members
     of A at shares 0.59 to 0.66 (B to A 0.27 to 0.37, B to B 0.17 to
     0.25). One of 48 changes reading after burn-in; chains started from
     either reading cross in burn-in and then stay, 5 of 48 in their
     lineage pair's minority. One lineage pair of four splits, on 260
     pairs. An unrelated B of three clones is its own group in all 16. A
     B of one clone is a partial member of A in 14 of 16; the other two
     hold it as duplicate clones in a group of their own, the fault under
     step 6's split chains (seen in 8 of 48 chains and lineage pairs
     here, and in one from the planted clones).
   - **The law** (`reference_law.R`, by enumeration; today's law and
     descent shares agree with the package to 1e-14 at single-precision
     tables). With f the founders' chance given two parents' alleles,
     F_G(a, b) its product over a group's clones and
     H_G(s) = Σ_x p_x F_G(s, x): a group apart is Σ_s p_s H_G(s); B with
     a parent that is an unsampled member of A is
     (1 − η) Σ_s p_s H_A(s) H_B(s) + η own_A own_B; B with the sampled
     clone m as a parent is own_A · H_B(x_m). At unlinked loci the first
     is the law of two groups that share one parent, whichever is
     upstream (1e-14), and of one clone of B it is a partial member at
     0.48. So direction is not in the data at any number of loci, and
     the forms considered (a parent named in another group, a parent
     drawn from another group's, a shared parent) are one; what is
     identified is the link and the clone that carries the shared allele
     at every locus. The literature has the same for diploids without
     ages (`design/history/nested-kin-literature.md`: sequoia, FRANz),
     and full sibships within half sibships as the precedent (Thomas and
     Hill 2002, whose chains also split families until a move joined
     them whole).
   - **Whether 26 loci hold it** (`identifiability.R`, founders known,
     10 alleles, 4 clones of A, mean log-likelihood in favour of the
     link): against B apart +12.7, +16.0 and +18.8 for 2, 3 and 5 clones
     of B, and against partial members +10.4, +25.5 and +59.3; with one
     clone of B there is nothing to tell. With B unrelated the link wins
     in under 3% of data sets, by 100 to 1 in under 0.5%. At 4 alleles
     the differences are 0.4 to 0.5 as large (the link wins by 100 to 1
     in 0.20 of data sets with two clones of B at 26 loci, 0.98 at 100).
     A sampled m is told from an unsampled one by +7.8 at two clones.
   - **Whether Zambezi shows it** (`candidate_parents.R`; read, not
     gated): no. Four pairs of a group and a clone outside it stand
     clear of chance (0.12 expected), all already partial members at
     0.62 to 0.72, and no pair of groups (largest z 2.9). A half-level
     link is expected at z 2.8 to 3.6 there, under the threshold of 4,
     so this rules out missing parents, not shared parents.
   - **Whether Namibia shows it** (2026-11-17; the same scan on the fit
     of all 2,585 samples with descent shares, 8bbf767; read, not
     gated): not between groups. Of 33,684 pairs of groups none reaches
     z 4 (1.8 expected by chance; largest 3.8). Of 186,150 pairs of a
     group and a clone outside it, 48 reach z 4 (9.4 expected), 41 of
     them already partial members of the group and 7 not. The pairs of
     clones near one group that are identical where both are outside
     the group's alleles are, in 19 of the top 20, two member clones of
     one group identical at 0.78 to 0.91 of all loci: one clone held as
     two, or near-identical relatives, not a second sibship. The
     outcross has not been fitted to these data.
   - **Being built (2026-11-17, decided with the user; `outcross`, off
     by default until its gate).** The definition the code follows:
     - *State.* Within a related group, its partial members (clones at a
       descent level below a member's) are partitioned into blocks. A
       block of one is a partial member as in step 6. A block of two or
       more is an **outcross**: its clones share one outsider parent and
       one side of the group's parents. Members are in no block. Every
       partial member keeps its descent level; the law reads it only
       while its block is the clone alone, so a clone that joins or
       leaves a block changes no other clone's state.
     - *Law.* At a locus, given the group's parents' alleles (P1, P2),
       an outcross s with founders x_c contributes
       ½ Σ_r G_s(P_r), with G_s(u) = Σ_X q(X) Π_c g(x_c | u, X) and
       g(x | u, X) = (1 − η)(1[u = x] + 1[X = x]) / 2 + η q(x): the
       outsider's allele X and the mismatch's fresh draw come from q,
       where a partial member's other alleles do (the mean of the sites'
       tables with free origins, else the group's table). The group's
       mass is the parents' sum of the members' and single partial
       members' factors, as before, times each outcross's
       (`UrnFounderLaw::collapsed_log_mass`'s `outcross`, built first and
       checked against direct sums; with q = p and exact parents it is
       Σ_s p_s H_A(s) H_B(s) above, and an outcross of one would be a
       partial member at (1 − η) / 2).
     - *Prior.* The levels as in step 6 (a member with chance 1 − ω, each
       partial level ω over their number). Given which clones of a group
       are partial, their blocks are a Chinese restaurant process with
       concentration `outcross_concentration` (9: two partial members of
       a group share an outsider with prior chance a tenth), fixed.
     - *Shared descent.* Two clones of one outcross share (1 − η)² / 2;
       an outcross's clone is recorded at descent share (1 − η) / 2 and
       shares with the group's other clones as a partial member at that
       share does.
     - *Moves.* The family Gibbs step weighs, for a clone and each
       group, joining each block of that group's partial members beside
       being a member or a partial member alone at each level; the level
       of a clone that joins a block is drawn from its prior. The
       founders' step takes an outcross clone's allele from the ratio of
       the group's masses. The slot move makes no outcross clone and
       leaves a slot alone whose clone, carried there only, is in one;
       the kin moves and the clone split-merge make and remove members
       only, as in step 6. The table moves keep a group with an
       outcross in step 6's open sum, each outcross's G refilled from
       the mean table's masses of the alleles it shows (its cost
       below). Then the move that turns a whole group into an outcross of
       another and back, which step 6 turned down when neither reading
       was right.
     - *Known duplicates, left to the prior.* A group that is one
       outcross and nothing else is a sibship with one parent from q;
       and of two sibships that share a parent either may hold the other
       as its outcross. Neither changes a pair's shared descent.
   - **The exact probe (`test-outcross-exact.R`, 2026-11-17).**
     `clone_slot_probe` enumerates, beside each clone's level and each
     group's origin, every partition of each group's partial members into
     blocks, scored from the definition above (the blocks' Chinese
     restaurant process, an outcross's levels unread). On step 6's
     setting with partial members at 2/3 and concentration 1/4 (119,899
     states, 30% of the mass with an outcross, 4% with one of three), the
     chain's joint agrees to 1e-6 and the slot move, the founders' step,
     the family step, the split-merge, the kin moves and all of them leave
     it (150,000 draws each; chi-squared p 0.07 to 0.77 over every state,
     and 0.006 at least over the states where a group holds an outcross
     beside another clone, which a million draws took to 0.15 and above).
     The longer runs in `data-raw/shared_clone_checks/outcross_exact.R`
     agree too: a million draws a move on this setting and on one
     population without free origins, 300,000 at two partial levels
     (667,456 states) and 400,000 at two loci. Planted errors caught: the
     family step without θ / (θ + n) for a partial member alone (z −64 on
     the share of draws with an outcross) or without the block's size for
     joining it (z −11); the slot move removing an outcross clone carried
     once (z −213); the founders' step passing outcross ids of 0 for a
     group's other clones (p 8e-9, over the states where a group holds an
     outcross beside another clone); a joining clone always at the first
     partial level (at two levels, the family step's p below 1e-300). Not
     covered: the table moves, three parents and K > 1 without free
     origins.
   - **The outcross exchange (2026-11-17, `src/outcross_exchange.cpp`).**
     The move that turns a whole group into an outcross of another and
     back, founders unchanged. An absorb takes a group B of two or more
     clones, every one a member, drawn uniformly among such groups; draws
     the group A it joins (any other group, of its population without
     free origins) in proportion to the target's terms that depend on A
     (A's founders' mass with B as one new outcross over its mass
     without, Γ(n_A + n_B) / Γ(n_A), and Γ(θ + p_A) / Γ(θ + p_A + n_B) of
     A's p_A partial members' blocks); and draws each of B's clones a
     partial level uniformly. A release takes an outcross beside another
     clone of its group, uniformly; its clones become members of a new
     group, whose origin (free origins) is drawn from its conditional
     given their founders. Each is the other's exact reverse, and its
     ratio, for an absorb, is the target's change (scored by the chain:
     the three groups' founder terms, the family partition with one group
     fewer, the levels at ω / L against 1 − ω, the blocks with one more,
     the origin's 1 / D) times [1 / R(y) · q(o_B)] / [1 / N_B(x) · w_A /
     S(x) · L^(−n_B)], with N_B and R the groups an absorb may take and
     the outcrosses a release may, and S the sum of the weights w over
     the groups B may join, taken for a release's reverse on the state
     after it. With a coin a half each, 4 attempts a sweep after the
     family step: 2.8 ms of a 131 ms sweep on Zambezi (about 95 groups),
     1.0 ms of 103 ms on the planted nested kin. With `outcross` off no
     code path or draw changes: `bit_identity.R` identical in all 18
     configurations and `bit_identity_groups.R`'s chains in all 12.
     The exact probe (`clone_slot_probe`'s "outcross", and within "all"
     and "sweep"; 4% of the test setting's mass is in states it may
     absorb from and 8% in states it may release from) passes: alone at
     a million draws p 0.08 to 0.77 over five statistics, absorbs 54,349
     of 79,478 accepted and releases 54,193 of 160,027; at two partial
     levels (300,000 draws) p 0.21 to 0.67. A fifth statistic pools the
     states by the move's choices (the groups it may absorb and the
     outcrosses it may release). Planted errors, each at 300,000 draws:
     the counts N_B and R left out (p 3e-15 on the choices, the only
     statistic that sees it: the test setting rarely has two choices),
     S left out (p 0 over every state, z 24 on the outcross share), the
     blocks' term left out of the ratio but not the draw (p 3e-84), the
     levels' draw left out of the ratio (p 0 at two levels; invisible at
     one, where it is log 1). The state probe is clean, the move
     accepted in both outcross configurations and on the planted data.
     First look (`data-raw/nested_kin/planted.R`, OUTCROSS=true,
     replicate 1, 4 chains, 3,000 + 1,000 sweeps): nested3 reads B as
     one outcross of A's group in all 4 chains of both lineage pairs, in
     every quarter of the run, where before the move one pair split three
     to one; unrelated3 holds B as its own group in all 8 chains and
     lineage pairs, B to A 0.00. In 400 sweeps of each the move accepted
     5 of 1,596 attempts (nested3) and 4 of 819 (unrelated3): it crosses
     once and the chain stays. The summaries' Bi - Bj shared descent
     reads 0.13 against 0.5 true, the outcross's recorded share, which
     step 8's reading of two clones of one outcross does not yet reach.
   - **The gate (2026-11-17, a3ccdc7, fitted on this machine; two data
     sets a setting, four chains of 6,000 + 2,000 sweeps).** Planted
     nested kin (`data-raw/nested_kin/planted.R`, two lineage pairs a
     data set), B of three clones:

     | | outcross off | on | on, started with B apart | on, started with B in A's group |
     |---|---|---|---|---|
     | chains and lineage pairs holding B and A as one group with an outcross, of 16 | 0 | 16 | 16 | 16 |
     | B to B shared descent (0.5) | 0.48 or 0.18 | 0.48 | 0.44 to 0.52 | 0.48 |
     | B to A's other clones (0.25) | 0.00 or 0.29 | 0.25 to 0.28 | 0.25 to 0.27 | |
     | B to m (0.5) | 0.00 or 0.29 | 0.26 to 0.28 | 0.26 to 0.30 | |

     Without it 11 hold B apart and 5 as partial members, as before. With
     it no pair is split between chains. From the start with B apart, 3
     of the 16 hold the mirror of the planted reading, A's clones as the
     outcross of B's group, which is the known duplicate and reads the
     same shared descent. B and m read as B and A's other clones do: the
     outcross names no parent. An unrelated B of three clones is its own
     group in all 16, at 0.00 with A. A B of one clone is as in step 6:
     a partial member of A in most chains, apart in 2 of 16 that hold it
     as duplicates, and in 4 an outcross made of its duplicates (pairs
     of one planted clone then read 0.86 to 0.95, not 1).

     Planted clones and sibships and no kin (`planted_kin.R`, even and
     uneven frames, `summary_gate.R`; means of four fits):

     | | kin, off | kin, on | no kin, off | no kin, on |
     |---|---|---|---|---|
     | false related pairs | 1.72 | 2.43 | 0.52 | 0.27 |
     | planted clone pairs, related | 0.977 | 0.971 | | |
     | planted sibship pairs, related | 0.853 | 0.879 | | |
     | clones in outcrosses a step | | 0 | | 0 |

     No chain of the eight fits held an outcross at any recorded step
     (0.04 to 0.5 partial members a step), so the differences are the
     fits' own spread (false pairs by fit 0.35 to 7.0 on, 0.35 to 4.4
     off). Fits took 7 to 13 minutes either way, before the open sum
     below. Passed at this size; not yet run: more data sets, the
     cluster's landscapes, loci of few alleles, and the Geweke check
     with outcrosses.
   - **The Geweke check (2026-11-17, bf156db).** `geweke.R`'s `OUTCROSS`
     (K = 1, `GROUP_PARENTS=2 DESCENT_SHARE=true START=exact`): the
     simulator draws each group's blocks and an outcross's founders from
     one side of the parents and one outsider's allele, as in the law
     above. At concentration 9 and ω ~ Beta(2, 3) a draw holds 0.054
     outcrosses and 0.114 of their clones; at concentration 1 and ω ~
     Beta(3, 2), 0.32 and 0.76. Beside the simulator, each count less its
     exact mean given the clone count (`outcross_means.R`; the groups,
     levels and blocks do not read the slots), which has no simulator
     error. With free origins, where the table moves keep the open sum,
     `site_field/geweke.R outcross` (12 samples at four sites,
     concentration 1, ω ~ Beta(1, 1); chains initialised and burnt in)
     checks the field's prior and the same exact counts. 48 chains a
     setting, 200,000 prior draws at K = 1:

     | z | K = 1, θ 1 (50,000 sweeps) | K = 1, θ 9 (50,000) | free origins, θ 1 (200,000) |
     |---|---|---|---|
     | outcrosses | −0.59 | −0.14 | |
     | outcross clones | −1.04 | −0.08 | |
     | outcrosses given the clones | −0.15 | 0.21 | 0.96 |
     | outcross clones given the clones | −0.77 | 0.20 | 0.79 |
     | partial members | −1.03 | 0.17 | 0.85 (given the clones) |
     | partial members' rate | −1.81 | −2.04 | 0.43 (against ½) |
     | largest other | 1.57 | 1.97 | 1.77 (field) |

     The rate's lean is step 6's (0.3991 against 0.4 there; 0.5995
     against 0.6005 and 0.3991 against 0.4005 here). Planted errors:
     the family step weighing a block of b by b + 1 (outcrosses given
     the clones z 66, the rate 40), and the blocks' prior without its
     normaliser Γ(θ) / Γ(θ + n) (which the outcross exchange's ratio
     reads; z 49), at K = 1 and θ 1; the open sum without the outcross's
     factor (field variance z 24, outcrosses given the clones 14). The
     open sum refilling G only once, so that later proposals score it
     under a stale mean table, the check misses (every |z| below 2): at
     12 samples the tables barely read G. The state probe catches it
     (founder prior 3.7 nats stale after `p`). The ω step has no
     Chinese restaurant term (a Beta draw from the counts), so no error
     was planted there. Not covered: three parents, and K > 1 without
     known sites, where the parent law does not run.
   - **Cost (2026-11-17).** One chain on the planted nested kin
     (nested3, replicate 1; planted.R's fit, one rung), ms a sweep over
     200 sweeps after 1,500, three seeds run twice each, the builds
     interleaved; means and ranges over the six (from 9e9a47e and
     bc573d2; a third run under load read the same):

     | move | outcross off | on, as built | on, now |
     |---|---|---|---|
     | table move (`p`, the site field) | 38.9 (34.7-44.6) | 69.8 (61.1-76.9) | 39.5 (36.4-43.5) |
     | founders' step | 0.6 (0.5-0.8) | 2.6 (1.6-3.7) | 2.1 (1.4-2.8) |
     | family step | 0.5 (0.4-0.6) | 2.0 (1.5-2.5) | 2.0 (1.5-2.6) |
     | outcross exchange | | 1.0 (0.9-1.0) | 1.0 (0.9-1.2) |
     | sweep | 61.0 (54.6-69.3) | 93.1 (82.2-101.6) | 63.4 (57.7-70.3) |

     As built, a group with an outcross was rescored in full, logs and
     all, at every table proposal, since its outcross reads every site's
     table through the mean table. Now it stays in step 6's open sum
     (`UrnFounderLaw::OpenCross`): an outcross's G depends on q only
     through the masses of the alleles it shows and their rest, so a
     proposal at another site than the group's origin moves those
     means, refills each outcross's G over its classes ((m + 1)² products
     of its clones' factors at m alleles shown, no log), and takes one
     pass over the parents' (k + 1)^M tuples and one log; at the
     group's origin it is rescored in full and its sum rebuilt, as for
     a partial member alone. The founders' step takes the mean table
     once (it had summed the 100 sites for each partial member's allele
     at each allele it scored). Left as they are, each 1 to 3% of a
     sweep by the call graph: the founders' step's law call at every
     allele for an outcross's clone, the family step's options of
     joining each block, and the exchange's release, which scores the
     new group's origin over every site with the parent law. The open
     sum equals the full law to 1e-10 for other backgrounds than it was
     built with (`test-outcross-law.R`); a G left unrefilled shows in
     the state probe (founder prior 3.7 nats stale after `p`). With
     `outcross` off `bit_identity.R` (18) and `bit_identity_groups.R`
     (12) are identical; with it on the founders' step's change leaves
     chains identical.

## Considered options

- **More sampler work at K > 1** (ticket 17's harness, option (a) of
  ticket 16). It would let chains agree on a home, but the homes are
  partitions that follow the sampling frame, so agreement would not make
  them structure.
- **For relatives between a group and none (step 6).** *Groups within
  groups*, a tree of related groups with continuous drift on its
  branches (coalescent and diffusion-tree priors): the general form of
  the descent share, a much larger build, and the tree of drifts is
  what held background structure in step 1. *Links between clones*, each
  copying a relative with a strength of its own (the distance-dependent
  Chinese restaurant process): it drops the bound of two parents' alleles
  a locus, which is what separates kin from background. *Relatedness
  fitted pair by pair, or latent factors on the frequencies*: 26 loci
  resolve one clone's share to about 0.15 at best. *A floor on κ
  computed from the panel before the fit*: summing κ out gives the same
  thresholds from the data, for each clone's own carriers and loci.
  *A move that merges and splits whole groups, or targeted tempering*:
  chains would weigh the two readings, and neither reading is right.
- **A low-rank surface** (several neutral scores). It fits clines shared
  across loci. At 8 to 9 components for half the variance here, it
  approximates a per-locus field at a similar cost without its reading.

## Not tested

Landscapes outside F_ST 0.05 to 0.10; real coordinates; more than 300
samples; read counts. Step 1b's variants are on replicate 1 only.

## Amendment, 2026-11-18: a partial member's other alleles from its group's origin

Model review F1 (ii) (`design/specs/model-review.md`,
`design/specs/parent-law-redesign.md`). With free origins a partial member
of a group of two or more drew its other alleles from the mean of the
sites' tables, while a clone alone drew every allele from its origin's.
The law then changed with the group's size: summed over a partner, a
clone's law is not the one it has alone, and a clone whose alleles fit no
single site gained by joining any group as a low-share partial member.
Its other alleles, and an outcross's outsider, now come from the group's
origin's table, so every clone's law sums to that table whatever else is
in its group (exact probes, the state probe and `site_field/geweke.R` in
`descent` and `outcross` modes, every |z| below 1.4). The mean table and
the open sums the table moves kept for it are gone; a fit at a fixed seed
is bit-identical before and after their removal.

This reads a migrant's offspring low again (the 0.35 to 0.40 above for a
planted 0.5). The next step gives every clone a second origin, the site of
its non-parental alleles, which represents that case exactly and keeps the
law the same whatever the group's size.

## Amendment, 2026-11-19: two origins per clone

`design/specs/parent-law-redesign.md`, (a), step two. With free origins at
two or more sites and descent shares, every clone has an outsider origin
o', the site of the alleles it does not take from its group's parents,
beside its group's origin o. o' is o with chance psi and otherwise any
other site equally, psi ~ Beta(`outsider_local_alpha`,
`outsider_local_beta`) (default 1, 1), one for the run, counted once for
each clone outside an outcross and once for each outcross, whose clones
share one o'. A partial member alone in its block takes its share of its
group's parents and the rest of p[o']; a group of one at a level above 0
is share p[o] + (1 - share) p[o'], so its level is drawn from its founders
and no longer from the prior; an outcross's outsider is a draw from p[o'],
and its mismatched allele from (p[o] + p[o']) / 2. A member's o' enters
its prior alone. Without free origins, at one site, or without descent
shares, o' is o and fits are bit-identical to the first step's.

The chain holds o' for every clone (`clone_outsider`): a Gibbs step over
the sites for each clone outside an outcross and each outcross, the origin
step with each unit's o' prior, psi from its Beta conditional, the family
step with o' held (a clone joins only an outcross of its own o'), the slot
move's new clone with o' summed out with its level and then drawn, the kin
moves and the clone split-merge drawing a new member's o' from its prior
with that density in their ratios, and the outcross exchange drawing an
absorbed outcross's o' from its conditional given the group it joins (the
group itself weighed with o' at the absorbed group's origin) and a released
outcross's members' from their prior. The table moves rescore every founder
term that reads the moved site, its origin or a partial member's o'. Fits
record `clone_outsider_origin` and `outsider_local_rate`.

Gates (2026-11-19). The state probe and the full suite pass. The exact
probes (`test-descent-share.R`, `test-outcross-exact.R`) enumerate the o'
of every partial member and outcross with its prior and sum out the rest,
whose o' the law does not read (399,394 and 526,570 states); they hold psi
at 0.2, since at a half with two sites every o' prior is a half and a move
that drops it goes unseen. Planted errors they catch, at the test's draws
or longer (`data-raw/shared_clone_checks/two_origins_exact.R`): the family
step or the origin step without the o' prior (p 1e-216, p 0), a lone
partial member's founders as its table's (p 7e-262), the split-merge, the
absorb and the kin births without their o' densities (p 2e-16, 3e-28,
4e-10; the kin births only at a fill rate of 0.5, where births are
common). `site_field/geweke.R`, 12 chains of 20,000 sweeps: `descent`
every |z| below 1.41, psi less a half z -1.03, the clones with local o'
less half the clones z -1.20; `outcross` every |z| below 1.50 (psi 0.96,
local o' 1.50, outcrosses -0.83, partial-member rate -1.45). The same
check with the origin step's or the family step's o' prior dropped gives
psi at z -13.7 and -15.7.

Cost: the slot move's new clone sums o' over the K sites for each group it
could join and over K^2 origin and o' pairs for a new group, each over the
levels and loci, so with many sites the slot move grows about K-fold. Not
yet profiled on real data, and no simulation gate (the migrant's offspring
arms of `half_relatives.R`) has been run.

## Amendment, 2026-11-19: parent likeness in the model

`design/specs/parent-law-redesign.md`, (c); model review F5. With two
parents (`group_parents = 2`) every related group holds a parent likeness
h, the chance that its two parents are one genome at a locus,
independently across loci, with the prior Beta(`parent_likeness_alpha`,
`parent_likeness_beta`) (default 1, 1). The group's founders at a locus
are h alike + (1 - h) apart: apart is the law as it was (the parents
separate draws from the origin's table), alike the same with one parent
genome drawn and both parents equal to it, and descent shares, the two
origins' fresh masses, outcross blocks and mismatches are as before under
each reading. The predictive of one more founder is each reading's,
weighted by its posterior chance given the founders. A single founder's
mass is the same under both, so a group of one does not read h. With
three parents or group tables nothing changes, and the options are
unused. Until now the sampler held every group's parents unrelated and h
was a bounded maximum-likelihood estimate per recorded step, biased up
at the boundary (0.09 at 26 loci for unrelated parents); that estimator
is gone.

Every family id with a clone holds an h, its prior in the target. A group
of one's h is then a draw of its prior that only its predictive reads,
which keeps every move's ratio exact without creating h when a group
reaches two clones (which would put a prior ratio on every join, and make
the family step's weight for joining a group of one an integral over h).
A move that makes a group draws its h from the prior: the family step and
the slot move's new clone as part of their Gibbs draws, and the clone
split-merge, the kin pair and sib births and the outcross release with
that density in their proposal and a removed group's in their reverse.
`update_parent_likeness` draws each group's h given its founders by data
augmentation, four rounds a sweep: whether the parents are one genome at
each locus given h, from the two readings' masses, then h from its Beta
given how many loci they are. Fits record `clone_parent_likeness`, each
clone's group's h per step, and `summarize_shared_clones()` reads it for
a pair's shared descent, (1 + h) / 2 for two clones of one group.

Gates (2026-11-19). The law's mass and predictive against direct sums
over the parents, with shares, fresh masses from another table and
outcrosses (`test-outcross-law.R`). The state probe passes in every
configuration, with one under a Beta(2, 3) prior and two origins, and
catches the likeness step left without rescoring the founder prior
(founder prior 1.9 nats off). The exact probes hold h at 0.4
(`test-descent-share.R`, `test-outcross-exact.R`) or put it on two
points, 0.15 and 0.8 at 0.3 and 0.7, which they enumerate for each group
of two or more (`test-clone-slot-conditional-likeness.R`, 34,504 states;
`parent_likeness_exact.R` in the descent setting, 794,764 states, and the
outcross setting, 1,091,020): every move's p-value above 0.05, with the
likeness move and the kin moves. Planted errors
(`parent_likeness_planted.sh`), each at p below 1e-4: every group's
predictive at h = 0 (slots, founders, families p 0); the clone
split-merge's new group without h's prior density (p 1e-12); the family
step's new group at a fixed h (p 0); the likeness step without h's prior
(p 0); the kin pair and sib births without it (p 4e-5 and 2e-6, by clone
count, in the descent setting at a fill rate of 0.5 and 300,000 draws;
unseen at 0.9, where births are rare); a clone joining an outcross
weighed at h = 0 (p 2e-5 at 400,000 draws); the outcross absorb without
the absorbed group's h density (p 5e-126 on the exchange's choices at
1,000,000 draws). `shared_clone_checks/geweke.R` with
`GROUP_PARENTS=2 DESCENT_SHARE=true START=exact` and h ~ Beta(2, 3), 72
chains of 40,000 sweeps: every |z| below 1.6, h summed over the groups of
two or more less its exact mean given their count z 1.55 (a first batch
of 24 chains gave 2.34; the next 48 alone 0.29). With
`OUTCROSS=true OUTCROSS_CONCENTRATION=1 DESCENT_ALPHA=3 DESCENT_BETA=2`,
48 chains: every |z| at or below 1.37 (h rows 1.25 and 1.10).
`site_field/geweke.R`, 12 chains of 20,000 steps under Beta(2, 3):
`descent` every |z| at or below 1.93 (h rows -0.17, -0.07), `outcross` at
or below 1.99 (0.77, 0.91). Planted in that check, 24 chains: the
likeness step without h's prior z 48.9, the family step's new group at a
fixed h z 11.2; the clone split-merge's birth without h's density
unseen (z 1.12), since it moves only groups of one's h, which the
summaries pool out.

Recovery (`parent_likeness_recovery.R`): 84 hosts, three selfed and three
outbred crosses of four offspring at mutation 0.02, the rest unrelated,
two data sets each at 26 and 150 loci, 4 chains of 3,000 + 1,000, every
chain agreeing to 0.1 or better. The posterior mean h of the group
holding a cross's clones, by data set:

| | selfed (truth 1) | outbred (truth 0) |
|---|---|---|
| 26 loci | 0.89, 0.80 | 0.30, 0.23 |
| 26 loci, exact given the true group | 0.92 to 0.94 | 0.09 to 0.28 |
| 150 loci | 0.98, 0.95 | 0.06, 0.04 |
| 150 loci, exact given the true group | 0.97 to 0.99 | 0.02 to 0.09 |

The exact row is h's posterior with the four offspring one group's
members at their true founders: at 26 loci the prior holds an outbred h
near a quarter, at 150 the loci decide it, and the fits follow. The
members' shared descent is 0.92 and 0.94 for selfed sibships at 26 loci
and 0.95 and 0.96 at 150 (pedigree 1; two members reach at most
(1 - 0.02)^2 = 0.96), related at every step; for outbred ones 0.31 and
0.56 at 26 loci and 0.45 and 0.42 at 150 (pedigree 0.5, members at h = 0
0.48), short because their pairs are related at only 0.56 and 1.00, and
0.83 and 0.78, of steps (a sibling held apart or as a partial member),
not through h. Unrelated pairs stay at 0.002 or less.

Cost: a group's term at a locus now sums both readings; on the recovery
data at 26 loci a sweep takes 31.6 ms of CPU against 28.0 before (about
13% more).

## Amendment, 2026-11-19: a side on each clone of a group

`design/specs/parent-law-redesign.md`, (b); model review F3. With two
parents and `parent_sides` (on by default with `group_parents = 2`)
every clone of a related group has a side: parent 1 or parent 2 at every
locus, or `*`, a parent chosen afresh at each locus (the law until now).
A member at side m is parent m, sampled; a partial member at side m an
offspring of parent m and an outsider, a half sibling of the members; an
outcross at side m has parent m on the group's side at every locus, its
clones sharing the block's side. Where the parents are one genome (h's
reading) the sides do not enter. Half siblings through one parent and
through opposite parents, a sampled parent with its offspring and a
member's own offspring are now representable (model.tex, the table under
eq:side-share).

Prior. A member is at each side with chance zeta / 2 and at `*` with
1 - zeta, zeta ~ Beta(`member_side_alpha`, `member_side_beta`), default
(1, 19); a partial member alone in its block, and each outcross, with
omega / 2 and 1 - omega, omega ~ Beta(`partial_side_alpha`,
`partial_side_beta`), default (1, 1) (the code's `partial_side_rate` is
omega, the chance of a side). No two members of a group hold one side
(they would both be that parent, one clone); a partial member or an
outcross may share a side with a member or with one another. The
members' sides are their product given that restriction, normalised: each
group with n members divides by Z_n(zeta) = (1 - zeta)^n + n zeta
(1 - zeta)^(n - 1) + n (n - 1) zeta^2 / 4 (1 - zeta)^(n - 2), the chance
that n independent members' sides are allowed. That is exact and keeps the
partition, levels and blocks on their own priors (the sides are a proper
conditional given them) and zeta's marginal prior its Beta; the Gibbs
moves that add a member carry Z_n / Z_(n + 1) in its weight, the
Metropolis-Hastings moves rescore the clone hyper-prior that holds the
normalisers, and zeta is drawn by slice sampling since the normalisers
read it. The restricted product left unnormalised, as the slot prior is,
would tilt the partition by prod_G Z_(n_G)(zeta), against groups of many
members as zeta grows. The default makes a sampled parent rare: with the
parents apart, one member at a side among members at `*` has exactly the
law of all at `*` (the members' parents are a uniform split between two
exchangeable genomes either way), so in a group of members the prior
decides; it matters to the data through partial members and through two
members at opposite sides. A group of one's founders do not read its
clone's side (with any share, outsider origin and h), nor does a group
whose only unit is one outcross; a group of one's side is a draw of its
prior, as its h is.

Shared descent of two clones of one group is kappa_c kappa_d
s(sigma_c, sigma_d): 1 at one side, h at opposite sides, (1 + h) / 2 if
either is at `*`, an outcross clone's kappa (1 - eta_P) / 2, and two clones
of one outcross (1 - eta_P)^2 / 2 as before; a pair of samples takes the
largest over their clones' pairs. Parent and offspring are at
(1 - eta_P)^2 / 2 at h = 0 whatever the parent's side, a parent and its
offspring by an outsider at (1 - eta_P) kappa.

The chain. The law (`family_founder_law.cpp`) takes each founder's side
and returns the predictive of one more founder at sides 1 and 2 beside
`*`'s from one sum over the parents; the predictive cache keys on side.
Moves: a Gibbs step on each unit's side given its group (a member over
the sides no other member holds); omega from its Beta and zeta by slice
sampling; the family step and the slot move's new clone sum the side
with the level (and outsider origin) and draw them together, a clone
joining an outcross taking its block's side; a new group's side from the
prior; the founders' step at the clone's side; the clone split-merge
placing a member at a side with its group (the side's prior and
normaliser change in its weight) and a new group's side from the prior,
those densities in its ratio; the kin member birth at a side drawn from
the prior over the free sides, the pair birth's from the prior and the
sib birth's two from their restricted prior, each density in the ratio;
the outcross absorb drawing the new block's side from its conditional
given its target (weighed with the block at `*`) and the release its
members' sides from their restricted prior. The origin, outsider-origin
and likeness steps and the table moves score the founder term with the
sides. Fits record `clone_side`, `member_side_rate` and
`partial_side_rate`. With `parent_sides = FALSE` every side is `*` and
fits are bit-identical to the commit before (three configurations: K = 1
with descent shares, two sites with outcrosses and free origins, members
only).

Gates (2026-11-19). The law's mass, both readings and the predictive at
each side against direct sums over both parents, every outcross's
outsider and h, with shares, fresh masses from another table, outcrosses
at a side and sides swapped (`test-parent-sides-law.R`, 315 checks). The
state probe passes in every configuration, with one where sides are
common (Beta(3, 2) on both rates) and every part of the parent law on.
The exact probes enumerate every unit's side in groups of two or more,
with no two members of a group at one side, at zeta 0.5, omega 0.6 and h
held at 0.4 (`sides_exact.R`; `test-clone-slot-conditional-sides.R` runs
the first setting in the suite), every move's p-value on every state at
40,000 draws, joint spread at most 1.3e-6 and no draw outside the
support:

| setting | states | slots | founders | families | split-merge | sides | kin | outcross | outsiders | sweep |
|---|---|---|---|---|---|---|---|---|---|---|
| members, one site | 210,919 | 0.91 | 0.03 | 0.47 | 0.87 | 0.076 | 0.84 (rho 0.5) | | | 0.53 |
| descent shares | 331,099 | 0.73 | 0.095 | 0.41 | 0.13 | 0.53 (0.0041 at 40,000) | 0.58 | | | 0.18 |
| with outcrosses | 422,269 | 0.41 | 0.29 | 0.68 | 0.22 | 0.88 | 0.46 | 0.99 (0.0081 at 40,000) | | 0.70 |
| two sites, two origins | 6,898,468 | 0.36 | 0.86 | 0.84 | 0.18 | 0.45 (0.033 at 40,000) | 0.25 | | 0.55 | 0.75 |

The three low values rerun at 200,000 draws are the ones in the table.
The descent, outcross, free-origin and likeness probes of the earlier
steps keep every side at `*` (`parent_sides = FALSE`), which reproduces
the law they test; their state counts would grow about tenfold with
sides. Planted errors (`sides_planted.sh`), each caught: every predictive
at `*` whatever the side (slots p 6e-33, families 1e-49; the split-merge
at 0.36 does not see it at 40,000 draws), the founders' step at `*`
(3e-22), a member joining at a side another holds (families 9e-8 and
about a tenth of the slot and family draws left outside the support),
the side step without that restriction (1e-15, 3,683 draws outside), a
member joining without the normaliser's change (slots 5e-15, families
1e-7), the side step without the prior (p 0), a new group's side left at
`*` (families 1e-110), the split-merge's new group without its side's
density (5e-32), the kin member and sib births without theirs (pooled by
sides 1.5e-9 and by clones 5e-24, at rho 0.5 and 200,000 draws), the
outcross absorb and release without theirs (8e-11 and 3e-82 at 200,000).

Geweke. `shared_clone_checks/geweke.R` with `GROUP_PARENTS=2
DESCENT_SHARE=true START=exact`, sides at Beta(2, 3) for members and
Beta(3, 2) for partial units, 72 chains of 40,000 sweeps: every |z| at or
below 1.51; the members at a side, the groups with both parents sampled
and the partial units at a side less their exact means given the groups
z -1.11, -1.39 and -0.60; zeta and omega against their exact means 1.22
and 1.42. With `OUTCROSS=true OUTCROSS_CONCENTRATION=1 DESCENT_ALPHA=3
DESCENT_BETA=2`, two batches of 48 chains against 150,000 simulator
draws: every |z| at or below 1.90, the side rows 0.07, 0.68 and -0.93,
zeta 0.73 and omega -0.92 against their exact means (the first batch
alone had the side rows at 2.21 and -2.07, the second at -1.76 and
0.80; against the first 20,000 simulator draws xi read 2.78 pooled, the
simulator's own mean being 2.5 standard errors from its exact 0.5, and
1.27 against that). Planted: zeta's step without the normalisers gives
zeta z -11.7 and the groups with both parents sampled 4.8; a new group's
side left at `*` gives the side rows -3.8 and -4.3 (24 chains each).
With `RELATED=true` too, 48 chains against 100,000 simulator draws:
every |z| at or below 1.93, the side rows 0.02, 1.23 and 1.40.
`site_field/geweke.R`, sides at Beta(2, 3) and Beta(3, 2): `descent` 24
chains, every |z| at or below 1.73 (side rows at or below 0.91; two
earlier batches of 12 had field rows at -2.33 and then 2.61, reversing,
and side rows at or below 1.75); `outcross` 12 chains, every |z| at or
below 1.48 (side rows at or below 1.28).

With `parent_sides = FALSE` fits are bit-identical to the commit before
sides (K = 1 with descent shares, two sites with outcrosses and free
origins, members only).

Cost: on the 26-locus pedigree data below a sweep takes 34.1 ms of CPU
against 20.6 ms before (best of three, 400 sweeps): the family step goes
from 4.5 to 12.1 ms and the slot move from 6.0 to 12.0 ms, each now
summing three sides with the levels; the side step takes 0.65 ms.

Pedigrees (`pedigree_sides.R`): 40 hosts of unrelated strains and seven
groups, each relative in a host of its own beside unrelated strains, 3 to
10 alleles a locus, mutation 0.02, two data sets each at 26 and 150 loci,
4 chains of 3,000 + 1,000, fitted on this build and on the commit before
(sides off there). Posterior mean shared descent by data set, before and
with sides, at 150 loci:

| group | pair | pedigree | before | with sides |
|---|---|---|---|---|
| half | half siblings through one parent | 0.25 | 0.09, 0.16 | 0.21, 0.17 |
| half | half siblings through opposite parents | 0 | 0.11, 0.12 and 0.10, 0.11 | 0.02, 0.06 and 0.02, 0.11 |
| half | member and half sibling | 0.25 | 0.13 to 0.30 | 0.15 to 0.31 |
| cousins | two offspring of one unsampled sibling | 0.25 | 0.18, 0.15 | 0.22, 0.15 |
| cousins | first cousins | 0.125 | 0.03 to 0.16 | 0.03 to 0.11 |
| nephew | member and nephew | 0.25 | 0.19 to 0.29 | 0.20 to 0.28 |
| parent | sampled parent and offspring | 0.5 | 0.51, 0.26 | 0.51, 0.24 |
| grandchild | member and its offspring | 0.5 | 0.47, 0.55 | 0.47, 0.56 |
| grandchild | member's sibling and that offspring | 0.25 | 0.21, 0.29 | 0.21, 0.26 |
| selfed | siblings | 1 | 0.95 | 0.95 |

Unrelated pairs stay at 0.0014 or less (0.0018 before). On the first
data set the half siblings' sides are read as planted: through one
parent at one side at 0.97 of steps, through opposite parents at
opposite sides at 0.96 and 0.99, in every chain. On the second the chains
disagree (one half sibling at a side at 0.03 to 0.21 by chain, the other
two at 0.44 to 1.00), with a member held as a partial member in three
chains of four, as it is before sides (members at 0.31 against 0.5): the
side step moves one unit at a time, and a group read wrong keeps its
sides wrong. A sampled parent stays at `*` (at a side at 0.09 and 0.31),
as the member law cannot tell it from a sibling and the prior favours
`*`; its shared descent is a member's either way. A member's own
offspring is read as a partial member at a side (0.81, 0.57), but not at
its parent's side (one side at 0.06, 0.03): the group does not re-centre
on the member. At 26 loci neither build groups the relatives at a quarter
(their shared descent 0.04 or less with and without sides) and the rest
read as before to within the chains' spread.

## Amendment, 2026-11-22: a group's levels and sides together, and a sample's phase

On the pedigree simulations (`data-raw/shared_clone_checks/pedigree_sides.R`,
40 background hosts and seven groups, 10 data sets a locus count, 3 to 10
alleles a locus) first-degree relatives were read worse past 50 loci: full
siblings' `post_related` 0.59, 0.97, 0.72 and 0.70 at 26, 50, 100 and 150
loci in the group of four, their relatives read as partial members, and
chains disagreeing about it (a start at the pedigree groups read them at
0.90).

Two moves were built. The second is the fix.

**Group-status move** (`src/group_status.cpp`, build 7da97d6). Up to four
clones of a related group take new levels and sides together by
sequential reallocation from the family step's conditionals, accepted on
the product of the new path's normalisers over the old path's; off with
outcrosses. Exact probes on four samples (groups of three and four) fail
an inverted ratio; dropping the old path's normalisers is not an error
(every normaliser is at most one, so the move is then a rejection
sampler). Geweke: every |z| under 1.9 at 96 chains in the descent and
related modes. It is accepted at 33 to 73% of attempts and the pedigree
readings did not move (full siblings 0.60, 0.97, 0.74, 0.70): levels and
sides given the rest already mixed.

**Founder-phase move** (`src/founder_phase.cpp`, build 6840a5a). The
readings split by the relatives' hosts: pairs in hosts of one strain were
read at 0.99 to 1.00 from 50 loci on, and the whole decline was in hosts
carrying other strains. There the relative's clone held a mix of its own
alleles and the other strains': its own at 54% (chains reading it a
partial member) to 66% (a member) of the loci where the host's strains
differ, whatever the locus count. The founder move draws one clone's
founder at a locus; where every strain of a sample is a clone, a clone
that takes another's allele leaves its own with no strain, so two clones
trade alleles only through a founder mismatch. The move is a Gibbs step
over two states, the founders of two of a sample's clones at a locus as
they are or exchanged: the sample's own term reads its clones' founders
as a set, so the states differ in the founder prior of the two clones'
groups (or tables) and in the terms of their other carriers. Every pair
of every sample's clones at every locus, with clone sharing.

Gates. The state probe runs it. Exact probes (`test-founder-phase.R`)
without groups, with sides and with descent shares fail four planted
errors: the probability inverted and the other carriers' terms dropped
(p 0 in every scenario), the groups' founder prior dropped (p 0 and
1e-149), a group holding both clones counted twice (p 1e-106 with
descent shares). The move's weights match the chain's founder prior and
carriers' terms recomputed in full to 1e-5. Geweke on 6840a5a: largest
|z| 1.38 (descent shares, 48 chains), 1.71 (sides alone), 2.03 (related
strains), and in the site field's descent mode h squared at 2.83, the
open H6 of `specs/model-review.md` (3.02 before the move), everything
else under 1.3. One probe result is unexplained: at 8,000,000 draws on
one seed the likeliest state was 0.9% short (z -5.3) with sides, and the
scenario without groups read p 0.005; with draws discarded between probe
steps both read clean (p 0.56, 0.92), and eight other seeds at 3,000,000
draws read clean with and without discarding. A bias in the move would
grow with the draws and show on every seed, so it is one stream's quirk
or chance; the sampler's generator (`std::ranlux24_base`, no discarding)
is recorded as H8.

Pedigrees on 6840a5a against 67b6630, full siblings' `post_related`, by
how many of the pair's two hosts carry other strains:

| hosts with other strains | build | 26 | 50 | 100 | 150 loci |
|---|---|---|---|---|---|
| neither | both | 0.69 | 0.99 | 0.99 | 1.00 |
| one | 67b6630 | 0.59 | 0.79 | 0.72 | 0.65 |
| one | 6840a5a | 0.61 | 0.81 | 0.95 | 0.99 |
| both | 67b6630 | 0.38 | 0.63 | 0.60 | 0.51 |
| both | 6840a5a | 0.42 | 0.70 | 0.84 | 0.96 |

Their shared descent with a host of several strains is 0.48 to 0.50 at
150 loci (0.31 to 0.37 before); a parent and its offspring with one such
host 1.00 (0.45); true members whose chains disagree on their level in
such hosts 4% (35%). Fits take no longer.

What is left is the data's. A relative's clone in a host of several
strains now holds its own allele at 70% of the loci where the strains
differ (76 to 78% in the group of four and the parent's at 50 loci); with
the parents known it could reach about 86%, since where another strain
carries a parent's allele the two cannot be told apart, and unrelated
strains' phase is not identified at all. Two full siblings each beside
two unrelated strains at 100 loci are grouped at 0 to 0.4 of steps with
the chains agreeing, and a start at the true group leaves it
(`data-raw/shared_clone_checks/mixed_host_siblings.R`): two hosts of
three strains share an allele by chance at most loci of 3 to 10 alleles.
At 12 to 20 alleles a locus every chain groups them, and the pedigrees
read first-degree pairs at 0.96, 0.93 and 0.83 at 26 loci in hosts of 1,
2 and 3 or more strains, 0.99 or more at 100 loci, with half siblings'
shared descent at 0.25 (`ALLELES=12:20`). So relatives in hosts of
several strains are read from the loci's diversity as much as from their
number, and a move drawing a clone's group with its phase was not built.

