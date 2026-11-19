# Parent law, second version: proposal

Drafted 2026-11-18 from the model review (F1, F3, F5 in `model-review.md`)
and Neon's packets F1, F2 and G (`$S/carbon/answers/`). For decision before
any code changes. ADR-0017 governs the parent law; this would amend it.

## What is wrong now

1. **The fresh table depends on the group's size (F1 ii).** Under
   `free_origin` a group of one takes its origin's table, while a partial
   member of a larger group draws its other alleles from the mean of the
   sites' tables. A clone whose alleles fit no single site gains by joining
   any group as a low-share partial member, and adding or dropping a
   partner's sample changes its law. This acts on the cross-site groups the
   paper reports.
2. **A partial member copies a parent chosen afresh at each locus (F3).**
   That is the law of an offspring of an unsampled full sibling of the
   members (a nephew or niece). Half siblings of the members, offspring of
   one parent and an outsider, copy one parent at every locus. Inside a
   group with members, two half siblings through one parent are reported at
   1/8 (truth 1/4), and through opposite parents at 1/8 (truth 0).
   Outcross blocks draw their side the same way. A sampled parent, or a
   member's own offspring, cannot be represented (Neon G, Q2 b and h).
3. **Parent likeness is estimated after the fit (F5).** The sampler holds
   the parents unrelated; afterwards a bounded maximum-likelihood estimate
   per step, biased up at the boundary (0.09 at 26 loci, 0.04 at 150 for
   unrelated parents), feeds shared descent. Selfing, common in
   P. falciparum, is a statement about the parents that the model itself
   never makes.

## Proposed

**(a) Two origins per clone** (decided 2026-11-18; built in two steps).
Step one, committed (dacc7de): a partial member's other alleles and an
outcross's outsider come from the group's origin table, not the mean of
the sites' tables, so a clone's law is the same whatever its group's size.
That under-reads a migrant's offspring (a clone at site B with one parent
from group A's site: share 0.42 to 0.48 for 0.5 with members present,
Neon H Q2). Step two gives every clone a second origin:

- every group G has its origin o_G (the parents' site), uniform over the K
  sites, as now; every clone c an **outsider origin** o'_c, the site of the
  alleles it did not take from the parents; an outcross block one o'_b;
- o'_c = o_G with probability psi, otherwise uniform over the other K - 1
  sites; psi ~ Beta(1, 1), one for the run (`outsider_local_alpha`,
  `_beta`);
- a partial member alone in its block: kappa #_x / 2 + (1 - kappa) pbar_{o'_c};
- an outcross block: outsider X_b ~ pbar_{o'_b}, and a mismatched allele
  from (pbar_{o_G} + pbar_{o'_b}) / 2, so that a block clone's marginal has
  weight exactly 1/2 on each origin (Neon H, outside the questions, 1);
- a group of one: pbar_{o_G} at level 0, kappa pbar_{o_G} + (1 - kappa)
  pbar_{o'_c} at a level above 0;
- one partial-member rate for every clone, alone or in a group, so that
  neither the law nor the level prior changes when a partner is added or
  dropped (a separate rate for lone clones would put a prior ratio on every
  group formed, Neon H Q4a).

Summed over a partner, a member's or partial member's law is the lone
law, given the origins and not (Neon H Q1). A migrant's offspring is a
partial member at level 5 with o'_c = B, exactly (Q2). Identified: a
partial member's o'_c once its group has members (about 40 to 50 loci at
F = 0.02, 7 to 9 at F = 0.1); a lone clone's admixture only from about 63
loci at F = 0.02 and 10 at F = 0.1, and then only as an unordered pair of
sites; psi only from partial members of groups (Q3). Without free origins,
or at K = 1, o'_c = o_G and the law is step one's.

Rejected: a lone partial member with the mean table (my P1, Neon G) and
the mean table itself (the old law, inconsistent and biased for the
migrant's offspring). Deferred: a distance kernel for o'_c around o_G
when sites have coordinates.

**(b) A side on each clone of a group** (built 2026-11-19; ADR-0017's
amendment of that day: members' side rate zeta ~ Beta(1, 19) with each
group's member sides normalised by Z_n(zeta), partial units' omega ~
Beta(1, 1), `parent_sides` on with two parents). sigma in {1, 2, *}, drawn
once per clone (and once per outcross block), not per locus:

| | sigma = * | sigma = m |
|---|---|---|
| member (level 0) | offspring of the two parents (now) | parent m itself |
| partial member | offspring of an unsampled full sibling and an outsider (now) | offspring of parent m and an outsider |
| outcross block | side drawn per locus (now) | side parent m at every locus |

At most one clone holds each parent. Prior: Pr(sigma = *) = omega and
(1 - omega)/2 for each side, omega with a Beta prior, members and partial
members kept apart if the data call for it. Shared descent of two clones of
one group is kappa_c kappa_d s(sigma_c, sigma_d) with s = 1 for one side,
h for opposite sides, (1 + h)/2 if either is *, and an outcross clone's
kappa taken as (1 - eta_P)/2 (Neon G, Q4). Within one outcross block,
(1 - eta_P)^2 / 2 as now.

What the data say (Neon G, Q3, 10 equal alleles, kappa 1/2, two members):
same against opposite side for two partial members, about 7 nats at 26 loci
and 40 at 150; sided against *, about 2 nats at 26 loci, so there largely
the prior, and 9 to 12 at 150. A lone partial member's side is not
identified (parent symmetry) and stays at its prior, which changes nothing
reported.

What becomes representable: half siblings through one or opposite parents
(0.25, 0), nephews and nieces (0.245 against a member), two offspring of
one unsampled sibling (0.25), first cousins (0.125), a sampled parent with
its offspring (0.49), and a member's own offspring against that member and
its sibling (by re-centring the parent on the member). Still not: more than
one generation below a sampled clone beyond that, and pedigrees needing
more than two founding parents.

**(c) Parent likeness in the model** (built 2026-11-19; ADR-0017's
amendment of that day). Each group of two or more clones has
h_G, the chance that its two parents are one genome at a locus, with a Beta
prior, sampled with the group. The group's law at a locus is
h_G alike + (1 - h_G) apart, the two readings already defined for the
post-hoc estimate. Shared descent then reads the sampled h_G, so selfed
sibships report near 1 and outbred ones near 1/2, with posterior
uncertainty rather than a bounded point estimate. The post-hoc estimator
goes.

## What changes in the code

- The group founder law (`src/family_founder_law.cpp`, `group_parent_terms`)
  takes sides, h_G and the origin table for the other alleles; the mean
  table goes.
- The family Gibbs step draws sides with levels and outcross blocks; the
  kin moves and the clone split-merge give a new member sigma = *; a step
  for h_G per group; a step for omega.
- The founders' step, the origin moves and the open sums the table moves
  keep read the new law.
- The fit records each clone's side and each group's h_G;
  `step_shared_descent()` uses them.
- The exact probes, the prior simulator (`family_calibration.R`), the
  Geweke harness and the site-field Geweke modes learn sides and h_G.

## Order and gates

One change at a time, each through its unit tests, the state probe, the
full suite, and the Geweke checks of the configurations it touches
(`shared_clone_checks/geweke.R` with `GROUP_PARENTS=2 DESCENT_SHARE=true`,
with `OUTCROSS=true`, with `RELATED=true`; `site_field/geweke.R` in
`descent` and `outcross` modes):

1. (a), the smallest.
2. (c), parent likeness sampled.
3. (b), sides, the largest.

Then a pedigree simulation, kept under `data-raw/`: groups with full and
half siblings through one and opposite parents, nephews, cousins, a sampled
parent and selfed sibships, at 26 and 150 loci, scoring each pair's
reported shared descent against its pedigree value and each group's h_G.

## Building two origins: checklist

Done (uncommitted at the time of writing): the founder law
(`family_founder_law.cpp`) gives a single founder share * table +
(1 - share) * fresh; an outcross's mismatched allele comes from
(p + q) / 2; the unused open sums are gone; `test-outcross-law.R` and
`test-parent-law.R` updated.

Chain, in order, each through `make test-file`, the state probe and the
exact probes:

1. State. `clone_outsider` per clone id (a site), with `clone_population`
   in `CloneState`, `KinSave`, `claim_clone_id`, `put_clone_state` and
   `start_given_clones`; `outsider_local_rate` (psi) with its Beta prior
   (`outsider_local_alpha`, `_beta`, default 1, 1). Active only with
   descent shares, free origins and K > 1 (`two_origins()`); otherwise
   o' = o_G always. Invariant: every clone of one outcross shares o'.
2. Prior. In `calculate_clone_hyper_prior`: Beta on psi, and log
   pi(o' | o_G, psi) per clone with carriers, once per outcross block.
3. Fresh masses from p[o'] for a partial member or an outcross clone in
   `family_locus_log_mass`, `outcross_join_log_mass`,
   `family_descent_terms`, `new_clone_descent_terms` (site masses from
   `origin_tables_.locus_masses`), the founders' step's
   `share_predictive` (`clone_sharing.cpp` around 1098) and
   `new_clone_in_family` (around 845); members keep the origin's.
4. Moves. (a) A Gibbs step on o' per clone in no outcross and per
   outcross block: weights over sites, the family's founder term at each,
   times the prior. (b) `update_clone_origins`: each candidate origin's
   weight adds log pi(o'_c | candidate, psi) for every clone; fresh
   masses stay at o'. (c) psi from its Beta given the count of clones
   (blocks) with o' = o_G. (d) The family step: a clone joining an
   outcross needs its o' equal to the block's; a level for a family of
   one is drawn from its likelihood now (kappa pbar_o + (1 - kappa)
   pbar_o'), not the prior. (e) The slot move's new clone: o' summed over
   sites in each option with partial levels, then drawn; created as a
   member, o' from its prior. (f) Kin moves and clone split-merge make
   members: o' from the prior on claim, which cancels in their ratios.
   (g) Outcross exchange: absorb draws the block's o' from its
   conditional and puts its density in the ratio; release gives each new
   member o' from the prior.
5. Table moves. `FounderTerms` holds each term's sites (origin and the
   o' of its partial members and outcrosses); a move of site k rescores
   every term holding k. `forget_shifted_tables` likewise.
6. Probes. Exact enumeration over o' per partial unit and per lone
   clone; `put_start_state` takes o'.
7. Output. `clone_outsider_origin` per step (1-based, with
   `clone_origin`), `outsider_local_rate` trace; `fit-object.md`;
   `R/clone_sharing.R` parent likeness reads o'.
8. Gates. `site_field/geweke.R` descent and outcross modes with psi and
   the share of clones with o' = o_G among the summaries; a migrant's
   offspring simulation (`half_relatives.R` arms) for the share read.
