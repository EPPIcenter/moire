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

**(a) Other alleles from the origin's table.** A partial member's alleles
not from the parents, and an outcross's outsider, are draws from the
group's origin table, as a group of one's founders are. Every clone's law
then sums to the origin table when its partners are summed out, in every
configuration, so adding or dropping a sample leaves it unchanged (Neon G,
Q1, with qtilde = pbar). What is given up: an outsider from another site is
modelled as from the group's origin. Under `free_origin` the carriers can
be anywhere, so cross-site kin are still read through the carriers.

Rejected: giving a lone partial member the group mixture (my P1). Neon G
showed it leaves outcrosses inconsistent and turns a lone clone's descent
level into an admixture parameter that the partial-member rate would then
absorb from unrelated singletons.

**(b) A side on each clone of a group.** sigma in {1, 2, *}, drawn once per
clone (and once per outcross block), not per locus:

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

**(c) Parent likeness in the model.** Each group of two or more clones has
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
