> Superseded: ADR-0007 made the sampler's (m, r) draws the post-hoc recovery
> under the fitted ZTPois, and ADR-0011 dropped the monoclonal fraction. Kept
> for its derivations; see `../lessons.md` for the findings.

# TODO / design notes: post-hoc COI & relatedness recovery (idea "A")

Status: **parked** while we finish the multi-population eCOI hierarchy (idea "B").
This file records the design so we can pick it up later.

## Decision that motivates this

The **effective COI (`e`) is the identified headline quantity**. Everything that
requires splitting `e` back into a *count* (COI `m`) and a *relatedness* (`r`) is
**not identified from the data alone** and is therefore treated as a **post-hoc**
analysis layered on top of the fitted eCOI posterior, given a user-supplied
assumption.

Consequence already acted on: we are **removing the atom at `e = 1`** (the
`pi_mono` monoclonal point mass) from the *model*. The monoclonal fraction is
itself a post-hoc quantity (it is just `P(m = 1)`, which depends on the assumed
COI/relatedness split), so it does not belong in the fitted likelihood. The
fitting prior on `e` becomes the purely continuous `e ~ 1 + Gamma(shape = k,
rate = k / mu_plus)` (per population).

## Core identity

With `m ⊥ r` and

```
e - 1 = (m - 1) * (1 - r),     m ~ P(m),   r ~ G on (0,1)
```

the Mellin transform factorizes:

```
M_{e-1}(s) = M_{m-1}(s) * M_{1-r}(s)
```

so given a **known** `P(m)`, the relatedness law is `M_{1-r} = M_{e-1} / M_{m-1}`.

## What we learned (empirical, see prototype)

`inst/scripts/prototype_ecoi_deconv.R` demonstrates:

1. **Not tied to Poisson.** Any *known* COI pmf (we used a bimodal/arbitrary one)
   recovers the relatedness density. Poisson is just a convenient 1-param family.
2. **One free COI parameter is jointly identifiable** with the relatedness law
   using the structural constraints (`r in (0,1)`, `e <= m`, independence).
3. **Identification budget.** You cannot leave *both* COI and relatedness
   arbitrary. COI overdispersion and relatedness *compete* to explain eCOI
   spread, so the COI **shape** must be pinned (assumption or low-dim parametric
   form). Fitting the wrong COI shape (Poisson on overdispersed truth) biases the
   recovered relatedness **and** the monoclonal fraction.

## Proposed post-hoc module (to build later)

Inputs:
- per-sample eCOI posterior draws from the fitted model (already exported as
  `effective_coi`);
- a user-specified COI law `P(m)` (Poisson / NegBin / geometric / arbitrary pmf),
  optionally **per-population**;
- optional: known/assumed relatedness law instead, to recover COI.

Outputs:
- relatedness distribution `G` (population level, and/or per-sample posterior);
- per-sample COI posterior `P(m | e, assumption)` (reuse `conditional_m_rel`);
- monoclonal fraction `P(m = 1)` as a derived quantity with a sensitivity band.

Method options:
- population level: fit the eCOI mixture density `sum_m P(m) * g((e-1)/(m-1))/(m-1)`
  by MLE / small Bayesian step (the harness in `prototype_ecoi_deconv.R`);
- per sample: `conditional_m_rel` already gives `P(m | e, r-law)`.

Must ship with a **sensitivity sweep**: vary the COI family and report how the
relatedness density and monoclonal fraction move, so users see the dependence on
the assumption rather than treating any single number as identified.

## Open questions

- Per-population vs global COI assumption in the post-hoc step.
- How to surface the identification caveat in the API so a single "monoclonal
  fraction" number is not over-trusted.
- Whether to expose a nonparametric `G` (discretized) or restrict to Beta.

## Pointers

- Prototype / harness: `inst/scripts/prototype_ecoi_deconv.R` (+ `.png`).
- Per-sample COI recovery primitive: `conditional_m_rel` in
  `src/inference/ecoi_marginal.h`.
