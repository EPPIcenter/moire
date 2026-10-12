# Spec: shared clones (`clone_sharing = TRUE`)

Status: draft, not published. Decision record: ADR-0014 (proposed). Labels
for the tracker if published: `ready-for-agent`.

## Problem Statement

A researcher fitting MOIRE to data from a low-transmission setting gets
misleading population structure and biased allele frequencies, with no
warning that the cause is in the data rather than the sampler. In such
settings one parasite clone reaches many hosts, and several of them are
sampled. MOIRE treats samples as independent draws from their population,
so:

- With more than one population, the spare populations fill with groups of
  samples that share a clone. On the Zambezi region of the Namibia data, a
  fit with eight populations reports one large population and seven small
  ones whose members are near-identical, the chains disagree about which
  samples go where, and the split-merge move can never act because no
  population is ever empty. The model genuinely prefers this: on simulated
  one-population data with clone sharing, the clone-carved state sits about
  1,700 log units of posterior above a single population. No amount of
  sampling, tempering or relabelling fixes it.
- Allele frequencies count a clone once per sample that carries it. When a
  clone carries a rare allele, that allele's frequency is overstated; on
  simulated data with such clones the frequency error more than triples,
  and on Zambezi one allele's frequency moves by 0.65 when clones are
  counted once.
- The researcher has no estimate of which samples share clones, which is
  itself of interest for transmission studies, and has to run a separate
  tool (Dcifer) on MOIRE's output to get one, with no uncertainty carried
  between the two.

COI and effective COI are not affected.

## Solution

An opt-in layer of shared clones. With `clone_sharing = TRUE`, each sample
can carry up to three shared clones (a strain other samples also carry);
each shared clone has a founder allele at every locus, which its carriers
show unless their strain differs there. The number of shared clones and
who carries them are inferred jointly with everything else. Populations
then describe allele-frequency structure only, because a clone no longer
gives a population a reason to form around it, and allele frequencies
count each clone once.

The researcher gets, from the same fit: the posterior probability that any
two samples share a clone, the posterior clones with their carriers and
founders, the clone fill rate, clone concentration and founder
mismatch rate, and population structure and frequencies that are no longer
distorted by clone sharing. Without `clone_sharing`, nothing changes.

## User Stories

1. As a researcher with data from a low-transmission setting, I want to turn
   on clone sharing with one option, so that MOIRE accounts for samples that
   share a clone without my preprocessing the data.
2. As a researcher, I want population structure (`num_populations` > 1) to
   describe allele-frequency structure rather than groups of clone-sharing
   samples, so that the populations I report mean what the method says.
3. As a researcher fitting one population's worth of clone-sharing data with
   a generous `num_populations`, I want the spare populations to empty, so
   that the overfitted mixture tells me there is one population.
4. As a researcher with genuinely structured data that also has clone
   sharing, I want the real populations still found, so that turning clone
   sharing on does not hide structure.
5. As a researcher, I want allele frequencies that count each shared clone
   once, so that a clone carrying a rare allele does not inflate that
   allele's frequency.
6. As a researcher, I want the posterior probability that each pair of
   samples shares a clone, so that I can describe transmission networks
   with uncertainty.
7. As a researcher, I want a set of posterior clones (shared clones as the fit settles on them), each with its
   carriers and founder alleles, so that I can name and follow particular
   clones.
8. As a researcher, I want a sample that carries two different shared
   clones to be represented as such, so that superinfected samples are not
   forced into one group.
9. As a researcher, I want the number of shared clones learned from the
   data, so that I do not have to guess it.
10. As a researcher, I want the clone fill rate, clone concentration and
    founder mismatch rate reported with intervals, so that I can describe
    how much clone sharing the data show.
11. As a researcher, I want COI, relatedness and effective COI estimates
    unchanged in meaning when clone sharing is on, so that existing analyses
    remain comparable.
12. As a researcher, I want the shared-clone estimates to agree with Dcifer
    where Dcifer is confident, so that I can trust them against an
    established pairwise method.
13. As a researcher, I want `check_fit()` to flag shared-clone quantities
    that have not mixed, so that I know when to run longer.
14. As a researcher using read counts, I want clone sharing to work with the
    count observation model, so that I do not have to choose between them.
15. As a researcher, I want a clear error if I combine clone sharing with
    the co-transmission model or the spatial surface, so that I am not given
    results from an untested combination.
16. As a researcher, I want a warning if I set a clone-sharing prior without
    turning clone sharing on, so that I notice the option did nothing.
17. As a researcher, I want sensible default priors (fill rate flat, a broad
    concentration, a founder mismatch rate centred at 0.05) that I can
    override, so that I can encode what I know about the setting.
18. As a researcher, I want to raise the number of clone slots per sample
    (`max_shared_clones`), so that high-COI settings can carry more clones.
19. As a researcher, I want fits with clone sharing off to be bit-identical
    to fits from before the feature, so that existing results reproduce.
20. As a researcher, I want the fit to record what ran (`fit$model` says
    clone sharing was on; `fit$sampler_args` holds its resolved priors), so
    that summaries and reports know which model they describe.
21. As a researcher, I want the seed to reproduce a clone-sharing fit
    exactly, so that I can rerun and share analyses.
22. As a researcher, I want the documentation to say plainly that without
    clone sharing, K > 1 on low-transmission data reports clones as
    populations, so that I know when to turn it on.
23. As a researcher, I want a vignette section showing clone sharing on
    simulated data and on a Namibia region, so that I can see what the
    outputs look like and how to read them.
24. As a researcher, I want to simulate data with shared clones (founders
    from the shared table or carrying rare alleles), so that I can check
    the method on my own designs.
25. As a researcher, I want samples missing a locus to contribute nothing at
    that locus to their clones' founders, so that missingness does not bias
    the founders.
26. As a researcher, I want the run time with clone sharing on to be
    reported and reasonable on a few hundred samples, so that I can plan
    real-data runs.
27. As a maintainer, I want the founder arithmetic tested against enumerated
    draws outside the sampler, so that errors there are caught in seconds.
28. As a maintainer, I want the state probe to cover every clone move, so
    that a move that forgets to rescore or restore a term fails by name.
29. As a maintainer, I want simulation-based calibration of the new
    parameters, so that the sampler is known to target the posterior.
30. As a maintainer, I want the five readiness checks in ADR-0014 runnable as
    scripts, so that the feature can be promoted from exploratory on
    evidence.
31. As a maintainer, I want clone ids treated like population labels in the
    summaries (never reported raw), so that label switching among clones
    never reaches a user.
32. As a maintainer, I want the option rules for clone sharing to live in
    the option-layer table with the others, so that adding or changing one
    touches one place.

## Implementation Decisions

Settled in the ADR-0014 review (2026-10-12):

- **Model.**
  - Each sample has min(m, `max_shared_clones`) slots, default 3. A slot is
    empty or holds a shared clone; a filled slot is one of the sample's m
    strains, so m is bounded below by the number of clones it carries.
  - Slots fill with the clone fill rate ρ ~ Beta(1, 1); filled slots seat
    at shared clones by a Chinese restaurant process with clone
    concentration γ ~ Gamma(shape 1, rate 0.01).
  - Each shared clone belongs to a population and has one founder allele
    per locus, drawn from that population's frequencies; all its carriers
    are in that population (revised 2026-10-13, ticket 05b; see ADR-0014).
    At K > 1 a clone group (clones linked through shared carriers, with
    their carriers) changes population by a Gibbs step with the founders
    summed out, the single-sample label moves skip carriers, and
    split-merge allocates clone groups whole.
  - At a locus, each founder a sample carries is in its latent genotype with
    probability 1 - η (founder mismatch rate η ~ Beta(1, 19), one value per
    run) and then occupies one of the sample's d lineages; the other
    lineages are fresh draws from the sample's population table. A sample
    with no clones has exactly today's likelihood.
- **The transmission process** takes the founder alleles a sample carries
  at a locus and η. With founders F, each present or not, the probability of
  latent genotype L under d lineages is the sum over the present subset T of
  (1 - η)^|T| η^(|F| - |T|) times P(L | T, d), where P(L | T, d) is zero
  unless T is in L and otherwise the inclusion-exclusion sum over S ⊆ L \ T
  of (-1)^|S| (p_L - p_S)^(d - |T|). This came from the prototype's kernel,
  which was checked against enumeration. Both the per-locus likelihood and
  the per-lineage-count factors used by the eff-COI sums take founders;
  with none, results are bit-identical to today.
- **Sampler moves.**
  - Slot move: for every slot of every sample, every sweep, a Gibbs step
    over (each existing shared clone the sample does not already carry, a
    new clone, empty), scored with the founder-aware, tempered transmission
    term and the Chinese restaurant prior. A new clone's founders are drawn
    from their conditional given the sample.
  - Founder move: each founder Gibbs-sampled given its clone's carriers and
    the shared table.
  - ρ by its Beta conditional; γ by the Escobar-West auxiliary update; η by
    a Metropolis step.
  - Latent-genotype proposals keep a sample's founder alleles, dropping each
    with probability η; the reverse density follows.
  - The eff-COI and COI moves respect m ≥ carried clones; their factors are
    founder-aware. The label conditional is founder-aware.
  - Each population table's update includes its clones' founders once as
    draws.
  - No split-merge for clones; slots start empty.
- **State and the state probe.** The clone state (slots, founders, ρ, γ, η)
  and every term it touches have the same save/restore discipline as the
  rest of the chain (ADR-0013), and the state probe compares them against a
  fresh rescore after every move.
- **Options** (one option-layer entry, "clone sharing"): `clone_sharing`
  (default FALSE), `max_shared_clones` (3), `clone_fill_alpha`/`_beta`
  (1, 1), `clone_concentration_shape`/`_rate` (1, 0.01),
  `founder_mismatch_alpha`/`_beta` (1, 19), `clone_formation_fraction`
  (0.25: the share of burn-in, from its start, that holds the label,
  mixing-weight and split-merge moves still so clones form first; in
  [0, 1)). Rules: an error with
  `co_transmission = TRUE` or `spatial = TRUE`; a warning when any other
  clone option is changed with clone sharing off.
- **Fit model and sampler arguments.** `fit$model` gains whether clone
  sharing ran; `fit$sampler_args` holds its resolved options.
- **Recorded draws.** Per recorded step: each sample's slots (clone ids or
  empty) and each clone's founders; traces of ρ, γ, η. Clone ids are
  arbitrary and switch between steps.
- **Summaries.** `summarize_shared_clones()` returns label-free summaries:
  the posterior co-carriage probability for every pair of samples, the
  number of shared clones and of carriers per step, and posterior clones
  (from the co-carriage matrix) with their carriers and modal founders.
  The parameter table gains ρ, γ, η; `check_fit()` covers them and the
  co-carriage of the most uncertain pairs.
- **Documentation.** `design/fit-object.md`, the `run_mcmc()` reference
  (a "Clone sharing" section), `design/status.md` (exploratory until the
  checks pass), NEWS, and a vignette section.

## Testing Decisions

- Good tests check behaviour a user or caller can see, through the highest
  existing seam, and never internal state for its own sake.
- **`run_mcmc()` with clone sharing and its summaries** (highest seam;
  recovery tests in the slow tier): on a Zambezi-like simulation, clones
  recovered with adjusted Rand index ≥ 0.95; allele-frequency error with
  rare-allele founders no worse than deduplicating by the true clones.
  Prior art: the slow recovery tests in the count-observation and
  co-transmission test files.
- **Population checks, as scripts** (`data-raw/shared_clone_checks/`, run
  and recorded by the readiness checks, not slow tests, since each needs
  several long multi-chain fits): on one-population clonal data at K = 8,
  in every chain at least 95% of recorded steps have one occupied
  population (`one_population_k8.R`); with real structure plus clones, the
  populations still found (`two_populations.R`).
- **`transmission_probe()`** extended with founders and η, against
  enumerated draws for each within-host law, against the founder-free
  results when there are no founders, and with the factors summed under a
  law equalling the likelihood. Prior art: the transmission-process tests.
- **`sweep_state_probe()`** with a clone-sharing configuration: every move
  leaves every term current. Prior art: the move-state tests.
- **`resolve_mcmc_args()`**: option rules and warnings, no sampler run.
  Prior art: the options and fit-model tests.
- **Bit-identity**: with clone sharing off, chains identical to the build
  before, in the usual configurations (default, independent, co-
  transmission, K = 3, counts, spatial).
- **Scripts, not tests**: simulation-based calibration of ρ, γ, η and the
  founders; the Zambezi checks against Dcifer and K = 8 agreement; run time
  on Zambezi and Kavango. Prior art: the between-host-relatedness and
  co-transmission check scripts.

## Out of Scope

- Clone sharing with the co-transmission model or the spatial surface (an
  error for now).
- A split-merge move for clones, and seeding slots from observed allele
  sets.
- Learning η per clone or per locus.
- Phased haplotypes or a strain dictionary across loci beyond founders.
- Promoting the layer from exploratory: that follows the checks, separately.

## Further Notes

- The prototype (R and C++, conditioned on MOIRE's COI and the observed
  allele sets) and its verdict are on the branch `prototype/clonal-clusters`.
  Its strain-level sampler found every simulated clonal pair (97% of found
  pairs true) and 91% of Dcifer's near-clonal pairs on Zambezi, with the
  extra pairs ones Dcifer calls related.
- The transmission process module that takes founders already exists
  (ADR-0009's seam), so the founder change is local to it.
- Build on a `clone-sharing` branch off `moire-ps`, in the order: transmission
  process with founders; clone state and moves; the R side; the checks.
- Do not publish the numbers from this layer until ADR-0014's five checks
  pass.
