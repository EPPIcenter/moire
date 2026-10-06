# MOIRE-PS build log, 2026-09-15 to 2026-09-21

Historical. This was the design doc and progress log while MOIRE-PS was
built, slices 1-10. It is not maintained, and much of it is superseded:
§1-2 describe the old branches' models, and the decisions now live in
`../adr/` (indexed in `../adr/README.md`). For where each feature stands,
read `../status.md`; for the lessons worth keeping, `../lessons.md`.

MOIRE-PS adds population structure to MOIRE. It is a rewrite on top of
`master`, not a merge of `multi-pop-inference`. See
[ADR-0001](../adr/0001-moire-ps-rewrites-from-master.md) for why. This document
records what the `multi-pop-inference` and `feat/update-p-zeta-propagation`
branches learned so the ideas survive even though the code does not.

Reference branches (read-only, pushed to `origin`):

- `multi-pop-inference` @ `e4314b5` — population mixture, observation-model
  layer, perf work.
- `feat/update-p-zeta-propagation` @ `02efe1f` — eCOI marginal mode. Does not
  run correctly; the design notes are what matter.
- `ecoi-prototypes-stash` (local only) — the uncommitted R oracle, validation
  scripts, and identifiability diagnostics behind the eCOI work.

## 1. The model on `multi-pop-inference`, as implemented

Notation follows master: sample \(i\), locus \(l\), COI \(m_i\), relatedness
\(r_i\), false-positive rate \(\epsilon^+_i\), false-negative rate
\(\epsilon^-_i\), latent genotype \(g_{il}\), observed barcode \(y_{il}\).

### 1.1 Population mixture

- \(K\) populations (`num_populations`), each with its own allele-frequency
  table \(p_{k l \cdot}\) (indexed population, locus, allele).
- A single global mixing weight vector \(\pi \in \Delta^{K-1}\)
  (`population_responsibility_vector`) with a symmetric Dirichlet prior,
  \(\pi \sim \mathrm{Dir}(\alpha)\), where `populations_prior` supplies
  \(\alpha\).
- **Population membership is marginalized, not sampled.** There is no latent
  label \(z_i\). The per-sample transmission likelihood is

  \[
  L_i = \log \sum_{k=1}^{K} \exp\Big( \sum_l \log P(g_{il} \mid m_i, r_i, p_{kl}) + \log P(m_i) + \log \pi_k \Big)
  \]

  and the total is \(\sum_i L_i\) plus the observation likelihood
  \(\sum_{il} \log P(y_{il} \mid g_{il}, \epsilon^\pm_i)\), which does not
  depend on \(k\).
- Per-sample posterior membership probabilities are computed as a
  log-softmax of the \(K\) logits at each recorded step
  (`population_assignment`) and summarized in R by
  `summarize_population_assignments()` as the frequency each population is the
  arg-max plus an entropy summary.

### 1.2 COI prior

Master uses a zero-truncated Poisson with a Gamma prior on the mean
(`mean_coi_shape`, `mean_coi_scale`). The branch replaces it with a choice
(`population_coi_method`):

- `"nb"`: zero-truncated negative binomial with \(p \sim \mathrm{Beta}\),
  \(r \sim \mathrm{Gamma}\).
- `"poisson"`: zero-truncated Poisson with \(\lambda \sim \mathrm{Gamma}\).

Despite the `population_coi_*` naming, **these hyperparameters are global**,
shared across all \(K\) populations (`population_coi_p`, `population_coi_r`
are scalars on `Chain`). A per-population COI hierarchy was the intent but was
only realized on the eCOI branch (§2).

### 1.3 Label switching

Two mechanisms, and they do not agree with each other:

- Inside the sampler, \(\pi\) is sorted descending at initialization and after
  every proposal (`update_population_responsibility_vector`). The
  allele-frequency tables \(p_k\) are **not** permuted alongside \(\pi\), so
  after a swap in \(\pi\) the weights and the frequency tables refer to
  different components. This is a modeling bug, not just an inefficiency: the
  chain's target is no longer the intended posterior. Do not carry this.
- In R, `correct_label_switching()` (`R/utils.R`) aligns per-step assignment
  matrices by greedy correlation matching, either step-to-previous
  (`"iterative"`) or step-to-first (`"reference"`). This is the sound
  approach; keep the post-hoc relabeling, drop the in-sampler sort.

### 1.4 Initialization

- Allele frequencies: either user-supplied per-population tables
  (`initial_allele_frequencies`, built with
  `prepare_initial_allele_frequencies(data, population_assignments, K)` from
  a hard partition plus pseudocount) or a clustering heuristic that seeds
  \(K\) centroids on a pairwise Jaccard similarity matrix and greedily grabs
  the \(\lceil N/K \rceil\) nearest samples per centroid
  (`calculate_clustered_allele_frequencies`).
- The Jaccard matrix is computed once on the full dataset and stored on
  `GenotypingData`. Worth keeping as a diagnostic even if the initializer
  changes.

### 1.5 Observation-model seam

`ObservationModel` (`src/observation/observation_model.h`) is a two-method
interface:

```cpp
float log_likelihood(latent_alleles, observed_barcode, eps_neg, eps_pos) const;
LatentGenotype sample_latent_genotype(sampler, observed_barcode, coi, eps_pos, eps_neg) const;
```

Two implementations: `binary` (master's presence/absence error process) and
`count_poisson` (read counts as Poisson emissions; loaders accept
`aggregate = "count"`). The seam is the right shape. The count model itself is
unvalidated and out of scope for the first PS release.

(Superseded by slice 10, 2026-09-17. The seam kept its shape but widened:
the scalars became an `Observation` and a `SampleErrorState`, and the
count model shipped is Dirichlet-multinomial with a per-host evenness
rather than the branch's Poisson emissions. ADR-0010 has the reasoning.)

### 1.6 Outputs added

`population_assignment` (per sample, per step, length-\(K\) log-probabilities),
`population_responsibility` (per step, \(\pi\)), `mean_coi` derived for the
Poisson case, plus the summaries `summarize_population_assignments()`,
`summarize_eda()`, `calculate_eda()`.

## 2. The eCOI marginal idea (`feat/update-p-zeta-propagation`)

The `(m, r)` sampler fights a ridge: many \((m, r)\) pairs give the same
effective COI \(e = (m-1)(1-r) + 1\), and the data mostly identify \(e\). The
branch reparameterizes to \((e, m)\), samples \(e\) as continuous, and sums
\(m\) out analytically against its prior (`ecoi_marginal.h`, `marginal_ecoi =
TRUE`). COI and relatedness marginals are recovered post hoc from
\(\pi(m \mid e, \text{data})\).

Per-population hierarchy: \(e_i - 1 \sim \mathrm{Gamma}(k_{z_i}, k_{z_i} /
\mu^+_{z_i})\) with hyperpriors `ecoi_mu_rate`, `ecoi_k_shape`, `ecoi_k_rate`.
An atom at \(e=1\) (monoclonal point mass) was tried and removed; the
monoclonal fraction is a derived quantity, see
[ADR-0002](../adr/0002-ecoi-is-the-identified-quantity.md) and
`posthoc-coi-relatedness-recovery.md`.

### 2.1 Identifiability finding

With \(m\) marginalized, a free per-sample \(\epsilon^+_i\) lets a polyclonal
sample explain its extra alleles as false positives and collapse to \(e
\approx 1\). This biases the heterogeneity parameter \(k\) low. The fix on the
branch: pool \(\epsilon^+\) **per locus** and anchor it with an informative
prior (`eps_pos_locus_alpha`, `eps_pos_locus_beta`, default Beta(1, 2000),
i.e. near the assay's known FP rate). \(\epsilon^-\) stays per sample.

This is the single most valuable result from the branch. Any MOIRE-PS design
that marginalizes or smooths COI must revisit FP-rate identifiability.

### 2.2 Numerical notes worth keeping

- `Sampler::dztnbinom` on the branch indexes a precomputed lgamma table with a
  truncated `(int)(x + r)`; it is approximate. The eCOI header uses exact
  `lgamma`. Prefer exact.
- The closed-form inclusion-exclusion transmission term loses precision as
  \(r \to 1\). The branch gates on \(\sum|\text{term}| / |\sum \text{term}| >
  10^8\) and falls back to a log-space mixture; validated to \(<5\times10^{-9}\)
  error with ~0.3 % fallback. Master's 3.6.0 adaptive `prob_any_missing`
  addresses the same failure mode from the other direction; reconcile these
  once, deliberately.

## 2b. Model decisions for MOIRE-PS (2026-09-15)

The branch model is a finite mixture of MOIRE likelihoods over allele-frequency
tables: STRUCTURE's no-admixture model with MOIRE's within-host likelihood in
place of the diploid one. That core is sound and is kept. The following depart
from the branch.

**Explicit labels, Metropolized.** Each sample carries a label \(z_i\)
([ADR-0003](../adr/0003-explicit-labels-metropolized.md)). Per-sample updates
evaluate only \(p_{z_i}\); updating \(p_{kl}\) touches only samples in \(k\).
The label move proposes a single \(k'\) from an informed proposal (cheap
per-sample scores against each \(p_k\), refreshed periodically) and accepts by
MH, so one sweep costs \(O(NLT)\) with no factor of \(K\). Every \(M\) sweeps a
full Gibbs pass over \(z\) runs, which also yields Rao-Blackwellized membership
probabilities for output. This is what lifts the branch's practical ceiling on
\(K\); see the cost table.

| Step | Branch (marginalized) | PS (explicit \(z\), MH) |
| --- | --- | --- |
| Per-sample updates (\(m, r, g, \epsilon\)) | \(O(NLKT)\) each | \(O(NLT)\) each |
| Allele-frequency updates, all \(K\) | \(O(NLKT)\) | \(O(NLT)\) |
| Label update | — | \(O(NLT)\) MH; \(O(NLKT)/M\) amortized Gibbs |
| \(\pi\) update | MH, \(O(NK)\) | Gibbs (Dirichlet-conjugate), \(O(K)\) |

\(T\) is one transmission-likelihood evaluation.

**Correlated allele frequencies (F-model).** \(p_{kl} \sim
\mathrm{Dir}\big(\theta_k\, p^{\mathrm{anc}}_{l}\big)\),
\(\theta_k = (1-F_k)/F_k\), with a shared ancestral table under a flat
Dirichlet prior, sampled, and a per-population drift \(F_k \sim
\mathrm{Beta}(1, 9)\): Falush, Stephens and Pritchard (2003) as written
([ADR-0006](../adr/0006-falush-f-model-sampled-ancestor.md), superseding the
formulation in [ADR-0004](../adr/0004-f-model-and-overfitted-mixture.md)).
Shrinks each population's tables towards the ancestor by an amount the data
choose per population, on the \(F_{ST}\) scale; \(F_k \to 1\) is master's
flat prior. Shares information across populations, regularizes small ones,
and lowers the cost of an extra table where populations are similar. An
earlier version fixed the shared table at the pooled frequencies and added
one to every concentration to avoid singular directions of the density; §4
slice 2 records why, and why that turned out to be unnecessary.

**Overfitted mixture for \(K\).** Set \(K_{\max}\) generously; use a sparse
symmetric Dirichlet on \(\pi\) (\(\alpha_k \ll 1\)) so unsupported components
empty. Report the number of occupied components. `populations_prior` on the
branch was documented as a probability but used as this concentration; PS
names it as a concentration.

**Membership is driven by genetics only, in the first release.** COI and
relatedness hyperpriors are shared across populations, so a high-COI sample is
not pulled toward a high-transmission population. Per-population COI is
reported as a post-hoc summary over memberships. A per-population hierarchy is
a later opt-in, evaluated on simulations for how much it moves assignments.

**Post-hoc relabeling only.** No ordering constraints in the sampler. Align
recorded steps with Stephens' KL relabeling or ECR (`label.switching`).

**eCOI is decoupled.** PS is built on master's \((m, r)\) sampler (which
already has an along-the-ridge `update_eff_coi` proposal). The eCOI marginal
mode is a contained follow-up, once a multi-population baseline exists to
validate it against. See the softened identifiability claim in ADR-0002.

Out of scope for the first release: strain-level admixture, migration between
populations, sample-by-locus error structure.

## 2c. The within-host model as a family (2026-09-17)

Written down after slice 9 made it concrete. It is the frame the rest of
this document's within-host material should be read in, and the one to carry
into any write-up.

**The invariant.** The transmission process at one locus is a sum over the
number \(d\) of distinct lineages contributing there:

\[
P(S_{il} \mid \cdot) = \sum_d \nu_i(d) \, f_l(d), \qquad
f_l(d) = \bigl(1 - \mathrm{pam}_l(d)\bigr)
         \Bigl(\textstyle\sum_{a \in S_{il}} p_{k a}\Bigr)^{d},
\]

and the per-locus factors \(f_l\) depend on the latent genotype and the
population's table alone. So a within-host model reaches the likelihood only
as \(\nu\), the law of the lineage count: **fix \(\nu\) and nothing else in
MOIRE can tell two within-host models apart.** A within-host model is
therefore a parameterised family of laws on \(\{1, 2, \dots\}\) plus a prior
over its parameters, and \(\nu\) is the seam (ADR-0009).

That is a claim about the code as well as the maths, and it checks out:
outside the weights, the sampler reads the within-host state through exactly
two more functionals of \(\nu\) and nothing else.

| What the code needs | Functional of \(\nu\) | Where |
| --- | --- | --- |
| the mixture weights | \(\nu(d)\) | `calc_transmission_process`, `eff_coi_log_marginal` |
| the largest admissible latent genotype | \(\max \mathrm{supp}\,\nu\) | `sample_latent_genotype`'s bound (`max_lineages`) |
| centre of the split-merge table proposal, and the eff-COI coordinate | \(E[\nu]\) | `effective_allele_counts`, `update_eff_coi` |

`LineageLaw` is those three accessors (`max_lineages`, `effective_coi`,
`dispersion`) over the coordinates, so the type states the claim.

**The family.** Every model MOIRE has had or plans is a shifted binomial,
\(d = b + \mathrm{Binom}(n, q)\), giving \(E[d] = b + nq\) and
\(\mathrm{Var}[d] = nq(1-q)\):

| Instance | \((b, n, q)\) | eCOI | Free per sample | Prior |
| --- | --- | --- | --- | --- |
| MOIRE, no relatedness | \((m, 0, \cdot)\) | \(m\) | \(m\) | \(\mathrm{ZTPois}(\lambda)\) |
| MOIRE, relatedness | \((1, m-1, 1-r)\) | \(1 + (m-1)(1-r)\) | \(m, r\) | \(\mathrm{ZTPois}(\lambda) \times \mathrm{Beta}(a,b)\) |
| Co-transmission (slice 9) | \((J, B, \psi)\) | \(J + B\psi\) | \(J, B\) | \(\mathrm{ZTPois}(\lambda_J) \times \mathrm{Binom}(J, \omega_k)\), \(\psi\) shared |

The instances **nest**, and that is the useful part: the co-transmission
model is a generalisation rather than an alternative.

- \(B = 0\) is MOIRE without relatedness, the inoculation count playing the
  part of the COI. The no-relatedness path in `calc_transmission_process` is
  a point mass at \(d = m\), kept as its own branch only because it needs no
  weights and no `pam` vector.
- \(J = 1\) is MOIRE with relatedness exactly, at \(m = B + 1\) and
  \(r = 1 - \psi\): one inoculation whose sub-events duplicate with
  probability \(1 - \psi\) is the same law as \(m\) strains related at
  \(r\). So the existing model is the single-inoculation face of the new
  one, which is the right reading of it — master's \(r\) was always
  describing within-brood duplication without saying so.

Both are checked in `test-lineage-law.R`, not asserted. Note what does
*not* hold: matching \(E[d]\), or even \(E[d]\) and \(\mathrm{Var}[d]\),
does not pin the law, because a binomial restricted to part of its support
is not another binomial. Instances at equal eCOI are genuinely different
models, which is why slice 9's identifiability calculation has anything to
find.

**What the frame predicts.** The data pin \(E[d]\) well, \(\mathrm{Var}[d]\)
weakly (10–30x weaker; slice 9) and higher moments essentially not. So an
instance gets about two free parameters per sample before it is fitting
prior; anything richer has to borrow strength across samples. That is not a
constraint discovered per model, it is a property of the family, and it
explains the pattern already seen: relatedness (two free) needs its prior to
do the work in the dispersion direction, which is why a flat Beta on \(r\)
inflates \(m\); the co-transmission model keeps two free per sample and
pushes the third quantity, \(\omega_k\), to the population level, where
\(N\) samples' worth of weak evidence makes it estimable at a posterior sd
of 0.04. Candidate future instances should be judged the same way before
being built.

Left open by the frame: consolidating the three float computations of
\(1 + (m-1)(1-r)\) onto `effective_coi()`. Correct but not free — the
current sites compute in float and the accessor in double, so it would move
the draws; worth folding into the next change that touches those lines
anyway.

## 3. What MOIRE-PS takes, and what it leaves

### Take

| Idea | Source | Form in PS |
| --- | --- | --- |
| Per-population allele frequencies | §1.1 | Core model, with explicit labels (§2b) and the F-model prior |
| Post-hoc label alignment | §1.3 | Replace correlation matching with Stephens / ECR; keep the tests as specs |
| Population-assignment and entropy summaries | §1.6 | Port `summarize_population_assignments()` on Rao-Blackwellized memberships |
| `ObservationModel` seam | §1.5 | Design the chain against it from the start; ship `binary` only |
| Per-population COI hierarchy | §2 (intent of §1.2) | Later opt-in (§2b) |
| eCOI as headline, `(m, r)` recovered post hoc | §2, ADR-0002 | Follow-up after PS baseline |
| Per-locus pooled \(\epsilon^+\) with informative prior | §2.1 | Prerequisite for any COI-marginalizing mode |
| Jaccard similarity matrix | §1.4 | Informed label proposal, initializer, diagnostic |
| R test files as behavioral specs | `test-population-assignments.R`, `test-label-switching.R` | Port, adapt to new output shapes |

### Leave

- The in-sampler descending sort of \(\pi\) (§1.3). Wrong.
- `MultiVector` / `RaggedMultiVector` container framework (~1.7k lines).
- `cpp/` standalone CMake test and benchmark tree, baseline data.
- TBB / RcppParallel threading. Master's threading model is adequate until
  profiling says otherwise.
- Incremental transmission caches, PAM slot caches, zeta/Möbius transforms.
  Real speedups, but built into the model code. Reintroduce as isolated
  commits against a benchmark after the model is correct.
- C++20 requirement, unless something specific needs it.
- Count observation model. Keep the interface, defer the implementation
  (now slice 10, with a loader and a proposal drawn from real read counts).
- eCOI marginal C++ (`ecoi_marginal.h`). Rewrite from the math, using the
  header's comments and the R oracle it references as the spec. The R oracle
  and its companions (`inst/scripts/prototype_ecoi_*.R`,
  `ecoi_marginal_reference.R`, `validate_ecoi_*.R`,
  `diagnose_ecoi_identifiability.R`, `vignettes/ecoi_marginal_demo.Rmd`) were
  never committed; they live on local branch `ecoi-prototypes-stash` (pinned
  from a stash, 46 files). Push it before relying on it.

### Keep from master that the branch lacks

Seedable runs and `$chain_seeds`, classed `moire_initialization_failure`
diagnostics, the 3.6.0 initialization guards, the monotone Hermite temperature
interpolator, CRAN-ready examples and return docs.

## 4. Build order

Vertical slices, each landing with a ported or new R test and a runnable
example on `namibia_data`.

1. **K populations, explicit labels, flat \(p_k\) prior.** Done 2026-09-15.
   `num_populations`, `population_concentration`, `initial_population_labels`;
   per-population \(p_k\); \(z_i\) by full Gibbs; \(\pi\) by conjugate Gibbs.
   Master's ZTP COI prior shared across populations. Chains return
   `population_labels`, `population_membership`, `population_weights`.
   \(K=1\) is bit-identical to master 3.7.0 for serial, PT, and
   no-relatedness runs under a fixed seed (no extra RNG draws when \(K=1\)).

   Finding at the time: on simulated data with two populations
   (favoured-allele frequency 0.35 vs 0.15, 20 samples each, 30 loci) the
   sampler collapsed to one population from a random start while a run
   started at the true partition held a higher likelihood. This was read as
   sampler stuckness. Slice 3 revised that reading (below): the likelihood is
   always higher with two tables, and under the flat prior the two-table
   state has less posterior mass at that sample size. The true-partition
   start also collapses given enough sweeps. Also found: once a population
   empties, its table random-walks under the flat prior to a vertex (and to
   `NaN`), so it can never be reoccupied.
2. **F-model prior.** Done 2026-09-15, pulled ahead of the label move
   because it changes the target the label move should be scored against.
   `drift_alpha`, `drift_beta`; chains return `population_drift`. Empty
   populations have \((F_k, p_k)\) redrawn from the prior every sweep, an
   exact Gibbs step for that block. \(K=1\) remains bit-identical to master.

   Formulations tried, on the two-population simulation above and a
   three-population one (50 per population, 30 loci), with \(K_{\max}\) at
   and above \(K_{\text{true}}\):

   - \(\mathrm{Dir}(\theta_k p^{\mathrm{anc}})\), \(p^{\mathrm{anc}}\)
     sampled (Falush et al.). Good \(F_k\) estimates when structure is weak
     and every allele is common. With strong structure (\(F_{ST} \approx
     0.2\)) or rare alleles, \(\theta_k p^{\mathrm{anc}}_a < 1\) and the
     density is unbounded at the table's floor, so an allele unobserved in
     a population sinks to \(10^{-12}\), which pulls \(F_k\) up, which lowers
     the concentration further; a singleton population's degenerate table
     drags \(p^{\mathrm{anc}}\) to a vertex. Prior term reached +1100 nats.
     Not robust for data with many rare alleles.
   - \(\mathrm{Dir}(1 + \theta_k p^{\mathrm{anc}})\), \(p^{\mathrm{anc}}\)
     sampled. Tables behave (no floor), but the conditional of
     \(p^{\mathrm{anc}}\) is nearly linear with weak concavity when
     \(\theta_k\) is small, so it collapses to a vertex, after which every
     table disagrees with it and \(F_k \to 1\).
   - \(\mathrm{Dir}(1 + \theta_k p^{\mathrm{pool}})\), pooled table fixed.
     Adopted at the time (since replaced; see the second look below). Two
     populations at \(F_{ST} \approx 0.05\) are recovered from
     a random start at 20 per population with 30 loci (the case slice 1
     could not), at 50 and 100 per population, and at 20 per population with
     100 loci; \(F_k\) estimates land near 0.07–0.10. Strong structure gives
     \(F_k \to 0.9\), the flat prior, as it should.

   Hyperprior on \(F_k\). Beta(1, 9), Beta(1, 3), Beta(0.5, 1) and
   Beta(0.5, 0.5) all recover \(K_{\text{true}}\) when \(K_{\max} =
   K_{\text{true}}\). They differ when \(K_{\max} > K_{\text{true}}\).
   Beta(1, 9) keeps empty populations near the pooled table, which is what
   lets a sample leave a merged population and start a split; it also
   recovers the 20-per-population weak case. Flatter priors turn the merged
   state into a trap in the weak regime. Beta(1, 9) charges ~16 nats per
   strongly differentiated population, which with 8 loci is enough to prefer
   merging two populations at \(F_{ST} \approx 0.2\); with 30 loci it is not.
   Beta(1, 9) was made the default at this point (since replaced by the
   learned prior; see the open questions); the weak-structure, many-loci
   regime is where malaria data live.

   What the F-model did not fix at the time: with \(K_{\max} >
   K_{\text{true}}\) the sampler did not reliably merge two sub-populations
   that each carried a table fitted to their own members, nor dissolve a
   singleton whose table fit its one sample. Slice 3 traced this to the
   allele-frequency Jacobian bug rather than to the label sampler; see
   there. The floor behaviour described under the first two formulations
   above had the same cause.

   **Second look (2026-09-15, after the fix; ADR-0006).** All four
   combinations of \{offset 1, offset 0\} \(\times\) \{pooled fixed,
   sampled\} now recover the partition in every regime. They differ in
   calibration: the offset of one inflates \(F_k\) for differentiated
   populations (0.31–0.57 at true \(F_{ST} = 0.21\)); a fixed pooled table
   in an unbalanced design (80 vs 20) gives the majority \(F \approx 0\) and
   the minority all the drift. Falush et al.'s form with a sampled
   ancestor gives \(F_k\) on the \(F_{ST}\) scale (0.06–0.09, 0.22–0.36,
   0.12–0.18 at true 0.053, 0.21, 0.13), equal drift for unequal
   populations (0.23/0.25), and an ancestral table at the true midpoint.
   Now the default; `ancestral_offset` and `sample_ancestral` keep the
   other variants available.
3. **Label moves that mix.** Done 2026-09-15 for the split-merge half; the
   Metropolized single-sample move is deferred (below). ADR-0005.

   Split-merge (Jain and Neal 2007) with sequential allocation (Dahl 2003),
   adapted to the finite mixture with explicit \(\pi\) and non-conjugate
   tables: the move proposes the labels of a whole population together with
   new tables for the populations whose membership changed, a fresh
   \((F_k, p_k)\) from the prior for a population being emptied, and
   \(\pi\) from its conditional given the proposed counts. Every proposal
   density is evaluated in both directions. Table proposals are
   \(\mathrm{Dir}(\max(\theta_k p^{\mathrm{anc}} + c, 0.5))\) with \(c\) the
   *effective* allele counts of the proposed members (the conjugate
   conditional were the strains' alleles observed; the bound keeps draws
   off the floor `sample_dirichlet` applies, and replaced an additive one
   on 2026-09-16, see "Trapped singletons" below): each sample's
   effective COI \(1 + (m_i - 1)(1 - r_i)\) spread over its latent alleles,
   since the transmission likelihood of a latent set is close to
   \((\sum_{a \in S} p_a)^{m}\). Presence counts miscentre the proposal by
   about one posterior s.d. per parameter, which over \(3L\) parameters
   costs tens of nats; an attempt at centring on the fitted tables instead
   was worse for small groups because it ignored the prior's concentration.
   Balance check: on the weak two-population case with \(K_{\max} = 4\) and
   concentration 0.1, \(P(\geq 3 \text{ occupied})\) is 0.319 without the
   move and 0.323 with it over four seeds of 2000 sweeps, with identical
   mean log-likelihood and drift. Cost is about 7% of a sweep at interval 1.

   The finding that mattered more: instrumenting the merge ratio showed
   the two halves of a spuriously split population held tables ~450 nats
   *worse* for their own members than a fresh count-centred draw, with
   entries at \(10^{-12}\) for alleles their members carry. The cause is
   in master's allele-frequency update: the Jacobian of the logit random
   walk was applied with the wrong sign, rewarding moves toward the
   simplex boundary. Verified on a pure-prior target (Dir(1,1,1,1) gives
   \(p_1 < 0.01\) with probability 1 under the old sign, the exact Beta(1,3)
   under the corrected one). With data the likelihood masks it for common
   alleles; it drives unobserved alleles to the floor and underestimates
   rare ones. This one bug explains the floor behaviour that ruled out the
   sampled ancestral table in slice 2, the singleton and splinter
   populations whose tables fit their few members "perfectly", and the
   merge trap in the strong regime. Fixed; \(K=1\) is no longer
   bit-identical to 3.7.0 by design, and the unit test now checks the
   update against its prior.

   With the fix, the overfitted mixture behaves as Rousseau and Mengersen
   (2011) say it should, given a sparse enough concentration. At
   \(\alpha = 0.01\) (now the default; Malsiner-Walli et al. 2016 use this
   order) every acceptance test passes from random starts across seeds:
   \(K_{\max} = 4\) on the weak case at 50 per population, \(K_{\max} = 3\)
   on the strong case at 8 and 30 loci, and \(K_{\max} = 3\) on the weak
   case at 20 per population, each with two modal groups at purity
   0.95–1.00. At \(\alpha = 0.1\) a third population is transiently occupied
   in about 30% of sweeps; at \(\alpha = 1\) every population stays
   occupied. Beta(1, 9) on \(F_k\) no longer traps the strong 8-locus case.

   Deferred: the Metropolized single-sample move with an informed proposal.
   The Gibbs label update costs \(O(KLT)\) per sample; measured, \(K = 4\)
   adds about 30% to a sweep over \(K = 1\) on 100 samples and 30 loci, so
   the flat-in-\(K\) move is an optimisation for \(K \gtrsim 10\), not a
   prerequisite for correctness. Done under slice 8 (below), with the
   mixing weights as the proposal rather than an informed score.
4. **Post-hoc relabeling and summaries.** Done 2026-09-16.

   ECR (Papastamoulis and Iliopoulos 2010) over Stephens' KL method: the
   sampler stores hard labels, so agreement with a pivot allocation is the
   natural loss, it needs no iteration, and it costs one \(K \times K\)
   assignment per step (0.5 s for Namibia's 2585 samples, 1000 steps,
   \(K = 8\)). The pivot is the allocation at the step of highest log
   posterior across chains, or user-supplied. The permutation is applied to
   labels, membership probabilities, weights, drifts and tables; per-step
   acceptance counters are cumulative and left alone. Populations empty at
   a step tie in the assignment and their prior draws are exchangeable, so
   their order is arbitrary there, which is harmless for every summary
   that excludes empty steps.

   Within a single chain the sampler almost never switches labels (the
   Namibia run had zero non-identity permutations over 1000 steps), so the
   alignment matters between chains, and between steps only when a
   split-merge move re-empties one population and refills another.

   Summaries: `summarize_population_assignments()` averages the stored
   per-step conditional membership probabilities rather than label
   indicators (Rao-Blackwellised, same target); `summarize_population_weights()`
   adds occupancy, the operational "is this population real" number for
   the overfitted mixture; `summarize_population_drift()` excludes empty
   steps and carries the learned prior's mean and concentration;
   `summarize_population_coi()` gives the posterior of each population's
   mean COI over its members; `summarize_ancestral_freqs()` reuses the
   allele-frequency summary on the ancestral table. The old branch's
   `summarize_population_assignments()` (marginal membership, correlation
   matching) was not ported.
5. **Observation-model interface.** Done 2026-09-16. `ObservationModel`
   (`src/observation_model.h`) has the two methods of the old branch's
   seam, `log_likelihood(latent, observed, eps_neg, eps_pos)` and
   `sample_latent_genotype(sampler, observed, coi, eps_pos, eps_neg)`,
   now with `std::vector` arguments and the sampler passed in rather than
   the `std::span` version. `BinaryObservationModel` holds master's
   presence/absence process verbatim, moved out of `Chain` and `Sampler`
   with `max_eps_neg` / `max_eps_pos` as constructor arguments;
   `make_observation_model(params)` is the factory, binary-only for now.
   The chain holds a `shared_ptr<const ObservationModel>` since chains are
   copied into the tempering ladder and the model is stateless. Output is
   bit-identical under a fixed seed for serial, tempered, no-relatedness
   and \(K = 3\) runs (29 chain fields each). The transmission process
   stays on `Chain`: it is the same for any observation model. The count
   (Poisson) model is not ported; it was unvalidated.
6. **Per-population COI hierarchy (opt-in).** Done 2026-09-16,
   [ADR-0008](../adr/0008-population-coi-opt-in.md). `population_coi = TRUE`
   gives each population its own mean \(\lambda_k\) with the existing
   Gamma hyperprior; \(m_i \sim \mathrm{ZTPois}(\lambda_{z_i})\).
   `mean_coi` on `Chain` is a vector of one or \(K\) entries and
   `coi_mean(i)` is the one sample \(i\) is drawn under, so the default
   path is unchanged and bit-identical. What the option touches:
   - The label conditional gains \(P(m_i \mid \lambda_k)\), so COI is a
     clustering feature.
   - The collapsed \(\lambda\) move runs per population over its members;
     an empty population's \(\lambda_k\) is redrawn from the truncated
     hyperprior (Gibbs).
   - Split-merge treats \(\lambda_k\) like drift: a split proposes the new
     population's mean from \(\mathrm{Gamma}(a + \sum m_i, 1/(1/s + n))\)
     over its proposed members (the Poisson-conjugate update, truncation
     ignored), a merge redraws the emptied population's from the prior,
     both truncated to \((10^{-5}, \texttt{max\_coi})\) with their
     densities in the ratio. With no data and split-merge every sweep the
     \(\lambda_k\) reproduce Gamma(4, 0.5) to within Monte Carlo error
     (means 1.98–2.05 over 40 000 draws; \(P(m = 1)\) 0.360–0.364 vs
     0.363).
   - `lam_coi` becomes a list of \(K\) vectors; `relabel_populations()`
     permutes it with the other per-population stores.

   Measured effect on assignments (two populations of 25, 20 loci, COI
   means 1.2 vs 4, \(K_{\max} = 4\)): with clear structure both settings
   find the two populations (purity 0.94–1.00); at the resolution edge
   (`hi = 0.30`) the per-population mean resolved one of two seeds that the
   shared mean collapsed to one population (purity 0.77 vs 0.50), and made
   no difference on the other. One population of 50 with COI means 1.2
   (half) and 5 (half) was not split by COI alone under either setting
   (modal \(K = 1\) on three seeds), though the per-population mean makes
   more transient excursions (mean \(K\) over steps 1.2–1.6 vs 1.1–1.3).
   Recovery of the means themselves is good (true 1.8 / 4.8 by population:
   shared mean gives 2.36 / 4.67 by shrinkage, per-population 1.86 / 6.08).
   Kept opt-in: the gain is at the margin and the model then clusters on
   COI, which is right when populations differ in transmission intensity
   and wrong when COI varies within a site for other reasons.
7. **eCOI marginal and post-hoc recovery.** Per ADR-0002 and
   `posthoc-coi-relatedness-recovery.md`, with \(\epsilon^+\) pooling and a
   sensitivity sweep. Validate against the R oracle on
   `ecoi-prototypes-stash`.

   Done 2026-09-16 in a narrower form, [ADR-0007](../adr/0007-ecoi-is-the-sampler-coordinate.md):
   the model keeps master's priors and only the sampler moves in \(e\).
   `update_eff_coi` replaces `update_r`, `update_eff_coi` and the unused
   `update_m_r`. Per sample: a logit random walk on \(e \in (1,
   \text{max\_coi})\), accepted against the posterior in \((m, e)\)
   coordinates summed over \(m\) (density \(P(m) \mathrm{Beta}(r(e, m)) /
   (m - 1) \prod_l L_l^{\text{temp}}\)), then \(m\) from its exact
   conditional given \(e\); and a jump between the atom \(m = 1\) and
   the continuum, \(r\) drawn from its prior on entry and \(e' - 1\)
   proposed log-uniformly on \((10^{-3}, \text{max\_coi} - 1)\) on exit,
   with ratio \(P(1) L_1 g(e) / \pi_{\text{marg}}(e)\). Latent genotypes
   stay fixed, so \(m \ge \max_l |S_l|\). The per-locus factors
   \(f_l(d) = P(\text{all latent alleles in } d \text{ draws}) (\sum p)^d\)
   depend on \(d\) alone and are computed once per sample up to
   `max_coi`; each \(e\) then costs the \(O(\text{max\_coi}^2)\)
   binomial weights and a weights-by-factors product per locus, in
   double with a per-locus offset. The marginal's per-locus terms match
   `calc_transmission_process` to \(4 \times 10^{-6}\).

   What it found. Master's sampler could not cross \(m = 1\) with
   relatedness on: the likelihood drops \(r\) there and no move changed
   \(r\) at \(m = 1\), so `update_m`'s \(1 \leftrightarrow 2\)
   proposal happened at a frozen \(r\). A first version of the new move
   that skipped the atom trapped monoclonal samples *at* \(m = 1\)
   (\(P(m = 1) = 0.99\)) for the same reason; master trapped them on the
   other side (\(m \approx 4\), \(r = 0.9998\), \(P(m = 1) = 0.30\)).
   With the jump, \(P(m = 1) = 0.81\) for the truly monoclonal samples,
   \(\lambda\) 3.3 against a true mean COI of 3.07 (master 4.4), and two
   seeds agree to RMS 0.06 on per-sample mean \(m\) (master 0.31). With
   no data the sampler reproduces the prior: the \(m\) pmf to three
   decimals, \(r\)'s quantiles to 0.002, \(\lambda\)'s hyperprior within
   Monte Carlo error over 40 000 draws. That test also exposed a second
   master defect: latent genotypes at missing loci were re-proposed in the
   COI moves although nothing reads them, adding an unconstrained variable
   whose admissible set grows with \(m\); they are now empty and untouched.
   Mixing: ESS per 600 draws on 400 Namibia samples 74 → 164 (\(e\)),
   22 → 146 (\(m\)), 30 → 159 (\(r\)) at an unchanged 0.041 s/sweep;
   Namibia mean COI 6.8 → 5.3 with \(e\) unchanged at 2.06.

   Deferred from the original plan: the branch's continuous per-population
   prior on \(e\), per-locus pooled \(\epsilon^+\), and a post-hoc module
   for other COI laws. The returned \((m, r)\) draws are exact conditional
   draws under the fitted \(\mathrm{ZTPois}(\lambda)\), which is the
   recovery ADR-0002 asks for under the model's own law.
8. **Performance.** Profile, then port incremental recalculation ideas one at
   a time. Started 2026-09-16.

   Profile (macOS `sample`, 400 Namibia samples, 26 loci, \(K = 6\),
   main thread only): 28% malloc/free churn from vectors built inside the
   per-locus hot paths (`calc_transmission_process`, the latent-genotype
   proposal, `probAnyMissing`); 23% re-summing the full \(N \times L\)
   likelihood array and the \(N\)-length prior arrays at every MH step;
   13% inclusion–exclusion in `probAnyMissing`; 12% `logf`/`expf`; 8% RNG
   and latent-genotype proposal; 5% observation likelihood. Population
   moves barely register.

   First win, running totals: the likelihood and prior arrays now carry a
   double-precision running sum updated at each write (a `RunningTotal`
   that counts non-finite terms separately, so a \(-\infty\) proposal
   term does not leave NaN behind when it is restored) and re-derived
   once per sweep; the accepted `llik` and `prior` are double too.
   \(O(N^2 L)\) per sweep becomes \(O(NL)\). Namibia full data at
   \(K = 12\): 1.39 to 0.59 s/sweep; the 400 subset 0.070/0.091/0.113 to
   0.059/0.073/0.081 at \(K = 1/6/12\). Not bit-identical (the old float
   sums carried rounding of about 0.002 nats at \(|\ell| \approx 27000\));
   posterior summaries on the subset agree within seed-to-seed variation,
   and 24 seeds of the surplus-population test behave identically on both
   builds. The running total was checked against the exact sum at every
   sweep boundary of a 300-sweep run: the difference was exactly 0, since
   float terms of this magnitude sum exactly in a double.

   Found on the way: `sample_constrained` overflowed `exp()` to `inf` and
   returned a NaN proposal with a NaN Jacobian when the adaptive variance
   grew large. Master rejected it only because the likelihood sum was NaN
   as well; with \(-\infty\) totals the ratio came out `-inf + NaN`, which
   is not less than \(\log u\), and a NaN relatedness was accepted and hung
   the gamma sampler in the next merge proposal. The proposal now returns
   the bound on overflow, and every MH decision goes through
   `mh_reject(log_ratio)`, which rejects a NaN ratio.

   Second win, no allocation in the per-locus path: `calc_transmission_process`
   keeps its two vectors as chain scratch and `probAnyMissing` gains an
   in-place overload; `sample_latent_genotype` writes into the destination
   `latent_genotypes_new[l][i]`, using it as workspace (positives then
   negatives, each segment shuffled in place with the same `std::shuffle`
   calls, so the RNG stream and the draw are unchanged), and returns the
   log probability instead of a `LatentGenotype` by value. Bit-identical
   on four configurations (serial, \(K = 3\), no relatedness, tempered).
   Subset 0.039/0.050/0.055 s/sweep at \(K = 1/6/12\); full Namibia at
   \(K = 12\) 0.41 s/sweep, 3.4× the morning's build.

   What remains is computation, not overhead (\(K = 6\) profile):
   inclusion–exclusion 33%, `logf` 14%, the observation likelihood 9%
   (four `logf` per call on terms that depend only on the sample's
   \(\epsilon\) and the locus's allele count, cacheable per proposal),
   transmission bookkeeping 7%, and about 10% RNG in the latent proposal's
   two full shuffles, where a partial Fisher–Yates over the kept prefix
   would draw a third as many uniforms at the cost of the RNG stream.
   Population moves are still invisible. The `k_ie_max = 10` crossover to
   the EGF path also looks high (at \(k = 8\), \(2^k \cdot n\) vs
   \(k n^2\) with \(n = 25\) favours EGF), but the EGF path works in
   double and would move results at \(k \in [8, 10]\).

   Third win, the flat-in-\(K\) label sweep (`label_gibbs_interval`): the
   one population move that does register at large \(K\) is the Gibbs
   label pass, \(O(KL)\) per sample. Details under "Informed label
   proposal" in §5. 1.3x at \(K_{\max} = 12\), 1.5x at 20; chosen
   automatically from the two kernels' estimated velocities by default.

   Fourth round, the per-call arithmetic (subset, \(K = 6\),
   `label_gibbs_interval = 1`, 0.050 s/sweep at the start). Done in three
   tiers by how they can be verified.

   Bit-identical, checked by a digest of 400 sweeps' draws on two
   configurations (labels and relatedness):
   - Observation log terms cached per (sample, locus) and refreshed on an
     accepted \(\epsilon\) move; confusion counts from an \(O(k)\) walk
     over the latent alleles (`ObservationModel::error_terms`). 0.050 to
     0.047.
   - Inclusion–exclusion over bitmask subsets in the combination
     generator's (size, lexicographic) order, each subset's base built by
     the same subtractions (strip the highest bit), so the sums are the
     same floats; four subsets' power chains interleaved; no scratch
     vector pushes; the base table never shrinks. 0.047 to 0.040.
   - Fixed scratch for the relatedness terms, `resize` for the pam vector,
     and in-place `logitVec`/`logitSum`/`logitScale`/`expitVec` in the
     allele-frequency proposal, which had been allocating about fifteen
     vectors per proposal (6% of the sweep in malloc/free).

   Same distribution, different stream: the latent-genotype proposal keeps
   a prefix of each allele segment, so a partial Fisher–Yates over the
   prefix draws the same subset with `keep` uniforms instead of the
   segment's length (25 draws to keep 0 or 1 on Namibia loci). Checked by
   a \(\chi^2\) on the subset and permutation distributions of the
   standalone routine, posterior summaries against the previous build,
   and the flip rate of the one-sweep starting-partition test over 400
   seeds (5.0% vs 5.75%; the test now tolerates the single flip). 0.040 to
   0.036.

   Same quantity to rounding: the relatedness sum of the transmission
   process, the per-locus factors of the eff-COI move, and its sum over
   \(m\) are evaluated in linear space in double with one log per call
   (binomial weights from a coefficient table and power tables so a rate
   at 0 or 1 gives exact zeros; the product over loci kept as a mantissa
   and binary exponent; a fallback to the log-space form within
   \(10^{-250}\) of the floor). Checked at function level by dumping the
   initial state's 10 400 transmission terms and 9 887 eff-COI marginals
   from both builds under one seed: terms agree to \(2.2 \times 10^{-7}\)
   relative, marginals to ten digits. The first attempt read the locus
   offsets from scratch at commit time, which is wrong for the collapsed
   \(\lambda\) move (it commits every member from stored terms after the
   scratch has moved on); the posterior comparison caught it as a 550-nat
   log-likelihood shift with a seed sd of 37, and the offsets now travel
   with the terms. 0.030 to 0.025.

   Net: subset 0.039/0.050/0.055 to 0.020/0.022/0.026 s/sweep at
   \(K = 1/6/12\). Profile now: inclusion–exclusion 19% (its power loops,
   \(2^k \times \max m\) multiplies per call, with the eff-COI factors
   asking for all \(m \le 25\)), the eff-COI sum 10% plus its `exp` per
   binomial weight (4%), the transmission wrapper 10%, the observation
   likelihood 5%, RNG 4%. Left on the table: the binomial weights of the
   eff-COI sum by recurrence from the mode (about 4%), truncating the sum
   over \(m\) where the ZTPois prior has no mass (changes the target by
   \(<10^{-12}\), so not exact), and the `k_ie_max` crossover.
9. **Lineage-count law and co-transmission (opt-in).** Started 2026-09-17,
   [ADR-0009](../adr/0009-lineage-count-law-and-co-transmission.md). Prompted by
   asking what the prior on \(r\) should be and finding that the question is
   unanswerable in \(r\)'s own units: nobody has a belief about the
   per-locus probability that a strain adds no new lineage, and the flat
   default is an active statement that \(r = 0.37\) is as plausible as
   \(r = 0.05\), which leaves the ZTPois tail as the only thing holding
   \(m\) down at a given \(e\) (\(E[m \mid e = 4.8] = 6.6\) at \(\lambda =
   6\), against 5.5 under a prior that decays; the vignette's COI panel has
   been showing it).

   What the data say, which is more than §2.1 implied. \(e\) is not
   sufficient: the likelihood consumes the whole law of the per-locus
   lineage count \(d\), so configurations matching \(e = E[d]\) still
   differ in \(\mathrm{Var}[d] = (m-1)r(1-r)\). Computed exactly on the
   per-locus distinct-allele count (a function of the observed set, so a
   floor on the information), with \(\epsilon^- = 0.10\),
   \(\epsilon^+ = 0.01\), 10 even alleles:

   - Superinfection against co-transmission at matched \(e\) — \(r = 0\)
     (every locus sees exactly \(m\) lineages) against \(r = 1/3\) — is
     0.037 nats/locus, ~1.1 nats over 30 loci for one sample. Real.
   - The runaway direction, \(m = 5, r = 0.5\) to \(m = 9, r = 0.75\) to
     \(m = 13, r = 0.83\), all at \(e = 3\): 0.003–0.005 nats/locus,
     0.09–0.15 nats over 30 loci. Flat, because those match \(\mathrm{Var}
     [d]\) as well as its mean. So the prior only does work in the
     direction the data cannot see, which is where a flat Beta is wrong,
     and \(m\) and \(r\) are formally identified with the second direction
     10–30x weaker than the first.

   Hence a co-transmission fraction is estimable. With \(m\) summed out
   under its prior (so only evidence surviving a free COI counts) and the
   superinfection component given background relatedness over 0 to 0.15
   rather than exactly zero, the per-sample log-LR is \(+1.8 / -1.4\) at 30
   loci and \(+6.0 / -3.8\) at 100, per-sample information on the fraction
   1.9 and 2.9, so a posterior sd of 0.052 and 0.042 at \(N = 200\) and
   0.023 and 0.019 at \(N = 1000\). Diversity is the binding constraint:
   four alleles per locus is fine (sd 0.048), biallelic is weak
   (\(I = 0.81\), wanting 300+ loci). Overlapping components cost little
   (accuracy 0.77, sd 0.051); \(\lambda = 5\) and \(7\) are marginally
   better than 3, since more strains means more duplication to observe.
   Per-sample evidence is 0.77–0.86 accuracy, a probability to report and
   not a call. Scripts: `/tmp/rinfo2.R`, `/tmp/winfo2.R` (not kept).

   The model, opt-in in the manner of `population_coi`: \(J \sim
   \mathrm{ZTPois}(\lambda_J)\) inoculations, \(B \sim \mathrm{Binom}
   (J, \omega_k)\) of them carrying co-transmitted siblings, a
   co-transmitting inoculation contributing a second lineage at a locus
   with probability \(\psi\). Then \(d = J + \mathrm{Binom}(B, \psi)\) and
   \(e = J + B\psi\). \(\omega_k\) is the co-transmission fraction per
   population with an exact Beta conditional; \((J_i, B_i)\) is an exact
   Gibbs draw over the enumerated grid. A brood of siblings presents as one
   or two lineages per locus however many strains it holds (the progeny of
   one oocyst carry two parental haplotypes), which is why the strain count
   is not a parameter of this model and `coi` becomes \(J\).

   Step one, done 2026-09-17: the law itself, and the family it belongs to
   (§2c, where the framing lives). `LineageLaw` carries the three
   coordinates with a named constructor per instance and the three
   functionals the sampler reads; `LineageWeights` fills a whole weight set
   per call, leaving the inner loops concrete.

   Writing the instances down produced the finding that they nest: \(J = 1\)
   is master's relatedness model exactly, at \(m = B + 1\),
   \(r = 1 - \psi\). Worth having found before building, because it says
   the new model generalises rather than replaces, and it reinterprets
   master's \(r\) as within-brood duplication under an assumption of one
   inoculation. A first attempt to assert a second coincidence — a
   co-transmission instance matching a relatedness instance on part of its
   support — was wrong and the test caught it: a binomial restricted to
   part of its support is not another binomial, so instances at equal eCOI
   really are different models.

   Also renamed at this step: the observation model's latent-genotype bound
   from `coi` to `max_lineages`, which is what it always was. Under the new
   model it is \(J + B\), not \(J\), and a parameter named `coi` would have
   been handed the wrong quantity.

   Step two, done 2026-09-17: the model, as `co_transmission = TRUE`. The
   framework earned its keep here — the only new arithmetic is
   `Chain::sample_law` returning a different instance, plus the moves on
   the new parameters. \(\omega_k\) is an exact Beta Gibbs draw over its
   population's members; \((J_i, B_i)\) an exact Gibbs draw over the
   enumerated grid against the same `ecoi_f_` factors the eff-COI move
   builds; \(\psi\) one MH move per sweep against the full likelihood, and
   \(\lambda\) the existing collapsed move, which needed only a second
   source for its per-sample table. The default path is bit-identical on
   all five configurations, with two co-transmission cases added to the
   harness.

   The sampler did get simpler, as predicted: no logit random walk on
   \(e\), no adaptive variance for it, no trans-dimensional jump to the
   \(m = 1\) atom and no \(1/(m-1)\) Jacobian, monoclonality being the
   ordinary grid point \((1, 0)\). Four of the ADR's quantitative estimates
   turned out wrong once measured and are corrected in its postscript:
   \(\omega\) is recovered about twice as precisely as predicted (sd
   0.018–0.027 at \(N = 200\), 100 eight-allele loci); \(\psi\) can be
   sampled rather than fixed at a cost under 0.002 in \(\omega\)'s sd; the
   runtime cost is 1.6x rather than 3x; and biallelic markers are a
   precondition rather than a weak case, because \(B \le J\) bounds \(e\)
   inside \([J, J(1+\psi)]\) and leaves \(J\) nearly determined by \(e\),
   so weak markers bias the whole decomposition rather than widening it.

   The drift confound the ADR flagged is real and measured: two
   populations of 100 at one \(\omega = 0.4\), fitted without structure,
   give 0.501 at \(F_{ST} = 0.05\) and 0.570 at \(F_{ST} = 0.15\) against
   a no-structure control of 0.434, so the leak runs roughly with
   \(F_{ST}\). Fitting `num_populations = 2` takes the \(F_{ST} = 0.15\)
   leak from +0.14 to +0.02. Slice 2 is therefore a precondition for
   reporting \(\omega_k\), which is what the ADR predicted.

   Two things this leaves open. \(\omega\) has a baseline upward bias near
   +0.03 that survives the no-structure control and appears at every truth
   tried, still unexplained. And the default relatedness prior is
   untouched: the flat Beta that started this still inflates \(m\) for
   everyone not using the new model.

   **Calibration and mixing (later on 2026-09-17).** The +0.03 was run
   down with pure simulation-based calibration, every parameter drawn
   from the fit's own prior, and it turned out to be three things stacked.
   Two were defects in code both models share: `sample_latent_genotype`
   misstated its own density when the lineage bound truncated the
   false-negative draw, and the joint moves entered the proposal term with
   the wrong sign, so the chain targeted \(\pi(L)\,q(L)^2\); and the joint
   moves were the only way a sample's latents could change, at 1–9%
   acceptance, so \(L\) sat where it was initialised. Fixed by computing
   the reverse density directly, a per-locus independence move on the
   latents, and a slice sampler for \(\psi\). The third was mixing along
   two ridges specific to this model. \(B\) cannot rise while the bound
   \(J + B\) forbids a third allele and no third allele can enter while
   \(B\) is low, which the joint moves crossed rarely because they redrew
   every locus; they now redraw only the loci whose observation reaches
   the smaller bound (a data-determined set, so still symmetric), which
   took acceptance from 5–9% to 18% and applies to the default model too.
   And \((\omega, \psi)\): extra lineages are marginally
   \(\mathrm{Binom}(J, \omega\psi)\), so the posterior runs along the
   product and only the across-locus variance of \(B\) picks a point on
   it. A collapsed move on \(\omega_k\) with \((J, B)\) summed out over the
   grid, and a collapsed move along the ridge (\(\psi\) proposed, every
   \(\omega_k\) scaled to hold the product, Jacobian \((\psi/\psi')^K\),
   grid rebuilt at the proposal) took \(\tau_\omega\) from 172 sweeps to
   73, \(\tau_\psi\) from 82 to 64 and \(\tau_{\Sigma B}\) from 187 to 82,
   at 1.6x the sweep cost. A collapsed \(\omega\) move alone did nothing,
   which is how the ridge was found: \(\omega \leftrightarrow B\) had never
   been the bottleneck. After all of it, 128-replicate SBC at \(N = 60\),
   30 six-allele loci: \(\omega\) rank mean 0.543 (KS \(p = 0.08\)),
   \(\psi\) 0.493 (\(p = 0.99\)), \(\lambda\) \(p = 0.61\), error rates
   0.499/0.499, \(J\) bias +0.016; the relatedness model calibrates the
   same way. The residual bias is gone.

   **What the calibrated sampler then exposed.** The recovery test
   (\(N = 120\), 60 eight-allele loci, \(\omega = 0.6\)) came back at 0.38
   under the package defaults, identically at 400 and 1500 sweeps, so not
   mixing: the defaults put \(\mathrm{Beta}(1, 1)\) on the error rates
   over \([0, 2]\), one expected false call per locus a priori, and the
   fit settled at 0.34 expected false negatives and 0.2 false positives per
   locus against truths of 0.1 and 0.01, explaining the extra alleles as
   noise and losing 0.5 strains per sample. Bounding the range to
   \([0, 0.1] \times [0, 0.5]\) gives 0.59 with the truth inside the
   interval and the strain count within 0.03. The earlier sampler passed
   this test because \(B\) was trapped near its initialisation, not
   because the posterior was right. This is the error-rate/lineage
   confound of a presence/absence observation model, and it is the
   strongest argument yet for a read-count observation model (§1.5 seam);
   until then the error range is a third precondition for reporting
   \(\omega_k\), alongside multiallelic markers and modelled structure.

   **Namibia, and the predictive check that stops the claim.** Fitted to
   the source data of the bundled `namibia_data` (2585 samples, 26
   microsatellites of 7–35 alleles, Tessema et al. eLife 2019), the model
   reads \(\omega \approx 0.78\), \(\psi \approx 0.28\), \(\lambda = 1.29\),
   and reproduces what the two prior analyses of these data reported: 77%
   polyclonal (76.7% by the paper's own naive definition, 78% by the
   model's) and the district ordering Andara \(\approx\) Rundu > Nyangana >
   Zambezi that the MOIRE paper tied to transmission intensity. Zambezi is
   also the one component the F-model separates (\(F_{ST}\) 0.080). The new
   part is mechanistic: the diversity those papers measured with \(1 -
   F_{WS}\) and MOI decomposes here into co-transmission rather than
   superinfection, which bears on their reading of Rundu's high within-host
   diversity as importation — though co-transmission and importation are
   not exclusive, and what the decomposition rules out is multiple
   *independent* infection events. \(\psi = 0.28\) implies sibling IBD of
   0.72 against 0.5 for full siblings, i.e. substantial selfing, which the
   setting predicts and nothing in the prior pushed toward.

   All of which is undercut by a posterior predictive check on the
   statistic the decomposition actually rests on. Both within-host models
   carry two free parameters per sample and so can match any mean lineage
   count; they differ only in how the across-locus *variance* is
   constrained. Replicating from each model's own draws, the observed
   within-sample across-locus variance of the allele count is 0.721 against
   0.435 (co-transmission) and 0.502 (relatedness), with every dispersion
   statistic at \(p = 0.00\) — the variance-to-mean slope 1.31 against
   0.71/0.80, and an excess of both single-allele loci (0.626 against
   0.569) and \(\ge 5\)-allele loci (0.028 against 0.020), so the data are
   bimodally overdispersed relative to both. Between-locus and residual
   components are each short by about a factor of two (0.104 vs 0.049;
   0.629 vs 0.39/0.46), the residual being the larger absolute gap.
   Co-transmission is the *further* of the two from the observed variance,
   as the more constrained model should be, so \(\omega \approx 0.8\) is
   most plausibly absorbing dispersion the model cannot express. Its
   stability under the nuisance sweep (weight-averaged \(\omega\) 0.770 to
   0.804 over a 17x range in assumed dropout) means precisely estimated,
   not correctly estimated. ADR-0009's postscript 2 has the full table and
   the two candidate sources, both observation-side: unequal within-host
   strain proportions (the residual half) and per-locus assay efficiency
   (the between-locus half). This is the real case for the read-count seam
   of §1.5 — a demonstrated misfit rather than a prior sensitivity — and
   until something reproduces the dispersion, \(\omega_k\) is exploratory.
   `calc_transmission_process` and `eff_coi_log_marginal` had been building
   the same law by different arithmetic, a coefficient table in linear
   space against `lgamma` plus an `exp` per term; they now share the first.
   That also removes the eff-COI sum's `exp` per weight, which §4 listed as
   4% left on the table: measured at 5% on the 400-sample Namibia subset,
   0.0219/0.0254/0.0285 to 0.0207/0.0241/0.0270 s/sweep at
   \(K = 1/6/12\).

   Bit-identical on five configurations (serial with and without
   relatedness, \(K = 3\), tempered, `population_coi`), which is weaker
   evidence than it sounds: the weights reach the draws only through
   acceptance decisions, so a change of \(10^{-16}\) essentially never
   shows. The law is therefore checked directly against `dbinom` over a
   grid of the family's coordinates through an internal export
   (`test-lineage-law.R`), along with each instance, both reductions, the
   three functionals, and the degenerate rates \(q = 0\) and
   \(q = 1\), which are why the law is evaluated in linear space at all: a
   log form takes \(\log 0\) there and carries NaN into the ratio. Keeping
   the summation order of the previous linear-space form is what preserves
   bit identity, and it is why the weight is written with the complement
   index, \(\binom{n}{n-k}(1-q)^{n-k}q^k\).

   Found on the way: the bundled `mcmc_results` had been the fixture for
   "results saved before population structure still summarise", and
   regenerating it on 2026-09-16 gave it the population level, so the test
   was asserting the old shape of a dataset that no longer had it. It now
   builds the legacy shape itself.

10. **Read-count observation model.** Done 2026-09-17, model (b) of the
    three below; the postscript records what it cost to get right and what
    it did and did not buy. Slice 9's predictive check ended in a
    30–40% shortfall of across-locus variance that presence/absence data
    cannot resolve, and an unpublished amplicon panel (1215 samples, 165 loci of median 5 alleles, median
    depth 1700 reads, Highland and Lowland) carries the reads that could.

    **What the loader carries.** `load_long_form_data()` takes a `reads`
    column and returns `read_counts` shaped exactly like `data` and
    aligned to the same allele order, so `read_counts[[l]][[i]] > 0` *is*
    `data[[l]][[i]]`; a `depth` matrix; and `detection_floor`, the
    smallest read count and within-locus fraction the upstream filter
    left, which for that panel is a 1% fraction floor. `min_depth` marks a
    sample-locus missing under a depth threshold and clears its calls.
    The presence/absence path is bit-identical without counts and the
    counts are inert in `run_mcmc()`, so count data fit today under the
    binary model. The floor is reported rather than applied because the
    count model has to condition on it: an allele under 1% was removed,
    not absent.

    **What the counts show, and so what the model needs.** Four facts
    from the panel, each pointing at a term.

    - *Proportions are unequal and consistent within a host.* At
      polyallelic loci the minor allele's read fraction has median 0.134
      with 5% under 0.015, and a sample's median minor fraction has
      across-sample IQR 0.204 against a within-sample IQR of 0.065. A
      host is a few strains at fixed proportions, and a minor strain at
      3% is what drops out. This is the residual half of the missing
      variance and the reason `eps_neg` is not a per-sample constant: a
      per-locus dropout probability that depends on how unequal the host
      is, its depth there and the floor.
    - *Depth is per locus as much as per sample.* Locus median depth
      spans 160 to 11,395 reads (71x; variance of \(\log_{10}\) locus
      medians 0.116 against 0.335 for samples). This is the between-locus
      half of the missing variance, and it is *observed*: depth enters the
      count model as a known offset, not as a latent per-locus efficiency
      to estimate.
    - *Dropout is depth-dependent below a few hundred reads and flat
      above.* Within mixed samples, centring each sample's polyallelic
      rate, loci under 200 reads sit 7 points low and loci over 500 reads
      within 1 point of the sample mean. The binary model's constant
      `eps_neg` averages over that; a count model with the floor gets it
      free.
    - *The floor binds.* 8.8% of minor calls in mixed samples are within
      2x of the 1% floor. Low-fraction calls (under 3%) are *depleted* at
      the locus's most common allele (29.7% against 62.7% of all calls),
      the opposite of what contamination or index hopping would produce
      and what a minor strain masked wherever it shares the major strain's
      allele does produce. They are real lineages, and the floor is
      censoring more of them.

    **Three candidate models**, in order of how much of the missing
    variance each can express.

    - *(a) Symmetric Dirichlet-multinomial.* Keep the latent genotype as
      the set of present alleles and give the present alleles exchangeable
      proportions, \(y_{il} \sim \mathrm{DirMult}(D_{il}, \alpha
      \mathbf 1 + \) error mass). Gains the depth offset and the floor but
      says nothing about hosts being unequal; misses the larger half.
    - *(b) Per-host unevenness, unphased* — **recommended first slice.**
      Each sample carries a concentration \(\kappa_i\) governing how
      unequal its strain proportions are. At a locus where the latent
      genotype has \(a\) alleles, their proportions are
      \(\mathrm{Dirichlet}(\kappa_i \mathbf 1_a)\) integrated out, reads
      are multinomial at depth \(D_{il}\) with false-positive mass
      \(\epsilon^+_i\) spread over absent alleles, and the observation is
      *censored at the floor*: alleles whose fraction would fall under
      \(\tau\) are unobserved, which is the model's dropout. This is one
      latent per sample, keeps the genotype-as-set representation that
      `ObservationModel`, the lineage law and all the collapsed moves
      assume, and is exactly the per-sample dropout heterogeneity the
      within-sample IQR of 0.065 exhibits. It does not know *which*
      strain is minor across loci, so it explains the consistency of the
      minor fraction's *level* but not its identity; that is what the
      residual variance needs.
    - *(c) Phased strain proportions.* \(\pi_i \sim \mathrm{Dirichlet}\)
      over the \(J + B\) (or \(m\)) strains, shared across loci, with a
      latent strain-to-allele assignment per locus. Expresses everything
      including which lineage is minor, and is what the eventual
      predictive check on the minor fraction's within-host consistency
      would need. It replaces the genotype set with an assignment, which
      touches the lineage law's counting argument, the latent-genotype
      proposals and the eff-COI factors, and multiplies the latent state
      by the strain count. Second slice if (b) leaves variance on the
      table.

    **Seam changes for (b).** `ObservationModel` takes `observed` as a
    binary vector; the count model needs the count vector, the depth and
    the floor, so `observed` becomes a per-sample-locus struct carrying
    all four (the binary model reads only the first). `ObservationErrorTerms`
    is per (sample, locus) already and gains \(\kappa_i\) and \(D_{il}\).
    `sample_latent_genotype` keeps its contract (a proposal the chain
    corrects) but should propose from the fractions: an allele at 40% is
    a lineage, one at 1.2% might be either. \(\kappa_i\) gets a
    hierarchical prior across samples, mixed by MH; the false-positive
    mass replaces `eps_pos` for count data. The simulator gains strain
    proportions and a floor so the model can be SBC'd. Success criterion
    is the predictive check that failed in slice 9, run on the amplicon panel: the
    across-locus variance of the allele count, the variance-to-mean slope,
    and the tails at 1 and \(\ge 5\) alleles, from the model's own draws.
    Then \(\omega_k\) on Highland against Lowland, with the transmission
    contrast as the external check.

    **Postscript, 2026-09-17: what the two dropouts cost to separate.**
    The model shipped is (b). `CountObservationModel` holds it,
    `ObservationModel` now passes an `Observation` (calls, counts, depth,
    bucket) and a `SampleErrorState` (the two error rates, \(\kappa\), and
    how far the per-size tables are filled) rather than four scalars, and
    the chain owns a per-sample `ObservationSampleCache` the terms point
    into, because the dropout table and the count terms are per sample and
    the terms struct is per locus. Bit-identical on the five
    configurations, once `initialize_kappa` was stopped from spending a
    draw the presence/absence path never spent.

    Three things were wrong on the way, and the middle one is the
    interesting one.

    - A lone lineage takes every read, so a pure floor model gives it
      dropout probability exactly zero, and \(-\infty \times 0\) is NaN.
      Fixing the arithmetic was not the answer: a single-allele genotype
      whose allele is unreported is a state the chain has to be able to
      occupy, and the assay really can lose an allele outright. Dropout
      therefore has two sources, the floor and the assay, and
      \(\epsilon^-\) goes on meaning something -- the half the reads cannot
      see.
    - The counts are censored below, so conditioning their density on
      clearing the floor introduces a normaliser, and that normaliser is
      the same probability the reported-set factor already charges. Left
      in, it counts the floor twice, and because the surviving fractions
      then look more even than the host is, \(\kappa\) reads high: 0.73
      against a truth of 0.3. Cancelling the *whole* reporting factor
      fixed \(\kappa\) (0.45) and broke everything else -- with nothing
      holding it down \(\epsilon^-\) ran to 0.69 against 0.10 under
      presence/absence, and the lineage count went with it, 3.54 against a
      truth of 2.50. Only the floor's half cancels. The assay's half is a
      plain Bernoulli and has to stay, which is what identifies
      \(\epsilon^-\) at all.
    - The Dirichlet-multinomial's multinomial coefficient cancels from
      every acceptance ratio, so leaving it out cost nothing in the
      posterior and put the reported log likelihood two orders of
      magnitude off, which would have shifted the tempered chains against
      each other by a chain-dependent constant.

    A simulator bug sat underneath all of it and is worth recording
    because it wasted the most time: `true_genotypes` holds the number of
    strains carrying each allele, not an indicator, so testing `== 1`
    treated every allele two strains shared as spurious and gave it a
    sliver of the reads. The fix is also the right mechanism: strain
    proportions are Dirichlet over strains, so by aggregation an allele
    carried by \(c\) of them has concentration \(\kappa c\).

    **Measured.** \(\kappa\) recovers at 1 ([0.98, 1.13] at 80 samples and
    50 eight-allele loci) and at 3 (2.59), and reads high at 0.3 (0.45),
    where the floor hides 0.32 alleles per sample and locus and the
    residual censoring in the count term bites. \(\epsilon^+\) is the
    clear win: 0.014 against a truth of 0.01, where presence/absence says
    0.042, because a read fraction says what a presence does not. Cost is
    2.3x a presence/absence sweep on 200 amplicon-panel samples over 157 loci,
    0.07 against 0.03 s/sweep.

    **The predictive check does not settle the Namibia question.** Run on
    200 amplicon-panel samples, both models reproduce the across-locus variance
    of the allele count (observed 0.169; count 0.187, presence/absence
    0.192), so the 30-40% shortfall that motivated this slice does not
    appear here at all. That is a property of the panel rather than a
    vindication: that panel averages 1.24 alleles per locus against
    Namibia's much richer microsatellites, so it barely exercises
    dispersion. What the counts do fix is the single-allele tail, which
    presence/absence misses at \(p = 0.00\) (0.780 against 0.793) and the
    count model matches at \(p = 0.57\).

    **A simulation where the filter does create the variance, 2026-09-21.**
    The phased assignment is not the next step: one observation per host
    does not identify which lineage is minor across loci. The check that
    is in reach is whether unequal proportions plus the floor, on a
    diverse panel, produce a variance the presence/absence model cannot
    match. They do not. With 60 samples, 30 loci of 24 alleles,
    \(\kappa = 0.3\), mean COI 3 and relatedness 0, the floor lifts the
    within-sample variance from 0.32 on the true genotypes to 0.46 on the
    filtered calls. Replicating from the count model at the true
    parameters gives 0.46, so the check is calibrated, and the posterior
    predictive ratios are 1.10 (count) and 1.06 (presence/absence): both
    cover the filtered variance, and presence/absence does not fall short.
    A 12-allele panel does not even create the lift (filter ratio about
    1.01). The free per-sample false-negative rate absorbs the extra
    scatter this mechanism makes. Twelve alleles with \(\kappa = 8\) is
    the same story, both ratios about 1.10. So this is not the Namibia
    gap.

    **Marker noise, same day.** Six of thirty loci drop present alleles
    at an expected-count rate of 4 and the rest at 0.05, relatedness 0,
    no count filter. Against a twin that uses the average rate, the
    within-sample variance rises by 17% and the residual does not rise
    at all; the between-locus piece goes from 0.06 to 0.17. Presence/absence
    matches the mean count (2.36 against 2.35) and the residual (ratio
    1.08) by spending complexity of infection, and misses the locus means:
    predicted between-locus variance 0.037 against 0.165, so the total
    variance ratio is 0.86. Replicating with the true locus rates
    recovers 0.65 against the observed 0.64. A per-locus term would close
    that 14% and leave the residual, which is the larger Namibia deficit,
    untouched. Not worth a parameter.

    **The error rates are prior-determined, and that is the answer.**
    \(\epsilon^-\) is unidentified under both observation models: it sits
    at 0.136-0.152 whatever the truth is over a 180x range (0.01 to 1.8),
    and weakening the prior from 1000 to 100 pseudo-observations barely
    moves the posterior, which is what no information looks like. Two
    mechanistic explanations were tested and both were wrong: there is no
    count-model truncation defect, because \(\epsilon^-\) misbehaves
    identically under presence/absence on binary data and the
    Dirichlet-multinomial factorisation is exact by aggregation; and
    multinomial sampling noise is not the missing channel either, because
    the count-based dropout probability differs from the model's Beta tail
    by a factor of 1.0-1.5 on a base of 0.005, implying a detection limit
    of 0.0089-0.0112 at every depth against an assumed 0.01. A dropped
    allele simply leaves no trace to learn from.

    The practical resolution is now the package default. False positives
    are rare and false negatives moderately so, so `run_mcmc()` centres
    them at 0.005 and 0.1 expected per locus (`Beta(1, 399)` and
    `Beta(10, 190)` on the unit scale, times `max_eps = 2`). At truths of
    0.01, 0.1 and 0.4 expected false negatives per locus, with
    \(\epsilon^+\) at 0.005, eCOI bias is +0.003, +0.004 and +0.018 and
    \(\kappa\) reads 1.187-1.190 against 1.2, where a flat prior costs
    -0.265 at the high end. Being wrong is survivable and asymmetric: with
    a truth of 0.2, centring the prior 4x low costs -0.018 in eCOI, 2x low
    -0.010, 2x high +0.047 and 4x high +0.137. Overstating dropout is the
    expensive direction, because the model invents lineages to carry the
    alleles it believes were lost, so err low. Within 2x of the truth
    holds eCOI bias under 0.05. This supersedes the `max_eps` bounds of
    §slice 9 as the control: the bounds were a blunt version of the same
    instrument.

    **What is left is real, and it is not a rate.** Detection in the
    amplicon panel depends on depth in a way no per-sample rate can
    express. Restricted to sample-loci above 300 reads, where a 1%
    fraction filter predicts a flat limit, a host's own deeper loci are
    1.14x more polyallelic than its shallower ones (\(p < 2 \times
    10^{-16}\), 1169 hosts). The within-host pairing holds COI fixed, so
    that gradient cannot be biology. The 1% cut is false-positive
    control: every allele in the file sits at \(\ge 0.010\), and at depth
    \(> 3\mathrm{k}\) the smallest kept allele already has 32 reads.
    Switching to raw counts would reintroduce artifacts. The assay is
    the other cut: a present allele drops when its Beta share falls under
    \(\tau = \max(\tau_{\text{filter}}, (T - 0.5)/D)\), with default
    \(T = 20\). At high depth the pipeline binds and 0.4% alleles stay
    unobservable; at low depth \(T/D\) binds, which is where a true 4%
    allele is six expected reads rather than 320. `detection_reads = 0`
    leaves only the pipeline. A 10% minor allele at \(T = 20\) has
    detection ratio \(\approx 1.24\) between depths 700 and 5000, in
    range of the 1.14x. Per-allele \(\lambda = D \cdot c/m\) (using
    strain counts rather than genotype size) is the next tightening if a
    residual remains between majors and minors at the same locus.

## 5. Open questions

- \(\lambda\) (the shared COI mean). Resolved 2026-09-16 for the case that
  matters. `update_mean_coi` now runs directly after `update_eff_coi` and,
  with relatedness on, accepts \(\lambda'\) against the target with every
  \(m_i\) summed out at its current \(e_i\) (each sample's `EffCoiTerms`
  from the eCOI move, an \(O(N \cdot \text{max\_coi})\) sum), then
  redraws the \(m_i\) under \(\lambda'\); atom samples contribute
  \(P(1 \mid \lambda)\). Simulation, 3000 draws: ESS 39 (master) → 136
  (slice 7) → 472; \(m\)'s ESS 1041 → 1325; Namibia \(m\) 146 → 205 per
  600 draws; no cost. With no data it does not help (ESS ~200 per 40 000
  either way): there \(\lambda\) is coupled to the free \(e_i\) through
  \(m \ge e\), and a joint rescaling of the \(e_i\) with \(\lambda\)
  would be the next step. Not worth it while data pin the \(e_i\). The
  same collapsed form carries over to a per-population \(\lambda_k\)
  (slice 6, done): sum over that population's members.

- Informed label proposal. Resolved 2026-09-16 without a score: the
  Metropolized move (`label_gibbs_interval`) proposes \(k' \sim \pi\),
  which is the prior factor of the Gibbs conditional and cancels in the
  ratio, leaving the likelihood ratio under \(p_{k'}\) versus
  \(p_{z_i}\) (plus the COI prior ratio with `population_coi`). The
  current transmission sum is recovered from the stored likelihood less
  the observation term, so the move costs one transmission evaluation per
  locus. Prior reproduced exactly with no data (occupancy distribution
  matches Gibbs to 0.002). On 300 samples, 60 loci, three true
  populations: 0.040 → 0.031 s/sweep at \(K_{\max} = 12\) and 0.050 →
  0.033 at 20 with \(M = 10\), same modal partition on four seeds. On
  weakly separated populations (\(K_{\max} = 4\)) the label switch rate
  drops from 0.11 to 0.08–0.10 and the saving is 10%, so the default stays
  \(M = 1\). An informed score (monoclonal approximation, Jaccard) would
  raise acceptance for ambiguous samples; not needed while the move is
  only a large-\(K\) optimisation. Membership is the Rao-Blackwellized
  conditional on Gibbs sweeps and one-hot on the others, so it stays
  consistent with the labels through split-merge events.

  Made adaptive the same day (`label_gibbs_interval = "auto"`, now the
  default). The Gibbs pass has every \(L_k\) and \(\pi\) in hand, so for
  the state it leaves it can write down both kernels' expected label
  switches next sweep: \(1 - p_{z_i}\) for Gibbs and
  \(\sum_{k' \ne z_i} \pi_{k'} \min(1, L_{k'}/L_{z_i})\) for the
  Metropolized move, at \(O(K)\) per sample. Velocity is switches per
  unit cost of the whole sweep; as a ratio of linear functions of the
  Gibbs fraction it is monotone, so the choice is between the endpoints,
  Gibbs every sweep or Metropolized with Gibbs every 10. Cost is counted,
  not timed, so that the decision and the draws are reproducible under a
  seed: transmission evaluations plus 0.25 per observation term for the
  label passes, and 3x the transmission evaluations for the rest of the
  sweep, the factor fitted to the measured Metropolized/Gibbs sweep-time
  ratios (0.91 at \(K_{\max} = 4\), 0.74 at 12, on 80 samples x 20 loci),
  which the count alone understated because latent-genotype proposals and
  priors are not transmission evaluations. The decision is remade at each
  Gibbs pass of burn-in with 5% hysteresis (one Metropolized pass in ten
  runs while on Gibbs to keep its cost current) and frozen from the first
  sample on, as the proposal variances are. Predicted switches per sweep
  against measured: 10.5/7.2 vs 9.9/6.9 (Gibbs/Metropolized, weak
  \(K_{\max} = 4\)), 13.8/8.1 vs 12.3/6.9 (weak \(K_{\max} = 12\)).
  Decisions: Gibbs on both weak cases (there Gibbs has more switches per
  second even at \(K_{\max} = 12\): 3961 vs 3017), Metropolized on
  well-separated data at \(K_{\max} = 8\), 12 and 20, where neither
  kernel moves a label and the floor of \(10^{-3}\) switches makes cost
  decide. The criterion is conservative toward Gibbs: it credits only
  label movement, not the extra sweeps the rest of the model gets. Per
  chain `label_schedule` reports the interval, the two velocities and
  their ingredients.
- How does parallel tempering interact with \(K > 1\)? Swaps are valid under
  label symmetry, but the recorded chain hops between label modes and
  post-hoc relabeling has to absorb it. Possibly relabel at swap time.
- Prior on \(F_k\): a shared Beta(1, 9). Revisited under ADR-0006's model
  against Beta(1, 3), Beta(1, 1) and Beta(0.5, 0.5) on five regimes.
  \(F_k\) estimates are prior-independent wherever the data carry
  information (30 loci: 0.04–0.13, 0.22–0.26, 0.30–0.36 against
  Dirichlet-implied 0.053, 0.22, 0.25); only the 8-locus case moves, where
  Beta(1, 9) gives 0.26–0.33 against 0.22 and flatter priors 0.27–0.45.
  Recovery and emptying are the same under all four. Kept as the fixed
  fallback, a mild version of STRUCTURE's small-\(F\) prior (mean 0.01
  there), useful only where data are thin.

  **Hierarchical prior, now the default** (`hierarchical_drift`): \(F_k \sim
  \mathrm{Beta}(\mu\kappa, (1-\mu)\kappa)\), \(\mu \sim U(0,1)\),
  \(\kappa \sim \mathrm{Gamma}(2, \text{scale } 10)\), for data with no
  prior sense of the scale of differentiation (the Namibia set). MH on
  \(\mathrm{logit}\,\mu\) and \(\log\kappa\) given the *occupied*
  populations' drifts; empty populations' drifts are prior draws with no
  data behind them, so they are marginalised out of the step and redrawn
  from the updated prior right after (a partially collapsed Gibbs pair).
  Verified: \(\kappa\)'s marginal with all data missing matches its
  hyperprior (mean 20.1, sd 14.3, tails 0.090/0.094 against 0.090/0.092);
  both moves match their exact conditionals in a Rao–Blackwell check
  (\(\mu\): 0.001 ± 0.006, \(\kappa\): −0.12 ± 0.79). Four populations at
  a shared \(F = 0.3\) with 8 loci give \(\mu = 0.31\), \(\kappa \approx
  25\), drifts 0.27–0.35.

  **On the Namibia data** (`namibia_data`, 2585 samples, 26 loci, 6–35
  alleles; 400 sampled evenly across the four health districts,
  \(K_{\max} = 6\), 2000 + 1000 sweeps, three seeds each):

  | prior | learned | modal sizes | stability |
  |---|---|---|---|
  | hierarchical | \(\mu\) 0.056–0.061, \(\kappa \approx 31\) | 290,42,24,17,16,11 | 0.90–0.95 |
  | fixed Beta(1, 9) | — | 124,112,83,30,29,22 | 0.75–0.86 |
  | fixed Beta(1, 19) | — | 285,42,24,19,17,13 | 0.92–0.95 |

  Stability is the agreement of modal labels between the first and second
  half of the samples. The learned prior lands at about half the default's
  mean and three times its concentration: real drift here is small
  (\(F_k\) 0.01–0.08) and homogeneous. The default's extra licence to
  differentiate lets the majority group fragment into two or three
  roughly equal pieces whose labels are unstable; setting the fixed prior
  to Beta(1, 19), the scale the hierarchical version learned, reproduces
  the hierarchical answer. So the hierarchical prior is not adding
  flexibility here, it is finding the tighter prior the data want, which
  is what a fixed default cannot do across data sets. Note the
  log-likelihood is *higher* under the loose prior (−26890 to −26960
  versus −27020 to −27070): the extra drift buys fit to noise, so it is
  not the quantity to compare. Little of the structure is geographic under
  any prior (districts are spread across populations; permutation \(p\)
  from 0.001 to 0.097 across runs), consistent with the low
  differentiation reported for this region.

  All 2585 samples, \(K_{\max} = 8\), 2000 + 1000 sweeps (about an hour
  per run by the progress bar): hierarchical learns \(\mu = 0.073\),
  \(\kappa = 33\) and gives one majority population of 1910 (\(F =
  0.018\), spread evenly across the four districts) plus seven satellites
  of 53–156 samples at \(F\) 0.05–0.12, stability 0.979. Fixed Beta(1, 9)
  finds the same satellites but splits the majority into 835/739/366/312
  at \(F\) 0.017–0.030, stability 0.917. Two satellites appear in both runs
  with identical composition (60 samples at \(F = 0.12\) and 88 at
  \(F = 0.054\), both Kavango-only) and two are Zambezi-enriched (56% and
  39% against an 18% base rate), so they look like real clusters, plausibly
  the related transmission groups reported for these districts. The
  Kavango/Zambezi regional difference is not resolved as a split of the
  majority under either prior; at \(F_{ST}\) of a percent or so it does not
  pay for the label entropy of dividing 1900 samples.

  **Both runs were saturated**: every one of the \(K_{\max}\) populations
  was occupied at every recorded step (found 2026-09-16 while chasing the
  split move; see the open question below). The sizes above are therefore
  lower bounds on the structure, not the mixture's own choice of \(K\).
  Rerunning the 400-sample subset at \(K_{\max} = 12\) (hierarchical,
  2000 + 1000, 5.5 min) leaves 10–11 occupied with one to two empty:
  modal sizes 201, 45, 26, 25, 24, 22, 18, 17, 13, 9; satellite drifts
  0.04–0.075 and the majority 0.011; learned \(\mu = 0.056\),
  \(\kappa = 45\). With empties available 582 splits were proposed and 0
  accepted, and 0 of 2415 merges, so the partition is stable rather than
  churning. Many small, tight groups is what related-infection clusters
  would look like under this model. The full data will need
  \(K_{\max}\) of 20 or more (runtime scales with \(K\): about an hour at
  8), not yet run.

  Two things found on the way. (1) The drift now has a floor of
  \(10^{-6}\) (was `FLT_MIN`): below it the tables are pinned to the
  ancestor anyway, and at `FLT_MIN` \(\theta \approx 10^{38}\) makes
  libc++'s gamma sampler overflow internally and never return; the
  hierarchical prior with no data can wander there, the fixed prior cannot
  in practice. The Beta prior is now explicitly truncated to
  \([10^{-6}, 0.99]\) with its normalising constant, and empty populations
  draw from the truncated distribution by inversion; `rdirichlet` returns
  a shape-weighted vertex instead of NaN when every gamma draw underflows.
  (2) A funnel: with no data, \((F_k, \text{tables}_k)\) mix slowly at small
  \(F_k\) (tables pinned, moves to larger \(F\) lose peak height), which
  biases a finite chain's \(F\) marginal low; mild under a fixed prior
  (0.47 for 0.5 at 10 loci) but a trap under the hierarchical one (0.26),
  since a small \(\mu\) pulls every \(F_k\) down together. Requires a
  population with no data pinning its tables, so it is a test artefact,
  not a data regime; a non-centred move on \((\theta, \text{tables})\)
  would remove it if it ever mattered (open question).
- \(F_k\) is the Dirichlet-scale \(F\), not the moment \(F_{ST}\). The two
  agree when differentiation is spread across alleles and disagree when it
  is concentrated: two populations at (0.85, 0.05, 0.05, 0.05) versus
  (0.05, 0.85, 0.05, 0.05) have moment \(F_{ST} = 0.54\) but the Dirichlet
  likelihood implies \(F = 0.25\), and the sampler returns 0.30–0.36. A
  one-parameter Dirichlet cannot fit per-allele variances; this is the
  F-model's known limitation, not an estimation problem.
- Prior on the ancestral table: flat for now. With few populations the
  ancestor is informed by only \(K\) tables of \(\theta_k\)
  pseudo-observations each; a hierarchical concentration would tighten it if
  real data show it wandering.
- Non-centred drift move. A joint proposal on \((\theta_k, \text{tables}_k)\)
  that rescales each table's deviation from the ancestor by
  \(\sqrt{(\theta+1)/(\theta'+1)}\) (with the affine Jacobian) would walk
  along the funnel at small \(F_k\) instead of across it. Only matters for
  a population whose tables nothing pins; not needed on any data regime
  seen.
- Split acceptance on large populations. Resolved 2026-09-16, and not
  what it looked like. The Namibia runs reported 0 accepted splits in
  1385 attempts; instrumenting the ratio showed no split was ever
  *proposed* after convergence, because all \(K_{\max}\) populations were
  occupied at every recorded step (6 of 6 on the 400-sample subset, 8 of
  8 on the full data, under both priors) and `propose_split` returns
  early with no empty population to split into, having counted the
  attempt. So the Namibia data hold at least \(K_{\max}\) populations'
  worth of structure and those runs need a larger \(K_{\max}\) before the
  overfitted-mixture logic can say how many; the counter now separates
  `split_blocked` from `split_attempt`.

  The proposal itself was checked from a merged start (all labels 1,
  \(K_{\max} = 2\); weights now initialised from the labels, so sweep 1
  cannot scatter it, and under the F-model the merged table starts at the
  pooled empirical frequencies, i.e. the converged merged fit). At
  \(F \approx 0.05\) with 300 per population the one-pass sequential
  allocation proposes 322/278 against a 300/300 truth and is accepted
  first time (+1400 nats). At \(F \approx 0.013\) with 500 per population
  the proposal is lopsided (155/845) but still accepted (+64 to +246
  nats) and Gibbs refines it to purity 0.9; at 150 per population the
  same. Jain and Neal's restricted Gibbs scans (implemented behind a
  `split_merge_scans` option, with the sequential allocation as launch
  state and the final scan as the proposal) changed none of this: same
  first-sweep acceptance, no sharper proposals over 1, 2 or 4 scans, about
  10% more per sweep, and on the Namibia subset the merge side's proposal
  term got 360 nats worse because the scanned launch state lands in a
  different arrangement of the weakly separated samples than the current
  one. The option was removed rather than shipped inert. What does bound
  merges of large weakly differentiated groups is the label entropy of
  reproducing one specific division of hundreds of samples (proposal
  terms of \(-1100\) nats on Namibia), which no launch scheme removes and
  which the Gibbs moves work around one sample at a time.
- Trapped singletons. Seen 2026-09-16 on the surplus-population test
  (two true populations of 20 at 30 loci, \(K_{\max} = 3\)): about one
  seed in thirty leaves one sample alone in its own population, with
  weight 0.025, drift 0.16 and a table fitted to its own genotype, and
  neither move undoes it. Gibbs cannot, because 30 loci of a tailored
  table outweigh the weight. The merge move proposed it 15 times in 400
  sweeps and never accepted: likelihood cost 31 nats, prior gain 116, but
  the proposal-density ratio \(\log q_{\text{rev}} - \log q_{\text{fwd}}\)
  between \(-110\) and \(-155\). Decomposed, the reverse split's terms
  (allocation \(\approx -1\), current tables under their proposal shapes
  70 + 140, weights 3) against the forward merge's (merged table 142,
  emptied population's prior table 157 which cancels against its prior,
  weights 24). The state the sampler should reach is 170 nats better
  than the trap, but a proposed merge lands only 85 nats better: the
  Dirichlet table proposal \(\text{Dir}(1 + \theta p_{\text{anc}} +
  \text{effective counts})\) is off the true conditional by about a nat
  per free parameter over 90 of them, and for a merge that lands on the
  wrong side. Pre-existing, independent of the running-totals change,
  and a candidate explanation for \(K_{\max}\) saturating on Namibia.
  Resolved 2026-09-16, and the mismatch was not spread over 90
  parameters: it was the additive one in the proposal shape. Evaluating
  the trapped state's current tables under alternative shapes, the
  singleton's table had log density 76 under \(1 + \theta p + c\), 95
  under \(0.5 + \theta p + c\), 101 under \(0.3 + \theta p + c\), 104
  under \(0.1 + \theta p + c\); a 2-member table gained 30 nats, even a
  19-member table 23. The reason: the conditional of a small
  population's table is close to \(\mathrm{Dir}(\theta p + c)\), which at
  alleles the members do not carry has concentration near 1 and lets
  the frequency sit near zero, where the proposal's 2 makes it
  improbable. The full table-dependent part of the merge ratio
  (transmission likelihood, table priors, both proposal densities),
  averaged over 8 forward draws on the same states: singleton merges
  from \(-56\) to \(-83\) at offset 1 to \(-3\) to \(-30\) with a lower
  bound of 0.5 (additive 0.1 and lower bounds of 0.3 and 0.1 all within
  a few nats of each other); merging the two halves of one true
  population (11 + 9) from \(-8\) to \(+16\). The remaining, non-table
  part of the ratio (labels and weights under the sparse prior) is
  about \(+15\), so most of these now clear. The shape is now
  \(\max(\theta p + c, 0.5)\): exactly the conjugate form wherever the
  concentration is already comfortable, lifted only for rare alleles;
  \(0.5\) keeps the floor probability per allele at \(10^{-6}\), where
  an additive \(0.1\) would let it reach \(10^{-12 \cdot 0.12}
  \approx 0.04\) for a rare unobserved allele and the continuous
  density evaluated at a floored draw would be badly overstated. Seed 99
  now resolves; 25 seeds of the surplus test all clean; the suite
  passes. On the Namibia subset at \(K_{\max} = 12\) nothing changed
  (10 to 11 occupied, smallest populations 13 to 15 samples, merging
  them costs 100 to 250 nats of likelihood), so the population count
  there is not a singleton artefact. The sequential allocation still
  scores against the smoothed predictive \(1 + \theta p + c\); that is a
  separate device used identically in both directions.
- Conjugate table updates. If latent genotypes were augmented with
  per-strain allele counts, \(p_{kl}\) would have a Dirichlet conditional
  and could be drawn exactly instead of by SALT, which would speed up
  mixing of the tables generally. The effective-count approximation used by
  the split-merge proposals is a step in that direction. Sizeable change to
  the core sampler.
- Concentration hyperprior. Malsiner-Walli et al. put a Gamma hyperprior
  on the concentration and learn it; we fix it at 0.01. Worth doing if
  real data sets disagree on the right order of magnitude.
- Per-population vs global \(\epsilon^\pm\).
