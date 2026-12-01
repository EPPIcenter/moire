---
status: accepted
date: 2026-11-30
---

# Exact EGF marginalization of latent genotypes (`marginalize_latents`)

Adds an opt-in exact marginalization engine (`src/egf_marginal.h`,
`src/egf_marginal.cpp`) that integrates out latent genotypes analytically under
the binary observation model (`count_observation = FALSE`) via exponential
generating functions (EGFs), keeping `marginalize_latents = FALSE` as the
default.

## Context

In the default binary-observation sampler, every sample–locus pair carries an
explicit latent genotype $g_{il} \subseteq \{1, \dots, A_l\}$ updated by
Metropolis–Hastings and Gibbs moves (`update_latent_genotypes`,
`update_samples`). Explicit latent genotypes are cheap per sweep—especially
inside `update_eps_neg` and `update_eps_pos`, which reduce to integer
allele-call counts—and mix well on typical datasets, but they introduce three
structural friction points:

1. **Latent-state coupling** across population labels (`update_z`), clone
   founders (`update_clone_founders`), and COI/relatedness (`update_eff_coi`),
   particularly in unlabelled mixtures ($K > 1$).
2. **Ill-conditioned starts** when observed allele counts exceed `max_coi`
   or false-positive / false-negative rates start tight, requiring retry loops
   to find finite-likelihood latent assignments.
3. **Non-differentiability** of the discrete latent genotype state with respect
   to allele frequencies $p$ and false-positive / false-negative rates
   $(\varepsilon^+, \varepsilon^-)$.

Because the binary observation model factors independently across alleles
given $g_{il}$, the sum over all $2^{A_l} - 1$ non-empty latent genotypes
admits an exact closed-form EGF that never enumerates subsets and never
subtracts inclusion–exclusion terms.

## Decision

### 1. Positive-term EGF marginalization

For a sample with per-allele false-positive rate $q^+$ and false-negative rate
$q^-$ at a locus with allele frequencies $p_1, \dots, p_{A_l}$ and binary calls
$y \in \{0, 1\}^{A_l}$, define $\psi_{a,0} = (q^+)^{y_a}(1 - q^+)^{1 - y_a}$
and $\psi_{a,1} = (1 - q^-)^{y_a}(q^-)^{1 - y_a}$, and the per-allele EGF
factor:

$$E_a(x) = \psi_{a,0} + \psi_{a,1}\bigl(e^{p_a x} - 1\bigr), \qquad
  C_a(x) = \psi_{a,1} e^{p_a x}.$$

Every coefficient of $E_a(x)$ and $C_a(x)$ is non-negative.

- **Plain (no shared clones):** The marginal probability of $y$ given $d \ge 1$
  fresh lineages is $M(d) = d!\,[x^d] \prod_{a=1}^{A_l} E_a(x)$, summed against
  the lineage-count law $P(d \mid \text{law})$. Because $d \ge 1$, the empty
  genotype ($d = 0$ term) is excluded automatically.
- **With shared clones (ADR-0014):** For $f \le 4$ carried clone founders
  with founder mismatch rate $\eta$ and distinct allele set $F_{\text{uniq}}$ of size
  $u \le f$, the exact marginal over present founder subsets $S \subseteq \{1,\dots,f\}$
  is accumulated over the $2^u$ covered subsets $U \subseteq F_{\text{uniq}}$
  using a binary tree of depth $u$ over $F_{\text{uniq}}$ on top of the base
  product $\prod_{a \notin F_{\text{uniq}}} E_a(x)$, divided by the exact
  normalization $Z = \sum_d P(d \mid \text{law}) P(\mathrm{Binom}(f, 1 - \eta) \le d)$.
- **Exact conditional latent recording:** When `record_latent_genotypes = TRUE`,
  `EgfMarginal::sample_latent_genotype()` draws
  $g_{il} \sim P(g \mid y_{il}, \text{law}, F, \eta, p, q^+, q^-)$ on demand
  at recorded steps via an exact backward DP over the forward polynomial layers
  using a separate deterministic recording PRNG, leaving the MCMC trajectory
  bit-identical to `record_latent_genotypes = FALSE`.
- **Reverse-mode adjoints:** `EgfMarginal::log_likelihood_and_grad()` computes
  exact derivatives with respect to $p$, $q^+$, and $q^-$ in a single backward
  pass (verified to $\le 1.9 \times 10^{-8}$ relative error against central
  finite differences).

### 2. Power-sum formal-`exp` shortcut and inductive cancellation guard

Direct allele-by-allele convolution costs $O(A_l \cdot \text{top}^2)$, which
becomes expensive at polymorphic microhaplotypes ($A_l = 15\text{–}60$). For
the unobserved uncovered allele set $N = \{a : y_a = 0, a \notin F_{\text{uniq}}\}$
with $r = q^- / (1 - q^+)$, factoring $(1 - q^+)^{|N|}$ yields:

$$\prod_{a \in N} E_a(x) = (1 - q^+)^{|N|} \exp\!\left(\sum_{k=1}^{\text{top}} \frac{c_k(r)}{k} S_k x^k\right), \qquad S_k = \sum_{a \in N} p_a^k,$$

where $c_k(r) = k [y^k] \log(1 + r(e^y - 1))$ are the scaled Bernoulli cumulants
(radius of convergence $\ge \pi$, memoized by $r$). Power sums $S_k$ are
accumulated directly per sample (never subtracted from a shared locus total),
and only the $|y| \approx 1\text{–}4$ observed or founder alleles are convolved
directly, reducing per-call cost to $O(A_l \cdot \text{top} + (1 + |y|)\cdot \text{top}^2)$.
In `founder_row()`, unobserved alleles are scored via the Horner ratio identity
$C_a(x)/E_a(x) = \sum_{j=0}^{\infty} c_{j+1}(r) p_a^j x^j$.

Because $c_k(r)$ alternates in sign, the formal exponential recurrence
$U_m = \frac{1}{m}\sum_{k=1}^m h_k U_{m-k}$ ($h_k = c_k(r) S_k$) is paired with
the inductive majorant
$\text{abs\_U}_0 = U_0$,
$\text{abs\_U}_m = \frac{1}{m}\sum_{k=1}^m |h_k| \text{abs\_U}_{m-k}$,
which bounds total cancellation across all recurrence depths. Whenever
$|N| < 4$, $r > 0.5$, $\text{deg} > 64$, $U_m \le 0$, or
$\text{abs\_U}_m > 10^3 U_m$, evaluation falls back automatically to the exact
positive-term allele-by-allele DP. Where the power-sum fast path runs
(typically $\text{top} \lesssim 20$ depending on $r$ and $p$, across
$A_l \in \{5, 15, 30, 60\}$, $r \le 0.5$, and $0\text{–}3$ founders), it
matches exact positive-term DP to $\le 1.3 \times 10^{-14}$ (and matches
60-digit arithmetic to $4 \times 10^{-15}$); at higher degrees such as
$\text{top} \ge 32$, the conservative per-degree majorant guard triggers
fallback to the exact positive-term DP so accuracy remains exact.

### 3. `PowerSumSalt` cache for single-allele frequency proposals

In `Chain::update_p()` and `Chain::site_field_sites()`, proposing one allele
$a$ rescales all other $A_l - 1$ alleles by a common factor
$\alpha = (1 - p'_a)/(1 - p_a)$. `EgfMarginal::PowerSumSalt` caches the
base-scale power sums $S_k$, observed-allele product $Q(u)$, and cumulative
scale factor $\sigma$, scoring each proposal in $O(\text{deg}^2)$ (independent
of $A_l$) and committing on accept. When a moving unobserved allele holds
$p_{\text{old}}^k > (1 - 10^{-6}) S_k$, $S_k$ is recomputed directly from $N$
rather than by subtraction; when $\sigma \notin [10^{-3}, 10^3]$ or the
cancellation guard triggers, the proposal falls back to full evaluation and
rebuilds the cache on accept. Note that `PowerSumSalt` tracks `float` allele
frequencies in `double`, so cached and direct `float` evaluations agree to
$\sim 10^{-7}$ (float32 rounding), well within MH acceptance tolerance and
verified by `sweep_state_probe`.

### 4. Fixed-founder fallback for capped clone groups (`K > 1`)

Under `marginalize_latents = TRUE`, every allele can enter a latent genotype
via false negative and carries its own frequency, so `group_locus_classes()`
assigns radix $A_l$ to every clone in a group. For multi-clone groups at
polymorphic loci ($A_l^c > 512$), collapsed-founder enumeration exceeds
`max_group_founder_classes = 512`. Rather than leaving the group frozen in
place, `update_clone_groups()` falls back to an exact Gibbs conditional draw
of the group's population holding current `clone_founders` fixed
(`move_clone_group_fixed_founders()` without families;
`urn_population_log_weights()` with legacy urn families), while still
incrementing `clone_group_capped` for telemetry. Because the cap condition
$A_l^c > 512$ depends only on clone count and $A_l$—both invariant under the
move—the fixed-founder Gibbs step satisfies exact detailed balance. This is
verified by `label_kernel_probe` against `fresh_group_given_founders` (error
$< 10^{-4}$ for both non-family and urn modes) and by $K = 2$, $A_l = 24$
exact-start Geweke checks.

### 5. Exploratory opt-in (`marginalize_latents = FALSE` default)

`marginalize_latents` is incompatible with `count_observation = TRUE`
(refused in `R/options.R`) and remains **off by default** (Paper 2 /
exploratory in `design/status.md`). Benchmarks on
`R CMD INSTALL --preclean` (`-O2`) builds (`data-raw/profiling/egf_marginal_bench.R`)
show that while the power-sum shortcut cuts high-$A_l$ cost nearly in half
versus naive EGF convolution:

- Raw sweep speed sits at `0.76×–0.87×` baseline on simulated $A_l \in \{5, 15, 30\}$,
  `0.56×–0.57×` on Zambezi $K=1$ / $K=3$ ($N = 457, L = 26, A_l \in [4, 29]$),
  and `0.85×` on the Zambezi paper config (`site_field + clone_families + 2 parents`),
  primarily because baseline's `update_eps_neg`/`update_eps_pos` are $O(L \cdot A_l)$
  integer counts with zero transmission calls.
- ESS per CPU-second beats baseline on unlabelled population mixing (`z(pi)`
  `3.26×` on Zambezi $K=3$), COI mixing (`m_i` `1.20×–1.27×` on simulated
  $A_l = 15$ and Zambezi paper config), and ill-conditioned starts (zero
  initialization failures even when $|y| > \text{max\_coi}$), while sitting at
  `0.52×–0.93×` on `p`, `eps_pos`, `eps_neg`, and `e_i` on standard runs.

Opt-in gives users the mixing, initialization-failure avoidance, and
exact-gradient benefits where needed without slowing default binary fits.

## Consequences

- `run_mcmc()` accepts `marginalize_latents` (default `FALSE`, resolved in
  `R/options.R`, recorded in `fit$sampler_args$marginalize_latents`). Because
  it targets the identical posterior, `fit$model` is unchanged.
- Checkpoints and windowed Parquet stores (`ADR-0020`) work unchanged:
  `EgfMarginal::clear_memos()` runs inside `Chain::canonicalize()`, and
  on-demand conditional latent draws stream cleanly to Parquet when
  `record_latent_genotypes = TRUE`.
- `EgfMarginal::log_likelihood_and_grad()` provides a validated differentiable
  marginal likelihood foundation for any future gradient-based sampler work.
