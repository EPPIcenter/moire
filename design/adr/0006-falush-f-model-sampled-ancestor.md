---
status: accepted (amended by ADR-0028: log-space frequency state and removal of the 1e-12 simplex floor)
date: 2026-09-15
supersedes: the F-model formulation in ADR-0004
---

# Falush et al.'s F-model with a sampled ancestral table

The population table prior is \(p_{kl} \sim \mathrm{Dir}(\theta_k\,
p^{\mathrm{anc}}_l)\), \(\theta_k = (1 - F_k)/F_k\), with the ancestral table
\(p^{\mathrm{anc}}\) given a flat Dirichlet prior and sampled by the same
one-allele logit random walk as the population tables. This is the model of
Falush, Stephens and Pritchard (2003) as written. Its prior mean is the
ancestral table and its variance is \(F_k\, p^{\mathrm{anc}} (1 -
p^{\mathrm{anc}})\), so \(F_k\) is on the \(F_{ST}\) scale and comparable
across populations and data sets. ADR-0004 had adopted
\(\mathrm{Dir}(1 + \theta_k p^{\mathrm{pool}})\) with the shared table fixed
at the pooled observed frequencies, after both sampled-ancestor variants
failed through floor behaviour; ADR-0005 traced that behaviour to the
allele-frequency Jacobian bug. Both knobs remain available
(`ancestral_offset`, `sample_ancestral`) so the comparison can be repeated.

## Evidence

All four combinations were re-run after the fix on five simulated regimes
(two populations; weak \(F_{ST} = 0.053\) at 20 and 50 per population, strong
\(F_{ST} = 0.21\) at 8 and 30 loci, and a rare-allele case with
\(F_{ST} = 0.13\)), each with \(K_{\max} = K_{\mathrm{true}} + 1\) or \(+2\)
and two seeds. Every combination now recovers the partition in every regime
(two modal groups, purity 0.95–1.00), so structure recovery no longer
discriminates. Calibration of \(F_k\) does:

| form | ancestor | weak (0.053) | strong (0.21) | rare (0.13) |
|---|---|---|---|---|
| offset 1 | fixed pooled | 0.04–0.08 | 0.31–0.57 | 0.17–0.22 |
| offset 1 | sampled | 0.17–0.44 | 0.33–0.66 | 0.26–0.49 |
| offset 0 | fixed pooled | 0.04–0.07 | 0.22–0.35 | 0.11–0.14 |
| offset 0 | sampled | 0.06–0.09 | 0.22–0.36 | 0.12–0.18 |

The offset of one pulls the prior mean toward uniform, so \(F_k\) has to
grow to allow real differentiation. With the offset and a sampled ancestor
the ancestral table's conditional is weakly informed and wanders (smallest
entry \(4 \times 10^{-7}\)); one seed lands on three groups. Under Falush's
form the sampled ancestor stays interior (smallest entry \(3 \times 10^{-3}\)
to \(3 \times 10^{-2}\)) and within 0.02–0.04 of the pooled table.

Fixed pooled versus sampled separates on unequal population sizes. At 80 vs
20 samples the pooled table is nearly the large population's table, so with
it fixed the large population gets \(F \approx 0\) and the small one carries
all the drift (0.21 weak, 0.72 strong under offset 1; 0.10 and 0.35 under
offset 0). Sampled, the ancestor is estimated at the true midpoint (0.25 on
every allele where pooled is 0.30, 0.28, 0.23, 0.19) and both populations
drift about equally: 0.07/0.07 weak, 0.23/0.25 strong.

## Considered options

- Keep ADR-0004's form. Simpler (no ancestral update) and it recovers
  structure, but \(F_k\) is not interpretable as \(F_{ST}\) and depends on
  which population happens to be largest.
- Falush's form with the pooled table fixed. Calibrated in balanced
  designs; in unbalanced ones \(F_k\) measures distance from the majority,
  not from an ancestor.
- Bounded density via the offset with a sampled ancestor. Worst of the four.
- A hierarchical prior on the ancestor (Dirichlet with learned concentration)
  instead of flat. Not needed on the evidence; the flat prior with \(K\)
  tables of \(\theta_k\) pseudo-observations each identifies the ancestor well
  enough at \(K = 2\).

## Consequences

- Concentrations below one are back, and with them an unbounded prior
  density at the boundary. This is the prior's intent for alleles rare in the
  ancestor and unobserved in a population, and the corrected logit random
  walk samples it. The split-merge table *proposals* floor each concentration at 0.5 so
  their draws never hit the floor `sample_dirichlet` applies; a proposal need
  not share the prior's form. Balance re-checked: \(P(\geq 3\) occupied\()\)
  0.227 without the move and 0.212 with it over five seeds of 3000 sweeps.
- Prior draws for an empty population can sit at a vertex when the drift
  draw is large; their mean is the ancestral table. Tests assert the mean.
- Per sweep, one extra logit random walk over \(L \times A\) ancestral
  entries; cost is not measurable against the tables' \(K \times L \times A\).
- `ancestral_freqs` is a new per-chain output, `ancestral_freq_accept` a new
  acceptance counter.
- Beta(1, 9) on \(F_k\) was chosen before the Jacobian fix for a reason
  that no longer applies (keeping empty populations near the pooled table).
  Re-checked against Beta(1, 3), Beta(1, 1) and Beta(0.5, 0.5): estimates
  are prior-independent with 30 loci and differ only with 8, where
  Beta(1, 9) is closest to the truth. Recovery and emptying are the same
  under all four. Beta(1, 9) is the fixed prior under `hierarchical_drift = FALSE`, a mild
  small-\(F\) prior in the spirit of STRUCTURE's default, and the starting
  value of the learned prior. `hierarchical_drift = TRUE`, the default,
  learns the prior's mean and concentration from the populations instead
  (mean uniform, concentration Gamma(2, scale 10)), for data sets where the
  scale of differentiation is unknown. On `namibia_data` it learns
  \(\mu \approx 0.06\), \(\kappa \approx 31\) — half the default's mean,
  three times its concentration — and the majority population stops
  fragmenting (modal-label stability 0.90–0.95 against 0.75–0.86). The
  design notes record the verification and the Namibia comparison. The drift is floored at \(10^{-6}\) and its Beta prior is
  truncated to \([10^{-6}, 0.99]\) with the normalising constant, which the
  learned prior needs and the fixed one did not.
- \(F_k\) is the \(F\) of the Dirichlet likelihood. It equals the moment
  \(F_{ST}\) when differentiation is spread across alleles and falls below
  it when concentrated on a few (moment 0.54 versus Dirichlet 0.25 for
  (0.85, 0.05, 0.05, 0.05) against (0.05, 0.85, 0.05, 0.05)). Users
  comparing \(F_k\) with published \(F_{ST}\) should expect that.
