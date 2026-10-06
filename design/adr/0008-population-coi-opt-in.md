---
status: accepted
date: 2026-09-16
---

# A per-population mean COI is an option, not the default

`multi-pop-inference` named its COI hyperparameters `population_coi_*` but
held one value for all populations; a per-population hierarchy was the
intent. MOIRE-PS builds it as `run_mcmc(population_coi = TRUE)` and leaves
it off.

## Decision

With the option on, \(m_i \sim \mathrm{ZTPois}(\lambda_{z_i})\) and each
\(\lambda_k\) has the Gamma(`mean_coi_shape`, `mean_coi_scale`) hyperprior
independently. There is no second level tying the \(\lambda_k\) together;
the hyperprior is the same one the shared mean has, so a population with
few members falls back to it. Every move that reads the mean reads the one
for the sample's population:

- The label conditional gains \(P(m_i \mid \lambda_k)\).
- The collapsed \(\lambda\) move (slice 7) runs per population over its
  members; an empty population's mean is a Gibbs draw from the truncated
  hyperprior.
- Split-merge treats \(\lambda_k\) as it treats drift. A split draws the new
  population's mean from the Poisson-conjugate
  \(\mathrm{Gamma}(a + \sum m_i,\ 1/(1/s + n))\) over its proposed members;
  a merge redraws the emptied population's from the prior. Both are
  truncated to \((10^{-5}, \texttt{max\_coi})\) and enter the ratio with
  their densities. With no data the \(\lambda_k\) reproduce their prior
  with split-merge running every sweep.

With the option off the code path is the shared mean and output is
bit-identical to before.

## Why not default

Turning it on makes COI a clustering feature. That is right where
populations differ in transmission intensity, which is the case the
Namibia data motivate, and wrong where COI varies within a site for other
reasons (age, immunity, treatment history), where it would pull the labels
toward a COI split the allele frequencies do not support. On simulation
(two populations of 25, 20 loci, means 1.2 and 4) the option resolved one
of two seeds at the edge of what the frequencies alone resolve and changed
nothing away from that edge; one population with a bimodal COI was not
split by COI alone at \(n = 50\), though it made more transient excursions.
A gain at the margin does not justify changing what the labels mean by
default. The user who wants transmission intensity per population turns it
on and reads `lam_coi` per population.

## Consequences

- `lam_coi` and `mean_coi` become lists of \(K\) vectors, permuted by
  `relabel_populations()`; `mean_coi_accept` and `mean_coi_var` have
  \(K\) entries.
- The shared mean shrinks populations toward each other (1.8 / 4.8 true
  gave 2.36 / 4.67); the per-population mean does not (1.86 / 6.08, the
  second inflated by the weak identification of large COI).
- A hierarchy on the \(\lambda_k\) (a learned mean and spread, as for
  drift) is the natural next step if the independent hyperprior proves too
  loose for many small populations; nothing in the moves depends on the
  hyperprior being fixed.
