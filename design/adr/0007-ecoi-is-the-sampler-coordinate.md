---
status: accepted; the "model unchanged" framing is amended by ADR-0009 (the model is the default, not a constraint) and ADR-0019 (`r_beta = 3` default)
date: 2026-09-16
---

# Effective COI is the sampler's coordinate; the model keeps master's priors

Slice 7 was planned as a port of the eCOI branch's model: a continuous prior
on \(e\) per population, \(m\) summed out against a COI law, per-locus pooled
\(\epsilon^+\) to hold the split identifiable, and a post-hoc module to
recover \(m\), \(r\) and the monoclonal fraction under a stated COI law. What
shipped is narrower. The model is master's, unchanged: \(m_i \sim
\mathrm{ZTPois}(\lambda)\), \(r_i \sim \mathrm{Beta}(a, b)\), independent.
Only the sampler moves in \(e\).

## Decision

Replace the per-sample updates of \(r\) and of \((m, r)\) with one move on
\(e = 1 + (m - 1)(1 - r)\). In \((m, e)\) coordinates the posterior is
master's density times the Jacobian \(1 / (m - 1)\). The move proposes
\(e'\) by a logit random walk, accepts against that density summed over
\(m\), and then draws \(m\) from its exact conditional given \(e'\), whose
terms the sum has just produced. A second step jumps between the atom
\(m = 1\) (where \(e = 1\) and \(r\) has its prior as conditional) and the
continuum, proposing \(e' - 1\) log-uniformly on the way out. Both steps are
ordinary MH on the joint; the posterior is the same as before.

## Why not the branch's model

- Master's model was never the problem the branch diagnosed; its sampler
  was. Testing the move showed that with `allow_relatedness = TRUE` master
  could not cross \(m = 1\): the likelihood drops \(r\) there, nothing moved
  \(r\) at \(m = 1\), and the only way across was `update_m` at whatever
  \(r\) the sample carried. Samples the data put at \(e \approx 1\) sat at
  \(m \ge 2\), \(r\) within \(10^{-3}\) of one, where the likelihood is flat
  in \(m\) and \(m\) follows its prior; this inflated COI and \(\lambda\)
  (4.4 against a true 3 on simulation; 6.8 to 5.3 on Namibia). A sampler
  change fixes that; a model change would have confounded it.
- Keeping the model keeps every validation exact: with no data the sampler
  must reproduce the prior, and it does (the \(m\) pmf to three decimals,
  \(r\)'s quantiles, \(\lambda\)'s hyperprior). The branch model has no
  such oracle short of its own R reference.
- The identifiability finding (ADR-0002, design doc §2.1) is a property of
  the likelihood, so it applies to master's model too, but the sampler now
  moves \(m\) freely at fixed \(e\), and the \((m, r)\) draws it returns are
  exact conditional draws under the model's own COI law. That is the
  post-hoc recovery, with the COI law being the fitted \(\mathrm{ZTPois}
  (\lambda)\). Sensitivity to other COI laws remains a downstream exercise
  on the stored \(e\) draws.
- Pooling \(\epsilon^+\) per locus is a change to the error model that
  users would see. It is not needed to make this move correct. It stays an
  option for later, to be judged on data.

## Consequences

- `coi` and `relatedness` draws are still returned and are still posterior
  draws, now well mixed; `summarize_effective_coi()` is unchanged. Chains
  report `eff_coi_accept` and `eff_coi_var` in place of `r_accept`,
  `m_r_accept` and `m_r_var`; `r_var` remains for the joint sample move.
- COI estimates with relatedness on drop relative to 3.7.0 wherever
  samples are near monoclonal; \(e\) does not move. Users comparing to
  earlier runs will see it.
- Cost per sweep is unchanged on Namibia (0.041 s at \(K = 1\)): the sum
  over \(m\) reuses one set of per-locus draw-count factors, and one move
  replaces two. Effective sample size per draw rises 2 to 7 times.
- \(\lambda\)'s update takes the same collapsed form: accepted against the
  target with the \(m_i\) summed out at their current \(e_i\), reusing the
  per-sample terms, then the \(m_i\) redrawn. Its ESS rose 12-fold over
  master on simulation. With no data \(\lambda\) stays coupled to the
  free \(e_i\); a joint rescaling would address that if it ever mattered.
- A per-population COI hierarchy (slice 6) attaches to \(\lambda\), not to
  \(e\), and is unaffected by this decision.

## Postscript (2026-09-17, ADR-0009)

"The model is master's, unchanged" was the right call for what this ADR was
deciding and is not a standing constraint. ADR-0009 puts a co-transmission
model behind the per-locus lineage-count law as an opt-in, and keeping the
model here is what makes that cheap: the move already sums the likelihood
over that law at fixed per-locus factors, so another model is another set of
weights rather than another sampler. The one thing this ADR did leave
unexamined is the relatedness prior it inherited, which is flat by default
and inflates \(m\) at fixed \(e\); see ADR-0009's opening.

## Amended 2026-10-06

The spatial prior on effective COI (ADR-0012) attaches a hierarchy to \(e\),
not only to \(\lambda\), when relatedness is on.

## Amended 2026-11-29 (ADR-0014)

With clone sharing, each clone a sample carries is a strain with a lineage
of its own, so its law is d = b + Binom(m - b, 1 - r) with b = max(1, clones
carried). The move works in e = b + (m - b)(1 - r), the Jacobian is
1 / (m - b), and the atom is m = b, where e = b and r has its prior as
conditional; the jump out proposes e - b log-uniformly on (10^-3,
max_coi - b). For b = 1, every sample without clone sharing, the move is
the one above and its chains are bit-identical.
