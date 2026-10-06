---
status: accepted
date: 2026-09-15
---

# MOIRE-PS is rewritten on master, not merged from multi-pop-inference

`multi-pop-inference` (51 commits, ~21k added lines) branched from `dev` before
3.5.0 and never saw the 3.5–3.7 stability, seeding, and CRAN work. Its
population model is interleaved with a perf layer (incremental transmission
caches, `MultiVector`, TBB) that rewrote the same hot paths master rewrote for
numerical stability; a merge conflicts in 23 files including every likelihood
file. We take the ideas (recorded in `design/history/moire-ps-build-log.md`) and rebuild on
`master` 3.7.0 in vertical slices, keeping the old branches pushed as read-only
reference. `feat/update-p-zeta-propagation` does not run and is treated the
same way.

## Consequences

- MOIRE-PS keeps master's hard-won correctness (3.6.0 initialization guards,
  adaptive `prob_any_missing`) as its baseline.
- The branch's measured speedups are lost until reintroduced deliberately, one
  at a time, after the model is correct.
- Anyone needing multi-population results before PS is ready runs analyses
  from `multi-pop-inference` as-is.
