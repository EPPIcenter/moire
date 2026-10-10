---
status: accepted
date: 2026-10-09
---

# Moves keep their own save and restore; a probe checks what they leave

Every move in `Chain` proposes, rescores the terms it touched, and on
rejection restores them, through about 18 `save_*`/`restore_*` helpers over
paired `_new`/`_old` arrays. The 2026-10-06 architecture review proposed a
move transaction instead: a journal that records each slot when a move first
writes it and commits or rolls back in one place, with `llik` and `prior`
derived from it.

## Decision

Keep the hand-written save and restore. Check it instead:
`sweep_state_probe()` (`src/chain_probe.cpp`, `test-move-state.R`) runs
sweeps through `MCMC::sweep` and, after every move, compares each cached
term with a fresh rescore of the chain and each saved copy with its live
one. A move that forgets to rescore a term, or a rejection that restores
only part of what the move changed, fails there with the move's and the
field's names. Deleting one `restore_eps_neg_likelihood` call fails it,
naming `eps_neg` and `eps_neg_prior`.

## Why not the transaction

- None of the sampler bugs found so far came from a rollback. The ω_k label
  bug (ADR-0009, postscript 3) was a missing term, which a transaction does
  not catch and `label_kernel_probe()` does.
- The running totals were a 2.4× speedup (`291e8cb`, `033f36a`) because
  moves write straight into flat arrays. A journal sits in that path, in
  every move, and has to be shown not to allocate or cost time.
- The part of the transaction that was about locality, label moves
  committing every per-population term, is now `commit_label_prior()` over
  the population parameters (Candidate 1 of the same review).

## Revisit if

A rollback bug reaches a fit despite the probe, or a new kind of state
(a cache with pointers into another, as the count model's terms have)
makes the save/restore pairs too many to keep in step by hand. The count
model's cache was one: its terms pointed into it, so a rejected move
recomputed them rather than copying them back. It now sits with the terms
in `ObservationState` (`src/observation_state.h`), whose save and restore
are plain copies.
