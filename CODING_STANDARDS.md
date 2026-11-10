# Coding standards

Judgement calls a reviewer applies to a diff. Mechanical rules belong in
`.lintr`, `.clang-format` or a hook, not here.

## Vocabulary

Name domain concepts as `GLOSSARY.md` defines them, in code, tests, roxygen,
NEWS and vignettes. A term on an entry's _Avoid_ line is a finding.

## Decisions

A change to the model, a default, or what a fit reports either follows an
ADR in `design/adr/` or comes with a new one. A diff that contradicts an
accepted ADR without superseding it is a finding.

## Sampler state

`Chain` keeps running totals (`llik`, `prior`, the per-term likelihood
vectors) and caches (`jb_state_`, the effective-COI locus factors, the
spatial field). Each one is valid only until a move
changes what it was computed from. In any diff that adds a move, reorders
the sweep in `mcmc.cpp`, or adds a cache:

- every cache states, at its declaration, which parameters it reads;
- every move that changes one of those parameters refreshes or invalidates
  the cache before the next reader runs;
- a move that changes the target is checked against its prior with no data
  (as `test-populations.R` does for the allele-frequency update);
- a move that depends on a sample's population is checked against the
  joint density by `label_kernel_probe()` (`test-label-conditional.R`);
- a new move runs inside `MCMC::sweep`, and a new cached term or saved copy
  is added to `ChainProbe::state_error()`, so `test-move-state.R` checks it
  after every move (ADR-0013);
- a changed sampler move passes its Geweke check under `data-raw/`, and
  the checks in `data-raw/slow_checks/` that cover the changed code pass.

## Options

`run_mcmc()`'s options are resolved in one place, `resolve_mcmc_args()`
(`R/options.R`); `run_mcmc()` keeps their defaults (its formals) and
documentation. An option that acts only in one part of the model
(populations, a within-host model, the count observation model, the spatial
surface) is listed in that part's entry of `option_layers`, which also
checks it and turns it into sampler arguments, so that setting it while the
part is off warns. A combination the sampler cannot run is an error in
`check_option_rules()`, not in the per-argument checks.

## Fits

moire-ps is a new major release, so a fit is read only through the fields
the current version writes (`fit$model`, `fit$sampler_args`, the chain
fields in `design/fit-object.md`). A fallback for fits saved by an earlier
version, or a summary that tests whether a field is present, is a finding.

## Numbers

Tunable values (prior parameters, thresholds, step sizes, read floors) are
named defaults of a function argument or named constants whose comment says
why that value. A bare literal in model code is a finding.

## Comments and prose

Comments say why, in as few lines as the reason needs. Comments describe the
code as it is: the history of a change goes in the commit message, and
provenance ("no third-party code", "ported from") is left out. User-facing
prose (roxygen, NEWS, vignettes) follows the `unslop` skill.

## Data

Only datasets cleared for release appear by name, in code, docs, NEWS,
vignettes or commit messages. Real-data examples use `namibia_data` or
simulated data.
