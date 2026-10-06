# Domain docs

How skills that read domain documentation should use this repo's.

## Before exploring

- `GLOSSARY.md` at the root is the glossary, one context for the whole repo.
- `design/fit-object.md` maps glossary terms to the fit's fields.
- `design/adr/README.md` indexes the ADRs by the code each one governs. Open
  the ADRs for the area you're touching, not all of them.
- `design/status.md` says which model features are shipped, opt-in,
  exploratory or parked.

## Use the glossary's vocabulary

When output names a domain concept (an issue title, a refactor proposal, a
test name), use the `GLOSSARY.md` term and none of its _Avoid_ terms. A
concept the glossary lacks is either invented language or a gap; say which.

## Flag ADR conflicts

If output contradicts an accepted ADR, say so and why it's worth reopening:

> _Contradicts ADR-0003 (explicit labels): but worth reopening because…_
