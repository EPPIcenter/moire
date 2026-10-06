---
status: accepted; narrows ADR-0002 (no monoclonal fraction)
date: 2026-09-21
---

# A fit reports effective COI together with the split, and checks the rest

Effective COI is the quantity the data identify. COI and relatedness are
reported beside it, because a user who is not given them will reconstruct
the split from the draws and quote it without the interval. The posterior
probability of more than one strain is not reported. On the ridge that
keeps effective COI at 1, that probability is where the COI prior sits.

The co-transmission fraction, the duplication probability, and extra
lineages per inoculation are reported when that model was fit. A fraction
that has not left its prior is still a number in the table. `check_fit()`
says so, instead of the summary withholding the fraction.

`check_fit()` names samples whose effective COI has not mixed;
`summarize_fit()` keeps them in its sample table. It applies the same mixing check to the parameter
table. Drift, the co-transmission fraction, and a per-population mean COI
are left out of that check when the population is empty in most steps, so
an overfitted mixture does not fill the flag table with spare populations.
Mixing weights are still checked. Error rates stay on
`summarize_epsilon_pos()` and `summarize_epsilon_neg()`: they are per
sample, and a false-positive rate that stays on Beta(1, 399) is the prior
doing what it was set there to do.

The cutoffs are arguments of `check_fit()`, not constants in the body.
