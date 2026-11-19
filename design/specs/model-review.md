# Review of `model.tex`, piece by piece

Started 2026-11-18. The specification is reviewed one piece at a time.
For each piece Gemini 4 Carbon gets one packet (the section's text and the
source lines that implement it) and a few closed questions. Each finding is
then checked against the code here before it gets a verdict.

Verdicts:

- **document**: the text misdescribes a model that is right. Fix `model.tex`.
- **state**: a property of the model that a paper has to state.
- **defect**: the model or the code is wrong and should change. Needs a
  decision.
- **wrong**: the finding does not hold.
- **candidate**: raised, not yet checked.

Candidates below come from Carbon's first pass over the whole document
(its notes, 2026-11-18) and from the open points in `model-trace.md`.

## A. Read-count observation term (`eq:obs-count`, `eq:dm`, `eq:dropout`)

| | Finding | Verdict |
|---|---|---|
| A1 | The term is not normalised over observations with two or more reported alleles, and the missing constant grows with the number of latent alleles (1.0, 1.37, 2.29, 4.07 for 1 to 4 alleles at one setting). Would lean COI up. | Holds in direction; the total-mass figure overstates the size. Carbon's packet answer (`A.md`) finds the code equal to `eq:obs-count` term by term, and its closed form for the mass checks by hand at one setting (1.478). But most of the excess is mass on read counts under the floor, which cannot be observed. On observations that can occur, the code differs from the conditioned model by the floor-clearing factor it cancels: the code gives every reported true allele (1 - q-), where the conditioned model also charges (1 - I_tau(kappa, kappa(s - 1))), which falls as the latent genotype grows. So a genotype with one more latent allele than reported is favoured by ((1 - I(s)) / (1 - I(s + 1)))^TP: 1.61 a locus at depth 100 and 1.12 at depth 1000, for two reported alleles and kappa 0.5 (computed here). The independence approximation itself costs 0.83 at depth 100 and 0.99 at depth 1000. Evidence against a large effect: `data-raw/count_vs_binary` (50 loci, 8 alleles) has the count model's effective COI at median error 0 with even shares and closer than presence/absence with uneven shares. That simulation has no spurious alleles. **state**, with the approximation named; a **decision** whether to restore the s-dependent factor. **Fixed 2026-11-18** (decision: restore it). Each reported true allele pays 1 - delta at the latent genotype's size, and the reads are divided by each reported allele's chance of clearing the floor among the reported set; the two cancel only when the floor hid nothing. ADR-0010 amended; `test-observation-model.R` recomputes the term in R. Gate: `data-raw/count_vs_binary/spurious_calls.R`. |
| A2 | A false positive pays `e+` in the reporting factor and again in the read factor through its concentration, when two or more alleles are reported. | Holds. For small concentration eps = kappa e+, Gamma(n + eps) / Gamma(eps) is about eps (n - 1)!, so the read factor gives a spurious allele with n >= 1 reads another factor of order kappa e+, on top of the reporting factor's e+. The untruncated Dirichlet-multinomial puts nearly all its mass at zero reads, which a reported allele cannot have. At e+ = 0.002 and depth 100 a false positive beside a true allele costs about 1e-5, not 0.002. So low-level spurious alleles above the floor are read as true alleles. Not covered by the count-against-binary simulation. **defect** in my reading: condition the spurious allele's reads on being at least 1. A **decision**. **Fixed 2026-11-18**, with A1: the clearing normaliser for a spurious allele is of order kappa rho and cancels its reads' factor, so it pays e+ once (tested: odds against a 3% call being spurious about 1/e+, not 1/e+^2). |
| A3 | Read shares are Dirichlet over latent alleles, not over strains or lineages, so two strains with one allele count once. | candidate |
| A4 | The floor is taken from the data and the depth is conditioned on. | candidate |
| A5 | The dropout table's assay rate uses the allele count of the sample's first locus (trace, open point 1). | Carbon: where a locus's allele count differs from the first locus's, even a one-allele genotype is unnormalised, by 1 + (q-_i - q-_il)(1 - (1 - e+)^(A_l - 1)). Small. candidate, not checked. |
| A6 | The code's false positive rate has no cap at 1, where the text writes min(1, .). | candidate, document |

## B. Transmission with founders (`eq:tx-founders`, `eq:tx-full`)

| | Finding | Verdict |
|---|---|---|
| B1 | The text says the term sums to one over non-empty genotypes. With more present founders than lineages it is zero, so it sums to P(present founders <= lineages). | **document**, fixed 2026-11-18. The code matches the equation: `founder_log_factors` runs d from `max(num_present, 1)`, so a set of present founders larger than d has no term. `model.tex` now states the mass (`eq:tx-mass`) and the normalised term (`eq:tx-normalised`). |
| B2 | The missing constant depends on COI, relatedness, the clones carried and the mismatch rate. With two clones in a sample of COI 2 it is about (1 - r) a locus. | Holds, checked by hand. For each set T of present founders with t <= d, the fresh draws give exactly one genotype containing a(T), so the sum over genotypes is 1, and the term's mass at d is P(Binom(founders, 1 - eta) <= d). Over d the locus's mass is Z = sum_d nu(d) P(Binom <= d), and the target is the stated priors times Z at every observed locus. At COI 2 with two clones and eta near 0, Z = 1 - r, so 26 loci multiply the prior on r by (1 - r)^26. Whether to divide by Z (the conditioned model) or keep it and state it is a **decision**. The Geweke and calibration checks do not cover it: their simulator runs with independent strains (`allow_relatedness = FALSE`) so that "a sample's present founders never outnumber its lineages" (`data-raw/shared_clone_checks/family_calibration.R:58-59`), which is the one case where Z = 1. Real fits have relatedness on. **defect, fixed 2026-11-18** (decision: divide by Z). `TransmissionProcess::founder_log_mass` computes log Z from the law, eta and the number of founders; the founder-aware `log_likelihood` subtracts it, the eff-COI marginal and its committed locus terms subtract it per m, and the two absent-founder shortcuts (`founder_row`, `exchange_rows`) carry Z(n - 1)/Z(n). Tests: the term sums to one over latent genotypes (`test-transmission-process.R`), the state probe and the full suite pass. `geweke.R` takes `RELATED=true` (simulator draws r and conditions each locus by rejection; the probe's exact start takes r). ADR-0014 amended. |
| B3 | The one-allele special case has the wrong upper limit of summation. | candidate |

## C. Clone slots (`eq:slots` and its marginalisation)

| | Finding | Verdict |
|---|---|---|
| C1 | Summing over placements over-counts when several clones have the same carriers, by the product of m_A! (or a missing 1/C! with labelled clones). Enumeration: 0.94 against 0.74. | **document**, on Carbon's second reading and the code's own comment. The chain holds clones under distinct ids, and the exact probe subtracts the log of the number of permutations of identical clones to match it (`src/chain_probe.cpp:1824-1831`, used at `2484` and `3096`). So the sampler's target is over labelled clones and is consistent; `eq:slots` written as a prior on unlabelled carrier sets lacks that factor. The text has to say which state space the density is on. Carbon's argument that the labelled weights cancel the factor exactly is not yet re-derived here. |
| C2 | Conditioning on validity drops a constant that depends on COI, rho and gamma (trace, open point 5). | candidate |
| C3 | A clone with one carrier, alone in its group, gives the same genotype law as no clone, so the clone count and its hyperparameters are not identified on such clones. | candidate |

## D. Site field (`eq:site-table` and the scale)

| | Finding | Verdict |
|---|---|---|
| D1 | The scale (1 - a)/a applies (1 - a) twice. The implied variance is half the F-model's at frequency 0.5. | Holds, algebra checked by hand, given fields independent across alleles. To first order p_a - a_a = a_a(u_a - sum_b a_b u_b), so Var(p_a) = a_a^2 (1 - a_a)^2 s_a + a_a^2 sum_{b != a} a_b^2 s_b. With s_b = F0 / a_b this is F0 a_a (1 - a_a) exactly. With the code's s_b = F0 (1 - a_b) / a_b (`src/site_field.cpp:114-118`) it is smaller: 0.5 of it at two alleles of 0.5, 0.81 at ten equal alleles. So F0 is not F at distance zero as the text says, and common alleles get less variance than the F-model gives them. **state**, or change the scale to F0 / a: a **decision**. **Fixed 2026-11-18** (decision: change the scale): s = F0 / a in `SiteField::scale`, its documentation, ADR-0017, `model.tex` and the three site-field scripts that simulate the prior (`geweke.R`, `absorption_check.R`, `outputs_check.R`). |
| D2 | The ancestral table against a constant shift of the field is identified only by the prior. | candidate |

## E. Partition prior (`eq:partition`)

| | Finding | Verdict |
|---|---|---|
| E1 | The prior probability that two clones share a group is xi / (xi + (n - 1)(1 - xi)), which falls with the number of clones. ADR-0017 says 1/(1 + xi) at any sample size. Raised independently by the specification's author and by Carbon. | Holds. The code uses Ewens at delta(n) = (n - 1)(1 - xi) / xi (`src/chain.h:581-587`, `src/clone_sharing.cpp:842-850`). Under Ewens(delta) two given items share a block with probability 1 / (1 + delta), which here is xi / (xi + (n - 1)(1 - xi)); what is free of n is the chance xi that the last clone joins a group. ADR-0017's sentence is wrong. How much it matters: xi is learned under a flat prior, so delta is free and the partition is Ewens with a learned concentration; what depends on n is the prior that xi's prior puts on delta, and n counts private clones, whose number the priors set (C3). At fixed xi the prior odds that a given pair is in one group fall as 1/n. **document** for the ADR, **state** for the paper. A prior on the pair probability itself, 1 / (1 + delta), would not depend on n: a possible **decision**. |

## F. Parent law, descent shares, outcross, shared descent

| | Finding | Verdict |
|---|---|---|
| F1 | A group's law is not consistent under removing a clone: an outcross of two against one, and a lone partial member (trace, open point 6). | Holds, two parts of different weight (Neon, packet F2, Q3, `$S/carbon/answers/F2.md`; algebra checked here). (i) Summing one clone of a two-clone outcross out leaves the other at share (1 - eta_P)/2 = 0.49 on the parents and 0.51 on the fresh table, where alone in its block it would take a grid share j/10: closest 0.5, a gap of eta_P/2. Negligible. (ii) Under `free_origin` a group of one takes its origin's table at every level (`eq:group-single`, by definition, ADR-0017 step 6), while a partial member of a group of two takes kappa times the origin's table plus (1 - kappa) times the mean of the sites' tables. So a clone whose alleles fit no single site gains by joining any group as a low-share partial member, which opens the mean table to it; dropping its partner's sample takes that away. Size not measured. **state**, and a **decision**: give a lone partial member the n_G = 1 case of `eq:group-locus`, or draw a partial member's fresh alleles from its origin's table. | |
| F2 | The offspring of a sampled member and an outsider shares 1/2 with that member; the model gives about 0.25, under the 0.3 rule. Known here as "the parent is not named". | Holds where the parent's sibling is also sampled; narrower than raised. Neon, packet F1, Q2 (`$S/carbon/answers/F1.md`): a parent and offspring sampled alone are exactly two members of one group (the same two-genome law as full siblings), reported at (1 - eta_P)^2 / 2 = 0.48. With the parent X in a sibship {X, Y} and its offspring O by an outsider, no configuration gives X-O 1/2 and Y-O 1/4: O as a partial member at 1/2 reports X-O at 0.245 (truth 0.5) and Y-O at 0.245 (truth 0.25), while O as a member reports Y-O at 0.48. Derivation checked here. More generally (F8) a group holds one generation. **state**. |
| F3 | Two partial members read at 1/8. Half siblings through one parent (1/4) and through opposite parents (0) are averaged, since the side is drawn locus by locus. | Holds, with a correction to its framing (Neon F2, Q5). For a pair alone only phi = kappa_1 kappa_2 (1 + h)/2 is identified, so shares of about 0.7 each report half siblings at 0.245, near their 0.25; the shares, not the report, are off. The fault shows once a group also holds members: member-partial pairs pin each half sibling's share at 1/2, and two half siblings through one parent are then reported at 1/8 (truth 1/4), and through opposite parents also at 1/8 (truth 0), because the parent copied is drawn locus by locus. A variant where each partial member copies one fixed parent at every locus gives 1/4 and 0, and with a third clone the data can tell the two apart. The same per-locus side draw holds for outcross blocks. **state**, and a **decision** on a fixed side per partial member and per outcross. | |
| F4 | Descent levels are prior-only in a lone clone and inside an outcross. In a group of two only the product of the shares is identified. | Holds by definition (Neon F1 and F2): a lone clone's law ignores its level (`eq:group-single`), an outcross clone's law does not read its level, and in a group of two the joint law depends on (kappa_1, kappa_2, h) only through kappa_1 kappa_2 (1 + h)/2. **state**. | |
| F5 | Parent likeness is held at 0 in the sampler and estimated after; in a group of two it is confounded with the shares and biased up. | Holds (Neon F2, Q4; checked here by the half-normal approximation). For two members at true h = 0, the bounded estimator's mean at 10 equal alleles is 0.090 at 26 loci and 0.038 at 150, from the boundary at 0. Through `eq:shared-descent` it raises a two-member sibship's reported shared descent from 0.480 to about 0.524 at 26 loci. **state**, or report shared descent at h = 0 (the sampler's own law) and give h separately: a **decision**. | |
| F6 | One shared clone with mismatch and a two-clone group at full shares give the same pair law; the prior on the mismatch rate separates them. | candidate |
| F7 | Shared descent of two samples takes the largest over clone pairs, and omits the mismatch factor for carriers of one clone. | First half holds by design: each sample enters a group by its largest share (`R/clone_sharing.R:402-407`), so the measure is the strongest single clone pair, not a combination over the clones carried. Neon F1 checked all six clone-pair cases (two members, member and partial, two partials, one outcross, outcross and member, outcross and partial) against the parent law: `eq:shared-descent` and `step_shared_descent` agree with the model's identity by descent in every case, given that the recorder stores (1 - eta_P)/2 for an outcross clone (`src/mcmc.cpp:784-798`, checked here). **state**. Second half not checked. |
| F8 | Which pedigrees a group can hold. | New, Neon F1, Q2. At parent likeness 0, a group cannot hold both parents and their offspring (every pair in a group shares some descent, the parents none), nor a triangle at (1/2, 1/2, 1/4) such as a parent with two half siblings, or a sibling, its sibling and that sibling's offspring. It holds a sibship, a sibship with one of its parents, and a sibship's offspring by outsiders as partial members. The reported values against pedigree truth: full siblings 0.48 (0.5), parent and offspring 0.48 (0.5), half siblings 0.245 (0.25), offspring against the parent's full sibling 0.245 (0.25), first cousins 0.125 (0.125). So `min_shared_descent = 0.3` counts clones, full siblings and parent-offspring pairs, and leaves out half siblings and cousins. Checked here. **state**: the paper must say that "related" at 0.3 means first degree, and that multi-generation pedigrees are represented one generation at a time. Parent likeness above 0 relaxes the triangle (Neon), not checked. |

## G. The rest

| | Finding | Verdict |
|---|---|---|
| G1 | Presence/absence: with one allele at a locus the rate can reach 1; empty observations are conditioned on without the constant. | candidate |
| G2 | The COI prior is cut at `max_coi` without renormalising, and the reported mean COI ignores the cut. | candidate |
| G3 | The evenness scale is clamped, not truncated (trace, open point 3); its hyperpriors are missing from the joint density as written. | candidate |
| G4 | The F-model's tables are held above 1e-12 without the constant. | candidate |
| G5 | Marginalisation 8.1 needs the present founders as a list, not a set of alleles; 8.4 needs the parent's index, not its allele; 8.5 misses a lower bound on COI. | candidate |
| G6 | Independent loci on linked panels: overstated certainty, and realised sharing between full siblings varies around a half. | candidate |

## H. Code findings that came out of the review

Not part of the model's mathematics. Listed so they are not lost.

| | Finding | Verdict |
|---|---|---|
| H1 | `parent_likeness()` tests `share < 1 - parent_mismatch_rate` in double precision against a share the sampler recorded from a single-precision rate. Where the float rounds up, every member reads as a partial member, and under free origins takes the mean table. | Confirmed numerically: members read as partial at rates 0.05 and 0.1, not at 0.01, 0.02 (the default), 0.03 or 0.06. A bug at non-default rates only. **Fixed 2026-11-18**: the fit records `clone_partial` (1 for a partial member) and `parent_likeness()` reads it; a share cannot say, since besides the rounding a member's share can equal a grid level (0.9 at a rate of 0.1 with nine levels). `test-parent-law.R` checks it at 0.05. |
| H2 | `load_long_form_data()` marks an allele with a row of zero reads as called. | candidate |
| H3 | With `population_labels` at one site the code uses the flat prior, not the F-model as the text says (`uses_f_model`). | candidate, document |
| H4 | The loader drops loci with one observed allele and counts alleles as observed in the data; the text does not say so. | candidate, document |
| H5 | `eq:marg-m`: the code's lower bound on COI is max(2, the largest latent genotype, the clones carried) and it excludes r at 0, and uses `r_alpha`, `r_beta`; the text has none of these. | candidate, document |
