# MOIRE

Bayesian inference of complexity of infection, within-host relatedness and
allele frequencies from noisy polyallelic genotyping data, with optional
population structure, co-transmission, read counts and a spatial surface.

## Language

### Model layers

**Transmission process**:
How a sample's strains and their alleles arise from a population's allele
frequencies.
_Avoid_: genetic model, prior on genotypes

**Within-host model**:
The account of how a sample's strains are related: the relatedness model or
the co-transmission model. It reaches the likelihood only through the
lineage-count law.
_Avoid_: infection model, COI model

**Observation model**:
How the observed barcode arises from the latent genotype: presence/absence,
or read counts.
_Avoid_: error model, emission model

### Within-host

**Sample**:
One biological specimen, one infection, observed at many loci.
_Avoid_: individual, host, isolate

**COI** (complexity of infection, \(m\)):
The number of genetically distinct parasite strains in a sample, at least 1.
_Avoid_: MOI, multiplicity, strain count

**COI rate** (\(\lambda\)):
The rate of the Poisson prior on COI, taken on 1 to `max_coi`. One value for every
sample, or one per population.
_Avoid_: mean COI (that is the prior's mean), lambda in prose

**Mean COI**:
The mean of the COI prior, about \(\lambda/(1-e^{-\lambda})\) when
`max_coi` cuts little of it.
_Avoid_: average COI (the average of sampled COIs is a different number)

**Relatedness** (\(r\)):
The probability that a strain after the first adds no new lineage at a locus.
Within a sample, never between samples (see **Clone sharing**). With clone
sharing, a clone's strain always adds a lineage of its own, so the parameter
\(r\) is the probability for the sample's other strains, and a sample's
relatedness is reported over all its strains, \(1 - (e - 1)/(m - 1)\).
_Avoid_: IBD, kinship

**Lineage count** (\(d\)):
The number of distinct lineages contributing alleles at one locus of a
sample. Its law is the seam between within-host models.
_Avoid_: strains at a locus, draws

**Spanning probability**:
The chance that \(d\) lineages, each carrying one of a latent genotype's
alleles at their frequencies renormalised to the genotype, between them
carry every one. Times the genotype's total frequency to the \(d\), it is the
transmission term at lineage count \(d\).
_Avoid_: coverage (that is sequencing depth), probability any missing

**Effective COI** (eCOI, \(e\)):
The mean of the lineage-count law, and the per-sample quantity the data
identify.
_Avoid_: adjusted COI, corrected COI, effective complexity

**Monoclonal**:
A sample with one strain. Its posterior probability is not reported, because
it rests on the COI prior.
_Avoid_: single-clone, clonal, polyclonal probability

**Post-hoc recovery**:
Reading COI and relatedness back out of effective COI under a stated COI
prior.
_Avoid_: deconvolution, decomposition

### Co-transmission

**Superinfection**:
Strains established by separate inoculations, unrelated beyond what the
population shares.
_Avoid_: mixed infection (which covers both mechanisms)

**Co-transmission**:
Several related strains, meiotic siblings, established by one inoculation.
_Avoid_: co-infection (that is superinfection)

**Inoculation** (\(J\)):
One event that established strains in a sample; the co-transmission model
counts them in place of COI.
_Avoid_: bite, COI

**Co-transmitting inoculation** (\(B\)):
An inoculation that carried co-transmitted siblings rather than one strain.
_Avoid_: sibling bite

**Strain count** (\(J + B\)):
The number of strains in a sample under the co-transmission model; COI is
the same quantity under the relatedness model.
_Avoid_: COI, when co-transmission is the model

**Co-transmission fraction** (\(\omega_k\)):
The probability an inoculation in population \(k\) is co-transmitting.
Exploratory: not yet validated by a predictive check.
_Avoid_: co-transmission rate, relatedness fraction

**Duplication probability** (\(\psi\)):
The probability a co-transmitting inoculation shows a second lineage at a
locus. One value shared by every sample.
_Avoid_: second-lineage rate, visibility

**Extra lineages per inoculation** (\(\omega\psi\)):
The expected lineages one inoculation adds beyond its own; the combination
the allele counts pin.
_Avoid_: co-transmission rate

### Observation

**Latent genotype** (\(g_{il}\)):
The set of alleles truly present in a sample at a locus.
_Avoid_: true genotype, hidden alleles

**Observed barcode** (\(y_{il}\)):
The set of alleles called in a sample at a locus.
_Avoid_: observation, call set, reads

**Naive COI**:
The largest number of alleles called at any locus of a sample. A data
summary, not an estimate.
_Avoid_: observed COI, detected richness

**False-positive rate** (\(\epsilon^+\)):
The probability an absent allele is called present.
_Avoid_: error rate, eps_pos in prose

**False-negative rate** (\(\epsilon^-\)):
The probability a present allele is not called. With read counts, only the
assay's share of dropout.
_Avoid_: error rate, dropout, eps_neg in prose

**Dropout**:
A present allele going unreported, whether from the assay or from falling
under the reporting floor.
_Avoid_: false negative (that is the assay's share only)

### Read counts

**Within-host evenness** (\(\kappa_i\)):
How equal a sample's strain proportions are; small means one strain
dominates.
_Avoid_: kappa in prose, concentration

**Reporting floor** (\(\tau\)):
The read fraction below which an allele goes unreported: the stricter of the
upstream filter and the detection threshold at that depth. An allele under it
was removed, not absent.
_Avoid_: cutoff, detection limit

**Detection threshold** (\(T\)):
The fewest expected reads the assay needs to report an allele.
_Avoid_: detection floor, reporting floor

**Recovered mass** (\(C_i\)):
The expected fraction of a sample's strain biomass that clears the reporting
floor.
_Avoid_: coverage (that is sequencing depth), completeness

**Detected richness**:
The expected number of a sample's lineages that clear the reporting floor.
_Avoid_: observed COI, naive COI

**Template biomass** (\(B_i\)):
Expected number of pre-PCR template molecules entering amplification for a sample
at an average-efficiency locus (`biomass_dropout = TRUE`, ADR-0030). Sets both
locus-level capture survival (when `include_zero_read_loci = TRUE`) and
allele-level pre-PCR Poisson dropout conditioned on locus capture.
_Avoid_: template scale, effective density

**Parasite density** (\(d_i\)):
External per-sample quantification (such as qPCR parasites/µL) used to anchor
**template biomass** through a learned per-batch calibration offset \(\alpha_{b(i)}\)
and, optionally, the density-aware false-positive hierarchy (`eps_pos_density = TRUE`).
_Avoid_: parasitemia (unless the assay specifically reports percent infected RBCs)

### Post-hoc phasing

**Post-hoc phasing**:
Inferring per-sample ordered **Strain proportions**, per-COI marginal
likelihoods, and COI posteriors from read counts via `phase_samples()`,
plugging in posterior allele frequencies and COI rate from a MOIRE fit
(ADR-0026).
_Avoid_: deconvolution, joint phasing

**Strain proportions** (\(p_1 \le \dots \le p_m\)):
Ordered simplex weights of a sample's \(m\) strains shared across all loci in
post-hoc phasing, parameterized in Helmert ILR coordinates.
_Avoid_: clone fractions, mixing weights (those belong to populations)

**Read overdispersion** (\(\phi_{\mathrm{read}}\)):
Dirichlet-multinomial concentration governing read-count variance around
expected allele fractions in post-hoc phasing; distinct from
**Within-host evenness** (\(\kappa_i\)).
_Avoid_: kappa in prose, evenness

**Template scale** (\(B_{\mathrm{tpl}}\)):
Expected number of input templates per locus in post-hoc phasing's Poisson
allelic-dropout model (`dropout = TRUE`); distinct from
**Co-transmitting inoculation** (\(B\)).
_Avoid_: B in prose

**Urn relatedness** (\(r_{\mathrm{urn}}\)):
Exchangeable Pólya-urn allele-sharing parameter in post-hoc phasing
(`relatedness = TRUE`, `urn_r`). Matches MOIRE's constant-\(r\)
**Relatedness** identically at \(m = 2\); at \(m \ge 3\) strain \(k\)'s
conditional sharing probability is
\((k - 1) r_{\mathrm{urn}} / (1 - r_{\mathrm{urn}} + (k - 1) r_{\mathrm{urn}})\),
distinct from MOIRE's \(d = 1 + \mathrm{Binom}(m - 1, 1 - r)\) lineage-count law.
_Avoid_: IBD, kinship

### Clone sharing

**Shared clone**:
A strain carried by two or more samples, spread by recent transmission.
_Avoid_: cluster, clonal cluster, haplotype

**Founder**:
A shared clone's allele at one locus, which every sample carrying the clone
shows unless it is missed.
_Avoid_: consensus allele, centroid

**Clone sharing**:
Two samples carrying the same shared clone; the between-sample counterpart
of relatedness.
_Avoid_: between-host relatedness, IBD (that is Dcifer's pairwise quantity)

**Clone slot**:
One of the \(\min(m, \text{max\_shared\_clones})\) places a sample has for
a shared clone. Each holds one with the clone fill rate; a filled slot is
one of the sample's \(m\) strains, and no sample holds one clone in two
slots.
_Avoid_: seat, table (those are the Chinese restaurant process's)

**Clone fill rate** (\(\rho\)):
The probability that one of a sample's clone slots holds a shared clone.
_Avoid_: sharing rate, clonality

**Clone concentration** (\(\gamma\)):
How readily a filled slot starts a new shared clone rather than joining one.
_Avoid_: alpha, CRP parameter

**Founder mismatch rate** (\(\eta\)):
The probability that a carrier's strain does not have its clone's founder
allele at a locus.
_Avoid_: dropout (that is the observation model's), recombination rate

**Clone group**:
The shared clones linked through samples that carry more than one of them,
together with their carriers. A clone and its carriers share one
population, so with several populations a clone group changes population
as a whole.
_Avoid_: component, cluster

**Clone formation**:
The first `clone_formation_fraction` of burn-in, during which no clone is
in a related group and the group moves wait, so that shared clones form
before groups can hold their pieces. Until 2026-10-15 it
also held the population labels, mixing weights and split-merge still.
_Avoid_: warm-up, clone burn-in

**Posterior clone**:
A shared clone as `summarize_shared_clones()` reports it: a set of samples
that carry one shared clone together at most recorded steps, with the
clone's most frequent founders. Shared-clone ids switch between steps;
posterior clones do not depend on them.
_Avoid_: consensus clone (too near **Founder**'s _consensus allele_), cluster

**Related group**:
Clones whose founders are drawn from one group table, with their carriers:
a sibship, or a small imported population, inside one population. Any
clone with a carrier can be in one, so a group can hold relatives that
share no clone. What `clone_families = TRUE` fits (ADR-0016).
_Avoid_: small population, cluster

**Descent share** (\(\kappa\)):
The share of a clone's loci at which its founder is one of its related
group's parents' alleles: 1 for a member, near a half for the offspring of
a member and an outsider, 0 for a clone outside the group. Fitted with
`descent_share` (ADR-0017, step 6); without it every clone of a group is
at one less the parent mismatch rate, 0.98.
_Avoid_: membership, admixture proportion, relatedness (two clones of one
group are related by half the product of their descent shares)

**Outcross**:
Two or more partial members of one related group that share one outsider
parent and one side of the group's parents: the offspring of a strain of
the group's lineage and a stranger. They are siblings of one another
(shared descent a half) and half relatives of the group's members (a
quarter). Fitted with `outcross` (ADR-0017, step 8); without it each
partial member's other alleles are its own.
_Avoid_: nested kin (the exploration's name for the case), sub-group, half
sibship, linked group (the group-label move's unit)

**Origin**:
The **Site** a related group arose at, whose allele frequencies its
parents are drawn from, whatever sites its carriers are at. Fitted with
`free_origin` (ADR-0017, step 4); without it a group's origin is its
carriers' site.
_Avoid_: home site, source population

**Outsider origin** (\(o'\)):
The **Site** whose allele frequencies a clone's alleles not taken from its
related group's parents are drawn from: a partial member's other alleles,
or an **Outcross**'s outsider parent, which its clones share. Its group's
**Origin** with the outsider local rate \(\psi\), otherwise any other site
equally. Fitted with `free_origin` and `descent_share` at two or more sites
(parent law, second version); otherwise it is the group's origin.
_Avoid_: second origin, admixture source

**Shared descent**:
Between two samples: the chance that strains of theirs carry one allele by
descent at a locus. 1 if they share a clone; for clones of one related
group, the largest over their clones' pairs of the product of their
descent shares times the chance that the parents' alleles they take are
one (with two parents 1 at one **Side**, the group's **Parent likeness**
at opposite sides, and a half plus half the parent likeness if either is
at side *); a half of a member's pair for two clones of one **Outcross**;
the group drift under group tables.
`post_shared_descent` in `summarize_shared_clones()`, which counts a pair
as related (`post_related`) at `min_shared_descent` (0.3) or more.
_Avoid_: relatedness (within a sample), kinship, IBD (Dcifer's pairwise
quantity), close kin (a pair at `min_shared_descent` or more is related)

**Parent likeness** (\(h\)):
The chance that the two parents of a related group are one genome,
identical by descent, at a locus, independently across loci: near 0 for a
sibship of unrelated parents, near 1 for a selfed sibship or a lineage
inbred among itself. Sampled with the group under a Beta prior
(`parent_likeness_alpha`, `parent_likeness_beta`; parent law, second
version) with two parents, and read for the shared descent of its
samples.
_Avoid_: inbreeding coefficient (a property of one genome), selfing rate
(a population's), group drift (the urn's)

**Side** (\(\sigma\)):
Which of a related group's two parents a clone takes its parents' alleles
from: one parent at every locus (side 1 or 2), or a parent chosen afresh
at each locus (side *). A member at a side is that parent, sampled; a
partial member at a side an offspring of that parent and an outsider (a
half sibling of the members); an **Outcross** at a side has that parent
on the group's side. At * a member is an offspring of both parents and a
partial member an offspring of an unsampled full sibling of the members.
No two members of a group hold one side. Fitted with `parent_sides` (on
with `group_parents = 2`; parent law, second version).
_Avoid_: parent (a side names one, it is not a clone), lineage, haplotype

**Clone family**:
The option's and the code's name for a **Related group**
(`clone_families`, `clone_family`, family ids). Until ADR-0016 it meant
ADR-0015's star family, whose clones copied one family founder per locus.
_Avoid_: lineage, clade, cluster

**Group table** (\(q_G\)):
A related group's frequencies over the alleles at one locus, drawn towards
its population's frequencies. Summed out of every move but the group-label
move, which draws it for its step.
_Avoid_: family founder (the star's single allele)

**Group drift** (\(F\)):
How far a related group's table sits from its population's frequencies, on
the same scale as **Drift**: the chance two founders of one group share an
allele by descent at a locus. One value for every group.
_Avoid_: family copying rate (\(\phi\), the star's), family drift,
relatedness (within a sample)

**Group share** (\(v_G\)):
The share of its carriers' strains that a related group holds, averaged over
its carriers. Near 1 with monoclonal carriers reads as a small population;
well below 1 as a group inside polyclonal hosts. Fit field `group_share`.
_Avoid_: coverage (that is sequencing depth), prevalence

**Clone split-merge**:
One Metropolis-Hastings step that combines two shared clones of one
population into one, or divides a shared clone's carriers between two,
with the clones' families and founders. The population-level move is the
**Split-merge move**.
_Avoid_: clone merge (one direction only)

**Posterior family**:
A related group's posterior clones as `summarize_shared_clones()` reports
them: posterior clones that are clones of one group at most recorded steps.
Group numbers switch between steps; posterior families do not depend on
them.
_Avoid_: consensus family, cluster

**Posterior group**:
A related group as `summarize_shared_clones()` reports it: samples that
carry clones of one group together at most recorded steps, with its group
share. Unlike a posterior family it holds carriers of clones carried once.
_Avoid_: consensus group, cluster

**Family joining rate** (\(\xi\)):
The probability that a clone belongs to the related group of another
clone, whatever their number.
_Avoid_: relatedness rate, sibling rate

**Family concentration** (\(\delta\)):
The Chinese restaurant process's concentration over the \(n\) clones in
related groups, \((n - 1)(1 - \xi) / \xi\), set by the family joining
rate.
_Avoid_: family alpha

**Linked group**:
The related groups and shared clones linked through samples that carry
clones of more than one, together with their carriers: what the
group-label move moves between populations as a whole. A group shares one
population with its clones and carriers, so with related groups a linked
group, not a clone group, changes population as a whole. The code calls it
a family group (`FamilyGroupLayout`).
_Avoid_: family group (before ADR-0016), component, cluster, related group
(the modelled group, not the sampler unit)

### Populations

**Population**:
One of \(K\) groups of samples, each with its own allele-frequency table.
Latent unless the populations are given as **Site**s; a latent population
is not a geographic label.
_Avoid_: cluster, subpopulation, deme, site

**Site**:
A place samples were taken from, known from the data, such as a village or
a health facility. Given as `population_labels`, each site is a population
whose labels never change.
_Avoid_: location, clinic (one kind of site), deme

**Sampling frame**:
Where and how densely samples were taken. On structure that varies
continuously over space, inferred populations and related groups follow it.
_Avoid_: sampling design, sampling bias

**Deme**:
A local breeding unit of parasites in a real or simulated landscape, such
as one cell of a stepping-stone lattice. Not a population: a fit's
populations may split or join demes.
_Avoid_: site (where samples were taken), population

**Allele frequencies** (\(p_{kl\cdot}\)):
A population's frequencies over the alleles at one locus.
_Avoid_: AF table, prevalence (that is an empirical count ratio)

**Ancestral frequencies** (\(p^{\mathrm{anc}}\)):
The shared table every population's frequencies are drawn towards, as in
Falush et al.'s F-model.
_Avoid_: global frequencies, average frequencies (the ancestor is not the
populations' average)

**Pooled frequencies**:
Observed allele frequencies over all samples, with one pseudocount per
allele; where the ancestral table starts.
_Avoid_: global frequencies

**Drift** (\(F_k\)):
How far population \(k\)'s frequencies sit from the ancestral table, on the
\(F_{ST}\) scale.
_Avoid_: divergence, differentiation

**Mixing weights** (\(\pi\)):
The prior probability that a sample belongs to each population.
_Avoid_: responsibility vector, population prior, proportions

**Mixing concentration** (\(\alpha\)):
The Dirichlet parameter on the mixing weights; small values empty
unsupported populations.
_Avoid_: concentration alone, populations prior

**Label** (\(z_i\)):
The population a sample belongs to at one step of the sampler. Latent, not
reported.
_Avoid_: assignment, cluster id

**Membership**:
A sample's posterior probability of belonging to each population. The
reported quantity.
_Avoid_: assignment, responsibility

**Label conditional**:
The log density of a sample's state if its label were \(k\); what every
label move scores.
_Avoid_: label likelihood, membership

**Occupied population**:
A population with at least one sample at a given step.
_Avoid_: active cluster, non-empty component

**Main population**:
The occupied population with the most samples at a given step; populations
tied for the most are all main. Two samples sharing any other population
share recent ancestry by that route.
_Avoid_: background population, largest cluster

**Spare population**:
A population occupied in too few steps for its parameters to be checked.
_Avoid_: empty population (it may have members at some steps)

**Label switching**:
The \(K!\) symmetric modes of a mixture posterior, resolved after sampling by
aligning every step's labels to a **pivot** allocation.
_Avoid_: relabeling problem, permutation ambiguity

**Effective allele count**:
A sample's evidence about an allele in its population: its effective COI
spread over the alleles of its latent genotype at that locus.
_Avoid_: allele count, presence count

### Sampler moves

**Gibbs label pass**:
A label update that scores a sample against every population.
_Avoid_: label update (ambiguous)

**Metropolized label move**:
A label update that proposes one population from the mixing weights and
scores only that one.
_Avoid_: informed proposal (the proposal is the weights)

**Split-merge move**:
One Metropolis-Hastings step that divides a population in two or combines two
into one, with everything that belongs to them.
_Avoid_: reversible jump (the number of populations is fixed)

**Outcross exchange move**:
One Metropolis-Hastings step between the two readings of a sibship whose
parent is of another group's lineage: an absorb makes a related group of
two or more members one outcross of another group, and a release makes an
outcross a related group of its own, founders unchanged. Runs with
`outcross` (ADR-0017, step 8).
_Avoid_: group merge, group exchange

**Tempered chain**:
A chain whose likelihood is raised to a temperature below 1 under parallel
tempering. Only the chain at temperature 1 samples the posterior. Under
observation-only tempering (used by the internal adaptive-tempering SMC
validation oracle), only the observation term is raised to the temperature while
the transmission process stays at temperature 1, so temperature 0 is the exact
generative prior.
_Avoid_: replica, heated chain

**Ill-conditioned start**:
A starting state whose likelihood is not finite.
_Avoid_: bad init

**Initialization failure**:
Every retry of a run ending in an ill-conditioned start. A **consistent
failure cause** is a locus or sample present in most of them; otherwise the
data are a **hard starting set**.
_Avoid_: crash, flaky init

### Site field

**Site field** (`site_field`):
A per-allele Gaussian-process prior over known sites' log allele frequencies
(given `site_coordinates`), letting nearby sites agree in place of each
site's independent F-model drift.
_Avoid_: spatial field (ambiguous), frequency surface

**Correlation length** (\(\ell\)):
The distance over which the site field stays correlated across sites
(`site_field_length`). At its ceiling, no spatial decay across sites.
_Avoid_: bandwidth, range, connectivity (an interpretation)

### Fit report

**Sample table**:
One row per sample: effective COI, the split the model fit, and membership.
_Avoid_: summary (ambiguous)

**Parameter table**:
One row per parameter and population.
_Avoid_: summary (ambiguous)

**Kin rate**:
The probability that two samples are related (`post_related`: a shared
descent of `min_shared_descent` or more, or a shared population other than
the main one), given pair covariates such as distance, time apart or site; as
`summarize_kin_rates()` reports it, the share of a bin's pairs related at a
recorded step, with its interval over the steps. It does not depend on how
many pairs were sampled at each covariate value. Read as kinship only when
the groups' drift is at kin level (ADR-0017).
_Avoid_: relatedness rate (relatedness is within a sample), share of pairs
related (over all pairs, which depends on the sampling frame), cluster rate

### Run store

**Sweep**:
One full MCMC pass updating all active model parameters.
_Avoid_: iteration (that names the 1-based on-disk index), step (ambiguous)

**Phase**:
Which stage of a Run a row comes from: `"burn_in"` or `"sampling"`. Only
`"sampling"` rows are posterior draws.
_Avoid_: stage, epoch, mode

**Window**:
A contiguous range of sweeps committed to disk atomically under one
`_closed/window-NNNNNN` marker. A hard kill loses at most the Window in flight.
_Avoid_: chunk, batch, segment

**Trace**:
A Parquet table with one row (or one row per sample, locus, allele, or clone)
per recorded sweep.
_Avoid_: series, history, log

**Block**:
A Parquet table with one row per Window (or per sampler or temperature pair per
Window), accumulating unthinned counts over every sweep of that Window.
_Avoid_: summary table, aggregate, window stats

**Run**:
One independent MCMC chain (which may hold multiple **Tempered chain**s under
parallel tempering) writing to one self-contained directory (`chain-01/`, ...).
_Avoid_: replica, job, worker

**Analysis**:
A collection of independent Runs sharing one dataset and model recipe, stored
as sibling Run directories under one root with `analysis.rds` and
`analysis.json`.
_Avoid_: project, experiment, fit directory

**Checkpoint**:
The state-only snapshot (`checkpoint.rds`, plus `checkpoint-burn-in.rds` at
burn-in end) holding primary sampler and RNG state for exact resumption,
excluding derived caches and recorded draws.
_Avoid_: backup, savepoint, dump

**Summary cache**:
The tables `write_summaries()` saves under `<analysis>/summaries/`, keyed by
the last closed Window of every Run and by the summary parameters.
_Avoid_: summary store, results cache
