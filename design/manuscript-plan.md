# Manuscript and simulation plan

Drafted 2026-11-18 for discussion. Nothing here is decided until the
"Decisions" section is answered. Terms follow `GLOSSARY.md`: relatedness is
within a sample, the pairwise quantity is shared descent, and Dcifer's
pairwise number is called Dcifer's estimate.

## What the paper argues

Shared descent from unlinked markers is always measured against some allele
frequencies. An analyst with samples from several facilities or regions has
to pick those frequencies (pooled, per site, per region) before a pairwise
method runs, and the pick decides what counts as related. The paper's claim
is that this choice, together with where and how densely samples were taken,
changes the answers people report, and that a joint model of COI, site-level
background and close kin gives answers that move less.

Three questions carry it, each answerable either way:

1. For one parasite population, how much do the reported summaries (kin
   rate by distance, connectivity between sites, clusters, COI) change when
   only the sampling scheme changes? For which estimation procedures?
2. What does the joint model report that a pairwise plug-in method cannot,
   and is it right when the truth is known?
3. How do the answers to 1 and 2 depend on the panel, from 12 loci to 150?

The evidence so far does not settle these. On Namibia the model's and
Dcifer's rates by distance are nearly the same (same facility 1.86% against
1.87%, over 200 km 0.099% against 0.083%); they differ pair by pair in
complex infections and in level (Dcifer's median 0.74 where the model reads
0.59). The simulation result that Dcifer calls hundreds of neighbours
significant fed Dcifer MOIRE's estimates, not its own, and has to be rerun.
The plan is written so that "Dcifer does as well here" is a reportable
result.

## The model the paper describes

Proposed paper configuration, to freeze before any production run:

- Known sites as populations, with the site field when sites have
  coordinates and the F-model when they have labels only.
- Related groups with two parents, descent shares, free origin.
- The read-count observation model when the data carry counts.
- Outcross in or out depending on the gate now on the cluster and on its
  cost at scale (about 4 times slower per sweep on Namibia, cause unknown).
- One population with related groups as the no-location tier.
- Inferred populations at K > 1 as a cautionary arm, not as a method.

Work the paper needs from the package before production runs:

- The outcross gate read and recorded (summaries on the cluster, VPN down).
- The slowdown at Namibia scale profiled, and the duplicate-clone fault
  fixed or shown harmless.
- Convergence at Namibia scale: the last fits had R-hat 1.158 and ESS 20.
  The paper needs a fit of the real data whose chains agree, or it says
  plainly what scale the method handles.
- Checkpointing, in progress in its own thread, for the long fits.
- The paper configuration behind one documented call, moved out of
  "exploratory" in `design/status.md` when its gates pass.

## The simulation

### Simulator

The stepping-stone lattice in `data-raw/sampling_frame/stepping_stone.R`
tracks deme frequencies only, and kin are planted on top by hand. The paper
needs kin that arise from transmission, at household coordinates, with the
truth read off a pedigree. Proposed design:

- Deep background from the existing lattice, run to equilibrium, so
  isolation by distance is already there and cheap.
- Then an individual-based phase for the last G generations. Hosts sit at
  household coordinates drawn from a clustered point process. A
  transmission picks a source host by a dispersal kernel, takes one or more
  of its clones, selfs or crosses them in the mosquito, and inoculates one
  or more products. Superinfection, co-transmission, clearance and
  importation are parameters.
- Loci at real panel positions on 14 chromosomes with a recombination map,
  so linkage is in the data. Both methods assume independent loci, and at
  150 loci that assumption is worth measuring.
- Truth at several depths. Each genome carries, per locus, the label of its
  ancestor 1, 2, 3, 5, 10 and G generations back. Two lineages share
  descent at depth g where the labels match. This gives clone, sibling,
  half-sibling and deeper pairs without planting, and it answers "how many
  generations back does each method see".
- Observation through the package's own error and read-count process, and
  through an independent one, so the model is not only tested on data it
  generated.

The simulator is validated before anything is fitted to it: the decay of
shared descent with distance against the Wright-Malécot expectation, sibling
pairs at 0.5 on average, and frequencies continuous with the lattice phase.

An existing simulator is the alternative (SLiM in continuous space with
tree-sequence recording, or a published malaria genomic simulator). The
literature agent checks what exists before the build starts. My
recommendation is the custom one: host-level multiplicity, co-transmission
and the mosquito cross are the parts that matter here and the parts general
simulators lack.

### Axes

One field, sampled many ways, analysed many ways. Fields are shared across
arms so every comparison is paired.

Sampling scheme:
- Passive detection at facilities, each host to its nearest facility.
- The same, reported by region.
- Household survey with coordinates, simple random.
- Two-stage cluster survey.
- Reactive detection around index cases, which enriches for kin.
- Uneven effort, one dense facility and the rest sparse.
- Sampling fraction and sample size.

Location the analyst uses: none, region, facility, coordinates.

Estimation procedure:
- Dcifer with its own estimates, frequencies pooled over all samples.
- Dcifer with its own estimates, frequencies per site. Pairs between sites
  have no agreed reference, which is itself a finding to show.
- Dcifer with MOIRE's COI and frequencies, the pipeline people run now.
- Monoclonal samples only, with a simple identity measure. Many analyses
  still do this and it shows what dropping polyclonal samples costs.
- MOIRE, one population with related groups.
- MOIRE, known sites, labels only.
- MOIRE, known sites with the site field.
- MOIRE, labels coarser than the truth, regions for facilities.
- MOIRE, inferred populations, as the cautionary arm.

Panel: 12, 26, 50, 100 and 150 loci; diversity drawn from real panels
(microsatellites as on Namibia, and a 150-locus microhaplotype panel);
presence and absence against read counts; missing loci and error rates.

Epidemiology: mean COI about 1.2, 2 and 3.5; dispersal short and long
against the spacing of sites; share of selfed transmissions; importation.

The full cross is too big. Run the scheme by procedure cross in full at one
core setting, the panel by procedure cross at the core scheme, and the
epidemiology axis one departure at a time. Six to ten fields per cell, the
number set by a pilot's between-field spread.

### What is measured

Written down before the runs, as continuous measures with their spread over
fields. No pass thresholds, following ADR-0017.

- Pairs. Detection by kind of relative and by the pair's COIs, at matched
  false discovery. Bias and error of the estimate against the truth at each
  depth. Calibration of the model's posterior probabilities.
- Sets. Whether a sibship or clone cluster comes back as one set, which a
  pairwise method can only give by thresholding and joining.
- Samples. COI, effective COI and relatedness, with and without relatives
  in the sample.
- Summaries people report. The kin rate by distance against the true
  curve. The matrix of related-pair shares between sites against the true
  one. The dispersal scale read off each. The share of cases with a relative
  in the sample.
- Frame dependence. For a fixed field and estimand, the spread of the
  estimate across sampling schemes. This is the headline number.
- Intervals. Coverage of the model's, and what a plug-in method's p-values
  mean when frequencies and COI were estimated from the same samples.
- Cost. Run time by sample count and loci, chain agreement, where the
  method stops being practical.

### Planned figures

1. Schematic of the model's layers and of the simulation.
2. One field, six sampling schemes: kin rate by distance from each
   procedure against the truth.
3. Connectivity between sites, true against estimated, by procedure and by
   the location the analyst used.
4. Pairs: detection and bias by kind of relative and COI, including the
   monoclonal-only practice.
5. What only the joint model reports: sets, the shared clone inside a
   polyclonal sample, nested kin, depth in generations.
6. Panel: detection limit and calibration against loci and diversity, with
   and without linkage.
7. Namibia, interpreted: descent by distance, clone clusters, where the
   model and Dcifer disagree and what those samples look like.
8. Cost and convergence, as a table.

## Real data

Namibia is read, not gated. If a 150-locus data set from the lab can go in
the paper, subsampling its loci to 26, 50 and 100 shows the panel effect on
real samples, which no simulation does as convincingly.

## The manuscript

Sections: introduction on the reference problem and sampling; model;
inference, with the moves and their exactness checks in a supplement;
simulation design; results in the order of the figures; Namibia;
discussion with guidance by study design and with the limits stated.

The math does not exist in one place. `design/specs/related-groups.tex`
dates from 17 October and predates the parent law, free origin, the site
field, descent shares and outcross, which live in ADR-0017 and the code. So
the first writing task is a full model specification derived from the code,
with each formula traced to a file and line.

## Work packages

| | Task | Who | Needs |
|---|---|---|---|
| A | Model specification from code, in LaTeX | Opus agent | nothing |
| B | Math review of A against the code | Gemini 4 Carbon, high | A |
| C | Literature: methods, sampling in spatial genetics, simulators | research agent, Crossref-checked | nothing |
| D | Simulator design, then build and validation | Opus agent, own worktree | C's simulator survey, decision 3 |
| E | Estimation harness: one script per arm to one pair table, summaries, figure code | Opus agent | D's data format |
| F | Package work: outcross gate, slowdown, convergence, paper configuration | me, agents for profiling | VPN |
| G | Pilot on this machine, then replicate counts | me | D, E |
| H | Production runs on CoreHPC | me | F, G, VPN, checkpointing |
| I | Namibia section | me | F |
| J | Drafting: methods from A, then results, introduction, discussion | me and Opus agents | A, H |
| K | Review of each draft section | Gemini 4 Carbon | J |

Carbon gets the files and the question, never my conclusions, and a fresh
delegate per round. I check each finding against the code before anything
changes, and any citation it offers against Crossref. Round one is the
model's math. Round two is the simulator's definition of truth and the
estimands, before production runs. Later rounds are manuscript sections.

A, C and the design half of D can start at once and don't touch the same
files.

## Decisions

Answered 2026-11-22.

1. Two papers. The first is the method: the model, its inference, its
   validation and Namibia, aimed at Genetics. The second is sampling
   design: one simulated field sampled many ways and analysed by many
   procedures, and how far the reported summaries move; it carries the
   scheme by procedure cross, the frame-dependence measure and the
   guidance by study design. The first paper still needs kin that arise
   from transmission, at one core sampling scheme, and a contained
   comparison with Dcifer on its own estimates (pair detection at matched
   false discovery).
2. The paper configuration as proposed, with outcross out: its gate
   (2026-11-20) showed no gain at 10 alleles and planted clones split in
   nested kin with it on.
3. A custom simulator (`design/specs/simulator.md`).
4. LaTeX in `manuscript/`, which `.gitignore` and `.Rbuildignore` both
   exclude, so the draft is not in this repository's history.
5. Genetics for the first paper (Dcifer's journal; long methods papers
   with a supplement). Bioinformatics published the first MOIRE paper but
   its original-paper format is short.
6. A 150-locus real data set can be used; which one, and its loci's
   positions, to come.
