# Transmission simulator: design

Drafted 2026-11-22 for review; nothing is built. It serves both papers
(`design/manuscript-plan.md`, Decisions): the first needs kin that arise
from transmission at one sampling scheme, the second the same fields
sampled many ways. So a run makes a **field**, every infection in the
study area at the sampling date with its truth, and sampling and
observation are separate steps applied to a field.

## What it has to give that the present simulations do not

- Kin that arise from transmission, not planted: clones, full and half
  siblings, parents with offspring, and deeper relatives, in the
  proportions the epidemiology gives.
- Truth read off a pedigree at several depths, so "related" is defined
  before any method runs.
- Hosts at household coordinates, relatives near one another because
  transmission is local.
- Linkage: loci at real panel positions with a recombination map.

## Process

**Background.** The stepping-stone lattice
(`data-raw/sampling_frame/stepping_stone.R`) run to equilibrium gives
each deme a table per locus, with isolation by distance. Allele counts a
locus are drawn from a real panel's, not fixed.

**Hosts.** Households from a clustered point process over the lattice's
area (villages, then households within them); each host has a household.
The host population is fixed.

**Time.** Steps of one transmission cycle, overlapping: an infection
persists to the next step with a given chance, so a parent strain and
its offspring can be sampled together. The last G steps are
individual-based (default 20); before that, the lattice.

**One step.** Each host receives a Poisson number of infectious bites,
its rate set by the target mean COI. For each bite:

1. With the importation chance, the bite carries one genome drawn from
   the host's deme's table (unrelated to everything).
2. Otherwise a source host is drawn among the infected by a dispersal
   kernel on household distance (scale sigma, against the lattice's
   spacing).
3. The mosquito takes up the source's strains. With one strain every
   product is that strain again (selfed: a clone). With several, each
   product is a meiotic product of two of them drawn at random: crossovers
   along each chromosome by map distance, chromosomes independent.
4. The bite inoculates one product, plus a Poisson number more
   (co-transmission): siblings in one host, or the same clone twice.
5. Each inoculated genome mutates at a locus with a small chance, to an
   allele drawn from the deme's table.

Several bites on one source in a step give full siblings in different
hosts; bites on a host from different sources give superinfection.

## Truth

Every genome has an id, the step it arose, its host, and its parents'
ids (one parent for a clone, two for a cross, none for an import or a
genome of the first individual-based step). That is the pedigree.

Shared descent at depth g is carried, not reconstructed: for each depth
(1, 2, 3, 5, 10 and G) every genome alive g steps before sampling gets a
label of its own at every locus, and descendants inherit labels with
their alleles. Two sampled strains share descent at depth g at the loci
where their labels match; the share of loci is the pair's shared descent
at that depth. Kinds of relative (clone, full sibling, half sibling,
parent and offspring) are read from the pedigree for the pairs that are.

## Output

One list a field, saved as `.rds`:

- `hosts`: id, coordinates, household, deme, nearest facility.
- `strains`: per host, a loci x strains matrix of allele indices, as
  `simulate_data(strains = )` takes them, and each strain's genome id.
- `pedigree`: the genome table.
- `descent`: per depth, a loci x genomes label matrix for the genomes
  present at sampling.
- `loci`: chromosome, position, allele count; the map used.
- `tables`: each deme's table at the sampling date, and the pooled one.
- `parameters` and the seed.

A **sample** is a field's hosts chosen by a scheme (the first paper: one
scheme; the second: passive at facilities, household survey, cluster
survey, reactive, uneven effort), observed by `simulate_data(strains = )`
with the package's error and read-count process, and later by an
independent one. The estimation harness turns a sample and its field
into one pair table: for each pair of sampled hosts, the largest shared
descent between a strain of each at every depth, the kind of the closest
pair, both hosts' strain counts and their distance.

## Checks before anything is fitted

Each runs in seconds on a small field and fails on a planted error.

1. Meiosis: full siblings share descent at depth 1 at a half on average;
   crossovers per chromosome are Poisson at its map length; two loci's
   co-inheritance follows their map distance.
2. Clones share descent at 1; a selfed bite's products are identical.
3. Labels: shared descent at depth g never falls as g grows; a pair's
   value from the labels equals the value computed from the pedigree by
   gene dropping.
4. The share of selfed transmissions equals the share of bites on
   single-strain sources.
5. Mean COI and its distribution hit the target.
6. Tables at the sampling date are continuous with the lattice's: F_ST by
   distance before and after the individual-based steps.
7. Shared descent against distance falls with the dispersal scale (and,
   where it applies, against the Wright-Malecot form).

## Build order

Small pieces, each with its check, so that nothing slow is needed to
find an error.

1. Meiosis with a map and the label arrays (checks 1 to 3).
2. The transmission step in one deme, no space (checks 4, 5).
3. Space: households, the kernel, the lattice background (6, 7).
4. Sampling schemes and the pair table.
5. A pilot: fields of about 100 sampled hosts at 26 loci, fits of
   minutes, to set replicate counts before any cluster run.

In R, vectorised over hosts; a field of 2,000 hosts, 20 steps and 150
loci is small. Under `data-raw/transmission_sim/` first.

## Open, for review

1. **Where it lives.** `data-raw/` as a study tool, or exported from the
   package as a simulator users can run. Exported means documentation
   and tests to the package's standard.
2. **The panel and its map.** Which 150-locus panel, with its loci's
   chromosomes and positions; the 26-locus microsatellite panel's
   positions too. The recombination rate to use for the map (a figure of
   about 13.5 kb per centimorgan is in the literature and is to be
   checked against its source before it is used).
3. **Default epidemiology.** Mean COI 1.2, 2 and 3.5 as the plan has
   them; the dispersal scale against the facilities' spacing; the
   importation chance; the persistence chance.
4. **One bite, several hosts.** Not modelled: siblings in different hosts
   come from separate bites on one source. Whether interrupted feeding
   matters enough to add.
5. **Field size.** The host population against the sample (a sampling
   fraction of 15% at 300 of 2,000), which sets how many relatives of a
   sampled strain are also sampled.
