# Nested kin: what the literature says about a pedigree of related groups

Research note, 2026-11-17. It records reading, one derivation and no
decision. The question is whether a related group's parent can be a clone
of another group, or an unsampled offspring of another group's parents,
so that the groups form a small pedigree with latent parents.

ADR-0017 step 6 already cites Pv3Rs (Taylor et al. 2019, Nature
Communications), MalKinID (Wong et al. 2024), conStruct and SpaceMix, and
elsewhere Taylor et al. (2019, Genetics). MalKinID and the Genetics paper
come up again below because their full texts say more than the ADR uses.
The other sources are new to the project.

**How sources were checked.** For every DOI below I fetched
`https://api.crossref.org/works/<doi>` on 2026-11-17 and compared the
title and authors with the entry. Each entry ends with a tag: `verified`
means that check passed, and the second word says how much I read.
`full text` means I read the relevant sections, `abstract` the abstract
only, and `record` the Crossref record only, in which case the summary is
from my memory of a well-known paper and should be read with that in
mind. Three full texts reached me only as a fetch tool's extraction, and
their tags say so. There are 92 verified entries, two of which ADR-0017
already cites. Sources I could not check this way are in "Unverified" at
the end.

## What changes the design

1. **The data cannot orient a chain.** For haploid genomes at unlinked
   loci, with latent parents drawn from one allele-frequency table, a
   parent among its offspring has the same law as one more sibling. A
   chain of sibships joined through single individuals has the same law
   whichever sibship is taken as the oldest. I derived this and checked it
   by enumeration (question 2, appendix). The diploid literature agrees as
   far as it goes: sequoia's documentation says "Purely genetically, it is
   impossible to tell who is the parent in a parent-offspring pair", and
   FRANz reports direction posteriors near 0.5 without ages. In diploids a
   parent and a full sibling still differ in how they share. In haploids
   they do not, and MalKinID separates them only by segment counts and
   lengths.
2. **So three of the forms we are considering are one model.** "The
   group's parent is a clone of another group", "the group's parent is an
   unsampled member of another group" and "the two groups share one
   parent" give two groups the same likelihood. What the data identify is
   an undirected link between two groups, with shared descent of 1/4
   across it, and which sampled clone, if any, sits on the link. The
   precedent for that structure is full sibships nested in half sibships
   (Thomas & Hill 2002; Wang & Santure 2009), with its known failure:
   chains split the half-sib level into its full-sib pieces.
3. **Two things do orient a link.** A group whose two parents are tied to
   two different sampled groups is identified as the offspring, which is
   sequoia's "complementary co-parent". A group whose two parents both
   come from one sibship shares at 3/4 within itself, against 1/2 for its
   parent sibship, so the more inbred group is the younger. The second
   case is the one malaria produces most, through serial co-transmission
   (Nkhoma et al. 2012, 2020; Wong et al. 2018; Zhu et al. 2019), and
   parent likeness already reads it.
4. **Existing samplers keep the graph acyclic by construction or by
   rejection, and lean on ages.** They use generation indices (Gasbarra
   et al. 2007; Ko & Nielsen 2019), an ordering of individuals (Almudevar
   2003), or a check on each proposal (FRANz, sequoia). Latent parents
   are summed out per sibship, or kept as dummy individuals that can be
   given parents of their own (sequoia). None of them orients links
   without ages, sex or a sampled co-parent.
5. **With 20 to 30 multiallelic loci the prior decides.** Ko & Nielsen
   (2019) found that with 20 microsatellites their pedigree prior
   overwhelmed the likelihood and "virtually all cousin pairs were
   estimated to be unrelated". Almudevar & LaCombe (2012) found the
   structural prior has "considerable influence" on accuracy. By my
   arithmetic in question 2, a third level (shared descent of 1/8) sits
   one standard deviation from its neighbours for a pair at 26 loci.
6. **Meiotic siblings are not draws of the two-parent law.** Distinct
   products of one meiosis share at 1/3 per locus, not 1/2, because two of
   the four products carry each parent's allele (Wong et al. 2018). A
   co-transmitted pair from one oocyst therefore reads below a full
   sibling pair.

The malaria literature has no model that puts clones, siblings and more
distant relatives in one inferred pedigree. MalKinID's authors say such a
model is what inbred settings need, and they supply the pedigree by hand.

## 1. Pedigree reconstruction with latent parents from unlinked markers

### Sibships with unsampled parents

- **Wang (2004).** Sibship reconstruction from genetic data with typing
  errors. *Genetics* 166:1963-1979. doi:10.1534/genetics.166.4.1963.
  [verified; record]
- **Wang & Santure (2009).** Parentage and sibship inference from
  multilocus genotype data under polygamy. *Genetics* 181:1579-1594.
  doi:10.1534/genetics.108.100214. [verified; abstract]
- **Jones & Wang (2010).** COLONY: a program for parentage and sibship
  inference from multilocus genotype data. *Molecular Ecology Resources*
  10:551-555. doi:10.1111/j.1755-0998.2009.02787.x. [verified; record]

  COLONY's line. A full likelihood over a configuration of full sibships
  nested in paternal and maternal half sibships, with unsampled parents'
  genotypes summed out, maximised by simulated annealing. The 2009 paper
  adds candidate parents from a second generation and implements "both
  diploid and haplodiploid species". It reports the joint method "much
  more powerful than pairwise methods". *For us.* The likelihood of a
  related group is this likelihood for a haploid sibship, and two groups
  sharing a parent is COLONY's half-sib nesting. COLONY stops at two
  generations.
- **Wang (2012).** Computationally efficient sibship and parentage
  assignment from multilocus marker data. *Genetics* 191:183-194.
  doi:10.1534/genetics.111.138149. [verified; abstract]

  Scores a configuration by the sum of pairwise log likelihoods, computed
  once. It is "more accurate than pairwise likelihood and exclusion-based
  methods, but is slightly less accurate than the full-likelihood
  method". *For us.* A pairwise score is a cheap proposal for links
  between groups, not a replacement for the group likelihood.
- **Wang (2013).** An improvement on the maximum likelihood
  reconstruction of pedigrees from marker data. *Heredity* 111:165-174.
  doi:10.1038/hdy.2013.34. [verified; abstract]

  Likelihood methods split large sibships into several small ones. Wang
  rescales the count of siblings sharing a genotype to stop it. *For us.*
  The split of one large group into pieces is a property of the
  likelihood, seen outside MOIRE.
- **Thomas & Hill (2002).** Sibship reconstruction in hierarchical
  population structures using Markov chain Monte Carlo techniques.
  *Genetical Research* 79:227-234. doi:10.1017/s0016672302005669.
  [verified; full text]

  MCMC over full sibships nested in half-sib families, parents summed
  out, with "uninformative prior distributions ... on constructed sibship
  sizes, so that every family size had equal probability". One individual
  at a time moves to another half-sib family, then to an existing or a new
  full sibship in it. See question 5 for what went wrong. *For us.* The
  closest published sampler to two groups that share a parent.
- **Smith, Herbinger & Merry (2001).** Accurate partition of individuals
  into full-sib families from genetic data without parental information.
  *Genetics* 158:1329-1338. doi:10.1093/genetics/158.3.1329. [verified;
  abstract]

  Two MCMC searches over full-sib partitions, one on a pairwise score and
  one on the full joint likelihood. "Very good accuracy can be obtained
  with as few as four loci when they have at least eight alleles."
  *For us.* One level of sibship needs few multiallelic loci. The levels
  above it are what cost loci.
- **Emery, Wilson, Craig, Boyle & Noble (2001).** Assignment of paternity
  groups without access to parental genotypes: multiple mating and
  developmental plasticity in squid. *Molecular Ecology* 10:1265-1278.
  doi:10.1046/j.1365-294x.2001.01258.x. [verified; abstract]

  A Bayesian sampler that groups a progeny array by father and
  reconstructs the parental genotypes, with five microsatellites. *For us.*
  An early case of sampling latent parents' genotypes instead of summing
  them out.
- **Anderson & Ng (2016).** Bayesian pedigree inference with small
  numbers of single nucleotide polymorphisms via a factor-graph
  representation. *Theoretical Population Biology* 107:39-51.
  doi:10.1016/j.tpb.2015.09.005. [verified; abstract]

  Represents the pedigree as a factor graph and uses sum-product messages
  so that the joint probability can be updated quickly "under a large
  class of rearrangements of the pedigree structure". Incomplete sampling
  and genotyping error are allowed, loops are not, and loci are unlinked.
  Applied to full-sibling groups of 1,157 salmon at 95 SNPs. *For us.* The
  cached-message idea is the general form of summing a group's parents
  out. Their restriction to pedigrees without loops excludes the inbred
  chains malaria has.

### Several generations

- **Huisman (2017).** Pedigree reconstruction from SNP data: parentage
  assignment, sibship clustering and beyond. *Molecular Ecology
  Resources* 17:1009-1024. doi:10.1111/1755-0998.12665. [verified; full
  text]
- **Huisman.** sequoia: Pedigree Inference from SNPs. CRAN package,
  version 3.2.0 (2026-01-09), main vignette.
  doi:10.32614/cran.package.sequoia. [verified; full text of the
  vignette source]

  The nearest thing to our proposal. Sequoia assigns parents, groups half
  siblings that share an unsampled parent and gives that parent a "dummy"
  individual, then assigns parents to the dummies, "providing pedigree
  links across generations". That includes "assignments of the dummy
  parent of one sibship ... as the grandparent of sibship A". It is a
  conservative hill climb, not a sampler: a link is made only when its
  likelihood beats the best alternative relationship by a set margin,
  conditional on the pedigree so far. Validity is three rules: no
  individual is its own ancestor, ancestors are born before descendants
  unless a birth year is unknown, and the two parents differ in sex. Age
  differences enter as a prior ratio per relationship. Hermaphrodites
  were re-implemented in versions 2.2 and 2.3, and "selfing is fully
  supported". The vignette lists the errors that remain: one sibship
  split in two, two merged, an aunt or uncle assigned as a sibship's
  grandparent, and a parent-offspring link between two dummies, or
  "between two genotyped individuals with unknown birth years, is flipped
  the wrong way around". *For us.* Dummy parents with parents of their
  own is the data structure we are describing, and sequoia's authors
  found its direction is the part that fails.
- **Riester, Stadler & Klemm (2009).** FRANz: reconstruction of wild
  multi-generation pedigrees. *Bioinformatics* 25:2134-2139.
  doi:10.1093/bioinformatics/btp064. [verified; full text]

  Defines a pedigree as an acyclic digraph, lists each individual's valid
  parent sets from Mendelian compatibility, age and sex, finds the best
  pedigree by simulated annealing as in Almudevar (2003), then samples
  pedigrees with Metropolis-coupled MCMC. Unsampled parents enter through
  the weight (N − n) of Nielsen et al. (2001), with N estimated alongside.
  Likely full siblings are forced to share parent sets, because "if we
  cannot exclude two full-sibs ... as parent and offspring, they in
  general give a higher likelihood than do true parents". The paper's
  result on direction: "Without age data, the direction of a large
  fraction of parent-offspring arcs cannot be determined ... These
  parentages are easily identified by their posterior probability which
  is typically near 0.5." *For us.* A sampler over directed links will sit
  at 0.5 on direction, which is a correct posterior and looks like poor
  mixing.
- **Almudevar (2003).** A simulated annealing algorithm for maximum
  likelihood pedigree reconstruction. *Theoretical Population Biology*
  63:63-75. doi:10.1016/s0040-5809(02)00048-5. [verified; abstract]

  Poses the search over a space of permutations of individuals, so that
  every state is a valid pedigree. *For us.* An order over groups, with
  parents allowed only from earlier groups, removes the cycle check. It is
  the pedigree version of order MCMC (question 5).
- **Gasbarra, Sillanpää & Arjas (2005).** Backward simulation of
  ancestors of sampled individuals. *Theoretical Population Biology*
  67:75-83. doi:10.1016/j.tpb.2004.08.003. [verified; abstract]
- **Gasbarra, Pirinen, Sillanpää, Salmela & Arjas (2007).** Estimating
  genealogies from unlinked marker data: a Bayesian approach.
  *Theoretical Population Biology* 72:305-322.
  doi:10.1016/j.tpb.2007.06.004. [verified; abstract]
- **Gasbarra, Pirinen, Sillanpää & Arjas (2007).** Estimating genealogies
  from linked marker data: a Bayesian approach. *BMC Bioinformatics*
  8:411. doi:10.1186/1471-2105-8-411. [verified; full text]

  The fully Bayesian line. The prior is a population model with
  non-overlapping generations indexed backwards from the sample, with
  parameters for the numbers of males and females and for the degree of
  monogamy. The state holds the ancestral graph, the paths of alleles
  through it and the founders' allele types. A typical move lets "a group
  of children ... change one or both of their parents". The pedigree is a
  nuisance: "one can then think of the sampled pedigrees as being merely
  vehicles" for identity by descent between sampled individuals. The
  authors report that cost "grows rapidly with an increasing depth of the
  pedigree", that they "cannot completely rule out ... slow mixing", and
  they sketch a tempered version. *For us.* Generations indexed back from
  the sample make cycles impossible without ages. Reporting shared
  descent and not the pedigree is the stance ADR-0017 already takes.
- **Ko & Nielsen (2017).** Composite likelihood method for inferring
  local pedigrees. *PLOS Genetics* 13:e1006963.
  doi:10.1371/journal.pgen.1006963. [verified; abstract]
- **Ko & Nielsen (2019).** Joint estimation of pedigrees and effective
  population size using Markov chain Monte Carlo. *Genetics* 212:855-868.
  doi:10.1534/genetics.119.302280. [verified; full text, as extracted
  by the fetch tool]

  A composite likelihood, "the product of the pairwise likelihoods", with
  a modified Gasbarra et al. (2005) prior whose parameters tie to
  effective population size. Every individual is a node whether sampled
  or not. Moves link two pedigrees through a new common ancestor, cut a
  child from a parent, split a parent's children onto a new parent, merge
  or split full siblings and parents, and swap maternal and paternal
  sides. Invalid proposals are rejected: "Our method does not support
  pedigrees that contain cycles, except those caused by full sibling
  relationships." Sampled individuals sit in the most recent generation
  and depth is capped at three. With 20 microsatellites of 10 alleles the
  accuracy fell, "likely due to the prior, which puts higher
  probabilities on sparsely connected pedigrees ... overwhelming the
  likelihoods", and "virtually all cousin pairs were estimated to be
  unrelated". They also report that "many pedigrees for the sample had
  similar likelihoods" and score pairs instead. *For us.* The move list is
  the closest template for link and cut moves between groups. Their
  microsatellite result is our panel size.
- **Cussens, Bartlett, Jones & Sheehan (2013).** Maximum likelihood
  pedigree reconstruction using integer linear programming. *Genetic
  Epidemiology* 37:69-83. doi:10.1002/gepi.21686. [verified; abstract]
- **Sheehan, Bartlett & Cussens (2014).** Improved maximum likelihood
  reconstruction of complex multi-generational pedigrees. *Theoretical
  Population Biology* 97:11-19. doi:10.1016/j.tpb.2014.07.002. [verified;
  abstract]

  Exact maximum likelihood pedigrees by integer programming with validity
  constraints, and the next-best pedigrees in order. The 2014 abstract
  notes the maximum is often not unique for large pedigrees, and that
  latent members, error and linkage are extensions not yet done. *For us.*
  A way to list the tied pedigrees for a small planted example, as a
  check on a sampler.
- **Letcher & King (2001).** Parentage and grandparentage assignment with
  known and unknown matings: application to Connecticut River Atlantic
  salmon restoration. *Canadian Journal of Fisheries and Aquatic
  Sciences* 58:1812-1821. doi:10.1139/f01-125. [verified; abstract]

  Assigning grandparents when the parents are unsampled. With known
  matings among the grandparents it "required at least twofold more
  alleles per locus" than parentage. With unknown matings and 14 loci it
  "was ineffective (assignment success = 20%)". *For us.* A link across an
  unsampled generation costs far more marker information than a link to a
  sampled parent.

### Parentage with unsampled candidates, and priors on pedigrees

- **Nielsen, Mattila, Clapham & Palsbøll (2001).** Statistical approaches
  to paternity analysis in natural populations and applications to the
  North Atlantic humpback whale. *Genetics* 157:1673-1682.
  doi:10.1093/genetics/157.4.1673. [verified; record, and as FRANz and
  the MasterBayes tutorial quote it]
- **Hadfield, Richardson & Burke (2006).** Towards unbiased parentage
  assignment: combining genetic, behavioural and spatial data in a
  Bayesian framework. *Molecular Ecology* 15:3715-3730.
  doi:10.1111/j.1365-294x.2006.03050.x. [verified; abstract]
- **Hadfield.** MasterBayes: Maximum Likelihood and Markov Chain Monte
  Carlo Methods for Pedigree Reconstruction and Analysis. CRAN package,
  tutorial vignette. doi:10.32614/cran.package.masterbayes. [verified;
  full text of the tutorial source]

  The unsampled parent is one more category for each offspring, weighted
  by the number of unsampled candidates, which MasterBayes estimates. Each
  offspring's parents are Gibbs-sampled from "a multinomial distribution
  with each category representing a unique parental combination", with a
  log-linear model of covariates such as distance on the category weights.
  The tutorial shows the estimated unsampled number is "sensitive to even
  low levels of genotyping error". *For us.* The family joining rate plays
  the part of the unsampled-parent weight, and covariates on who can be a
  parent (site, date) fit in the same place.
- **Almudevar & LaCombe (2012).** On the choice of prior density for the
  Bayesian analysis of pedigree structure. *Theoretical Population
  Biology* 81:131-143. doi:10.1016/j.tpb.2011.12.003. [verified;
  abstract]

  They find that "the choice of prior has considerable influence on the
  accuracy of the estimation". They propose priors whose marginal on a
  node's local properties, such as its number of parents and offspring,
  does not depend on the number of nodes, and derive them from
  description length. *For us.* A prior on links between groups should be
  stated per group, so that adding samples does not change the chance
  that a given group has a linked parent. The Chinese restaurant process
  over clones does not have that property for links.
- **Egeland, Mostad, Mevåg & Stenersen (2000).** Beyond traditional
  paternity and identification cases. Selecting the most probable
  pedigree. *Forensic Science International* 110:47-59.
  doi:10.1016/s0379-0738(00)00147-x. [verified; abstract]
- **Sheehan & Egeland (2007).** Structured incorporation of prior
  information in relationship identification problems. *Annals of Human
  Genetics* 71:501-518. doi:10.1111/j.1469-1809.2006.00345.x. [verified;
  abstract]

  Posterior probabilities over an enumerated set of candidate pedigrees,
  with a prior built from local information on parts of the pedigree and
  global information such as ages. *For us.* With two or three groups in a
  linked set, enumerating the few link patterns and scoring each is an
  option, as Familias does for people.

### Methods that need linkage, for contrast

- **Staples, Qiao, Cho, Silverman, Nickerson & Below (2014).** PRIMUS:
  rapid reconstruction of pedigrees from genome-wide estimates of
  identity by descent. *American Journal of Human Genetics* 95:553-564.
  doi:10.1016/j.ajhg.2014.10.005. [verified; abstract]
- **Kirkpatrick, Li, Karp & Halperin (2011).** Pedigree reconstruction
  using identity by descent. *Journal of Computational Biology*
  18:1481-1493. doi:10.1089/cmb.2011.0156. [verified; abstract]
- **Jewett, McManus, Freyman & Auton (2021).** Bonsai: an efficient
  method for inferring large human pedigrees from genotype data.
  *American Journal of Human Genetics* 108:2052-2070.
  doi:10.1016/j.ajhg.2021.09.013. [verified; abstract]

  PRIMUS enumerates and scores every pedigree consistent with pairwise
  genome-wide sharing up to third degree. Kirkpatrick et al. rebuild
  generation by generation and treat inbred and outbred cases with
  separate methods. Bonsai joins small pedigrees through segment sharing
  and puts ages in the likelihood. All three rest on genome-wide data.
  *For us.* None transfers to 26 to 150 unlinked loci. The point they share
  with the methods above is that ages do the orienting.

## 2. Identifiability

### What the literature says

- **Thompson (1975).** The estimation of pairwise relationships. *Annals
  of Human Genetics* 39:173-188.
  doi:10.1111/j.1469-1809.1975.tb00120.x. [verified; abstract]

  The founding treatment of inferring a pair's relationship from unlinked
  loci. The rest of this entry is the standard theory and not the
  abstract. At unlinked loci a pair's likelihood depends on the
  relationship only through the probabilities of its per-locus sharing
  states. For diploids those are three numbers, and for haploids one.
  That is why every haploid pair with the same expected sharing has the
  same pairwise likelihood.
- **Thompson & Meagher (1987).** Parental and sib likelihoods in
  genealogy reconstruction. *Biometrics* 43:585. doi:10.2307/2531997.
  [verified; abstract]

  In diploids, "bilateral relatives such as full sibs may be more likely
  parents than the true parent individuals". *For us.* Even where a
  parent and a sibling differ in law, siblings are the standard false
  parent.
- **Hill & White (2013).** Identification of pedigree relationship from
  genome sharing. *G3* 3:1553-1571. doi:10.1534/g3.113.007500. [verified;
  full text]

  "Without use of information ... regarding shared genomic regions and
  merely considering resemblance locus by locus, relationships such as
  uncle-nephew and half-sib cannot be distinguished at all." With segment
  information the two can be told apart weakly: the log likelihood ratio
  has a mean of about one standard deviation, and points the right way
  about 5 times in 6. *For us.* At unlinked loci the kinds of
  second-degree relative are one class.
- **sequoia vignette** (as above). "Half-siblings,
  grandparent-grand-offspring and full avuncular pairs are genetically
  indistinguishable, even with perfect genetic data", unless "both
  individuals already have a parent assigned". On direction: "A parent
  will only be assigned if it is known to be older ... or if a
  complementary co-parent is identified. Purely genetically, it is
  impossible to tell who is the parent in a parent-offspring pair. But
  once an individual has been assigned parents, any remaining individuals
  with which it forms a parent-offspring pair must be its offspring." And
  on selfing: "if the true parent is unsampled and the product of
  selfing, a sampled grandparent will be indistinguishable from a
  parent." *For us.* Selfing in a haploid parasite is clonal passage, so a
  clone that passes through several hosts between crosses erases those
  generations, and "generation" can only mean a cross.
- **Wong, Wang, Schaffner, Li, Cheeseman, Anderson, Vaughan, Ferdig,
  Volkman, Hartl & Wirth (2024).** MalKinID: a classification model for
  identifying malaria parasite genealogical relationships using
  identity-by-descent. *Genetics* 229:iyae197.
  doi:10.1093/genetics/iyae197. [verified; full text. Already cited in
  ADR-0017.]

  Parent-child and full-sibling pairs have the same expected sharing,
  0.5. What separates them is that "relative to FS, PC have fewer but
  larger IBD segments that were more likely to span the entire length of
  the chromosome". The likelihood uses the genome-wide share, the largest
  segment per chromosome and the number of segments per chromosome, 29
  features in all. The paper calls genealogical inference "a
  surprisingly nuanced problem in malaria": haploid progeny "are not
  guaranteed to inherit half of their genomes from each parent", and the
  diploid devices for inbreeding "do not work in malaria because its
  predominantly haploid genome prevents using the IBD between homologous
  chromosomes". *For us.* Every feature that separates parent from sibling
  in MalKinID is a segment feature. With unlinked loci only the first of
  its three feature types exists.
- **Sieberts, Wijsman & Thompson (2002).** Relationship inference from
  trios of individuals, in the presence of typing error. *American
  Journal of Human Genetics* 70:170-180. doi:10.1086/338444. [verified;
  abstract]

  "Data on a third relative can often clarify relationships." MalKinID
  cites this for its three-way comparisons. *For us.* Joint likelihoods
  over a group do add information that pairs lack, which is what a
  related group already does. The enumeration below shows where that
  stops.
- **Howard, van de Weg & Luby (2022).** A new method to reconstruct the
  direction of parent-offspring duo relationships using SNP array data
  and its demonstration on ancient and modern cultivars in the
  outcrossing species Malus × domestica. *Horticulture Research*
  9:uhab069. doi:10.1093/hr/uhab069. [verified; abstract, and the full
  text as extracted by the fetch tool]

  "Unordered parent-offspring (PO) relationships are an outstanding issue
  in pedigree reconstruction studies ... no such PO order resolution
  (POR) tests currently exist." Their tests orient a pair by finding that
  one individual's haplotypes are recombinants of the other's phased
  homologues, which needs a dense, phased SNP array and a genetic map.
  *For us.* Direction is recoverable from recombination breakpoints, so
  from linked data only.
- **Runge, König, Lindholm & Bendesky (2022).** Parent-offspring
  inference in inbred populations. *Molecular Ecology Resources*
  22:2981-2993. doi:10.1111/1755-0998.13680. [verified; abstract]

  "Inbreeding can obscure genetic differences between individuals, making
  it difficult to even distinguish first-degree relatives such as
  parent-offspring from full siblings", in diploids with genome-wide
  data. *For us.* Inbreeding makes the diploid problem look like our
  haploid one.
- **Steel & Hein (2006).** Reconstructing pedigrees: a combinatorial
  perspective. *Journal of Theoretical Biology* 240:360-367.
  doi:10.1016/j.jtbi.2005.09.026. [verified; abstract]
- **Thatte & Steel (2008).** Reconstructing pedigrees: a stochastic
  perspective. *Journal of Theoretical Biology* 251:440-449.
  doi:10.1016/j.jtbi.2007.12.004. [verified; abstract]
- **Thatte (2013).** Reconstructing pedigrees: some identifiability
  questions for a recombination-mutation model. *Journal of Mathematical
  Biology* 66:37-74. doi:10.1007/s00285-011-0503-8. [verified; abstract]

  The mathematical line on whether a pedigree is determined by data on
  its living members. Pairwise ancestry alone does not determine it:
  "pedigree reconstruction may be fundamentally impossible if one uses
  just the degrees of relatedness between different extant individuals".
  With recombination along sequences, partial identifiability returns.
  *For us.* These results concern long linked sequences and deep pedigrees.
  I found nothing in this line for unlinked loci and haploids.

### Haploid recombinant progeny: a derivation

I found no paper that states which pedigrees of haploid recombinants are
distinguishable at unlinked loci. The following is mine, and exact.

At an unlinked locus the data's law under a pedigree depends on the
pedigree only through the law of the partition of the sampled genomes
into classes that carry one founder's allele, provided the latent
founders are unrelated draws from one table. Loci are independent, so two
pedigrees with the same partition law at a locus have the same
likelihood for any data and any number of loci. Each non-founder copies
one of its two parents with chance 1/2, so the partition law of a small
pedigree can be enumerated. The appendix has the script. Results:

| Sampled genomes | Pedigrees compared | Partition law |
|---|---|---|
| A parent and three of its offspring by an unsampled mate | against four siblings of two unsampled parents | identical |
| Siblings S1, S2, S3, and T1, T2, the offspring of S1 and an unsampled outsider | against T1, T2 and S1 as the sibship with S2, S3 as S1's offspring; against S1 as one parent of both pairs | all identical |
| The same with S1 unsampled | against the reverse; against two sibships that share one parent | all identical |
| Three sibships in a chain through unsampled members | forwards; backwards; with the middle sibship the oldest | all identical |
| The same | against a path of sibships sharing parents pairwise | different: first and third share at 1/8 against 0 |
| Two unrelated sampled parents and their child | against the child as a parent of both | different: the child never differs from both parents, and they share nothing |
| A sibship whose two parents are members of two unrelated sibships | against the two reversed forms I tried | different |
| T1, T2, the offspring of siblings S1 and S2, with a third sibling S3 | against five siblings | different: T1 and T2 share at 3/4, and each shares 1/2 with S3, whether or not S1 and S2 are sampled |

The reason for the identical rows is a relabelling. A member of a
two-parent group carries one of two alleles at each locus. If one parent
has no other line of descent in the sample, then at each locus "the
allele this member carries" and "the other one" can stand for the two
parents, and the member becomes a parent whose mate carries the other
allele. Nothing in the data marks the member as an offspring.

What follows for a model of linked groups:

- A sampled parent with its offspring is a draw of the two-parent law.
  ADR-0017 step 1b listed "parent-offspring pairs (a sampled parent is
  not a draw of the law)" as open. With the other parent unsampled, it is
  one.
- A chain of groups joined through single individuals is an unrooted
  tree. The data identify the tree and which sampled clone sits at a
  joint, since that clone shares 1/2 with both sides. They do not identify
  the root. A prior or sampling dates would have to supply it.
- For two groups, a shared parent is the simplest member of the
  equivalence class. This is not the M = 3 law of step 1b, in which every
  member picks among three parents. Here one group picks between parents
  A and B, and the other between A and C.
- Depth is real from three levels. A chain of three differs from three
  groups sharing parents pairwise by 1/8 of shared descent between its
  ends.
- Orientation comes from a group with two tied parents, or from
  inbreeding. Both are in the table. The inbred case needs no new
  machinery to detect, since the group's parent likeness is 1/2.
- The symmetry needs the latent parents to come from one table. If the
  outsider parent is a draw from another population's allele frequencies,
  the reversed pedigree needs parents that are mosaics of two tables, so
  population structure can orient a link in principle. I did not find
  this used anywhere, and at the drift values in ADR-0017 the information
  would be small.

### How many loci

- **Wang (2006).** Informativeness of genetic markers for pairwise
  relationship and relatedness inference. *Theoretical Population
  Biology* 70:300-321. doi:10.1016/j.tpb.2005.11.003. [verified;
  abstract]

  Defines the information a marker set carries for telling two candidate
  relationships apart, for "haploid and diploid individuals", with
  mutation and typing error. *For us.* The published tool for computing a
  panel's power between shared descent of 1/2, 1/4 and 0 before fitting.
  ADR-0017's "floor on κ computed from the panel" is the same idea.
- **Anderson & Garza (2006).** The power of single-nucleotide
  polymorphisms for large-scale parentage inference. *Genetics*
  172:2567-2582. doi:10.1534/genetics.105.048074. [verified; abstract]

  "60-100 SNPs may allow accurate pedigree reconstruction" of
  mother-father-offspring trios among thousands of candidates. *For us.*
  Trios with both parents sampled are the easy, oriented case.
- **Baetscher, Clemento, Ng, Anderson & Garza (2018).** Microhaplotypes
  provide increased power from short-read DNA sequences for relationship
  inference. *Molecular Ecology Resources* 18:296-305.
  doi:10.1111/1755-0998.12737. [verified; abstract]

  Multiallelic amplicon loci cut false-positive rates "by several orders
  of magnitude" against SNPs for full siblings and single
  parent-offspring pairs. But "the identification of half-sibling pairs
  requires so much data that physical linkage becomes a consideration,
  and ... most published studies that attempt to do so are dramatically
  underpowered". *For us.* Our marker type, and a warning that the link
  between two groups (1/4) is the half-sibling problem.
- **Bravington, Skaug & Anderson (2016).** Close-kin mark-recapture.
  *Statistical Science* 31:259-274. doi:10.1214/16-sts552. [verified;
  abstract]

  Uses parent-offspring and half-sibling pairs, with a pairwise
  pseudo-likelihood that "approximates the full likelihood under sparse
  sampling of large populations". *For us.* When sampled kin are mostly
  isolated pairs, a pairwise treatment loses little. That argues for
  building links only where a group has several members.
- **Taylor, Jacob, Neafsey & Buckee (2019).** Estimating relatedness
  between malaria parasites. *Genetics* 212:1337-1351.
  doi:10.1534/genetics.119.302120. [verified; full text. Already cited in
  ADR-0017.]

  Relatedness between two haploid genomes is one number, the chance of
  identity by descent at a locus, and the independence model is the HMM
  with infinite distance between loci. The marker counts ADR-0017 quotes
  are for estimating that one number.

Putting numbers on it, by my arithmetic and not from a source. If
identity by descent were observed without error at L unlinked loci, a
pair's share would have standard error √(r(1 − r)/L): 0.10 at r = 1/2 and
0.085 at r = 1/4 with 26 loci, and 0.04 and 0.035 with 150. That bound
puts 1/2 and 1/4 about 2.7 standard errors apart at 26 loci and 6.5 at
150. Identity is observed by state, though. Take loci at which two
unrelated genomes match one time in four, and count matching loci for
two monoclonal samples:

| Shares compared | 26 loci | 150 loci |
|---|---|---|
| 1/2 against 1/4 | 16.2 against 11.4 matches, 2.0 SD apart | 4.7 SD |
| 1/4 against 0 | 11.4 against 6.5, 2.1 SD | 4.9 SD |
| 1/8 against 0 | 8.9 against 6.5, 1.0 SD | 2.5 SD |
| 1/4 against 1/8 | 11.4 against 8.9, 1.0 SD | 2.4 SD |

A likelihood that weighs rare alleles does better than a count of
matches, and mixed samples do worse. So for one pair at 26 loci, a link
at 1/4 is distinguishable from siblings and from nothing about five times
in six, and a third level at 1/8 is not distinguishable from either
neighbour. Groups pool their members, which helps the link between two
groups more than it helps any pair.

## 3. Malaria-specific work

### Multi-generation relatedness inside and between infections

- **Wong, Wenger, Hartl & Wirth (2018).** Modeling the genetic
  relatedness of Plasmodium falciparum parasites following meiotic
  recombination and cotransmission. *PLOS Computational Biology*
  14:e1005923. doi:10.1371/journal.pcbi.1005923. [verified; full text]

  A simulation of meiosis, oocysts and sporozoite sampling, with nine
  pedigrees for how two co-transmitted strains can be related. "The
  expected relatedness of cotransmitted strains in single-oocyst
  transmission simulations was always 0.33 ... the expected relatedness
  of genetically distinct meiotic siblings." Half siblings sit at 0.25
  and full siblings and parent-offspring pairs at 0.5. In serial
  co-transmission, "the relatedness of polygenomic infections increases
  with each transmission event", and superinfection lowers it. *For us.*
  Three things. Meiotic siblings break the independent-choice law of a
  related group. The appendix reproduces the 1/3. Parent-offspring pairs
  are co-transmitted alongside siblings, so a group that holds a parent
  is expected in real data. And serial co-transmission is the mechanism
  that makes chains inbred.
- **Nkhoma, Nair, Cheeseman, Rohr-Allegrini, Singlam, Nosten & Anderson
  (2012).** Close kinship within multiple-genotype malaria parasite
  infections. *Proceedings of the Royal Society B* 279:2589-2598.
  doi:10.1098/rspb.2012.0113. [verified; full text]

  336 clones from 14 patients, 384 SNPs. "15.2 per cent of parasites
  within Malawi MIs and 21.1 per cent of parasites within Thai MIs show
  levels of allele-sharing that exceed those expected for siblings",
  which they attribute in part to serial transmission of related
  parasites. Their simulated classes include one and two generations of
  inbreeding. *For us.* Sharing above 1/2 within a group is common in the
  field, so parent likeness above 0 is the usual case and not a corner.
- **Nkhoma, Trevino, Gorena, Nair, Khoswe, Jett, Garcia, Daniel, Dia,
  Terlouw, Ward, Anderson & Cheeseman (2020).** Co-transmission of
  related malaria parasite lineages shapes within-host parasite
  diversity. *Cell Host & Microbe* 27:93-103.
  doi:10.1016/j.chom.2019.12.001. [verified; abstract]

  485 single-cell genomes from 15 patients in Malawi. "Both closely and
  distantly related parasites comprise an infection, suggesting
  sequential transmission of complex infections between multiple hosts.
  We identified tetrads and reconstructed parental haplotypes, which
  revealed the inbred ancestry of infections." *For us.* The one malaria
  study that reconstructs latent parents from sibling haploid genomes. It
  does so with whole genomes of single cells, where the tetrad structure
  is visible.
- **Zhu, Hendry, Almagro-Garcia, Pearson, Amato, Miles, Weiss, Lucas,
  Nguyen, Gething, Kwiatkowski, McVean & Pf3k Project (2019).** The
  origins and relatedness structure of mixed infections vary with local
  prevalence of P. falciparum malaria. *eLife* 8:e40845.
  doi:10.7554/elife.40845. [verified; full text]

  Deconvolves strains with their identity-by-descent profile, then
  classifies dual infections by the number of meioses since two unrelated
  strains met, M = 0 to 3, "representing serial transmission of the mixed
  infection", from segment length and fraction. 47% of dual infections
  classed as siblings. *For us.* Generations since outcrossing is their
  version of depth, and they read it from segment lengths.
- **Wong, Griggs, Daniels, Schaffner, Ndiaye, Bei, Deme, MacInnis,
  Volkman, Hartl, Neafsey & Wirth (2017).** Genetic relatedness analysis
  reveals the cotransmission of genetically related Plasmodium falciparum
  parasites in Thiès, Senegal. *Genome Medicine* 9.
  doi:10.1186/s13073-017-0398-0. [verified; full text]

  Relatedness within 31 polygenomic infections runs evenly from 0 to
  0.90. *For us.* The within-host distribution has no gap at sibling level
  to anchor on.
- **MalKinID** (as above). On pairs it classifies eleven relationships in
  outcrossed simulations. Under serial co-transmission "second- and
  third-degree relatives were consistently misidentified as PC", with F1
  scores of 0.76 for parent-child, 0.23 for full siblings and under 0.05
  beyond. The remedy they propose is "multisample comparisons ... based
  on a predefined pedigree", which "shifts the focus of genealogical
  inference from identifying the most likely pairwise relationship to the
  most likely pedigree tree that best explains the relatedness within a
  sample cluster". They note that "such pedigrees are difficult to
  specify in genomic epidemiology studies" and apply it only to a
  two-generation laboratory cross. *For us.* This is the published
  statement of the gap that a pedigree of related groups would fill, from
  the group that built the pairwise classifier.

### Genetic crosses

- **Button-Simons, Kumar, Carmago, Haile, Jett, Checkley, Kennedy,
  Pinapati et al. (2021).** The power and promise of genetic mapping from
  Plasmodium falciparum crosses utilizing human liver-chimeric mice.
  *Communications Biology* 4. doi:10.1038/s42003-021-02210-1.
  [verified; abstract]

  144 unique recombinant clones from two crosses. In the cross between
  two Asian parasites "inbred progeny predominate". MalKinID's
  two-generation cross found that most second-generation progeny were F1
  or backcrosses to one parent. *For us.* Crosses with both parents
  sequenced are the planted data for a gate, and they show that selfed
  and backcrossed progeny are the bulk of what a second generation holds.

### Transmission chains, networks and models of the whole process

- **Daniels, Schaffner, Wenger, Proctor, Chang, Wong, Baro, Ndiaye et al.
  (2015).** Modeling malaria genomics reveals transmission decline and
  rebound in Senegal. *PNAS* 112:7067-7072.
  doi:10.1073/pnas.1505691112. [verified; abstract]

  1,007 samples at 24 SNPs over eight years. Identical barcodes were
  "sometimes persisting across years" and "formed networks of related
  groups". From 164 genomes, "in at least two cases we found
  first-generation recombinant offspring of parents whose genomes are
  similar or identical to genomes also present in the sample". *For us.*
  Sampled parents exist in real collections. And because a clone persists
  for years, a parent clone can be sampled after its offspring, so
  sampling dates bound direction only weakly. That last step is my
  inference from the persistence they report.
- **Schaffner, Badiane, Khorgade, Ndiop, Gomis, Wong, Ndiaye, Diedhiou et
  al. (2023).** Malaria surveillance reveals parasite relatedness,
  signatures of selection, and correlates of transmission across Senegal.
  *Nature Communications* 14. doi:10.1038/s41467-023-43087-4.
  [verified; abstract]

  "58% of related parasites belonged to a single network of relatives",
  and two nearby areas with the same fraction of relatives differed in
  kind, "one was dominated by clones and the other by outcrossed
  relatives". *For us.* Pairwise networks of relatives join into one large
  component, which is the picture a pedigree of groups would have to
  break into parts. It also supports reporting clonal and outcrossed kin
  separately.
- **Redmond, MacInnis, Bopp, Bei, Ndiaye, Hartl, Wirth, Volkman &
  Neafsey (2018).** De novo mutations resolve disease transmission
  pathways in clonal malaria. *Molecular Biology and Evolution*
  35:1678-1689. doi:10.1093/molbev/msy059. [verified; abstract]

  New mutations order the members of a clonal lineage over one to two
  years. *For us.* Mutation is the one genetic signal of direction, and an
  amplicon panel does not see it.
- **Camponovo, Buckee & Taylor (2023).** Measurably recombining malaria
  parasites. *Trends in Parasitology* 39:17-25.
  doi:10.1016/j.pt.2022.11.002. [verified; full text]

  A position paper. Viral phylodynamics rests on measurable mutation,
  which "does not apply easily to sexually recombining parasites". They
  propose an inferential framework built on the ancestral recombination
  graph, with broods of clones, siblings and strangers as its units, and
  list as open questions the distribution of those three classes within a
  brood. *For us.* Confirms that no such inferential model exists yet, and
  names the same three classes Pv3Rs uses.
- **Kwiatkowski (2024).** Modelling transmission dynamics and genomic
  diversity in a recombining parasite population. *Wellcome Open
  Research* 9:215. doi:10.12688/wellcomeopenres.19092.1. [verified;
  first part of the full text, as extracted by the fetch tool]

  The genomic transmission graph. Hosts are nodes, mosquito transmissions
  are edges, and a lineage is defined at a single locus and traced back
  through the graph, so that different loci of one parasite take different
  paths where chains cross at a superinfected host. It gives fast
  simulation of coalescence times and "a crude preliminary estimate as
  proof of concept" of two transmission parameters from within-host
  diversity. *For us.* The nearest thing to a coalescent with recombination
  made for unlinked loci and malaria, and a simulator, `coalestr`, that
  could plant multi-generation kin for a gate. It does not infer
  relationships among samples.
- **Hendry, Kwiatkowski & McVean (2021).** Elucidating relationships
  between P. falciparum prevalence and measures of genetic diversity with
  a combined genetic-epidemiological model of malaria. *PLOS
  Computational Biology* 17:e1009287. doi:10.1371/journal.pcbi.1009287.
  [verified; abstract]

  A forward simulation that tracks parasite genomes through hosts and
  vectors. *For us.* A second source of simulated data in which chained kin
  arise from transmission and are not planted.
- **Foo, White & Taylor (2025, in volume 42 of 2026).** Pv3Rs:
  Plasmodium vivax relapse, recrudescence, and reinfection statistical
  genetic inference. *Bioinformatics* 42:btaf643.
  doi:10.1093/bioinformatics/btaf643. [verified; full text]

  The software paper for the model ADR-0017 cites. It sums over
  "relationship graphs: graphs whose vertices (parasite genotypes) are
  unlinked in the case of strangers, or linked by either clonal or sibling
  edges", with a uniform prior over graphs. "We model all sibling
  parasites as regular siblings, e.g. drawing from at most two parental
  alleles [not true of half siblings, or of Taylor et al. (2019)]", and
  "half-sibling misspecification sometimes leads to some
  misclassification of relapses as reinfections". *For us.* The one
  published model I found that places clones, siblings and strangers in
  one structure for amplicon data, by enumeration over a handful of
  genotypes within one person. It has one level of kin and its authors
  name the half sibling as the failure, as ADR-0017 notes from the
  README.
- **Mehra, Neafsey, White & Taylor (2025).** Systematic bias in malaria
  parasite relatedness estimation. *G3* 15:jkaf018.
  doi:10.1093/g3journal/jkaf018. [verified; abstract]

  "Allele frequency estimates encode, locus-by-locus, relatedness
  averaged over the set of sampled parasites used to compute them", so
  estimates under independence between markers are biased down and should
  be read as relative to the population. *For us.* A link at 1/4 or 1/8 is
  small against that bias. Fitting frequencies jointly, as MOIRE does,
  moves the problem into the frequency prior without removing it.
- **Huber, Hsiang, Dlamini, Murphy, Vilakati, Nhlabathi, Lerch, Nielsen
  et al. (2022).** Inferring person-to-person networks of Plasmodium
  falciparum transmission: are analyses of routine surveillance data up
  to the task? *Malaria Journal* 21. doi:10.1186/s12936-022-04072-2.
  [verified; abstract]

  Transmission networks inferred from place, time and travel history.
  "The information content of these data types may be limited", with
  accurate answers "only when outbreaks were temporally focal or travel
  histories were accurate". *For us.* Dates and places alone do not orient
  malaria transmission links either.
- **Jombart, Cori, Didelot, Cauchemez, Fraser & Ferguson (2014).**
  Bayesian reconstruction of disease outbreaks by combining epidemiologic
  and genomic data. *PLOS Computational Biology* 10:e1003457.
  doi:10.1371/journal.pcbi.1003457. [verified; abstract]
- **Didelot, Fraser, Gardy & Colijn (2017).** Genomic infectious disease
  epidemiology in partially sampled and ongoing outbreaks. *Molecular
  Biology and Evolution*. doi:10.1093/molbev/msw275. [verified; abstract]
- **Sashittal & El-Kebir (2020).** Sampling and summarizing transmission
  trees with multi-strain infections. *Bioinformatics* 36:i362-i370.
  doi:10.1093/bioinformatics/btaa438. [verified; abstract]

  Transmission-tree samplers for pathogens that mutate and do not
  recombine. Each case has one infector, unsampled cases are latent nodes
  added by reversible jump (Didelot et al.), and the third allows several
  strains per host. *For us.* These are the models for the clonal part of
  MOIRE, where a shared clone's carriers form a tree. None has a node
  with two parents, so none transfers to crosses.

## 4. Models for nested or chained clusters that could be the prior

Each entry ends with whether it fits unlinked loci and latent parents.

- **Blei, Griffiths & Jordan (2010).** The nested Chinese restaurant
  process and Bayesian nonparametric inference of topic hierarchies.
  *Journal of the ACM* 57:1-30. doi:10.1145/1667053.1667056. [verified;
  abstract]
- **Paisley, Wang, Blei & Jordan (2015).** Nested hierarchical Dirichlet
  processes. *IEEE Transactions on Pattern Analysis and Machine
  Intelligence* 37:256-270. doi:10.1109/tpami.2014.2318728. [verified;
  record]

  A prior on infinitely branching trees in which each item is a path from
  the root, and its parts are allocated to the levels of its path. The
  2015 extension lets an item use several paths. *Fit.* Partly. A clone as a
  path, with each locus allocated to a level, is close to a descent share
  per level, and unlinked loci suit it. But a node has one parent, so it
  describes a group inside a group and cannot describe a cross.
- **Teh, Jordan, Beal & Blei (2006).** Hierarchical Dirichlet processes.
  *Journal of the American Statistical Association* 101:1566-1581.
  doi:10.1198/016214506000000302. [verified; record]
- **Rodríguez, Dunson & Gelfand (2008).** The nested Dirichlet process.
  *Journal of the American Statistical Association* 103:1131-1154.
  doi:10.1198/016214508000000553. [verified; abstract]

  Two ways to tie many clusterings together: shared atoms across groups,
  or groups clustered by their whole distribution. *Fit.* No for kinship. A
  Dirichlet process over alleles has unboundedly many parents, and
  ADR-0017 records that step 1's group tables held background structure.
  They fit the level above, sites sharing allele-frequency tables.
- **Heller & Ghahramani (2005).** Bayesian hierarchical clustering.
  *Proceedings of the 22nd International Conference on Machine Learning*,
  297-304. doi:10.1145/1102351.1102389. [verified; record]
- **Neal (2003).** Density modeling and clustering using Dirichlet
  diffusion trees. *Bayesian Statistics 7*, 619-629.
  doi:10.1093/oso/9780198526155.003.0042. [verified; record]

  Tree priors with continuous divergence along branches. *Fit.* No. They
  are the "tree of drifts" ADR-0017 lists among alternatives, and drift
  along a branch does not keep the bound of two alleles a locus that
  separates kin from background.
- **Heller, Williamson & Ghahramani (2008).** Statistical models for
  partial membership. *Proceedings of the 25th International Conference
  on Machine Learning*, 392-399. doi:10.1145/1390156.1390206. [verified;
  abstract]
- **Pritchard, Stephens & Donnelly (2000).** Inference of population
  structure using multilocus genotype data. *Genetics* 155:945-959.
  doi:10.1093/genetics/155.2.945. [verified; record]

  Partial membership two ways. Heller et al. give each item fractional
  weights and multiply the clusters' densities raised to those weights.
  The admixture model of Pritchard et al. gives each item proportions and
  lets each locus pick one cluster. *Fit.* The admixture form is the
  descent share exactly, a per-locus choice between the group's parents
  and the population, and it assumes unlinked loci. The product form does
  not match Mendelian copying.
- **Jiao, Vembu, Deshwar, Stein & Morris (2014).** Inferring clonal
  evolution of tumors from single nucleotide somatic mutations. *BMC
  Bioinformatics* 15:35. doi:10.1186/1471-2105-15-35. [verified;
  abstract]
- **Deshwar, Vembu, Yung, Jang, Stein & Morris (2015).** PhyloWGS:
  reconstructing subclonal composition and evolution from whole-genome
  sequencing of tumors. *Genome Biology* 16:35.
  doi:10.1186/s13059-015-0602-8. [verified; abstract]
- **Wintersinger, Dobson, Kulman, Stein, Dick & Morris (2022).**
  Reconstructing complex cancer evolutionary histories from multiple bulk
  DNA samples using Pairtree. *Blood Cancer Discovery* 3:208-219.
  doi:10.1158/2643-3230.bcd-21-0092. [verified; abstract]

  Clusters arranged in a tree, each inheriting from its parent cluster,
  observed through mixtures. PhyloSub and PhyloWGS use "a Bayesian
  nonparametric prior over trees", the tree-structured stick-breaking
  process (see "Unverified"). Pairtree first computes, for every pair of
  clusters, the posterior of each pairwise relation, then uses that tensor
  to constrain and propose trees. *Fit.* Partly. Latent ancestors,
  mixtures and independent sites all match, and the tree-structured prior
  is a ready prior on which group descends from which. A cluster has one
  parent, so a cross needs an extension, and direction there comes from
  mutations accumulating, which we lack. Pairtree's two-stage scheme
  transfers: score links between pairs of groups first, then propose
  pedigrees from those scores.
- **Wakeley, King, Low & Ramachandran (2012).** Gene genealogies within a
  fixed pedigree, and the robustness of Kingman's coalescent. *Genetics*
  190:1433-1445. doi:10.1534/genetics.111.135574. [verified; abstract]

  The pedigree "should be treated as a fixed parameter, not as a random
  quantity", and gene genealogies are "the outcome of the percolation of
  genetic lineages through the population pedigree". *Fit.* Yes, as the
  statement of the model. Conditional on the pedigree, unlinked loci are
  independent draws, which is the likelihood used in question 2.
- **Griffiths & Marjoram (1996).** Ancestral inference from samples of
  DNA sequences with recombination. *Journal of Computational Biology*
  3:479-502. doi:10.1089/cmb.1996.3.479. [verified; record]
- **McVean & Cardin (2005).** Approximating the coalescent with
  recombination. *Philosophical Transactions of the Royal Society B*
  360:1387-1393. doi:10.1098/rstb.2005.1673. [verified; record]

  The ancestral recombination graph and its sequentially Markov
  approximation along a chromosome. *Fit.* No. Both model how genealogies
  change between neighbouring sites. With unlinked loci there are no
  neighbours, and the graph reduces to independent genealogies inside one
  pedigree, which is Wakeley et al.'s picture.
- **Wen, Yu & Nakhleh (2016).** Bayesian inference of reticulate
  phylogenies under the multispecies network coalescent. *PLOS Genetics*
  12:e1006006. doi:10.1371/journal.pgen.1006006. [verified; full text]
- **Zhang, Ogilvie, Drummond & Stadler (2018).** Bayesian inference of
  species networks from multilocus sequence data. *Molecular Biology and
  Evolution* 35:504-517. doi:10.1093/molbev/msx307. [verified; full text]

  The closest statistical relative I found. A rooted acyclic network over
  populations, in which a reticulation node has two parents and an
  inheritance probability γ: each locus's lineage, independently, takes
  one parent with chance γ. Loci are unlinked, ancestors are latent, and
  the network is sampled by MCMC. Wen et al. put a Poisson prior on the
  number of reticulations, normalised by the count of networks of that
  size, "controlling for overfitting, as estimated phylogenetic networks
  could get arbitrarily complex otherwise". Zhang et al. use a
  birth-hybridization process. Both put a uniform prior on γ. *Fit.* Yes in
  form. A related group with a descent share is a reticulation node with
  γ = κ, between its parents and the population. What they have that we
  lack is branch lengths in time, which root their networks. Their moves
  are in question 5.
- **Pickrell & Pritchard (2012).** Inference of population splits and
  mixtures from genome-wide allele frequency data. *PLOS Genetics*
  8:e1002967. doi:10.1371/journal.pgen.1002967. [verified; abstract]

  TreeMix: a graph of ancestral populations with migration edges, fitted
  to allele-frequency covariances. *Fit.* No for kin, since it works on
  drift between populations with many loci. It is the frequency-level
  cousin of the same graph, and question 5 uses what is known about its
  identifiability.
- **Gavryushkina, Welch, Stadler & Drummond (2014).** Bayesian inference
  of sampled ancestor trees for epidemiology and fossil calibration.
  *PLOS Computational Biology* 10:e1003919.
  doi:10.1371/journal.pcbi.1003919. [verified; abstract]

  Trees "in which sampled individuals can be direct ancestors of other
  sampled individuals", with a birth-death prior in which a sampled
  individual stays in the process with some probability, and moves that
  turn a tip into an ancestor and back. They show that ignoring sampled
  ancestors biases the other parameters, and that some versions are
  "non-identifiable and thus require one parameter to be known". *Fit.*
  Partly. It is the worked example of the choice between "the parent is a
  sampled clone" and "the parent is unsampled" as a prior probability
  with its own move. Its trees have one parent per node and sampling
  times.

## 5. Known failure modes

### Reported for sibship and pedigree samplers

- **Thomas & Hill (2002)** (as above). "Because full-sib families have
  greater resolving power, they were found to be generated in preference
  to half-sib families, so half-sib families were often split into their
  component full-sib families." The remedy: "periodically (e.g. every 200
  cycles) an entire half-sib family was joined to another randomly
  selected half-sib family", a step "allowing larger steps across the
  likelihood surface, helping to prevent the chain becoming stranded on a
  false peak". *For us.* Expect the linked level to dissolve into separate
  groups, and expect to need a move that links or unlinks whole groups,
  which ADR-0017 already lists as a merge and split of whole groups.
- **Butler, Field, Herbinger & Smith (2004).** Accuracy, efficiency and
  robustness of four algorithms allowing full sibship reconstruction from
  DNA marker data. *Molecular Ecology* 13:1589-1600.
  doi:10.1111/j.1365-294x.2004.02152.x. [verified; abstract]

  Of four algorithms, the MCMC on the full joint likelihood "performed
  best in small data sets comprising several medium-sized families but
  did not work well under most other conditions. It appears that the
  likelihood surface may be rough". *For us.* An independent report that
  the full sibship likelihood is hard to search with single-item moves.
- **Almudevar & Anderson (2012).** A new version of PRT software for
  sibling groups reconstruction with comments regarding several issues in
  the sibling reconstruction problem. *Molecular Ecology Resources*
  12:164-178. doi:10.1111/j.1755-0998.2011.03061.x. [verified; abstract]

  Enumeration-based sibling reconstruction, with a discussion of open
  problems. Huisman (2017) cites Anderson & Ng (2016) for "the lack of
  concordance between a sibship's posterior probability and its
  correctness". *For us.* A sibship's posterior probability from these
  samplers has been found poorly calibrated, so the gate should score
  calibration of links and not only recovery.
- **Wang (2013)** (as above). Large sibships split. **Ko & Nielsen
  (2019)** (as above). Many pedigrees with similar likelihoods, a prior
  that dominates with few loci, and convergence judged only by
  log-likelihood traces of independent chains. **Gasbarra et al. (2007)**
  (as above). Cost and mixing worsen quickly with depth. **Sheehan et
  al. (2014)** (as above). The maximum is often not unique. **sequoia**
  (as above). Flipped parent-offspring links, and "the 'secondary' errors
  derived from these cases": a wrong direction propagates.
- **Riester et al. (2009)** (as above). FRANz "automatically uses
  parallel Metropolis coupled Markov chain Monte Carlo", with swaps
  between heated chains.
- **Geyer & Thompson (1995).** Annealing Markov chain Monte Carlo with
  applications to ancestral inference. *Journal of the American
  Statistical Association* 90:909-920.
  doi:10.1080/01621459.1995.10476590. [verified; abstract]

  Simulated tempering, introduced for inference on pedigrees. "Even when
  there is only one distribution of interest, these annealing-like
  samplers may be the only known way to get a rapidly mixing sampler."
  *For us.* Tempering has been the standard answer in this field since
  1995. MOIRE has it.
- **Sheehan (2000).** On the application of Markov chain Monte Carlo
  methods to genetic analyses on complex pedigrees. *International
  Statistical Review* 68:83-110. doi:10.1111/j.1751-5823.2000.tb00389.x.
  [verified; abstract]

  On a fixed pedigree, a single-site Gibbs sampler over latent genotypes
  "may be reducible". *For us.* An argument for keeping parents summed out.
  If a linked parent's alleles become explicit state, updating one locus
  of one parent at a time can fail to reach all states.

### Sampling directed acyclic graphs

- **Friedman & Koller (2003).** Being Bayesian about network structure. A
  Bayesian approach to structure discovery in Bayesian networks. *Machine
  Learning* 50:95-125. doi:10.1023/a:1020249912095. [verified; abstract]

  MCMC "over orders rather than over network structures. The space of
  orders is smaller and more regular than the space of structures, and
  has much a smoother posterior landscape". Given an order, the sum over
  all graphs consistent with it is closed form when parent sets are
  small. *For us.* With at most two parents a group, sampling an order of
  groups and summing over which earlier groups supply parents is feasible
  and never proposes a cycle.
- **Giudici & Castelo (2003).** Improving Markov chain Monte Carlo model
  search for data mining. *Machine Learning* 50:127-158.
  doi:10.1023/a:1020202028934. [verified; record]

  Structure MCMC with single-edge moves, and an ancestor matrix kept up
  to date so that a proposed edge is checked for a cycle in constant
  time. *For us.* The bookkeeping if links are proposed one at a time.
- **Grzegorczyk & Husmeier (2008).** Improving the structure MCMC sampler
  for Bayesian networks by introducing a new edge reversal move. *Machine
  Learning* 71:265-305. doi:10.1007/s10994-008-5057-7. [verified; record]

  Reversing one edge alone is almost always rejected, because both nodes'
  other parents were fitted to the old direction. Their move reverses the
  edge and redraws both nodes' parent sets from their conditionals in the
  same step. *For us.* If links stay directed, a flip must redraw the two
  groups' other parents with it. Given question 2, a flip with nothing
  else attached is a move between states of equal likelihood, and only
  the prior decides it.
- **Kuipers & Moffa (2017).** Partition MCMC for inference on acyclic
  digraphs. *Journal of the American Statistical Association*
  112:282-299. doi:10.1080/01621459.2015.1133426. [verified; abstract]

  Order MCMC is biased, because a graph consistent with many orders is
  counted many times. Sampling ordered partitions of the nodes into
  layers removes the bias and keeps most of the gain. *For us.* Layers are
  generations. A state made of groups assigned to generations, with
  parents only from earlier ones, is Gasbarra's and Ko & Nielsen's
  representation with the bias accounted for.
- **Andersson, Madigan & Perlman (1997).** A characterization of Markov
  equivalence classes for acyclic digraphs. *Annals of Statistics*
  25:505-541. doi:10.1214/aos/1031833662. [verified; record]

  Graphs with the same adjacencies and the same colliders encode the same
  independences, and the class is represented by a graph with some edges
  undirected. *For us.* An analogy and not a proof, since our equivalence
  comes from summing out founders under one specific copying law. The
  practical lesson carries over: sample the equivalence class, with
  undirected links where the data cannot orient them, and the direction
  symmetry stops costing mixing.

### Sampling networks with two-parent nodes

- **Wen et al. (2016)** and **Zhang et al. (2018)** (as above). Wen et
  al. use seven moves: change a branch length, change an inheritance
  probability, relocate a child of a tree node, relocate the head of a
  reticulation edge, reverse the direction of a reticulation edge, and add
  or delete a reticulation by reversible jump. Proposals that create a
  cycle are discarded. Zhang et al. truncated their spruce data "to
  achieve proper mixing and convergence in a reasonable time", and found
  with two loci that "the distribution of species network topologies is
  sensitive to the prior". On seven yeast species, "the complexity of
  hybridizations caused difficulty and poor mixing of MCMC ... The
  species network topology may stay unchanged for long durations of the
  MCMC chain and independent runs give different numbers and directions
  of hybridizations". With five species the runs agreed, on a network
  with the "opposite hybridization direction" to the one Wen and Nakhleh
  had reported. *For us.* The move set transfers nearly one for one, with
  add and delete of a link, moving a link's source, flipping it and
  updating the descent share. The count and the direction of two-parent
  nodes are what their chains disagreed on.
- **Pardi & Scornavacca (2015).** Reconstructible phylogenetic networks:
  do not distinguish the indistinguishable. *PLOS Computational Biology*
  11:e1004135. doi:10.1371/journal.pcbi.1004135. [verified; abstract]

  "Different networks may display exactly the same set of trees", so
  methods that score a network by its displayed trees cannot separate
  them. Branch lengths reduce the problem without removing it. They
  propose inferring only a canonical network that stands for each
  indistinguishable set. *For us.* The same advice as from the graphical
  models literature, from the field nearest ours. Define the canonical
  form of a linked set of groups and sample that.
- **Maier, Flegontov, Flegontova, Işıldak, Changmai & Reich (2023).** On
  the limits of fitting complex models of population history to
  f-statistics. *eLife* 12:e85492. doi:10.7554/elife.85492. [verified;
  abstract]

  A systematic search over admixture graphs. Published graphs had mostly
  been found by hand, "leaving the majority of alternative models
  unexplored". For the graphs behind eight publications, "in nearly all
  cases many alternative models fit nominally or significantly better
  than the published one", and the authors advise strong claims only
  "when all well-fitting and temporally plausible models share common
  topological features". *For us.* With latent nodes and two-parent
  nodes, many graphs fit equally, and the published answer has usually
  been the one somebody thought of. A posterior over pedigrees of groups
  should be reported as shared descent between samples, which is the
  same across the tied graphs.

## Where the literature is thin, and where I found nothing

- **Haploid pedigrees at unlinked loci.** I found no paper on which
  pedigrees of haploid recombinants can be told apart, for malaria,
  fungi, bryophytes or gametes. Searches on haploid kinship, parentage in
  fungi and identifiability returned diploid work. The nearest are Wang
  (2006), whose marker-information measures cover haploids for pairs,
  COLONY's haplodiploid likelihood, and MalKinID's remarks. The
  derivation in question 2 is therefore unreviewed. It is exact for the
  cases enumerated and I have not proved the general statement.
- **Direction without dates.** Every method that orients a link uses
  ages, sex, a sampled co-parent, linkage (Howard et al. 2022) or
  mutation (Redmond et al. 2018). I found none that claims to orient a
  link from unlinked genotypes alone.
- **Malaria.** No inferential model reconstructs a multi-generation
  pedigree from field samples. MalKinID does it for a laboratory cross
  with the pedigree given. Kwiatkowski (2024) and Camponovo et al. (2023)
  are a simulator and a position paper. Nothing treats meiotic siblings,
  full siblings and more distant kin jointly for amplicon panels, beyond
  Pv3Rs's enumeration within one person.
- **Nonparametric priors on pedigrees.** I found no sibship or pedigree
  method with a Chinese restaurant or other partition-process prior.
  Published priors are uniform over family sizes (Thomas & Hill 2002),
  population mating models (Gasbarra et al. 2005) or description-length
  priors (Almudevar & LaCombe 2012). I found no nested Chinese restaurant
  process used for kinship, and no partial membership in a pedigree model
  other than the admixture form.
- **Mixing.** Reports of mixing problems in pedigree samplers are short
  asides. I found no systematic study of convergence for MCMC over
  pedigrees with latent parents.

## Unverified

Sources I believe exist and could not verify through Crossref, with what
I tried.

- Adams, Ghahramani & Jordan (2010). Tree-structured stick breaking for
  hierarchical data. *Advances in Neural Information Processing Systems*
  23. The prior PhyloSub and PhyloWGS use: every node of an unbounded
  tree can hold data, so ancestors can be sampled or latent. No Crossref
  DOI: the bibliographic search returned only papers that cite it. The
  arXiv API returns arXiv:1006.1062, "Tree-Structured Stick Breaking
  Processes for Hierarchical Data", with these three authors.
- Teh, Daumé & Roy (2008). Bayesian agglomerative clustering with
  coalescents. *Advances in Neural Information Processing Systems* 20.
  Kingman's coalescent as a prior on a clustering tree. No Crossref DOI.
  My first guess at its arXiv number was a different paper. The arXiv
  title search returns arXiv:0907.0781 with this title and these authors.
- Airoldi, Blei, Fienberg & Xing (2008). Mixed membership stochastic
  blockmodels. *Journal of Machine Learning Research* 9:1981-2014.
  Crossref's bibliographic search returned only a 2005 workshop paper by
  the same authors under another title. Not used above.
- The COLONY user guide, for its sibship-size prior and its options for
  inbreeding and selfing. Not fetched. What I say about COLONY rests on
  the papers.
- The supplementary material of Pv3Rs, where the relationship-graph prior
  and the half-sibling cases are worked out. I read the main text only.
- Kwiatkowski (2024) beyond its first 100,000 characters, and the
  full texts of the entries tagged `abstract` or `record`.

## Appendix: the enumeration

Python, standard library only. `law()` returns the exact law of the
partition of the sampled genomes into classes carrying one founder's
allele, at one locus.

```python
from itertools import product, permutations
from fractions import Fraction
from collections import defaultdict

def law(ped, sampled):
    """ped maps child -> (parent, parent), parents listed before children.
    Any name that is not a key is an unrelated founder."""
    kids, out = list(ped), defaultdict(Fraction)
    for choice in product((0, 1), repeat=len(kids)):
        src = {}
        for k, c in zip(kids, choice):
            p = ped[k][c]
            src[k] = src.get(p, p)
        first = {}
        part = tuple(first.setdefault(src.get(s, s), len(first)) for s in sampled)
        out[part] += Fraction(1, 2 ** len(kids))
    return dict(out)

# a parent with three offspring, against four siblings
assert law({"c1": ("P", "Q"), "c2": ("P", "Q"), "c3": ("P", "Q")},
           ["P", "c1", "c2", "c3"]) == \
       law({s: ("A", "B") for s in ("s1", "s2", "s3", "s4")},
           ["s1", "s2", "s3", "s4"])

# a chain through a sampled member, three ways
S = ["S1", "S2", "S3", "T1", "T2"]
chain = law({"S1": ("A", "B"), "S2": ("A", "B"), "S3": ("A", "B"),
             "T1": ("S1", "U"), "T2": ("S1", "U")}, S)
assert chain == law({"S1": ("X", "Y"), "T1": ("X", "Y"), "T2": ("X", "Y"),
                     "S2": ("S1", "V"), "S3": ("S1", "V")}, S)
assert chain == law({"S2": ("S1", "B"), "S3": ("S1", "B"),
                     "T1": ("S1", "U"), "T2": ("S1", "U")}, S)

# a chain through an unsampled member, against two sibships sharing a parent
S = ["S2", "S3", "T1", "T2"]
assert law({"L": ("A", "B"), "S2": ("A", "B"), "S3": ("A", "B"),
            "T1": ("L", "U"), "T2": ("L", "U")}, S) == \
       law({"S2": ("A", "B"), "S3": ("A", "B"),
            "T1": ("A", "U"), "T2": ("A", "U")}, S)

# a trio, against the child as a parent of both: these differ
assert law({"c": ("p", "q")}, ["p", "q", "c"]) != \
       law({"p": ("c", "V"), "q": ("c", "W")}, ["p", "q", "c"])

# offspring of two siblings share at 3/4
inbred = law({"S1": ("A", "B"), "S2": ("A", "B"),
              "T1": ("S1", "S2"), "T2": ("S1", "S2")}, ["T1", "T2"])
assert inbred[(0, 0)] == Fraction(3, 4)

# two distinct products of one meiosis share at 1/3
tetrads = set(permutations("AABB"))
assert Fraction(sum(t[0] == t[1] for t in tetrads), len(tetrads)) == Fraction(1, 3)
```

The three-generation rows of the table use the same function with one
more level.
