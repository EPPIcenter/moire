
<!-- badges: start -->

[![R-CMD-check](https://github.com/EPPIcenter/moire/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/EPPIcenter/moire/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

# moire <img src="man/figures/logo.svg" align="right"/>

`moire` is a package implementing an MCMC based approach to estimating
complexity of infection (COI), within-host relatedness, effective COI,
and population allele frequencies from polyallelic genomics data.

The default model is described in `vignette("mcmc_demo")` and
`vignette("relatedness")`. Optional extensions:

- Population structure: `run_mcmc(num_populations = K)` fits latent
  populations with F-model allele frequencies. See
  `vignette("populations")`.
- Read counts: a `reads` column in long-form data turns on the
  read-count observation model. See `vignette("count_data")` and
  `vignette("count_observation")`.
- Co-transmission: `run_mcmc(co_transmission = TRUE)`. The
  co-transmission fraction is exploratory. See
  `vignette("co_transmission")`.
- Known sites and related groups: `run_mcmc(population_labels = sites, site_coordinates = coords, clone_families = TRUE)` fits per-site allele frequencies (with a spatial Gaussian-process site field) and two-parent related groups with shared clones. See "Known sites" and "Clone families" in `?run_mcmc`.

## Installation

`moire` can be installed either using our r-universe repository
(preferred)

``` r
# Install from r-universe
install.packages("moire", repos = c("https://eppicenter.r-universe.dev", "https://cloud.r-project.org"))
```

or from GitHub using `remotes`

``` r
# Install development version from Github
remotes::install_github("EPPIcenter/moire")
```

## Usage

moire supports loading data from either a long format `data.frame` using
`load_long_form_data()` or from a wide format `data.frame` using
`load_delimited_data()`.

``` r
df <- read.csv("your_data.csv")
data <- load_long_form_data(df)

# With data in appropriate format, run MCMC as follows
fit <- moire::run_mcmc(data, seed = 1)
fit                      # printing runs check_fit()
report <- summarize_fit(fit)
report$samples           # one row per sample
report$parameters        # one row per parameter and population
```

## Manuscript

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.10092403.svg)](https://doi.org/10.5281/zenodo.10092403)

The paper describing our method may be found
[here](https://doi.org/10.1093/bioinformatics/btae619)
