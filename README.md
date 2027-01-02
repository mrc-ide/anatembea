# anatembea

<!-- badges: start -->

[![R-CMD-check](https://github.com/mrc-ide/anatembea/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mrc-ide/anatembea/actions/workflows/R-CMD-check.yaml)

<!-- badges: end -->

*anatembea* is a tool for AnteNatal Assessment of Temporal malaria Epidemiology using Mechanistic models, Bayesian Estimation, and Analysis, an open-source R package, which translates monthly malaria prevalence collected at first antenatal clinic visit (ANC1) into seasonal patterns in malaria transmission and clinical cases. Our framework is underpinned by an established mechanistic model of malaria dynamics, providing the basis for simulating data-informed hypothetical scenarios to evaluate the likely impact of alternative intervention approaches.

For more information, see the published article in *The Lancet Microbe*: <https://www.sciencedirect.com/science/article/pii/S2666524726000704>

## Installation

The package compiles its models when you run them, so you need a C++ compiler. On
Windows, install the version of [Rtools](https://cran.r-project.org/bin/windows/Rtools/)
that matches your version of R.

Install the latest release, version 2.0.0, with:

``` r
# install.packages("remotes")
remotes::install_github("mrc-ide/anatembea@v2.0.0")
library(anatembea)
```

Naming the version means that everyone working on an analysis uses the same code.
To try changes that haven't been released yet, leave out `@v2.0.0`.

### Moving from version 1.1.0

Version 2.0.0 uses a corrected mosquito model by default, so the same call gives
different results from version 1.1.0. The [changelog](https://mrc-ide.github.io/anatembea/news/)
lists every change. To repeat an analysis made with version 1.1.0, install that version:

``` r
remotes::install_github("mrc-ide/anatembea@v1.1.0")
```

## Reproducibility for accepted ANC pMCMC manuscript

The current package continues to develop beyond the published analysis. The exact package state used for that work remains preserved at the `v1.0-paper` tag.

The analyses were run with R 4.4 using this frozen package state. To install the paper version, use:

``` r
remotes::install_github("mrc-ide/anatembea@v1.0-paper")
```

Key package versions used in the manuscript workflow included:

- `odin` 1.5.11
- `dust` 0.15.3
- `mcstate` 0.9.22

Analysis scripts and workflow are available at:
<https://github.com/jt-hicks/anc_pmcmc_pub>



## Usage

For an example implementation, check out the vignette at <https://mrc-ide.github.io/anatembea/articles/anatembea_intro.html>

For your own data, follow these guides in order:

1. [Preparing an analysis](https://mrc-ide.github.io/anatembea/articles/preparing-an-analysis.html)
2. [Tuning](https://mrc-ide.github.io/anatembea/articles/tuning-pmcmc.html)
3. [Confirmation and production runs](https://mrc-ide.github.io/anatembea/articles/production-pmcmc.html)
