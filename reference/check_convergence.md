# Check whether pMCMC chains have converged

Compares independent chains after removing burn-in from each one. It
checks every fitted parameter and, where the runs saved them, all-age
clinical incidence in each complete year.

## Usage

``` r
check_convergence(runs, burnin = 0.5, max_rhat = 1.01, min_ess = 400)
```

## Arguments

- runs:

  A result from
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  with several chains, or a list of results from separate runs of the
  same data and settings with different seeds.

- burnin:

  Proportion of each chain to remove from its start.

- max_rhat:

  Largest acceptable R-hat.

- min_ess:

  Smallest acceptable bulk and tail effective sample size.

## Value

A list with elements:

- passed:

  `TRUE` if there are at least two chains and every quantity passed.

- quantities:

  R-hat and bulk and tail effective sample size for each quantity,
  calculated by the `posterior` package, and whether it passed.

- chains:

  For each chain, which of `runs` it came from, its number in that run,
  the number of samples kept and the proportion of proposals accepted.

## Details

Passing is necessary but not sufficient: also look at the traces and the
fitted trajectories.

## See also

[`check_precision()`](https://mrc-ide.github.io/anatembea/reference/check_precision.md),
[`annual_incidence()`](https://mrc-ide.github.io/anatembea/reference/annual_incidence.md)

## Examples

``` r
if (FALSE) { # \dontrun{
runs <- lapply(1:4, function(seed) {
  run_pmcmc(data_raw = my_data, n_steps = 5000, seed = seed)
})
check_convergence(runs)
} # }
```
