# Estimate clinical incidence in each year

Summarises fitted clinical incidence by calendar year, after removing
burn-in from each chain.

## Usage

``` r
annual_incidence(
  runs,
  age_group = c("all", "under5"),
  burnin = 0.5,
  level = 0.95,
  draws = FALSE
)
```

## Arguments

- runs:

  A result from
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md),
  or a list of results from separate runs of the same data and settings
  with different seeds. They must have been run with
  `save_trajectories = TRUE` and an `output_level` of `"standard"` or
  `"diagnostic"`.

- age_group:

  `"all"` for all ages, or `"under5"` for children under five.

- burnin:

  Proportion of each chain to remove from its start.

- level:

  Width of the credible interval.

- draws:

  If `TRUE`, return every sample instead of a summary.

## Value

A data frame with one row per year: `year`, `months`, `months_tested`,
`complete`, and the `median`, `lower` and `upper` incidence. With
`draws = TRUE`, one row per sample and year, with `sample` and
`incidence` in place of the summary.

## Details

Incidence is the number of new clinical malaria episodes, treated or
not, per 1,000 person-years. The model's daily rate in the middle of
each month is used for the whole month, and months are weighted by their
number of days.

A year is `complete` when the model was fitted over all 12 of its
months. Otherwise the estimate covers only part of the year and, because
malaria is seasonal, shouldn't be compared with complete years.
`months_tested` shows how many months had any tests: the rest rely on
the model alone.

The intervals describe uncertainty in the fitted model only. Check
[`check_convergence()`](https://mrc-ide.github.io/anatembea/reference/check_convergence.md)
before using the estimates.

## Examples

``` r
if (FALSE) { # \dontrun{
annual_incidence(runs)
annual_incidence(runs, age_group = "under5")
} # }
```
