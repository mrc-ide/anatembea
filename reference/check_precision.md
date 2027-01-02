# Check how precisely the particle filter estimates the log likelihood

Runs the particle filter repeatedly at the same parameter values. The
more the estimates vary, the more likely a pMCMC is to get stuck. Use it
to choose `n_particles` before a long run.

## Usage

``` r
check_precision(setup, pars, n_reps = 30, max_variance = 2, seed = 1L)
```

## Arguments

- setup:

  The result of
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md).

- pars:

  Parameter values to check: a named vector, or a data frame or matrix
  with one row for each set of values.

- n_reps:

  Number of times to run the filter for each set of values. Estimates of
  variance from fewer than 30 are unreliable.

- max_variance:

  Largest acceptable variance of the log likelihood.

- seed:

  Seed for the random numbers R uses to resample particles.

## Value

A data frame with one row for each set of parameter values, giving the
mean and variance of the log likelihood, an approximate 95% interval for
the variance, the average time for one run of the filter, and `passed`,
which is `TRUE` if the variance is no more than `max_variance`.

## Details

Precision depends on the parameter values, so check low, middle and high
values from a pilot run, as in the example.

## See also

[`check_convergence()`](https://mrc-ide.github.io/anatembea/reference/check_convergence.md)

## Examples

``` r
if (FALSE) { # \dontrun{
setup <- setup_pmcmc(data_raw = my_data, n_particles = 400)
pilot_values <- quantile(pilot$pars$volatility, c(0.05, 0.5, 0.95))
check_precision(setup, data.frame(volatility = pilot_values))
} # }
```
