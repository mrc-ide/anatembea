# Set up the particle filter and parameters for a pMCMC

Prepares the data, initial state, compiled model, particle filter and
pMCMC parameters used by
[`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md),
without running a pMCMC. Use it to check a configuration, or to evaluate
the likelihood at chosen parameter values, before committing to a long
run.

## Usage

``` r
setup_pmcmc(
  data_raw = NULL,
  data_raw_pg = NULL,
  data_raw_mg = NULL,
  init_EIR = NULL,
  target_prev = NULL,
  target_prev_group = "u5",
  n_particles = 200,
  proposal_matrix = matrix(1),
  max_param = 125,
  prop_treated = 0.4,
  n_threads = 4,
  state_check = 0,
  country = NULL,
  admin_unit = NULL,
  seasonality_on = TRUE,
  check_flexibility = FALSE,
  seed = 1L,
  start_pf_time = 30 * 12,
  particle_tune = FALSE,
  comparison = "u5",
  initial = "informed",
  output_level = c("diagnostic", "standard", "minimal"),
  ode_atol = 1e-06,
  ode_rtol = 1e-06,
  ode_max_steps = 1e+07,
  ode_step_size_min = 1e-15,
  likelihood = c("binomial", "betabinomial"),
  overdispersion = NULL,
  mosquito_model = c("corrected", "original")
)
```

## Arguments

- data_raw:

  Time series data to fit model

- data_raw_pg:

  Time series of primigravidae ANC data to fit model

- data_raw_mg:

  Time series of multigravidae ANC data to fit model

- init_EIR:

  A single value or a dataframe with two columns (time and EIR) to
  specify historical malaria transmission levels before data collection
  began.

- target_prev:

  Return an initial EIR value (from the equilibrium solution), given a
  target prevalence in under 5yos or 2 to 10 year olds If `NULL`,
  first-year prevalence in the data is used. For 'pgmg' and 'pgsg',
  first-year prevalence in primigravidae is converted to prevalence in
  under 5yos.

- target_prev_group:

  Age group used for target prevalence ('u5' or '2to10')

- n_particles:

  Number of particles to be used in pMCMC (default = 200)

- proposal_matrix:

  Proposal matrix for MCMC parameters

- max_param:

  Ceiling for proposed stochastic parameter (either EIR or betaa) values
  (default = 125)

- prop_treated:

  Proportion of clinical cases that receive effective treatment (default
  = 40%)

- n_threads:

  Number of processing threads (default = 4)

- state_check:

  If state_check = TRUE, returns expected deriv values which should
  equal 0 and sets stochastic model to have EIR constant at init_EIR If
  state_check = TRUE and seasonality_on = 1, then the deterministic
  seasonal model is still run, but theta2 is forced to 1, forcing a
  constant seasonality profile If state_check = FALSE, no values are
  printed

- country:

  Name of country (needed if using seasonality model)

- admin_unit:

  Name of administrative unit (needed if using seasonality model)

- seasonality_on:

  Toggle seasonality model run before observed time period (default =
  TRUE)

- check_flexibility:

  Toggle saving values of flexibility period

- seed:

  Seed for all random numbers, including the starting parameter values
  (default = 1L). The same seed and settings give the same result. Give
  each separate run of the same data a different seed.

- start_pf_time:

  Number of days before first observation that particle filter will
  start (default = 30 \* 12)

- particle_tune:

  Logical to determine if tuning the number of particles should be
  performed.

- comparison:

  The comparison function to be used. Either 'u5' which equates the
  observed prevalence to prevalence under 5 years old in the model or
  'pgmg' which calculates prevalence in primigravid and multigravid
  pregnant women for comparison with observed ANC data.
  c('u5','pg','sg','mg','pgmg','pgsg','ancall') If in a format XtoY,
  where X and Y are two numbers, will compare to general population
  between those two ages.

- initial:

  Is the initial equilibrium state informed by the user ('informed', the
  default) or by the observed data ('fitted')?

- output_level:

  Amount of model output to retain in the particle-filter state index.
  `"minimal"` keeps only likelihood inputs, `"standard"` keeps key
  fitted prevalence, EIR, betaa, and clinical incidence outputs, and
  `"diagnostic"` preserves the previous full state index and is the
  default for backward compatibility.

- ode_atol:

  Absolute tolerance passed to
  [`dust::dust_ode_control()`](https://rdrr.io/pkg/dust/man/dust_ode_control.html).

- ode_rtol:

  Relative tolerance passed to
  [`dust::dust_ode_control()`](https://rdrr.io/pkg/dust/man/dust_ode_control.html).

- ode_max_steps:

  Maximum ODE steps passed to
  [`dust::dust_ode_control()`](https://rdrr.io/pkg/dust/man/dust_ode_control.html).

- ode_step_size_min:

  Smallest step, in days, that the ODE solver may take before stopping
  with "step too small". The default, 1e-15, is lower than the `dust`
  default of 1e-8, which can stop a valid run when a step ends just
  before a scheduled update. Use 1e-8 to reproduce how version 1.1.0
  handled these cases.

- likelihood:

  How observed positive tests are compared with the model. `"binomial"`
  (the default) assumes independent tests. `"betabinomial"` allows extra
  month-to-month variation and needs `overdispersion`.

- overdispersion:

  Correlation between test results in the same month and group, between
  0 and 1. Required for, and only used with,
  `likelihood = "betabinomial"`. It multiplies the binomial variance by
  `1 + (tested - 1) * overdispersion`, and is fixed, not estimated.

- mosquito_model:

  How mosquitoes die during incubation. `"corrected"`, the default, lets
  them die throughout it. `"original"` removes a fixed proportion at the
  end, which gives lower survival and can make the number of incubating
  mosquitoes slightly negative if emergence almost stops. Use
  `"original"` to reproduce results from version 1.1.0 and earlier.

## Value

A list of class `anatembea_setup` with elements:

- filter:

  The
  [`mcstate::particle_filter`](https://rdrr.io/pkg/mcstate/man/particle_filter.html)
  object.

- parameters:

  The
  [`mcstate::pmcmc_parameters`](https://rdrr.io/pkg/mcstate/man/pmcmc_parameters.html)
  object. Its `model()` method converts fitted parameters into model
  inputs.

- data:

  The processed data given to the filter.

- stochastic_schedule:

  Times, in days, at which mosquito emergence is updated.

- model_parameters:

  The fixed model parameter list.

- deterministic_model:

  The model run before the observed period, or `NULL` if none is used.

- n_threads:

  The number of threads available to the filter.

- time_origin:

  The date of day 0 in the model's times.

- months_tested:

  Months in which at least one person was tested.

## Details

`seed` sets the filter's random numbers and the starting parameter
values, and leaves R's own random numbers as they were. `mcstate` also
uses R's random numbers when it resamples particles, so call
[`set.seed()`](https://rdrr.io/r/base/Random.html) immediately before
running the filter if you need to repeat a result exactly.

## See also

[`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)

## Examples

``` r
if (FALSE) { # \dontrun{
example_data <- as.data.frame(sim_data_tanzania)[1:24, ]
setup <- setup_pmcmc(data_raw = example_data, target_prev = 0.4,
                     n_particles = 100)

# Estimate the log likelihood at one value of volatility
set.seed(1)
setup$filter$run(setup$parameters$model(c(volatility = 0.5)))
} # }
```
