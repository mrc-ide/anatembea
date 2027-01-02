# Run a pMCMC

This function sets up and runs a particle MCMC that uses Dust, Odin and
MCState. Use
[`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md)
to build and check the particle filter without running a pMCMC.

## Usage

``` r
run_pmcmc(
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
  n_steps = 500,
  n_threads = 4,
  n_chains = 1,
  n_workers = 1,
  state_check = 0,
  country = NULL,
  admin_unit = NULL,
  seasonality_on = TRUE,
  seasonality_check = FALSE,
  check_flexibility = FALSE,
  seed = 1L,
  start_pf_time = 30 * 12,
  particle_tune = FALSE,
  comparison = "u5",
  initial = "informed",
  save_state = TRUE,
  save_trajectories = TRUE,
  output_level = c("diagnostic", "standard", "minimal"),
  ode_atol = 1e-06,
  ode_rtol = 1e-06,
  ode_max_steps = 1e+07,
  ode_step_size_min = 1e-15,
  likelihood = c("binomial", "betabinomial"),
  overdispersion = NULL,
  mosquito_model = c("corrected", "original"),
  progress_dir = NULL,
  save_every = 100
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

- n_steps:

  Number of MCMC steps in a single chain (default = 500)

- n_threads:

  Number of processing threads (default = 4)

- n_chains:

  Number of chains (default = 1). Each chain starts from its own random
  draw from the priors.

- n_workers:

  Number of workers (default = 1)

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

- seasonality_check:

  Toggle saving values of seasonality equilibrium (default = FALSE)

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

- save_state:

  Control whether the underlying `mcstate` pMCMC run retains model state
  values during execution. The raw `mcstate` object is not returned by
  `run_pmcmc()`. Defaults to `TRUE` to preserve the pre-1.1 execution
  behaviour.

- save_trajectories:

  Save particle-filter trajectories. Set to `TRUE` when downstream
  summaries or plots need `history` and `times`. Defaults to `TRUE` to
  preserve the pre-1.1 output behaviour.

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

- progress_dir:

  Folder in which to save progress, so that an interrupted run can
  continue. The default, `NULL`, saves nothing. Use a new folder for
  each run. To continue a run, make the same call again: the result is
  identical to an uninterrupted run. With one chain, a larger `n_steps`
  continues a finished run for longer. The folder includes a copy of the
  data.

- save_every:

  Number of steps between saves when `progress_dir` is set (default =
  100).

## Value

A list with the samples (`pars`, `probs` and both together in `mcmc`),
the chain each sample came from (`chain`), fitted trajectories
(`history`, with dimensions value, sample and time, and `times`, in
days), the main settings, and `run_info`, which records how to repeat
the run:

- settings:

  Every argument except the data, `progress_dir` and `save_every`.

- data:

  A checksum and totals for each data set, not the data itself.

- start:

  Starting parameter values, with one column per chain.

- versions, platform, model_md5:

  Package versions, the operating system and a checksum of the model
  file.

- time_origin:

  The date of day 0 in `times`.

- months_tested:

  Months in which at least one person was tested.

- started, finished, sessions:

  When the run started and finished, and how many times it was started
  or continued.

Clinical incidence in `history` is a daily rate per person:
`clininc_all` for all ages, `clininc_under5` for under 5 years, and
`clininc_05`, which despite its name covers under 7.5 years. Use
[`annual_incidence()`](https://mrc-ide.github.io/anatembea/reference/annual_incidence.md)
for yearly totals.
