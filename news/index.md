# Changelog

## anatembea 2.0.0

### Changes that affect results

The same call can give different results from version 1.1.0. The README
explains how to repeat an analysis made with version 1.1.0.

- [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  and
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md)
  now use a corrected mosquito model by default. Mosquitoes can die
  throughout incubation, instead of a fixed proportion being removed at
  the end. With default parameters, survival through incubation rises
  from 26.7% to 28.9%, and starting mosquito density falls so that the
  starting EIR is unchanged. This also applies to seasonal starts and to
  starts with a changing EIR. Use `mosquito_model = "original"` to
  reproduce earlier results.
- `seed` now also sets the starting parameter values, so the same seed,
  settings and package versions give the same result. Version 1.1.0 drew
  the starting values before using `seed`, so they depended on the state
  of R’s random numbers when
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  was called. An earlier run can only be repeated exactly if that state
  is known, for example because
  [`set.seed()`](https://rdrr.io/r/base/Random.html) was called just
  before it.
- With `n_chains` above 1, each chain now starts from its own random
  draw. Before, all chains started from the same point, which can hide
  poor convergence.

### New features and fixes

- Added
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md),
  which prepares the data, model, particle filter and parameters without
  running a pMCMC.
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  now uses it internally, which did not change its results.
- Added tests for the likelihoods, equilibrium, particle filter and
  complete pMCMC runs.
- Fixed `comparison = "pgmg"` and `"pgsg"`, which failed with “invalid
  function value in ‘optimize’” unless `target_prev` was supplied. The
  starting level now comes from first-year prevalence in primigravidae,
  converted to prevalence in children under 5. Other comparisons are
  unchanged.
- Added `ode_step_size_min` to
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  and
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md).
  Its default, 1e-15, replaces the `dust` default of 1e-8, which could
  stop a valid run with “step too small” when a solver step ended just
  before a scheduled update. Runs that never reached the old limit give
  the same results; runs that stopped with this error can now continue.
  The value used is returned in `ode_control$step_size_min`.
- Added a beta-binomial likelihood to
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  and
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md),
  for data that vary more between months than a binomial allows. Use
  `likelihood = "betabinomial"` and set `overdispersion`, which has no
  default. The binomial likelihood remains the default and gives the
  same results.
- Added `progress_dir` and `save_every` to
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md).
  They save progress so that an interrupted run can continue by making
  the same call again. The result is identical to an uninterrupted run.
  A finished chain can also be made longer.
- Results from
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  now include `chain`, the chain each sample came from, and `run_info`,
  which records every setting, the seed, starting values, package
  versions, and checksums of the data and model file.
- Added
  [`check_precision()`](https://mrc-ide.github.io/anatembea/reference/check_precision.md),
  which measures how much the log likelihood varies between particle
  filter runs, to help choose the number of particles.
- Added
  [`check_convergence()`](https://mrc-ide.github.io/anatembea/reference/check_convergence.md),
  which compares chains using R-hat and effective sample size for every
  parameter and for annual incidence.
- Added
  [`annual_incidence()`](https://mrc-ide.github.io/anatembea/reference/annual_incidence.md),
  which gives clinical incidence per 1,000 person-years in each calendar
  year, for all ages or children under five.
- `history` now includes all-age incidence (`clininc_all`) at the
  `"standard"` output level, and incidence under 5 years
  (`clininc_under5`) at the `"standard"` and `"diagnostic"` levels. The
  existing `clininc_05` covers under 7.5 years.
- The `posterior` package is now required.

## anatembea 1.1.0

- Added opt-in pMCMC output modes that reduce runtime and memory use
  when full state trajectories are not required. Existing calls retain
  the previous full-output behaviour by default; use
  `output_level = "minimal"`, `save_state = FALSE`, and
  `save_trajectories = FALSE` for the smallest output.
- Bounded fitted `log_init_EIR` proposals and corrected their prior
  specification, improving the reliability of `initial = "fitted"` runs.
- Added staged articles for preparing data and configuration, tuning
  pMCMC, and assessing confirmation and production chains.
- Added user controls for ODE absolute tolerance, relative tolerance,
  and the maximum number of ODE steps.

## anatembea 1.0 (accepted manuscript freeze)

- Frozen reproducibility point for the accepted ANC pMCMC manuscript,
  published in **The Lancet Microbe**.
- Published article:
  <https://www.sciencedirect.com/science/article/pii/S2666524726000704>.
- Associated preservation tag: `v1.0-paper`.
- Intended manuscript runtime context: R 4.4 with `odin` 1.5.11, `dust`
  0.15.3, and `mcstate` 0.9.22.
- Analysis repository: <https://github.com/jt-hicks/anc_pmcmc_pub>.
