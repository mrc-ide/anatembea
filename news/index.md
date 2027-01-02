# Changelog

## anatembea (development version)

- Added
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md),
  which prepares the data, model, particle filter and parameters without
  running a pMCMC.
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  now uses it internally; its arguments and results are unchanged.
- Added tests for the likelihoods, equilibrium, particle filter and
  complete pMCMC runs.
- Added `ode_step_size_min` to
  [`run_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/run_pmcmc.md)
  and
  [`setup_pmcmc()`](https://mrc-ide.github.io/anatembea/reference/setup_pmcmc.md).
  Its default, 1e-15, replaces the `dust` default of 1e-8, which could
  stop a valid run with “step too small” when a solver step ended just
  before a scheduled update. Runs that never reached the old limit give
  the same results; runs that stopped with this error can now continue.
  The value used is returned in `ode_control$step_size_min`.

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
