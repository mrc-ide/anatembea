pmcmc_trajectories <- function(pmcmc_run) {
  if (is.null(pmcmc_run$trajectories)) {
    return(list(times = NULL, history = NULL))
  }
  list(times = pmcmc_run$trajectories$time,
       history = pmcmc_run$trajectories$state)
}

#' Run a pMCMC
#'
#' This function sets up and runs a particle MCMC that uses Dust, Odin and MCState.
#' Use [setup_pmcmc()] to build and check the particle filter without running a pMCMC.
#'
#' @param data_raw Time series data to fit model
#' @param data_raw_pg Time series of primigravidae ANC data to fit model
#' @param data_raw_mg Time series of multigravidae ANC data to fit model
#' @param n_particles Number of particles to be used in pMCMC (default = 200)
#' @param init_EIR A single value or a dataframe with two columns (time and EIR)
#'                  to specify historical malaria transmission levels before
#'                  data collection began.
#' @param target_prev Return an initial EIR value (from the equilibrium solution),
#'                    given a target prevalence in under 5yos or 2 to 10 year olds
#' @param target_prev_group Age group used for target prevalence ('u5' or '2to10')
#' @param proposal_matrix Proposal matrix for MCMC parameters
#' @param max_param Ceiling for proposed stochastic parameter (either EIR or betaa) values (default = 125)
#' @param prop_treated Proportion of clinical cases that receive effective treatment (default = 40%)
#' @param n_steps Number of MCMC steps in a single chain (default = 500)
#' @param n_threads Number of processing threads (default = 4)
#' @param n_chains Number of chains (default = 1)
#' @param n_workers Number of workers (default = 1)
#' @param state_check If state_check = TRUE, returns expected deriv values which should equal 0 and sets stochastic model to have EIR constant at init_EIR
#'                    If state_check = TRUE and seasonality_on = 1, then the deterministic seasonal model is still run, but theta2 is forced to 1, forcing a constant seasonality profile
#'                    If state_check = FALSE, no values are printed
#' @param country Name of country (needed if using seasonality model)
#' @param admin_unit Name of administrative unit (needed if using seasonality model)
#' @param seasonality_on Toggle seasonality model run before observed time period (default = TRUE)
#' @param seasonality_check Toggle saving values of seasonality equilibrium (default = FALSE)
#' @param check_flexibility Toggle saving values of flexibility period
#' @param seed Allows user to specify a seed (default = 1L)
#' @param start_pf_time Number of days before first observation that particle filter will start (default = 30 * 12)
#' @param particle_tune Logical to determine if tuning the number of particles should be performed.
#' @param initial Is the initial equilibrium state informed by the user ('informed', the default) or by the observed data ('fitted')?
#' @param comparison The comparison function to be used. Either 'u5' which
#'          equates the observed prevalence to prevalence under 5 years old in
#'          the model or 'pgmg' which calculates prevalence in primigravid and
#'          multigravid pregnant women for comparison with observed ANC data. c('u5','pg','sg','mg','pgmg','pgsg','ancall')
#'          If in a format XtoY, where X and Y are two numbers, will compare to general population between those two ages.
#' @param save_state Control whether the underlying `mcstate` pMCMC run retains
#'          model state values during execution. The raw `mcstate` object is not
#'          returned by `run_pmcmc()`. Defaults to `TRUE` to preserve the pre-1.1
#'          execution behaviour.
#' @param save_trajectories Save particle-filter trajectories. Set to `TRUE`
#'          when downstream summaries or plots need `history` and `times`.
#'          Defaults to `TRUE` to preserve the pre-1.1 output behaviour.
#' @param output_level Amount of model output to retain in the particle-filter
#'          state index. `"minimal"` keeps only likelihood inputs, `"standard"`
#'          keeps key fitted prevalence, EIR, betaa, and under-5 incidence
#'          outputs, and `"diagnostic"` preserves the previous full state index
#'          and is the default for backward compatibility.
#'
#' @param ode_atol Absolute tolerance passed to `dust::dust_ode_control()`.
#' @param ode_rtol Relative tolerance passed to `dust::dust_ode_control()`.
#' @param ode_max_steps Maximum ODE steps passed to `dust::dust_ode_control()`.
#' @param ode_step_size_min Smallest step, in days, that the ODE solver may take
#'          before stopping with "step too small". The default, 1e-15, is lower
#'          than the `dust` default of 1e-8, which can stop a valid run when a
#'          step ends just before a scheduled update. Use 1e-8 to reproduce how
#'          version 1.1.0 handled these cases.
#' @param likelihood How observed positive tests are compared with the model.
#'          `"binomial"` (the default) assumes independent tests.
#'          `"betabinomial"` allows extra month-to-month variation and needs
#'          `overdispersion`.
#' @param overdispersion Correlation between test results in the same month and
#'          group, between 0 and 1. Required for, and only used with,
#'          `likelihood = "betabinomial"`. It multiplies the binomial variance by
#'          `1 + (tested - 1) * overdispersion`, and is fixed, not estimated.
#' @param mosquito_model How mosquitoes die during incubation. `"corrected"`, the
#'          default, lets them die throughout it. `"original"` removes a fixed
#'          proportion at the end, which gives lower survival and can make the
#'          number of incubating mosquitoes slightly negative if emergence almost
#'          stops. Use `"original"` to reproduce results from version 1.1.0 and
#'          earlier.
#' @export
run_pmcmc <- function(data_raw=NULL,
                      data_raw_pg=NULL,
                      data_raw_mg=NULL,
                      init_EIR = NULL,
                      target_prev=NULL,
                      target_prev_group='u5',
                      n_particles=200,
                      proposal_matrix=matrix(1),
                      max_param=125,
                      prop_treated = 0.4,
                      n_steps = 500,
                      n_threads = 4,
                      n_chains = 1,
                      n_workers = 1,
                      state_check = 0,## Run equilibrium checks
                      # If state_check = TRUE, returns expected deriv values which should equal 0 and sets stochastic model to have EIR constant at init_EIR
                      # If state_check = TRUE and seasonality_on = 1, then the deterministic seasonal model is still run, but theta2 is forced to 1, forcing a constant seasonality profile
                      # If state_check = FALSE, no values are printed
                      country = NULL,
                      admin_unit = NULL,
                      seasonality_on = TRUE,  ## state_check = TRUE runs a deterministic seasonal model before running the stochastic model to get more realistic immunity levels
                      ## If seasonality_on = FALSE, runs the stochastic model based on the standard equilibrium solution
                      seasonality_check = FALSE,##If TRUE, saves values of seasonality equilibrium
                      check_flexibility = FALSE,
                      seed = 1L,
                      start_pf_time = 30*12,
                      particle_tune = FALSE,
                      comparison = 'u5',
                      initial = 'informed',
                      save_state = TRUE,
                      save_trajectories = TRUE,
                      output_level = c("diagnostic", "standard", "minimal"),
                      ode_atol = 1e-6,
                      ode_rtol = 1e-6,
                      ode_max_steps = 1e7,
                      ode_step_size_min = 1e-15,
                      likelihood = c("binomial", "betabinomial"),
                      overdispersion = NULL,
                      mosquito_model = c("corrected", "original")){
  output_level <- match.arg(output_level)
  likelihood <- match.arg(likelihood)
  mosquito_model <- match.arg(mosquito_model)
  setup <- setup_pmcmc(data_raw = data_raw,
                       data_raw_pg = data_raw_pg,
                       data_raw_mg = data_raw_mg,
                       init_EIR = init_EIR,
                       target_prev = target_prev,
                       target_prev_group = target_prev_group,
                       n_particles = n_particles,
                       proposal_matrix = proposal_matrix,
                       max_param = max_param,
                       prop_treated = prop_treated,
                       n_threads = n_threads,
                       state_check = state_check,
                       country = country,
                       admin_unit = admin_unit,
                       seasonality_on = seasonality_on,
                       check_flexibility = check_flexibility,
                       seed = seed,
                       start_pf_time = start_pf_time,
                       particle_tune = particle_tune,
                       comparison = comparison,
                       initial = initial,
                       output_level = output_level,
                       ode_atol = ode_atol,
                       ode_rtol = ode_rtol,
                       ode_max_steps = ode_max_steps,
                       ode_step_size_min = ode_step_size_min,
                       likelihood = likelihood,
                       overdispersion = overdispersion,
                       mosquito_model = mosquito_model)
  n_threads <- setup$n_threads

  set.seed(seed) #To reproduce pMCMC results

  ### Set pmcmc control
  control <- mcstate::pmcmc_control(
    n_steps,
    save_state = save_state,
    save_trajectories = save_trajectories,
    progress = TRUE,
    n_chains = n_chains,
    n_workers = n_workers,
    n_threads_total = n_threads,
    rerun_every = 50, #Re-runs particle filter about every 50 steps (random distribution, mean=50)
    rerun_random = TRUE)

  ### Run pMCMC
  start.time <- Sys.time()
  pmcmc_run <- mcstate::pmcmc(setup$parameters, setup$filter, control = control)
  run_time <- difftime(Sys.time(),start.time,units = 'secs')
  message(sprintf("pMCMC completed in %.1f seconds", as.numeric(run_time)))

  pars <- pmcmc_run$pars
  probs <- pmcmc_run$probabilities
  mcmc <- coda::as.mcmc(cbind(probs, pars))
  trajectories <- pmcmc_trajectories(pmcmc_run)

  ##Save seasonality equilibrium trajectories if checking equilibrium
  seas_pretime <- NULL
  if(seasonality_on & seasonality_check){
    message('Saving seasonality equilibrium trajectories')
    # Create list of seasonality trajectories for each set of sampled parameters in the posterior
    seas_pretime <- parallel::mclapply(1:nrow(pars), function(x) check_seasonality(theta=pars[x,],mpl_pf=setup$model_parameters,season_model=setup$deterministic_model))
  }
  to_return <- list(threads = n_threads,
                    particles = n_particles,
                    run_time = run_time,
                    mcmc = as.data.frame(mcmc),
                    pars = as.data.frame(pars),
                    probs = as.data.frame(probs),
                    times = trajectories$times,
                    history = trajectories$history,
                    seas_history = seas_pretime,
                    output_level = output_level,
                    save_state = save_state,
                    save_trajectories = save_trajectories,
                    ode_control = list(atol = ode_atol,
                                       rtol = ode_rtol,
                                       max_steps = ode_max_steps,
                                       step_size_min = ode_step_size_min),
                    likelihood = likelihood,
                    overdispersion = overdispersion,
                    mosquito_model = mosquito_model)

  return(to_return)
}
