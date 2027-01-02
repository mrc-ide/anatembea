pmcmc_run_index <- function(info, comparison) {
  if (comparison == "u5") {
    c(prev = info$index$prev)
  } else if (comparison == "pg") {
    c(prev_pg = info$index$prev_preg_pg)
  } else if (comparison == "pgmg") {
    c(prev_pg = info$index$prev_preg_pg,
      prev_mg = info$index$prev_preg_mg)
  } else if (comparison == "pgsg") {
    c(prev_pg = info$index$prev_preg_pg,
      prev_mg = info$index$prev_preg_sg)
  } else if (comparison == "sg") {
    c(prev_mg = info$index$prev_preg_sg)
  } else if (comparison == "mg") {
    c(prev_mg = info$index$prev_preg_mg)
  } else if (comparison == "ancall") {
    c(prev_anc_all = info$index$prev_preg_all)
  } else if (grepl("\\d+to\\d+", comparison)) {
    c(prev_flex = info$index$prev_flex)
  } else {
    stop("Unknown comparison: ", comparison)
  }
}

pmcmc_prevalence_state_index <- function(info, comparison) {
  if (comparison == "u5") {
    c(prev_05 = info$index$prev,
      prev_flex = info$index$prev_flex)
  } else if (comparison == "pg") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_sg = info$index$prev_preg_sg,
      prev_mg = info$index$prev_preg_mg)
  } else if (comparison == "pgmg") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_sg = info$index$prev_preg_sg,
      prev_mg = info$index$prev_preg_mg)
  } else if (comparison == "pgsg") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_mg = info$index$prev_preg_sg,
      prev_mg_mg = info$index$prev_preg_mg)
  } else if (comparison == "sg") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_mg = info$index$prev_preg_sg,
      prev_mg_mg = info$index$prev_preg_mg)
  } else if (comparison == "mg") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_sg = info$index$prev_preg_sg,
      prev_mg = info$index$prev_preg_mg)
  } else if (comparison == "ancall") {
    c(prev_05 = info$index$prev,
      prev_pg = info$index$prev_preg_pg,
      prev_sg = info$index$prev_preg_sg,
      prev_mg = info$index$prev_preg_mg,
      prev_anc_all = info$index$prev_preg_all)
  } else if (grepl("\\d+to\\d+", comparison)) {
    c(prev_05 = info$index$prev,
      prev_flex = info$index$prev_flex,
      prev_pg = info$index$prev_preg_pg,
      prev_sg = info$index$prev_preg_sg,
      prev_mg = info$index$prev_preg_mg,
      prev_anc_all = info$index$prev_preg_all)
  } else {
    stop("Unknown comparison: ", comparison)
  }
}

pmcmc_state_index <- function(info, comparison, output_level) {
  if (output_level == "minimal") {
    return(pmcmc_run_index(info, comparison))
  }

  standard <- c(pmcmc_prevalence_state_index(info, comparison),
                EIR = info$index$EIR_out,
                betaa = info$index$betaa_out,
                clininc_05 = info$index$inc05,
                clininc_all = info$index$inc,
                clininc_under5 = info$index$incunder5)

  if (output_level == "standard") {
    return(standard)
  }

  c(pmcmc_prevalence_state_index(info, comparison),
    EIR = info$index$EIR_out,
    betaa = info$index$betaa_out,
    clininc_all = info$index$inc,
    prev_all = info$index$prevall,
    clininc_05 = info$index$inc05,
    Dout = info$index$Dout,
    Aout = info$index$Aout,
    Uout = info$index$Uout,
    p_det_out = info$index$p_det_out,
    phi_out = info$index$phi_out,
    b_out = info$index$b_out,
    IC_out = info$index$IC_out,
    IB_out = info$index$IB_out,
    ID_out = info$index$ID_out,
    spz_rate = info$index$spz_rate,
    eff_moz_pop = info$index$eff_moz_pop,
    moz2human_ratio = info$index$moz2human_ratio,
    clininc_under5 = info$index$incunder5)
}

make_pmcmc_index <- function(comparison, output_level) {
  force(comparison)
  force(output_level)
  function(info) {
    list(run = pmcmc_run_index(info, comparison),
         state = pmcmc_state_index(info, comparison, output_level))
  }
}

check_overdispersion <- function(likelihood, overdispersion) {
  if (likelihood == "binomial") {
    if (!is.null(overdispersion)) {
      stop("`overdispersion` is only used with `likelihood = \"betabinomial\"`")
    }
    return(invisible(NULL))
  }
  if (is.null(overdispersion)) {
    stop("Set `overdispersion` when using `likelihood = \"betabinomial\"`. ",
         "There is no default, because a suitable value depends on the data")
  }
  check_overdispersion_value(overdispersion)
}

check_overdispersion_value <- function(overdispersion) {
  if (!is.numeric(overdispersion) || length(overdispersion) != 1 ||
      !is.finite(overdispersion) || overdispersion <= 0 || overdispersion >= 1) {
    stop("`overdispersion` must be a single number between 0 and 1")
  }
  invisible(NULL)
}

pmcmc_compare_function <- function(comparison, overdispersion = NULL) {
  compare <- if (comparison == "u5") {
    compare_u5
  } else if (comparison == "pg") {
    compare_pg
  } else if (comparison == "pgmg" || comparison == "pgsg") {
    compare_pgmg
  } else if (comparison == "sg" || comparison == "mg") {
    compare_mg
  } else if (comparison == "ancall") {
    compare_ancall
  } else if (grepl("\\d+to\\d+", comparison)) {
    compare_flex
  } else {
    stop("Unknown comparison: ", comparison)
  }
  if (is.null(overdispersion)) {
    return(compare)
  }
  function(state, observed, pars = NULL) {
    compare(state, observed, pars, overdispersion = overdispersion)
  }
}

# Prevalence in children under 5 implied by prevalence in primigravidae, using
# the same relationship as the observation model.
child_prev_from_pg <- function(prev_pg) {
  if (!is.finite(prev_pg) || prev_pg <= 0 || prev_pg >= 1) {
    stop("The first 12 months of primigravidae data must include at least one ",
         "positive and one negative test")
  }
  log_OR <- model_param_list_create(comparison = "pg",
                                    avg_prev = prev_pg)$log_OR_pg_v_c
  get_prev_from_log_odds(log(get_odds_from_prev(prev_pg)) - log_OR)
}

#' Set up the particle filter and parameters for a pMCMC
#'
#' Prepares the data, initial state, compiled model, particle filter and pMCMC
#' parameters used by [run_pmcmc()], without running a pMCMC. Use it to check a
#' configuration, or to evaluate the likelihood at chosen parameter values,
#' before committing to a long run.
#'
#' `seed` sets the filter's random numbers and the starting parameter values, and
#' leaves R's own random numbers as they were. `mcstate` also uses R's random
#' numbers when it resamples particles, so call [set.seed()] immediately before
#' running the filter if you need to repeat a result exactly.
#'
#' @inheritParams run_pmcmc
#'
#' @return A list of class `anatembea_setup` with elements:
#' \describe{
#'   \item{filter}{The `mcstate::particle_filter` object.}
#'   \item{parameters}{The `mcstate::pmcmc_parameters` object. Its `model()`
#'     method converts fitted parameters into model inputs.}
#'   \item{data}{The processed data given to the filter.}
#'   \item{stochastic_schedule}{Times, in days, at which mosquito emergence is
#'     updated.}
#'   \item{model_parameters}{The fixed model parameter list.}
#'   \item{deterministic_model}{The model run before the observed period, or
#'     `NULL` if none is used.}
#'   \item{n_threads}{The number of threads available to the filter.}
#'   \item{time_origin}{The date of day 0 in the model's times.}
#'   \item{months_tested}{Months in which at least one person was tested.}
#' }
#' @seealso [run_pmcmc()]
#' @examples
#' \dontrun{
#' example_data <- as.data.frame(sim_data_tanzania)[1:24, ]
#' setup <- setup_pmcmc(data_raw = example_data, target_prev = 0.4,
#'                      n_particles = 100)
#'
#' # Estimate the log likelihood at one value of volatility
#' set.seed(1)
#' setup$filter$run(setup$parameters$model(c(volatility = 0.5)))
#' }
#' @importFrom stats dgamma dnorm rgamma rnorm
#' @export
setup_pmcmc <- function(data_raw = NULL,
                        data_raw_pg = NULL,
                        data_raw_mg = NULL,
                        init_EIR = NULL,
                        target_prev = NULL,
                        target_prev_group = 'u5',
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
                        start_pf_time = 30*12,
                        particle_tune = FALSE,
                        comparison = 'u5',
                        initial = 'informed',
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
  model_suffix <- if (mosquito_model == "corrected") "_corrected.R" else ".R"
  check_overdispersion(likelihood, overdispersion)

  # Everything random in the setup depends only on `seed`.
  old_seed <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old_seed)) {
    rm(".Random.seed", envir = globalenv())
  } else {
    assign(".Random.seed", old_seed, envir = globalenv())
  })
  set.seed(seed)
  start <- draw_starting_values(1, initial)

  if (!is.numeric(ode_step_size_min) || length(ode_step_size_min) != 1 ||
      !is.finite(ode_step_size_min) || ode_step_size_min <= 0) {
    stop("`ode_step_size_min` must be a single positive number")
  }
  ##Merge primigrav and multigrav datasets if necessary.
  if(comparison=='pgmg' | comparison=='pgsg'){
    data_raw_pg <- format_na(data_raw_pg)
    data_raw_mg <- format_na(data_raw_mg)

    data_raw <- dplyr::left_join(data_raw_pg,data_raw_mg,by=c('month'),suffix = c('.pg','.mg'))
    pg_avg_prev <- sum(data_raw[1:12,'positive.pg'],na.rm=TRUE)/sum(data_raw[1:12,'tested.pg'],na.rm=TRUE)
    mg_avg_prev <- sum(data_raw[1:12,'positive.mg'],na.rm=TRUE)/sum(data_raw[1:12,'tested.mg'],na.rm=TRUE)
    avg_prev <- c(pg_avg_prev,mg_avg_prev)
  } else if(grepl("\\d+to\\d+",comparison)){
    data_raw <- format_na(data_raw)
    avg_prev <- target_prev
  } else {
    data_raw <- format_na(data_raw)
    avg_prev <- sum(data_raw[1:12,'positive'],na.rm=TRUE)/sum(data_raw[1:12,'tested'],na.rm=TRUE)
  }
  if(initial=='informed'&is.null(target_prev)){
    if(comparison=='pgmg' | comparison=='pgsg'){
      ## The target is a single prevalence in children under 5, so convert it from
      ## primigravidae, the group model_param_list_create() also uses.
      target_prev <- child_prev_from_pg(avg_prev[1])
      target_prev_group <- 'u5'
    } else {
      target_prev <- avg_prev
    }
  }
  Sys.setenv("MC_CORES"=n_threads)
  data_proc <- data_process(data_raw=data_raw,start_pf_time=start_pf_time,check_flexibility = check_flexibility)
  data <- data_proc$data
  stochastic_schedule <- data_proc$stochastic_schedule

  #Provide age categories, and number of heterogeneity brackets
  init_age <- c(0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 3.5, 5, 7.5, 10, 15, 20, 30, 40, 50, 60, 70, 80)
  het_brackets <- 5
  lag_rates <- 10
  preyears <- 5 #Length of time in years the deterministic seasonal model should run before Jan 1 of the year observations began

  #Create model parameter list. Also loads seasonality profile data file to match to desired admin_unit and country
  mpl_pf <- anatembea::model_param_list_create(init_age = init_age,
                                    prop_treated = prop_treated,
                                    het_brackets = het_brackets,
                                    max_param = max_param,
                                    target_prev = target_prev,
                                    target_prev_group = target_prev_group,
                                    state_check = state_check,
                                    lag_rates = lag_rates,
                                    mosquito_model = mosquito_model,
                                    country = country,
                                    admin_unit = admin_unit,
                                    start_stoch = data_proc$start_stoch,
                                    time_origin = data_proc$time_origin,
                                    seasonality_on = seasonality_on,
                                    preyears = preyears,
                                    particle_tune = particle_tune,
                                    comparison = comparison,
                                    avg_prev = avg_prev)

  ## If a deterministic seasonal model is needed prior to the stochastic model, this loads the deterministic odin model
  det_model <- NULL
  if(seasonality_on & !is.data.frame(init_EIR)){
    odin_det <- system.file("odin", paste0("odin_model_stripped_seasonal", model_suffix), package = "anatembea")
    det_model <- suppressMessages(odin::odin(odin_det))
  } else if(!(seasonality_on) & is.data.frame(init_EIR)){
    odin_det <- system.file("odin", paste0("odin_model_stripped_matched", model_suffix), package = "anatembea")
    det_model <- suppressMessages(odin::odin(odin_det))
  } else if(seasonality_on & is.data.frame(init_EIR)){
    message('Seasonality not supported with multiple EIR values. Reverting to piece-wise constant EIR.')
    odin_det <- system.file("odin", paste0("odin_model_stripped_matched", model_suffix), package = "anatembea")
    det_model <- suppressMessages(odin::odin(odin_det))
  }

  ## Load stochastic model in odin.dust
  odin_stoch <- stochastic_model_path(mosquito_model)

  model <- odin.dust::odin_dust(odin_stoch,verbose = FALSE)

  if(!model$public_methods$has_openmp()) warning('openmp must be enabled to run particle filter in parallel')

  volatility <- mcstate::pmcmc_parameter("volatility", start[["volatility", 1]], min = 0,
                                         prior = function(p) dgamma(p, shape = 3.4, rate = 3.1, log = TRUE))
  if(initial == 'informed'){
    ## Set initial state based on a user-given equilibrium EIR or target prevalence or first year average prevalence
    init_state <- initialise(init_EIR=init_EIR,mpl=mpl_pf,det_model=det_model)
    pars = list(volatility = volatility) ## Put pmcmc parameters into a list
    mcmc_pars <- mcstate::pmcmc_parameters$new(pars,
                                               proposal_matrix,
                                               transform = user_informed(init_state)) ## Calls transformation function based on pmcmc parameters
   }else if(initial == 'fitted'){
    log_init_EIR <- mcstate::pmcmc_parameter("log_init_EIR", start[["log_init_EIR", 1]],
                                              min = log_init_EIR_range[1], max = log_init_EIR_range[2],
                                             prior = function(p) dnorm(p, mean = log(10), sd = 1, log = TRUE)) 
    pars = list(log_init_EIR = log_init_EIR, volatility = volatility) ## Put pmcmc parameters into a list
    mcmc_pars <- mcstate::pmcmc_parameters$new(pars,
                                               proposal_matrix,
                                               transform = data_informed(mpl_pf,det_model)) ## Calls transformation function based on pmcmc parameters
  }


  n_threads <- dust::dust_openmp_threads(n_threads, action = "fix")
  index <- make_pmcmc_index(comparison, output_level)
  compare_funct <- pmcmc_compare_function(comparison, overdispersion)

  ### Set particle filter
  pf <- mcstate::particle_filter$new(data, model, n_particles, compare_funct,
                                     index = index, seed = seed,
                                     stochastic_schedule = stochastic_schedule,
                                     ode_control = dust::dust_ode_control(max_steps = ode_max_steps, atol = ode_atol, rtol = ode_rtol,
                                                                          step_size_min = ode_step_size_min, debug_record_step_times=FALSE),
                                     n_threads = n_threads)

  structure(list(filter = pf,
                 parameters = mcmc_pars,
                 data = data,
                 stochastic_schedule = stochastic_schedule,
                 model_parameters = mpl_pf,
                 deterministic_model = det_model,
                 n_threads = n_threads,
                 time_origin = data_proc$time_origin,
                 months_tested = months_with_tests(data_raw)),
            class = "anatembea_setup")
}
