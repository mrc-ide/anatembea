model_start <- function(model, ...) {
  data <- as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")]
  suppressMessages(setup_pmcmc(
    data_raw = data, n_particles = 2, n_threads = 1, start_pf_time = 60,
    mosquito_model = model, ...
  ))
}

equilibrium <- function(model) {
  params <- model_param_list_create(
    comparison = "u5", mosquito_model = model,
    init_age = c(0, 1, 2, 5, 10, 20, 40, 60, 80), prop_treated = 0.4,
    het_brackets = 5
  )
  state <- suppressMessages(equilibrium_init_create_stripped(
    age_vector = params$init_age, het_brackets = 5, ft = 0.4, init_EIR = 20,
    model_param_list = params
  ))
  list(params = params, state = state)
}

test_that("the corrected equilibrium balances every incubation stage", {
  eq <- equilibrium("corrected")
  p <- eq$params
  s <- eq$state
  stages <- s$init_Ev_stages
  rate <- p$lag_rates / p$delayMos
  infected <- s$FOIv_eq * s$init_Sv * s$mv0

  expect_length(stages, p$lag_rates)
  expect_equal(c(infected, rate * stages[-p$lag_rates]), (rate + p$mu0) * stages)
  expect_equal(rate * stages[p$lag_rates], p$mu0 * s$init_Iv * s$mv0)
  expect_equal(sum(stages), s$init_Ev * s$mv0)
  expect_equal(s$betaa_eq, infected + p$mu0 * s$init_Sv * s$mv0)
})

test_that("the printed equilibrium check balances for both mosquito models", {
  for (model in c("corrected", "original")) {
    params <- model_param_list_create(
      comparison = "u5", mosquito_model = model, seasonality_on = TRUE,
      init_age = c(0, 1, 2, 5, 10, 20, 40, 60, 80), prop_treated = 0.4,
      het_brackets = 5
    )
    printed <- utils::capture.output(suppressMessages(
      equilibrium_init_create_stripped(
        age_vector = params$init_age, het_brackets = 5, ft = 0.4, init_EIR = 20,
        model_param_list = params, state_check = 1
      )
    ))
    for (state in c("Ev", "Iv")) {
      line <- grep(paste0("^", state, " derivative"), printed, value = TRUE)
      expect_length(line, 1)
      expect_equal(as.numeric(sub(".*=", "", line)), 0, tolerance = 1e-10)
    }
  }
})

test_that("correcting survival leaves people and infectious mosquitoes the same", {
  corrected <- equilibrium("corrected")
  original <- equilibrium("original")
  expect_equal(original$params$Surv0, exp(-0.132 * 10))
  expect_equal(corrected$params$Surv0, 1.132^-10)
  expect_equal(corrected$state$prev05, original$state$prev05)
  expect_equal(corrected$state$init_Iv * corrected$state$mv0,
               original$state$init_Iv * original$state$mv0)
  expect_null(original$state$init_Ev_stages)
})

test_that("incubating mosquitoes stay positive only in the corrected model", {
  skip_on_cran()
  lowest <- function(model) {
    setup <- model_start(model, target_prev = 0.3, seasonality_on = FALSE,
                         ode_atol = 1e-15, ode_rtol = 1e-9)
    pars <- setup$parameters$model(c(volatility = 0))
    pars$betaa_eq <- pars$betaa_eq / 1e8
    run <- setup$filter$run_begin(pars)$model
    exposed <- run$info()$index$Ev
    start <- run$time()
    min(vapply(1:120, function(day) {
      run$run(start + day)
      run$state()[exposed, 1]
    }, 0))
  }
  expect_gt(lowest("corrected"), 0)
  expect_lt(lowest("original"), 0)
})

test_that("seasonal and changing-EIR starts pass on the incubation stages", {
  skip_on_cran()
  check_start <- function(setup) {
    pars <- setup$parameters$model(c(volatility = 0))
    expect_length(pars$init_Ev_stages, 10)
    expect_true(all(pars$init_Ev_stages > 0))
    expect_equal(sum(pars$init_Ev_stages), pars$init_Ev * pars$mv0)
    set.seed(1)
    expect_true(is.finite(setup$filter$run(pars)))
    pars
  }

  # Without a location there is no seasonality, so prevalence must not move.
  flat <- check_start(model_start("corrected", target_prev = 0.3,
                                  seasonality_on = TRUE))
  expect_equal(flat$prev05, 0.3, tolerance = 1e-4)

  check_start(model_start("corrected", target_prev = 0.3, seasonality_on = TRUE,
                          country = "Tanzania", admin_unit = "Tanga"))
  check_start(model_start("corrected", seasonality_on = FALSE,
                          init_EIR = data.frame(time = c(0, 365), EIR = c(20, 30))))
})

test_that("corrected and original model files differ only in mosquito incubation", {
  read_model <- function(name) {
    lines <- readLines(system.file("odin", name, package = "anatembea"))
    lines <- trimws(sub("#.*", "", lines))
    lines[nzchar(lines)]
  }
  incubation <- "Ev|ince|incv|surv|delayMos"
  for (name in c("odinmodelmatchedstoch_mozemerg", "odin_model_stripped_seasonal",
                 "odin_model_stripped_matched")) {
    original <- read_model(paste0(name, ".R"))
    corrected <- read_model(paste0(name, "_corrected.R"))
    changed <- c(setdiff(original, corrected), setdiff(corrected, original))
    expect_gt(length(changed), 0)
    expect_true(all(grepl(incubation, changed)), info = name)
  }
})
