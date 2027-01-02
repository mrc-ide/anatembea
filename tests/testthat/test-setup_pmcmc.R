# These tests compile the model, which takes about a minute the first time.
# dust reuses the compiled model for the rest of the R session.

example_data <- function(n = 14) {
  as.data.frame(sim_data_tanzania)[seq_len(n), c("month", "positive", "tested")]
}

small_setup <- function(...) {
  settings <- utils::modifyList(
    list(data_raw = example_data(), target_prev = 0.3, n_particles = 10,
         n_threads = 1, seasonality_on = FALSE, start_pf_time = 60, seed = 7L),
    list(...)
  )
  suppressMessages(do.call(setup_pmcmc, settings))
}

test_that("setup_pmcmc and run_pmcmc share the same arguments and defaults", {
  setup_args <- as.list(formals(setup_pmcmc))
  run_args <- as.list(formals(run_pmcmc))

  expect_true(all(names(setup_args) %in% names(run_args)))
  expect_equal(setup_args, run_args[names(setup_args)])
  expect_setequal(
    setdiff(names(run_args), names(setup_args)),
    c("n_steps", "n_chains", "n_workers", "seasonality_check", "save_state",
      "save_trajectories", "progress_dir", "save_every")
  )
})

test_that("setup_pmcmc returns a filter that can be run on its own", {
  skip_on_cran()
  setup <- small_setup()

  expect_s3_class(setup, "anatembea_setup")
  expect_s3_class(setup$filter, "particle_filter")
  expect_s3_class(setup$parameters, "pmcmc_parameters")
  expect_equal(setup$parameters$names(), "volatility")
  expect_null(setup$deterministic_model)

  pars <- setup$parameters$model(c(volatility = 0.5))
  set.seed(1)
  first <- setup$filter$run(pars)
  expect_true(is.finite(first))

  # The same seeds must give exactly the same answer in a new filter.
  again <- small_setup()
  set.seed(1)
  expect_identical(again$filter$run(pars), first)
})

test_that("setup_pmcmc passes the ODE settings to the filter", {
  skip_on_cran()
  setup <- small_setup(ode_atol = 1e-8, ode_rtol = 1e-7, ode_max_steps = 12345)
  control <- setup$filter$inputs()$ode_control

  expect_equal(control$atol, 1e-8)
  expect_equal(control$rtol, 1e-7)
  expect_equal(control$max_steps, 12345)
})

test_that("the minimum ODE step reaches the compiled model", {
  skip_on_cran()
  model_floor <- function(setup) {
    pars <- setup$parameters$model(c(volatility = 0.5))
    setup$filter$run_begin(pars)$model$ode_control()$step_size_min
  }
  expect_equal(model_floor(small_setup()), 1e-15, tolerance = 1e-12)
  expect_equal(model_floor(small_setup(ode_step_size_min = 1e-8)), 1e-8,
               tolerance = 1e-12)
})

test_that("a tiny leftover step stops the old minimum but not the default", {
  skip_on_cran()
  # Stopping twice, 1e-10 days apart, forces the tiny step that the solver takes
  # when it ends just before a scheduled update.
  run_past_tiny_step <- function(...) {
    setup <- small_setup(...)
    model <- setup$filter$run_begin(
      setup$parameters$model(c(volatility = 0.5)))$model
    start <- model$time()
    model$run(start + 1)
    model$run(start + 1 + 1e-10)
    model$run(start + 2)
  }
  expect_error(run_past_tiny_step(ode_step_size_min = 1e-8), "step too small")
  expect_true(all(is.finite(run_past_tiny_step())))
})

test_that("the minimum ODE step does not change an ordinary run", {
  skip_on_cran()
  likelihood <- function(...) {
    setup <- small_setup(...)
    set.seed(1)
    setup$filter$run(setup$parameters$model(c(volatility = 0.5)))
  }
  expect_identical(likelihood(), likelihood(ode_step_size_min = 1e-8))
})

test_that("setup_pmcmc rejects an invalid minimum ODE step", {
  for (bad in list(0, -1, NA_real_, c(1e-8, 1e-9), "small")) {
    expect_error(small_setup(ode_step_size_min = bad), "single positive number")
  }
})

test_that("log likelihood is unchanged when there is no random variation", {
  skip_on_cran()
  # With volatility at zero every particle follows the same path, so these values
  # do not depend on random numbers. A change here means that the scientific
  # results have changed: update the values only if that was intended.
  expected <- list(corrected = c(-356.9040872597, -117.7822464293),
                   original = c(-356.904114934655, -118.0461088062))
  for (model in names(expected)) {
    setup <- small_setup(mosquito_model = model)
    pars <- setup$parameters$model(c(volatility = 0))
    set.seed(1)
    expect_equal(setup$filter$run(pars), expected[[model]][1], tolerance = 1e-6)

    # At equilibrium the result barely depends on mosquito timing. Halving
    # emergence makes transmission fall, which tests the mosquito model too.
    pars$betaa_eq <- pars$betaa_eq / 2
    set.seed(1)
    expect_equal(setup$filter$run(pars), expected[[model]][2], tolerance = 1e-6)
  }
})

test_that("fitting the initial EIR adds a second parameter", {
  skip_on_cran()
  setup <- small_setup(initial = "fitted", proposal_matrix = diag(2) * 0.1)
  expect_equal(setup$parameters$names(), c("log_init_EIR", "volatility"))
})

test_that("setup_pmcmc rejects an unknown comparison", {
  expect_error(small_setup(comparison = "not-a-group"), "Unknown comparison")
})

test_that("run_pmcmc gives the same result as running its setup directly", {
  skip_on_cran()
  settings <- list(data_raw = example_data(), target_prev = 0.3,
                   n_particles = 10, n_threads = 1, seasonality_on = FALSE,
                   start_pf_time = 60, seed = 7L)

  set.seed(99)
  result <- suppressMessages(do.call(run_pmcmc, c(settings, n_steps = 3)))

  set.seed(99)
  setup <- suppressMessages(do.call(setup_pmcmc, settings))
  set.seed(7L)
  control <- mcstate::pmcmc_control(
    3, save_state = TRUE, save_trajectories = TRUE, n_threads_total = 1,
    rerun_every = 50, rerun_random = TRUE
  )
  direct <- mcstate::pmcmc(setup$parameters, setup$filter, control = control)

  expect_equal(result$pars, as.data.frame(direct$pars))
  expect_equal(result$probs, as.data.frame(direct$probabilities))
  expect_equal(result$history, direct$trajectories$state)
  expect_equal(result$ode_control$step_size_min, 1e-15, tolerance = 1e-12)
  expect_equal(result$mosquito_model, "corrected")
})
