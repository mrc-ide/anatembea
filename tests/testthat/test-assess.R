# A result with known values, so that the answers can be worked out by hand.
# Incidence is `rate` per person per day, for every sample and month.
made_up_run <- function(seed = 1, n = 1000, n_chains = 1, rate = 1 / 365,
                        months = seq(as.Date("2020-01-01"), as.Date("2021-06-01"), "month"),
                        volatility = NULL) {
  set.seed(seed)
  if (is.null(volatility)) {
    volatility <- stats::rnorm(n * n_chains, 1, 0.1)
  }
  origin <- as.Date("2019-01-01")
  middle <- floor(as.numeric(zoo::as.Date(zoo::as.yearmon(months), frac = 0.5)))
  times <- c(0, middle - as.numeric(origin))
  rate <- rep_len(rate, length(months))
  history <- array(rep(c(99, rate), each = 2 * n * n_chains),
                   c(2, n * n_chains, length(times)),
                   list(c("clininc_all", "clininc_under5"), NULL, NULL))
  history["clininc_under5", , ] <- 2 * history["clininc_under5", , ]
  list(pars = data.frame(volatility = volatility),
       chain = rep(seq_len(n_chains), each = n),
       times = times, history = history,
       run_info = list(
         settings = list(seed = seed, n_steps = n, n_chains = n_chains,
                         prop_treated = 0.4),
         data = list(data_raw = list(md5 = "abc")), model_md5 = "def",
         time_origin = origin,
         months_tested = setdiff(format(months, "%Y-%m"), "2020-03")))
}

test_that("annual incidence is per 1,000 person-years in leap and part years", {
  result <- annual_incidence(made_up_run())
  # One episode per person per 365 days, whatever the number of days observed.
  expect_equal(result$median, c(1000, 1000))
  expect_equal(result$lower, result$upper)
  expect_equal(result$year, 2020:2021)
  expect_equal(result$months, c(12, 6))
  expect_equal(result$months_tested, c(11, 6))
  expect_equal(result$complete, c(TRUE, FALSE))
  expect_equal(annual_incidence(made_up_run(), "under5")$median, c(2000, 2000))
})

test_that("annual incidence weights months by their number of days", {
  months <- seq(as.Date("2021-01-01"), as.Date("2021-12-01"), "month")
  rate <- seq(0.001, 0.012, by = 0.001)
  days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  result <- annual_incidence(made_up_run(rate = rate, months = months))
  expect_equal(result$median, sum(rate * days) * 1000)

  # A missing month makes the year incomplete.
  gap <- annual_incidence(made_up_run(months = months[-6]))
  expect_equal(gap$months, 11)
  expect_false(gap$complete)
})

test_that("annual incidence removes burn-in from each chain", {
  run <- made_up_run(n = 10, n_chains = 2)
  # Give the first half of both chains a value that must not be used.
  run$history["clininc_all", c(1:5, 11:15), ] <- 50
  expect_equal(annual_incidence(run)$median, c(1000, 1000))
  expect_gt(annual_incidence(run, burnin = 0)$upper[1], 1000)

  draws <- annual_incidence(list(run, made_up_run(seed = 2, n = 10)), draws = TRUE)
  expect_equal(nrow(draws), 2 * (5 + 5 + 5))
  expect_equal(draws$incidence, rep(1000, nrow(draws)))
})

test_that("runs that can't be combined are rejected", {
  first <- made_up_run()
  expect_error(annual_incidence(list(first, first)), "same seed")
  second <- made_up_run(seed = 2)
  second$run_info$settings$prop_treated <- 0.5
  expect_error(annual_incidence(list(first, second)), "different data, settings")
  second <- made_up_run(seed = 2)
  second$run_info$data$data_raw$md5 <- "other"
  expect_error(check_convergence(list(first, second)), "different data, settings")

  expect_error(annual_incidence(list(pars = data.frame(volatility = 1))), "later than 1.1.0")
  first$history <- NULL
  expect_error(annual_incidence(first), "output_level")
  expect_error(annual_incidence(made_up_run(), burnin = 1), "burnin")
})

test_that("convergence passes for matching chains and fails for different ones", {
  good <- lapply(1:4, made_up_run)
  # Incidence must vary for its convergence to be defined.
  good <- lapply(good, function(run) {
    run$history <- run$history * rep(run$pars$volatility, each = 2)
    run
  })
  result <- check_convergence(good)
  expect_true(result$passed)
  expect_equal(result$quantities$quantity, c("volatility", "incidence_2020"))
  expect_equal(result$chains$samples, rep(500, 4))
  expect_equal(result$chains$acceptance, rep(1, 4))
  draws <- vapply(good, function(run) run$pars$volatility[501:1000], numeric(500))
  expect_equal(result$quantities$rhat[1], posterior::rhat(draws))

  moved <- good
  moved[[4]]$pars$volatility <- moved[[4]]$pars$volatility + 0.3
  expect_false(check_convergence(moved)$passed)
})

test_that("chains that are single, stuck or uneven do not pass", {
  expect_warning(single <- check_convergence(made_up_run()), "one chain")
  expect_false(single$passed)

  stuck <- made_up_run(n_chains = 2, volatility = rep(1, 2000))
  expect_false(check_convergence(stuck)$passed)
  expect_equal(check_convergence(stuck)$chains$acceptance, c(0, 0))

  expect_error(check_convergence(list(made_up_run(), made_up_run(seed = 2, n = 500))),
               "same number of samples")
})

test_that("check_precision measures variation in the log likelihood", {
  skip_on_cran()
  setup <- suppressMessages(setup_pmcmc(
    data_raw = as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")],
    target_prev = 0.3, n_particles = 10, n_threads = 1, seasonality_on = FALSE,
    start_pf_time = 60, output_level = "minimal"
  ))
  set.seed(5)
  before <- .Random.seed
  result <- check_precision(setup, data.frame(volatility = c(0, 0.5)), n_reps = 5)
  expect_identical(.Random.seed, before)

  expect_equal(result$volatility, c(0, 0.5))
  # With no random variation, every particle gives the same answer.
  expect_equal(result$variance[1], 0, tolerance = 1e-10)
  expect_true(result$passed[1])
  expect_gt(result$variance[2], 0)
  expect_equal(result$passed[2], result$variance[2] <= 2)
  expect_true(result$variance_lower[2] < result$variance[2] &&
                result$variance_upper[2] > result$variance[2])

  expect_equal(nrow(check_precision(setup, c(volatility = 0), n_reps = 2)), 1)
  expect_error(check_precision(setup, c(vol = 1)), "volatility")
  expect_error(check_precision(list(), c(volatility = 1)), "setup_pmcmc")
})

test_that("results from real runs can be assessed together", {
  skip_on_cran()
  run <- function(seed) {
    suppressMessages(run_pmcmc(
      data_raw = as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")],
      target_prev = 0.3, n_particles = 5, n_threads = 1, seasonality_on = FALSE,
      start_pf_time = 60, output_level = "standard", n_steps = 8, n_chains = 2,
      seed = seed
    ))
  }
  runs <- list(run(1), run(2))
  result <- check_convergence(runs)
  # The data cover January 2017 to February 2018, so only 2017 is complete.
  expect_equal(result$quantities$quantity, c("volatility", "incidence_2017"))
  expect_equal(result$chains$run, c(1, 1, 2, 2))
  expect_equal(result$chains$chain, c(1, 2, 1, 2))
  expect_equal(result$chains$samples, rep(4, 4))
  expect_false(result$passed)

  incidence <- annual_incidence(runs)
  expect_equal(incidence$complete, c(TRUE, FALSE))
  # Calculate the first sample's incidence directly from its daily rates.
  first <- runs[[1]]$history["clininc_all", 5, 2:13]
  days <- c(31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)
  expect_equal(annual_incidence(runs, draws = TRUE)$incidence[1], sum(first * days) * 1000,
               ignore_attr = TRUE)
})

test_that("steady transmission gives the annual incidence of the equilibrium", {
  skip_on_cran()
  settings <- list(
    data_raw = as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")],
    target_prev = 0.3, n_particles = 2, n_threads = 1, seasonality_on = FALSE,
    start_pf_time = 60
  )
  run <- suppressMessages(do.call(run_pmcmc, c(settings, n_steps = 2, output_level = "standard")))
  expect_true(all(c("clininc_all", "clininc_under5", "clininc_05") %in% rownames(run$history)))
  expect_true(all(is.finite(annual_incidence(run)$median)))

  # Replace the samples with a path in which transmission stays constant.
  setup <- suppressMessages(do.call(setup_pmcmc, c(settings, output_level = "standard")))
  pars <- setup$parameters$model(c(volatility = 0))
  setup$filter$run(pars, save_history = TRUE)
  run$history <- aperm(setup$filter$history(), c(1, 2, 3))
  # When nothing is changing, new episodes equal the people leaving the treated
  # and untreated clinical groups by recovering, dying or growing older.
  treated <- rowSums(pars$init_T)
  untreated <- rowSums(pars$init_D)
  last <- pars$age59
  all_ages <- sum(treated) * (pars$rT + pars$eta) + sum(untreated) * (pars$rD + pars$eta)
  under5 <- sum(treated[1:last]) * (pars$rT + pars$eta) +
    sum(untreated[1:last]) * (pars$rD + pars$eta) +
    (treated[last] + untreated[last]) * pars$age_rate[last]
  expect_equal(sum(pars$den), 1)
  expect_equal(annual_incidence(run)$median, rep(all_ages * 365 * 1000, 2), tolerance = 1e-3)
  expect_equal(annual_incidence(run, "under5")$median,
               rep(under5 / sum(pars$den[1:last]) * 365 * 1000, 2), tolerance = 1e-3)
})
