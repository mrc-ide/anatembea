# Antenatal data consistent with 30% prevalence in children under 5.
two_group_data <- function(child_prev = 0.3) {
  anc <- get_anc_from_u5(prev_u5 = child_prev, avg_prev = child_prev)
  month <- as.data.frame(sim_data_tanzania)$month[1:14]
  group <- function(prev) {
    data.frame(month = month, positive = round(prev * 1e5), tested = 1e5)
  }
  list(pg = group(anc$prev_preg_pg), sg = group(anc$prev_preg_sg),
       mg = group(anc$prev_preg_mg))
}

two_group_setup <- function(comparison, data, second, ...) {
  suppressMessages(setup_pmcmc(
    data_raw_pg = data$pg, data_raw_mg = data[[second]], comparison = comparison,
    n_particles = 4, n_threads = 1, seasonality_on = FALSE, start_pf_time = 60,
    ...
  ))
}

test_that("child prevalence is recovered from primigravidae prevalence", {
  for (child in c(0.02, 0.1, 0.3, 0.6)) {
    pg <- get_anc_from_u5(prev_u5 = child, avg_prev = child)$prev_preg_pg
    expect_equal(child_prev_from_pg(pg), child, tolerance = 1e-8)
  }
})

test_that("two-group comparisons choose a matching starting level", {
  skip_on_cran()
  data <- two_group_data(0.3)

  for (case in list(c("pgmg", "mg"), c("pgsg", "sg"))) {
    setup <- two_group_setup(case[1], data, case[2])
    expect_equal(setup$model_parameters$target_prev, 0.3, tolerance = 1e-4)

    # The fitted starting state must reproduce that prevalence.
    pars <- setup$parameters$model(c(volatility = 0))
    expect_equal(pars$prev05, 0.3, tolerance = 1e-3)
    set.seed(1)
    expect_true(is.finite(setup$filter$run(pars)))
  }
})

test_that("a supplied target prevalence is still used", {
  skip_on_cran()
  setup <- two_group_setup("pgmg", two_group_data(0.3), "mg", target_prev = 0.2)
  expect_equal(setup$model_parameters$target_prev, 0.2)
})

test_that("first-year data with all negative or all positive tests gives a clear error", {
  data <- two_group_data(0.3)
  data$pg$positive <- 0
  expect_error(two_group_setup("pgmg", data, "mg"), "at least one positive")

  data$pg$positive <- data$pg$tested
  expect_error(two_group_setup("pgmg", data, "mg"), "one negative test")
})
