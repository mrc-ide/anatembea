density_at <- function(positive, tested, prob, rho) {
  vapply(positive, function(x) log_density_positive(x, tested, prob, rho), 0)
}

test_that("beta-binomial probabilities have the documented mean and variance", {
  for (rho in c(0.001, 0.05, 0.5)) {
    for (prob in c(0.02, 0.3, 0.9)) {
      n <- 40
      x <- 0:n
      p <- exp(density_at(x, n, prob, rho))
      expect_equal(sum(p), 1)
      expect_equal(sum(x * p), n * prob)
      expect_equal(sum((x - n * prob)^2 * p),
                   n * prob * (1 - prob) * (1 + (n - 1) * rho))
    }
  }
})

test_that("beta-binomial averages the binomial over varying prevalence", {
  rho <- 0.02
  prob <- 0.3
  shape <- c(prob, 1 - prob) * (1 - rho) / rho
  average <- stats::integrate(function(p) {
    dbinom(12, 50, p) * stats::dbeta(p, shape[1], shape[2])
  }, 0, 1, rel.tol = 1e-10)$value
  expect_equal(log_density_positive(12, 50, prob, rho), log(average),
               tolerance = 1e-8)
})

test_that("a very small overdispersion approaches the binomial", {
  expect_equal(log_density_positive(300, 1000, c(0.28, 0.35), 1e-8),
               dbinom(300, 1000, c(0.28, 0.35), log = TRUE), tolerance = 1e-4)
})

test_that("tiny overdispersion stays accurate", {
  prob <- c(0.02, 0.3, 0.9)
  for (rho in c(1e-20, 1e-12, 1e-9)) {
    expect_equal(log_density_positive(12, 50, prob, rho),
                 dbinom(12, 50, prob, log = TRUE), tolerance = 1e-6)
  }
  # The two ways of calculating it agree where one takes over from the other.
  expect_equal(log_density_positive(300, 3000, prob, 0.999999e-6),
               log_density_positive(300, 3000, prob, 1e-6), tolerance = 1e-7)
  expect_equal(log_density_positive(0, 50, c(0, 0.3, 1), 1e-9),
               dbinom(0, 50, c(0, 0.3, 1), log = TRUE), tolerance = 1e-6)
})

test_that("comparison functions reject invalid overdispersion", {
  state <- rbind(prev = 0.3, prev_pg = 0.3, prev_mg = 0.3)
  one <- list(positive = 12, tested = 50)
  two <- list(positive.pg = 12, tested.pg = 50, positive.mg = 9, tested.mg = 60)
  for (bad in list(0, 1, -0.1, NA_real_, c(0.1, 0.2))) {
    expect_error(compare_u5(state, one, overdispersion = bad), "between 0 and 1")
    expect_error(compare_pgmg(state, two, overdispersion = bad), "between 0 and 1")
  }
})

test_that("extreme prevalences and impossible counts are handled", {
  expect_equal(log_density_positive(0, 50, c(0, 1), 0.01), c(0, -Inf))
  expect_equal(log_density_positive(50, 50, c(0, 1), 0.01), c(-Inf, 0))
  expect_equal(log_density_positive(0, 0, c(0, 0.3), 0.01), c(0, 0))
  expect_equal(log_density_positive(51, 50, 0.3, 0.01), -Inf)
})

test_that("every comparison uses its own prevalence with the beta-binomial", {
  state <- rbind(prev = c(0.50, 0.60), prev_pg = c(0.30, 0.40),
                 prev_mg = c(0.10, 0.20), prev_anc_all = c(0.15, 0.25),
                 prev_flex = c(0.05, 0.35))
  one <- list(positive = 12, tested = 50)
  rows <- c(u5 = "prev", pg = "prev_pg", sg = "prev_mg", mg = "prev_mg",
            ancall = "prev_anc_all", "2to10" = "prev_flex")
  for (comparison in names(rows)) {
    compare <- pmcmc_compare_function(comparison, 0.02)
    expect_equal(unname(compare(state, one)),
                 unname(log_density_positive(12, 50, state[rows[[comparison]], ], 0.02)))
    expect_equal(unname(compare(state, list(positive = NA, tested = 50))), c(0, 0))
  }

  two <- list(positive.pg = 12, tested.pg = 50, positive.mg = 9, tested.mg = 60)
  pg <- log_density_positive(12, 50, c(0.30, 0.40), 0.02)
  mg <- log_density_positive(9, 60, c(0.10, 0.20), 0.02)
  for (comparison in c("pgmg", "pgsg")) {
    compare <- pmcmc_compare_function(comparison, 0.02)
    expect_equal(unname(compare(state, two)), pg + mg)
    two_missing <- utils::modifyList(two, list(positive.mg = NA_real_))
    expect_equal(unname(compare(state, two_missing)), pg)
  }
})

test_that("overdispersion must be set for, and only for, the beta-binomial", {
  expect_error(setup_pmcmc(likelihood = "betabinomial"), "Set `overdispersion`")
  expect_error(run_pmcmc(likelihood = "betabinomial"), "Set `overdispersion`")
  expect_error(setup_pmcmc(overdispersion = 0.01), "only used with")
  for (bad in list(0, 1, -0.1, NA_real_, c(0.1, 0.2), "high")) {
    expect_error(setup_pmcmc(likelihood = "betabinomial", overdispersion = bad),
                 "between 0 and 1")
  }
  expect_error(setup_pmcmc(likelihood = "poisson"), "should be one of")
})

test_that("pMCMC runs use and record the beta-binomial", {
  skip_on_cran()
  data <- as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")]
  settings <- list(data_raw = data, target_prev = 0.3, n_particles = 4,
                   n_threads = 1, seasonality_on = FALSE, start_pf_time = 60,
                   likelihood = "betabinomial", overdispersion = 0.01)

  # With no random variation, prevalence stays at its starting value of 30%.
  setup <- suppressMessages(do.call(setup_pmcmc, settings))
  set.seed(1)
  ll <- setup$filter$run(setup$parameters$model(c(volatility = 0)))
  expected <- mapply(log_density_positive, data$positive, data$tested,
                     MoreArgs = list(prob = 0.3, overdispersion = 0.01))
  expect_equal(ll, sum(expected), tolerance = 1e-3)

  result <- suppressMessages(do.call(run_pmcmc, c(settings, n_steps = 2)))
  expect_equal(result$likelihood, "betabinomial")
  expect_equal(result$overdispersion, 0.01)
  expect_true(all(is.finite(result$probs$log_likelihood)))
})
