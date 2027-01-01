equilibrium <- function(init_EIR) {
  age <- c(0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 3.5, 5, 7.5, 10, 15, 20,
           30, 40, 50, 60, 70, 80)
  mpl <- model_param_list_create(comparison = "u5", avg_prev = 0.3,
                                 init_age = age, prop_treated = 0.4,
                                 het_brackets = 5, lag_rates = 10,
                                 max_param = 125, state_check = 0)
  equilibrium_init_create_stripped(age_vector = age, het_brackets = 5,
                                   ft = 0.4, init_EIR = init_EIR,
                                   model_param_list = mpl)
}

test_that("equilibrium population and mosquito proportions each sum to one", {
  eq <- equilibrium(20)
  people <- sum(eq$init_S, eq$init_T, eq$init_D, eq$init_A, eq$init_U, eq$init_P)

  expect_equal(people, 1, tolerance = 1e-6)
  expect_equal(eq$init_Sv + eq$init_Ev + eq$init_Iv, 1, tolerance = 1e-6)
  expect_true(all(c(eq$init_Sv, eq$init_Ev, eq$init_Iv) > 0))
})

test_that("equilibrium prevalence rises with transmission", {
  prevalence <- vapply(c(1, 10, 100), function(x) equilibrium(x)$prev05, numeric(1))
  expect_true(all(diff(prevalence) > 0))
  expect_true(all(prevalence > 0 & prevalence < 1))
})
