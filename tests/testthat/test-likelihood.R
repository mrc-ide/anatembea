# Each comparison must read its own model output and match the binomial density.
state <- rbind(prev_pg = c(0.30, 0.40), prev_mg = c(0.10, 0.20),
               prev_anc_all = c(0.15, 0.25), prev_flex = c(0.05, 0.35))

test_that("single-group comparisons match the binomial density", {
  observed <- list(positive = 12, tested = 50)
  expected <- function(name) {
    dbinom(12, 50, unname(state[name, ]), log = TRUE)
  }

  expect_equal(unname(compare_pg(state, observed)), expected("prev_pg"))
  expect_equal(unname(compare_mg(state, observed)), expected("prev_mg"))
  expect_equal(unname(compare_ancall(state, observed)), expected("prev_anc_all"))
  expect_equal(unname(compare_flex(state, observed)), expected("prev_flex"))
})

test_that("two-group comparison adds the groups and skips a missing one", {
  pg <- dbinom(12, 50, c(0.30, 0.40), log = TRUE)
  mg <- dbinom(9, 60, c(0.10, 0.20), log = TRUE)
  both <- list(positive.pg = 12, tested.pg = 50, positive.mg = 9, tested.mg = 60)
  pg_only <- utils::modifyList(both, list(positive.mg = NA_real_))

  expect_equal(unname(compare_pgmg(state, both)), pg + mg)
  expect_equal(unname(compare_pgmg(state, pg_only)), pg)
})

test_that("months without tests contribute nothing to the likelihood", {
  observed <- format_na(data.frame(tested = NA, positive = NA))
  expect_equal(unname(compare_pg(state, observed)), c(0, 0))
})

test_that("blank positives with tests recorded are missing, not zero", {
  cleaned <- format_na(data.frame(tested = c(100, 100), positive = c(NA, 0)))
  expect_equal(cleaned$positive, c(NA, 0))

  # A blank is skipped, but a recorded zero is evidence of low prevalence.
  expect_equal(unname(compare_pg(state, as.list(cleaned[1, ]))), c(0, 0))
  expect_true(all(compare_pg(state, as.list(cleaned[2, ])) < 0))
})
