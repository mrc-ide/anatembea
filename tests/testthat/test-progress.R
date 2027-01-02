new_folder <- function() {
  dir <- tempfile("progress")
  dir.create(dir)
  dir
}

progress_settings <- function(...) {
  utils::modifyList(
    list(data_raw = as.data.frame(sim_data_tanzania)[1:14, c("month", "positive", "tested")],
         target_prev = 0.3, n_particles = 5, n_steps = 6, n_threads = 1,
         seasonality_on = FALSE, start_pf_time = 60, seed = 7L,
         output_level = "standard"),
    list(...)
  )
}

run_quietly <- function(...) {
  suppressMessages(do.call(run_pmcmc, progress_settings(...)))
}

# Stop a run just after it saves for the nth time, as if the job was killed.
run_interrupted <- function(after, ...) {
  saves <- 0
  tryCatch(
    withCallingHandlers(
      do.call(run_pmcmc, progress_settings(...)),
      message = function(m) {
        saves <<- saves + grepl("steps saved", conditionMessage(m))
        if (saves == after) stop("interrupted")
        invokeRestart("muffleMessage")
      }
    ),
    error = function(e) conditionMessage(e)
  )
}

samples <- function(run) {
  run[c("mcmc", "pars", "probs", "chain", "times", "history")]
}

test_that("a seed fixes the whole result, including the starting values", {
  skip_on_cran()
  set.seed(1)
  first <- run_quietly(n_steps = 3)
  set.seed(2)
  second <- run_quietly(n_steps = 3)
  expect_identical(samples(first), samples(second))

  other <- run_quietly(n_steps = 3, seed = 8L)
  expect_false(identical(first$run_info$start, other$run_info$start))
})

test_that("setup_pmcmc leaves R's random numbers alone", {
  skip_on_cran()
  set.seed(1)
  expected <- stats::runif(1)
  set.seed(1)
  settings <- progress_settings()
  settings$n_steps <- NULL
  suppressMessages(do.call(setup_pmcmc, settings))
  expect_identical(stats::runif(1), expected)
})

test_that("a continued run is identical to an mcstate run", {
  skip_on_cran()
  whole <- run_quietly(n_chains = 2)
  dir <- new_folder()

  # Stop in the first chain, then between the chains, then finish.
  expect_equal(run_interrupted(1, n_chains = 2, progress_dir = dir, save_every = 2),
               "interrupted")
  expect_equal(readRDS(file.path(dir, "progress.rds"))$step, 2)
  expect_equal(run_interrupted(1, n_chains = 2, progress_dir = dir, save_every = 7),
               "interrupted")
  continued <- run_quietly(n_chains = 2, progress_dir = dir, save_every = 5)

  expect_identical(samples(continued), samples(whole))
  expect_equal(continued$chain, rep(1:2, each = 6))
  expect_equal(continued$run_info$sessions, 3)
  expect_false(continued$run_info$start[1, 1] == continued$run_info$start[1, 2])
})

test_that("a fitted run without paths can be continued and extended", {
  skip_on_cran()
  settings <- list(initial = "fitted", proposal_matrix = diag(2) * 0.1,
                   output_level = "minimal", save_trajectories = FALSE,
                   save_state = FALSE)
  run <- function(...) do.call(run_quietly, c(settings, list(...)))
  dir <- new_folder()

  run(n_steps = 2, progress_dir = dir)
  longer <- run(progress_dir = dir)
  expect_identical(samples(longer), samples(run()))
  expect_null(longer$history)

  # A finished run is returned without adding more samples.
  expect_identical(samples(run(progress_dir = dir)), samples(longer))
  expect_error(run(n_steps = 2, progress_dir = dir), "6 steps are already saved")
})

test_that("progress is not mixed with a different run", {
  skip_on_cran()
  dir <- new_folder()
  run_quietly(n_steps = 1, progress_dir = dir)
  other_data <- progress_settings()$data_raw
  other_data$positive[1] <- other_data$positive[1] + 1

  expect_error(run_quietly(progress_dir = dir, prop_treated = 0.5), "prop_treated")
  expect_error(run_quietly(progress_dir = dir, seed = 8L), "seed")
  expect_error(run_quietly(progress_dir = dir, data_raw = other_data), "the data")

  saved <- readRDS(file.path(dir, "progress.rds"))
  saved$package_versions[["dust"]] <- "0.0.1"
  saveRDS(saved, file.path(dir, "progress.rds"))
  expect_warning(run_quietly(n_steps = 2, progress_dir = dir), "dust")
})

test_that("unusable progress settings are rejected before the model is compiled", {
  used <- new_folder()
  writeLines("other work", file.path(used, "notes.txt"))
  expect_error(run_quietly(progress_dir = used), "other files")
  expect_true(file.exists(file.path(used, "notes.txt")))

  expect_error(run_quietly(progress_dir = c("a", "b")), "single folder")
  expect_error(run_quietly(progress_dir = tempfile(), save_every = 0), "save_every")
  expect_error(run_quietly(progress_dir = tempfile(), n_workers = 2, n_chains = 2),
               "n_workers")
})

test_that("checksums don't depend on the operating system's line endings", {
  model <- readLines(stochastic_model_path("corrected"))
  files <- c(tempfile(), tempfile())
  for (i in 1:2) {
    connection <- file(files[i], "wb")
    writeLines(model, connection, sep = c("\n", "\r\n")[i])
    close(connection)
  }
  expect_false(tools::md5sum(files[1]) == tools::md5sum(files[2]))
  expect_identical(text_md5(readLines(files[1])), text_md5(readLines(files[2])))

  # Worked out separately from the bytes "a\nb\n".
  expect_identical(text_md5(c("a", "b")), "dd8c6a395b5dd36c56d23275028f526c")
})

test_that("a result records how to repeat it", {
  skip_on_cran()
  data <- progress_settings()$data_raw
  data$tested[3] <- NA
  data$positive[3] <- NA
  info <- run_quietly(n_steps = 1, data_raw = data)$run_info

  expect_equal(info$settings$seed, 7L)
  expect_equal(info$settings$mosquito_model, "corrected")
  expect_setequal(names(info$settings),
                  setdiff(names(formals(run_pmcmc)),
                          c("data_raw", "data_raw_pg", "data_raw_mg",
                            "progress_dir", "save_every")))
  expect_named(info$data, "data_raw")
  expect_equal(info$data$data_raw$tested, sum(data$tested, na.rm = TRUE))
  expect_match(info$data$data_raw$md5, "^[0-9a-f]{32}$")
  expect_true(all(c("R", "anatembea", "mcstate", "dust") %in% names(info$versions)))
  expect_length(info$months_tested, 13)
  expect_s3_class(info$time_origin, "Date")

  # Repeating the recorded settings gives the recorded start.
  again <- suppressMessages(do.call(run_pmcmc, c(list(data_raw = data), info$settings)))
  expect_identical(again$run_info$start, info$start)
})
