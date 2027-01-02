# Accept one result or a list of results, and check that they can be combined.
as_run_list <- function(runs) {
  if (is.list(runs) && !is.null(runs$pars)) {
    runs <- list(runs)
  }
  if (!is.list(runs) || length(runs) == 0) {
    stop("`runs` must be a result from run_pmcmc(), or a list of them")
  }
  recorded <- vapply(runs, function(run) {
    is.list(run) && !is.null(run$run_info) && !is.null(run$chain)
  }, logical(1))
  if (!all(recorded)) {
    stop("`runs` must come from run_pmcmc() in a version of anatembea later than 1.1.0")
  }
  if (length(runs) == 1) {
    return(runs)
  }

  # These can differ between chains without changing what is being estimated.
  free <- c(progress_free_settings, "seed", "n_chains", "proposal_matrix",
            "n_particles", "save_trajectories", "output_level")
  described <- lapply(runs, function(run) {
    settings <- run$run_info$settings
    list(data = lapply(run$run_info$data, `[[`, "md5"),
         model = run$run_info$model_md5,
         settings = settings[setdiff(names(settings), free)])
  })
  for (i in seq_along(described)[-1]) {
    if (!isTRUE(all.equal(described[[i]], described[[1]], tolerance = 0))) {
      stop(sprintf("Run %d used different data, settings or model from run 1", i))
    }
  }
  seeds <- vapply(runs, function(run) as.numeric(run$run_info$settings$seed), numeric(1))
  if (anyDuplicated(seeds)) {
    stop("Runs with the same seed are not independent. Give each run its own `seed`")
  }
  runs
}

check_burnin <- function(burnin) {
  if (!is.numeric(burnin) || length(burnin) != 1 || !is.finite(burnin) ||
      burnin < 0 || burnin >= 1) {
    stop("`burnin` must be a single number from 0 up to, but not including, 1")
  }
  invisible(NULL)
}

# The rows of each chain that remain after burn-in, as a list with one element
# per chain: which run it is in, and which samples.
kept_samples <- function(runs, burnin) {
  check_burnin(burnin)
  chains <- lapply(seq_along(runs), function(i) {
    lapply(unname(split(seq_along(runs[[i]]$chain), runs[[i]]$chain)), function(rows) {
      list(run = i, rows = rows[seq_along(rows) > floor(length(rows) * burnin)])
    })
  })
  unlist(chains, recursive = FALSE)
}

#' Check how precisely the particle filter estimates the log likelihood
#'
#' Runs the particle filter repeatedly at the same parameter values. The more
#' the estimates vary, the more likely a pMCMC is to get stuck. Use it to choose
#' `n_particles` before a long run.
#'
#' Precision depends on the parameter values, so check low, middle and high
#' values from a pilot run, as in the example.
#'
#' @param setup The result of [setup_pmcmc()].
#' @param pars Parameter values to check: a named vector, or a data frame or
#'   matrix with one row for each set of values.
#' @param n_reps Number of times to run the filter for each set of values.
#'   Estimates of variance from fewer than 30 are unreliable.
#' @param max_variance Largest acceptable variance of the log likelihood.
#' @param seed Seed for the random numbers R uses to resample particles.
#'
#' @return A data frame with one row for each set of parameter values, giving
#'   the mean and variance of the log likelihood, an approximate 95% interval for
#'   the variance, the average time for one run of the filter, and `passed`, which
#'   is `TRUE` if the variance is no more than `max_variance`.
#' @seealso [check_convergence()]
#' @examples
#' \dontrun{
#' setup <- setup_pmcmc(data_raw = my_data, n_particles = 400)
#' pilot_values <- quantile(pilot$pars$volatility, c(0.05, 0.5, 0.95))
#' check_precision(setup, data.frame(volatility = pilot_values))
#' }
#' @export
check_precision <- function(setup, pars, n_reps = 30, max_variance = 2, seed = 1L) {
  if (!inherits(setup, "anatembea_setup")) {
    stop("`setup` must be a result from setup_pmcmc()")
  }
  if (!is.numeric(n_reps) || length(n_reps) != 1 || !is.finite(n_reps) || n_reps < 2) {
    stop("`n_reps` must be at least 2")
  }
  if (is.null(dim(pars))) {
    pars <- t(pars)
  }
  pars <- as.data.frame(pars)
  needed <- setup$parameters$names()
  if (!setequal(names(pars), needed)) {
    stop("`pars` must have these names: ", paste(needed, collapse = ", "))
  }
  pars <- pars[needed]
  rownames(pars) <- NULL
  if (!all(vapply(pars, function(x) is.numeric(x) && all(is.finite(x)), logical(1)))) {
    stop("`pars` must contain only finite numbers")
  }

  with_fixed_seed(seed, {
    rows <- lapply(seq_len(nrow(pars)), function(i) {
      model_pars <- setup$parameters$model(unlist(pars[i, , drop = FALSE]))
      started <- Sys.time()
      estimates <- vapply(seq_len(n_reps), function(rep) {
        setup$filter$run(model_pars)
      }, numeric(1))
      seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
      variance <- stats::var(estimates)
      df <- n_reps - 1
      data.frame(
        n_particles = setup$filter$n_particles,
        n_reps = n_reps,
        mean = mean(estimates),
        variance = variance,
        variance_lower = df * variance / stats::qchisq(0.975, df),
        variance_upper = df * variance / stats::qchisq(0.025, df),
        seconds_per_run = seconds / n_reps,
        passed = is.finite(variance) && variance <= max_variance
      )
    })
    cbind(pars, do.call(rbind, rows))
  })
}

#' Check whether pMCMC chains have converged
#'
#' Compares independent chains after removing burn-in from each one. It checks
#' every fitted parameter and, where the runs saved them, all-age clinical
#' incidence in each complete year.
#'
#' Passing is necessary but not sufficient: also look at the traces and the
#' fitted trajectories.
#'
#' @param runs A result from [run_pmcmc()] with several chains, or a list of
#'   results from separate runs of the same data and settings with different seeds.
#' @param burnin Proportion of each chain to remove from its start.
#' @param max_rhat Largest acceptable R-hat.
#' @param min_ess Smallest acceptable bulk and tail effective sample size.
#'
#' @return A list with elements:
#' \describe{
#'   \item{passed}{`TRUE` if there are at least two chains and every quantity
#'     passed.}
#'   \item{quantities}{R-hat and bulk and tail effective sample size for each
#'     quantity, calculated by the `posterior` package, and whether it passed.}
#'   \item{chains}{For each chain, which of `runs` it came from, its number in
#'     that run, the number of samples kept and the proportion of proposals
#'     accepted.}
#' }
#' @seealso [check_precision()], [annual_incidence()]
#' @examples
#' \dontrun{
#' runs <- lapply(1:4, function(seed) {
#'   run_pmcmc(data_raw = my_data, n_steps = 5000, seed = seed)
#' })
#' check_convergence(runs)
#' }
#' @export
check_convergence <- function(runs, burnin = 0.5, max_rhat = 1.01, min_ess = 400) {
  runs <- as_run_list(runs)
  kept <- kept_samples(runs, burnin)
  n_kept <- vapply(kept, function(x) length(x$rows), integer(1))
  if (length(unique(n_kept)) > 1) {
    stop("Every chain must have the same number of samples. They have: ",
         paste(n_kept, collapse = ", "))
  }

  values <- lapply(names(runs[[1]]$pars), function(name) {
    vapply(kept, function(x) runs[[x$run]]$pars[x$rows, name], numeric(n_kept[1]))
  })
  names(values) <- names(runs[[1]]$pars)
  if (all(vapply(runs, has_all_age_incidence, logical(1)))) {
    yearly <- yearly_incidence(runs, kept, "clininc_all")
    for (i in which(yearly$years$complete)) {
      name <- paste0("incidence_", yearly$years$year[i])
      values[[name]] <- matrix(yearly$draws[, i], nrow = n_kept[1])
    }
  }

  quantities <- do.call(rbind, lapply(names(values), function(name) {
    draws <- matrix(values[[name]], nrow = n_kept[1])
    data.frame(quantity = name,
               rhat = posterior::rhat(draws),
               ess_bulk = posterior::ess_bulk(draws),
               ess_tail = posterior::ess_tail(draws))
  }))
  passed <- quantities$rhat <= max_rhat & quantities$ess_bulk >= min_ess &
    quantities$ess_tail >= min_ess
  # A chain that never moved has no defined R-hat, and has not passed.
  quantities$passed <- !is.na(passed) & passed

  if (length(kept) < 2) {
    warning("Convergence can't be shown with one chain. Run at least two",
            call. = FALSE)
  }
  chains <- do.call(rbind, lapply(kept, function(x) {
    pars <- as.matrix(runs[[x$run]]$pars[x$rows, , drop = FALSE])
    moved <- rowSums(pars[-1, , drop = FALSE] != pars[-nrow(pars), , drop = FALSE]) > 0
    data.frame(run = x$run, chain = runs[[x$run]]$chain[x$rows[1]],
               samples = length(x$rows), acceptance = mean(moved))
  }))
  list(passed = length(kept) >= 2 && all(quantities$passed),
       quantities = quantities, chains = chains)
}

has_all_age_incidence <- function(run) {
  !is.null(run$history) && "clininc_all" %in% rownames(run$history)
}

# Incidence per 1,000 person-years in each calendar year, for each kept sample.
# The model gives a daily rate in the middle of each month, which is taken as the
# average for that month.
yearly_incidence <- function(runs, kept, measure) {
  # The first time is the start of the model, not the middle of a month.
  dates <- runs[[1]]$run_info$time_origin + runs[[1]]$times[-1]
  # As in data_process(), which rounds down to a whole day.
  middle <- zoo::as.Date(zoo::as.yearmon(dates), frac = 0.5)
  use <- which(as.numeric(dates) == floor(as.numeric(middle)) &
                 !duplicated(format(dates, "%Y-%m")))
  month <- format(dates[use], "%Y-%m")
  year <- as.integer(substr(month, 1, 4))
  days <- as.integer(lubridate::days_in_month(dates[use]))

  rates <- do.call(rbind, lapply(kept, function(x) {
    matrix(runs[[x$run]]$history[measure, x$rows, use + 1],
           nrow = length(x$rows), ncol = length(use))
  }))
  years <- sort(unique(year))
  draws <- vapply(years, function(y) {
    in_year <- which(year == y)
    person_years <- sum(days[in_year]) / 365
    drop(rates[, in_year, drop = FALSE] %*% days[in_year]) / person_years * 1000
  }, numeric(nrow(rates)))
  draws <- matrix(draws, nrow = nrow(rates), dimnames = list(NULL, years))

  tested <- runs[[1]]$run_info$months_tested
  months <- vapply(years, function(y) sum(year == y), integer(1))
  list(draws = draws,
       years = data.frame(
         year = years,
         months = months,
         months_tested = vapply(years, function(y) {
           sum(month[year == y] %in% tested)
         }, integer(1)),
         complete = months == 12
       ))
}

#' Estimate clinical incidence in each year
#'
#' Summarises fitted clinical incidence by calendar year, after removing burn-in
#' from each chain.
#'
#' Incidence is the number of new clinical malaria episodes, treated or not, per
#' 1,000 person-years. The model's daily rate in the middle of each month is used
#' for the whole month, and months are weighted by their number of days.
#'
#' A year is `complete` when the model was fitted over all 12 of its months.
#' Otherwise the estimate covers only part of the year and, because malaria is
#' seasonal, shouldn't be compared with complete years. `months_tested` shows how
#' many months had any tests: the rest rely on the model alone.
#'
#' The intervals describe uncertainty in the fitted model only. Check
#' [check_convergence()] before using the estimates.
#'
#' @param runs A result from [run_pmcmc()], or a list of results from separate
#'   runs of the same data and settings with different seeds. They must have been
#'   run with `save_trajectories = TRUE` and an `output_level` of `"standard"` or
#'   `"diagnostic"`.
#' @param age_group `"all"` for all ages, or `"under5"` for children under five.
#' @param burnin Proportion of each chain to remove from its start.
#' @param level Width of the credible interval.
#' @param draws If `TRUE`, return every sample instead of a summary.
#'
#' @return A data frame with one row per year: `year`, `months`, `months_tested`,
#'   `complete`, and the `median`, `lower` and `upper` incidence. With
#'   `draws = TRUE`, one row per sample and year, with `sample` and `incidence`
#'   in place of the summary.
#' @examples
#' \dontrun{
#' annual_incidence(runs)
#' annual_incidence(runs, age_group = "under5")
#' }
#' @export
annual_incidence <- function(runs, age_group = c("all", "under5"), burnin = 0.5,
                             level = 0.95, draws = FALSE) {
  age_group <- match.arg(age_group)
  if (!is.numeric(level) || length(level) != 1 || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1")
  }
  runs <- as_run_list(runs)
  measure <- c(all = "clininc_all", under5 = "clininc_under5")[[age_group]]
  available <- vapply(runs, function(run) {
    !is.null(run$history) && measure %in% rownames(run$history)
  }, logical(1))
  if (!all(available)) {
    stop("Incidence was not saved. Use `save_trajectories = TRUE` and ",
         "`output_level = \"standard\"` or \"diagnostic\" in run_pmcmc()")
  }

  yearly <- yearly_incidence(runs, kept_samples(runs, burnin), measure)
  if (draws) {
    n <- nrow(yearly$draws)
    rows <- rep(seq_len(nrow(yearly$years)), each = n)
    result <- cbind(yearly$years[rows, ],
                    sample = rep(seq_len(n), times = nrow(yearly$years)),
                    incidence = as.vector(yearly$draws))
    rownames(result) <- NULL
    return(result)
  }
  tail <- (1 - level) / 2
  summary <- apply(yearly$draws, 2, stats::quantile,
                   probs = c(0.5, tail, 1 - tail), names = FALSE)
  cbind(yearly$years, median = summary[1, ], lower = summary[2, ],
        upper = summary[3, ])
}
