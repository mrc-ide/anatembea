# Running a pMCMC so that it can be stopped and continued.
#
# This repeats the steps of `mcstate::pmcmc()` for one worker, using the same
# random numbers in the same order, and saves everything needed to continue.
# The results must be identical to those of mcstate: see test-progress.R.

progress_version <- 1L

# Write to a temporary file first, so that stopping part-way through a write
# cannot damage the file that is already there.
save_rds_safely <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) {
    stop("Could not save progress to ", path)
  }
  invisible(path)
}

progress_state_path <- function(dir) file.path(dir, "progress.rds")

progress_block_path <- function(dir, chain, block) {
  file.path(dir, sprintf("chain%02d_block%05d.rds", chain, block))
}

check_progress_arguments <- function(progress_dir, save_every, n_workers) {
  if (is.null(progress_dir)) {
    return(invisible(NULL))
  }
  if (!is.character(progress_dir) || length(progress_dir) != 1 ||
      is.na(progress_dir) || !nzchar(progress_dir)) {
    stop("`progress_dir` must be the path of a single folder")
  }
  if (!is.numeric(save_every) || length(save_every) != 1 ||
      !is.finite(save_every) || save_every < 1 || save_every != round(save_every)) {
    stop("`save_every` must be a single whole number of at least 1")
  }
  if (n_workers != 1) {
    stop("`progress_dir` needs `n_workers = 1`. To run chains at the same time, ",
         "run each as a separate job with its own `seed` and `progress_dir`")
  }
  invisible(NULL)
}

# Settings that can change without changing the samples already saved.
progress_free_settings <- c("n_steps", "n_threads", "n_workers", "progress_dir",
                            "save_every", "save_state", "seasonality_check")

# Read saved progress and check that it belongs to this run. Returns NULL when
# there is nothing saved yet.
read_progress <- function(progress_dir, settings, data, model_md5) {
  path <- progress_state_path(progress_dir)
  if (!file.exists(path)) {
    others <- list.files(progress_dir, all.files = TRUE, no.. = TRUE)
    # Blocks can be left behind if a run stopped before its first full save.
    others <- others[!grepl("^chain\\d+_block\\d+\\.rds(\\.tmp)?$|^progress\\.rds\\.tmp$",
                            others)]
    if (length(others) > 0) {
      stop("`progress_dir` contains other files. Use a new or empty folder: ",
           progress_dir)
    }
    return(NULL)
  }

  saved <- readRDS(path)
  if (!identical(saved$version, progress_version)) {
    stop("The progress in ", progress_dir,
         " was saved by a different version of anatembea and can't be continued")
  }
  same <- function(x, y) isTRUE(all.equal(x, y, tolerance = 0))
  compared <- setdiff(union(names(settings), names(saved$settings)),
                      progress_free_settings)
  changed <- compared[!vapply(compared, function(name) {
    same(settings[[name]], saved$settings[[name]])
  }, logical(1))]
  if (!same(data, saved$data)) {
    changed <- c("the data", changed)
  }
  if (!identical(model_md5, saved$model_md5)) {
    changed <- c(changed, "the model file")
  }
  if (length(changed) > 0) {
    stop("The progress in ", progress_dir, " is from a run with different ",
         "settings: ", paste(changed, collapse = ", "),
         ". Use the same settings to continue it, or a new folder to start again")
  }

  n_steps <- settings$n_steps
  if (n_steps != saved$settings$n_steps) {
    if (settings$n_chains > 1) {
      stop("`n_steps` can only be changed for a saved run with one chain")
    }
    if (n_steps < saved$step) {
      stop(sprintf("%d steps are already saved, so `n_steps` must be at least %d",
                   saved$step, saved$step))
    }
  }

  versions <- package_versions()
  differs <- names(versions)[versions != saved$package_versions[names(versions)]]
  if (length(differs) > 0) {
    warning("Continuing a run that was started with different versions of: ",
            paste(differs, collapse = ", "),
            ". The result may differ from an uninterrupted run", call. = FALSE)
  }
  saved
}

# mcstate only makes the random state of the first particle public. All of them
# are needed to continue exactly.
filter_random_state <- function(filter) {
  model <- filter$.__enclos_env__$private$last_model[[1]]
  if (is.null(model) || !is.function(model$rng_state)) {
    stop("Can't save progress with this version of mcstate")
  }
  model$rng_state()
}

filter_with_random_state <- function(filter, seed) {
  inputs <- filter$inputs()
  mcstate::particle_filter$new(
    data = inputs$data, model = inputs$model, n_particles = inputs$n_particles,
    compare = inputs$compare, index = inputs$index, initial = inputs$initial,
    constant_log_likelihood = inputs$constant_log_likelihood,
    n_threads = inputs$n_threads, seed = seed,
    stochastic_schedule = inputs$stochastic_schedule,
    ode_control = inputs$ode_control
  )
}

run_pmcmc_saving <- function(setup, start, settings, data, model_md5, saved = NULL) {
  dir <- settings$progress_dir
  n_steps <- settings$n_steps
  n_chains <- settings$n_chains
  keep_paths <- settings$save_trajectories
  rerun_every <- 50 # as in run_pmcmc()
  pars <- setup$parameters
  filter <- setup$filter
  session_start <- Sys.time()

  evaluate <- function(theta) {
    filter$run(pars$model(theta), keep_paths)
  }
  # mcstate draws a particle even when its path is not kept.
  draw_path <- function() {
    i <- sample.int(filter$n_particles, 1)
    if (!keep_paths) {
      return(NULL)
    }
    path <- filter$history(i)
    array(path, dim(path)[-2], list(rownames(path), NULL))
  }

  if (is.null(saved)) {
    dir.create(dir, showWarnings = FALSE, recursive = TRUE)
    if (!dir.exists(dir)) {
      stop("Could not create `progress_dir`: ", dir)
    }
    saved <- list(version = progress_version, data = data, model_md5 = model_md5,
                  package_versions = package_versions(), start = start,
                  started = session_start, seconds = 0, sessions = 0L,
                  chain = 1L, step = 0L, blocks = integer(n_chains))
    set.seed(settings$seed)
  } else {
    message(sprintf("Continuing from step %d of chain %d", saved$step, saved$chain))
    filter <- filter_with_random_state(filter, saved$filter_seed)
    assign(".Random.seed", saved$r_seed, envir = globalenv())
  }
  saved$settings <- settings
  saved$sessions <- saved$sessions + 1L
  seconds_before <- saved$seconds

  repeat {
    current <- saved$current
    if (saved$step == 0L && is.null(current)) {
      theta <- start[, saved$chain]
      current <- list(pars = theta, prior = pars$prior(theta))
      current$likelihood <- evaluate(theta)
      current$posterior <- current$prior + current$likelihood
      current$path <- draw_path()
    }

    while (saved$step < n_steps) {
      steps <- seq(saved$step + 1L, min(saved$step + settings$save_every, n_steps))
      block_pars <- block_probs <- block_paths <- vector("list", length(steps))
      for (k in seq_along(steps)) {
        if (stats::runif(1) < 1 / rerun_every) {
          current$likelihood <- evaluate(current$pars)
          current$posterior <- current$prior + current$likelihood
          current$path <- draw_path()
        }
        proposed <- pars$propose(current$pars)
        prior <- pars$prior(proposed)
        u <- stats::runif(1)
        likelihood <- evaluate(proposed)
        posterior <- prior + likelihood
        if (u < min(1, exp(posterior - current$posterior))) {
          current <- list(pars = proposed, prior = prior, likelihood = likelihood,
                          posterior = posterior)
          current$path <- draw_path()
        }
        block_pars[[k]] <- current$pars
        block_probs[[k]] <- c(log_prior = current$prior,
                              log_likelihood = current$likelihood,
                              log_posterior = current$posterior)
        block_paths[[k]] <- current$path
      }

      # The block is saved before the progress file that refers to it. If a run
      # stops between the two, the block is simply written again.
      block <- saved$blocks[saved$chain] + 1L
      save_rds_safely(list(pars = do.call(rbind, block_pars),
                           probabilities = do.call(rbind, block_probs),
                           paths = if (keep_paths) simplify2array(block_paths)),
                      progress_block_path(dir, saved$chain, block))
      saved$blocks[saved$chain] <- block
      saved$step <- as.integer(steps[length(steps)])
      saved$current <- current
      saved$r_seed <- get(".Random.seed", envir = globalenv())
      saved$filter_seed <- filter_random_state(filter)
      saved$seconds <- seconds_before +
        as.numeric(difftime(Sys.time(), session_start, units = "secs"))
      save_rds_safely(saved, progress_state_path(dir))
      message(sprintf("Chain %d of %d: %d of %d steps saved", saved$chain,
                      n_chains, saved$step, n_steps))
    }

    if (saved$chain == n_chains) {
      break
    }
    saved$chain <- saved$chain + 1L
    saved$step <- 0L
    saved["current"] <- list(NULL)
  }

  c(collect_progress(dir, saved, filter, keep_paths),
    list(seconds = saved$seconds, sessions = saved$sessions,
         started = saved$started))
}

collect_progress <- function(dir, saved, filter, keep_paths) {
  chain <- rep(seq_along(saved$blocks), saved$blocks)
  block <- sequence(saved$blocks)
  blocks <- lapply(seq_along(chain), function(i) {
    readRDS(progress_block_path(dir, chain[i], block[i]))
  })
  rows <- vapply(blocks, function(x) nrow(x$pars), integer(1))

  trajectories <- NULL
  if (keep_paths) {
    first <- blocks[[1]]$paths
    # Stored as value, time, step; mcstate returns value, step, time.
    state <- array(unlist(lapply(blocks, `[[`, "paths"), use.names = FALSE),
                   c(dim(first)[1:2], sum(rows)))
    state <- aperm(state, c(1, 3, 2))
    rownames(state) <- rownames(first)
    times <- attr(filter$inputs()$data, "times")
    trajectories <- list(time = c(times[[1]], times[, 2]), state = state)
  }
  list(pars = do.call(rbind, lapply(blocks, `[[`, "pars")),
       probabilities = do.call(rbind, lapply(blocks, `[[`, "probabilities")),
       trajectories = trajectories,
       chain = rep(chain, rows))
}
