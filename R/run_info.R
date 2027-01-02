# Recording what was run, so that a result can be checked and repeated.

package_versions <- function() {
  packages <- c("anatembea", "mcstate", "dust", "odin.dust", "odin")
  versions <- vapply(packages, function(package) {
    description <- utils::packageDescription(package)
    commit <- description$RemoteSha
    paste0(description$Version,
           if (!is.null(commit) && nchar(commit) >= 7) {
             paste0(" (", substr(commit, 1, 7), ")")
           })
  }, character(1))
  c(R = as.character(getRversion()), versions)
}

stochastic_model_path <- function(mosquito_model) {
  suffix <- if (mosquito_model == "corrected") "_corrected.R" else ".R"
  system.file("odin", paste0("odinmodelmatchedstoch_mozemerg", suffix),
              package = "anatembea", mustWork = TRUE)
}

# Windows and Linux end lines differently, so the same file can have different
# checksums. Writing the lines in one way first avoids that.
text_md5 <- function(lines) {
  path <- tempfile()
  on.exit(unlink(path))
  connection <- file(path, "wb")
  writeLines(lines, connection, sep = "\n")
  close(connection)
  unname(tools::md5sum(path))
}

# A checksum and totals identify the data without copying it into the result.
describe_data <- function(data) {
  data <- Filter(Negate(is.null), data)
  lapply(data, function(x) {
    x <- as.data.frame(x)
    lines <- utils::capture.output(utils::write.csv(x, row.names = FALSE))
    list(md5 = text_md5(lines),
         rows = nrow(x),
         first_month = format(zoo::as.yearmon(min(zoo::as.Date(zoo::as.yearmon(x$month)))), "%Y-%m"),
         last_month = format(zoo::as.yearmon(max(zoo::as.Date(zoo::as.yearmon(x$month)))), "%Y-%m"),
         tested = sum(x$tested, na.rm = TRUE),
         positive = sum(x$positive, na.rm = TRUE))
  })
}

# Months in which at least one person was tested.
months_with_tests <- function(data) {
  tested <- grep("^tested", names(data), value = TRUE)
  any_tested <- rowSums(as.data.frame(data)[tested] > 0, na.rm = TRUE) > 0
  sort(unique(format(zoo::as.yearmon(data$month[any_tested]), "%Y-%m")))
}

# Evaluate code from a fixed seed without changing the caller's random numbers.
with_fixed_seed <- function(seed, code) {
  old <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (is.null(old)) {
      rm(".Random.seed", envir = globalenv())
    } else {
      assign(".Random.seed", old, envir = globalenv())
    }
  })
  set.seed(seed)
  force(code)
}

log_init_EIR_range <- log(c(1e-3, 500))

# Draw a starting point for each chain from the priors. Parameters are in rows,
# in the order used by mcstate, and chains are in columns.
draw_starting_values <- function(n_chains, initial) {
  start <- vapply(seq_len(n_chains), function(chain) {
    volatility <- rgamma(1, shape = 3.4, rate = 3.1)
    if (initial != "fitted") {
      return(c(NA, volatility))
    }
    repeat {
      log_init_EIR <- rnorm(1, mean = log(10), sd = 1)
      if (log_init_EIR > log_init_EIR_range[1] && log_init_EIR < log_init_EIR_range[2]) {
        break
      }
    }
    c(log_init_EIR, volatility)
  }, numeric(2))
  rownames(start) <- c("log_init_EIR", "volatility")
  if (initial != "fitted") {
    start <- start["volatility", , drop = FALSE]
  }
  start
}
