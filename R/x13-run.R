#' Run X-13ARIMA-SEATS on a spec file
#'
#' Runs the X-13ARIMA-SEATS program in a new process and waits for it. X-13
#' reads `<spec>.spc` and writes its output files to a new temporary directory,
#' so runs do not affect each other and the spec's own directory does not
#' change.
#'
#' Relative paths inside the spec file refer to the R working directory.
#'
#' @section Errors:
#' When X-13 fails, `x13_run()` raises an error of class `x13r_error` with the
#' reasons that X-13 gave. Its `output` field holds the path of the output
#' files. Some conditions have their own class, which inherits from
#' `x13r_error`:
#'
#' * `x13r_no_adjustment`: SEATS could not decompose the series, so X-13
#'   finished without a seasonal adjustment.
#' * `x13r_crash`: X-13 stopped before it finished, so the output files may be
#'   incomplete.
#' * `x13r_path_too_long`: a path or flag is longer than X-13 accepts, so it
#'   did not start. The error has no `output` field.
#' * `x13r_start_failed`: the system could not start X-13. The error has no
#'   `output` field.
#'
#' @param spec Path to the spec file, without the `.spc` extension. The
#'   normalized path can have at most 500 bytes.
#' @param flags Command-line flags passed to X-13. The default matches
#'   `seasonal::seas()`: `-n` skips the printed tables and `-s` writes the
#'   diagnostics summary.
#'
#' @return The path of the output files, without an extension. Table `d11`,
#'   for example, is in `<output>.d11`, and the messages that X-13 prints are
#'   in `<output>.console`. The files are deleted when the R session ends.
#' @keywords internal
x13_run <- function(spec, flags = c("-n", "-s")) {
  spec <- normalizePath(spec, mustWork = FALSE)
  spc_file <- paste0(spec, ".spc")
  output_dir <- tempfile("x13r-")
  output <- file.path(output_dir, basename(spec))

  check_path_length(c(spec, flags), x13_max_arg_bytes)
  check_path_length(output, x13_max_output_bytes)

  if (!file.exists(spc_file)) {
    cli::cli_abort("Spec file {.file {spc_file}} does not exist.")
  }

  dir.create(output_dir)
  console <- paste0(output, ".console")
  status <- run_program(x13_program(), c(spec, flags, "-o", output), console)

  if (status == x13_failed) {
    cli::cli_abort(
      c("X-13 failed to process {.file {spc_file}}.", x13_reasons(output)),
      class = "x13r_error",
      output = output
    )
  }

  if (status == x13_no_adjustment) {
    cli::cli_abort(
      c(
        "X-13 produced no seasonal adjustment for {.file {spc_file}}.",
        "x" = "SEATS found no valid decomposition for the ARIMA model.",
        "i" = "Try another model, or set {.code noadmiss = yes} in the seats spec for an approximation."
      ),
      class = c("x13r_no_adjustment", "x13r_error"),
      output = output
    )
  }

  if (status != x13_finished) {
    cli::cli_abort(
      c(
        "X-13 crashed on {.file {spc_file}}.",
        "x" = "{crash_reason(status, console)}"
      ),
      class = c("x13r_crash", "x13r_error"),
      output = output
    )
  }

  output
}

# The X-13 program -------------------------------------------------------------

# X-13 is written as a program that runs once: it expects its static memory
# to start zeroed, and some errors end the process. Every run therefore gets
# a new process.

# Exit statuses set by src/x13r_main.f. Any other status is a crash.
x13_finished <- 3L
x13_failed <- 4L
x13_no_adjustment <- 5L

# The program is in bin/ of the installed package, or in src/ after
# devtools::load_all().
x13_program <- function() {
  name <- if (.Platform$OS.type == "windows") "x13as.exe" else "x13as"
  programs <- file.path(
    getNamespaceInfo("x13r", "path"),
    c("bin", "src"),
    name
  )
  c(programs[file.exists(programs)], programs)[1]
}

# Runs `program`, waits for it, and returns its exit status, or minus the
# signal number if a signal ended it. What it prints goes to the file
# `console`. system2() also works on Unix, but the shell that it starts adds
# about 2 ms to each run.
run_program <- function(program, args, console, call = rlang::caller_env()) {
  start_failed <- function(reason) {
    cli::cli_abort(
      c(
        "Could not start the X-13 program {.file {program}}.",
        "x" = "{reason}",
        "i" = "Reinstalling x13r restores the program if it is missing."
      ),
      class = c("x13r_start_failed", "x13r_error"),
      call = call
    )
  }

  status <- tryCatch(
    if (.Platform$OS.type == "windows") {
      args <- shQuote(args, type = "cmd")
      system2(program, args, stdout = console, stderr = console)
    } else {
      .Call(x13r_run, program, args, console)
    },
    # system2() warns if the program cannot start, but not about its status.
    warning = function(cnd) start_failed(conditionMessage(cnd)),
    error = function(cnd) start_failed(conditionMessage(cnd))
  )

  # Some systems report a program that cannot start only through this status.
  if (status == 127) {
    start_failed("The system could not run it.")
  }
  status
}

# The Fortran runtime prints a message for most crashes.
crash_reason <- function(status, console) {
  pattern <- "^(Fortran runtime error|Program received signal|(ERROR )?STOP)"
  reason <- grep(
    pattern,
    trimws(readLines(console, warn = FALSE)),
    value = TRUE,
    useBytes = TRUE
  )

  if (length(reason) > 0) {
    reason[1]
  } else if (status < 0 && .Platform$OS.type == "unix") {
    paste("Signal", -status, "ended it.")
  } else {
    paste("It ended with exit status", paste0(status, "."))
  }
}

# Path limits ------------------------------------------------------------------

# X-13 stores each argument in a 512-character buffer (PFILCR in stdio.i)
# and appends extensions such as ".spc" to the spec path in place. SEATS
# copies the output path and a four-character extension into a 180-character
# buffer (analts.f). Longer paths would be truncated, so reject them.
x13_max_arg_bytes <- 500L
x13_max_output_bytes <- 176L

check_path_length <- function(paths, max_bytes, call = rlang::caller_env()) {
  too_long <- paths[nchar(paths, type = "bytes") > max_bytes]
  if (length(too_long) > 0) {
    cli::cli_abort(
      c(
        "X-13 accepts at most {max_bytes} bytes here.",
        "x" = "{.val {too_long}} {?is/are} too long."
      ),
      class = c("x13r_path_too_long", "x13r_error"),
      call = call
    )
  }
}

# Error messages ---------------------------------------------------------------

# Returns the reasons X-13 gave for a failed run, named for cli::cli_abort()
# bullets. X-13 writes most errors to both the console and `<output>.err`, and
# some to only one of them. A few carry no ERROR label, so fall back to all of
# `<output>.err`.
x13_reasons <- function(output) {
  err <- read_messages(paste0(output, ".err"))
  console <- read_messages(paste0(output, ".console"))

  errors <- grep("^ERROR", err, value = TRUE)
  printed <- grep("^ERROR", console, value = TRUE)
  # Console messages can run into the progress message that follows them.
  repeated <- vapply(
    printed,
    function(x) any(startsWith(x, errors)),
    logical(1)
  )
  reasons <- unique(c(printed[!repeated], errors))
  if (length(reasons) == 0) {
    reasons <- grep(
      "^Error messages generated",
      err,
      value = TRUE,
      invert = TRUE
    )
  }

  reasons <- gsub("([{}])", "\\1\\1", reasons)
  rlang::set_names(reasons, rep("x", length(reasons)))
}

# Splits an X-13 text file into messages. A message starts at a blank line or
# at an ERROR label and runs until the next one.
read_messages <- function(path) {
  if (!file.exists(path)) {
    return(character())
  }

  lines <- trimws(readLines(path, warn = FALSE))
  starts <- lines == "" | grepl("^ERROR", lines)
  messages <- tapply(lines, cumsum(starts), paste, collapse = " ")
  messages <- gsub("\\s+", " ", trimws(messages))
  unname(messages[messages != ""])
}
