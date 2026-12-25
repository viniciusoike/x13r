#' Run X-13ARIMA-SEATS on a spec file
#'
#' Runs the X-13ARIMA-SEATS program inside the R process. X-13 reads
#' `<spec>.spc` and writes its output files to a new temporary directory, so
#' each run starts clean and the spec's own directory does not change.
#'
#' Relative paths inside the spec file refer to the R working directory.
#'
#' X-13 expects to start in a new process, so the package reloads its shared
#' library before each run to clear the memory of the previous one. Run one
#' series at a time in each R process.
#'
#' @section Errors:
#' When X-13 fails, `x13_run()` raises an error of class `x13r_error` with the
#' reasons that X-13 gave. Its `output` field holds the path of the output
#' files. Some conditions have their own class, which inherits from
#' `x13r_error`:
#'
#' * `x13r_no_adjustment`: SEATS could not decompose the series, so X-13
#'   finished without a seasonal adjustment.
#' * `x13r_path_too_long`: a path or flag is longer than X-13 accepts, so it
#'   did not start. The error has no `output` field.
#' * `x13r_load_failed`: the package could not reload its shared library, so
#'   X-13 did not start. The error has no `output` field.
#'
#' A few internal X-13 failures still end the R session.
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
  args <- c(paste0(output, ".console"), spec, flags, "-o", output)
  status <- .Call(fresh_x13_routine(), args)

  if (status == 1) {
    cli::cli_abort(
      c("X-13 failed to process {.file {spc_file}}.", x13_reasons(output)),
      class = "x13r_error",
      output = output
    )
  }

  if (status == 2) {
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

  output
}

# Fresh state ------------------------------------------------------------------

# X-13 is written as a program that runs once: it expects its static memory
# to start zeroed, and a second run would see values left by the first.
# Reloading the shared library restores the memory of a new process. The
# routine must be looked up after each reload, because its address can change.
#
# The path comes from the namespace, which still has it when an earlier reload
# failed and left the library unloaded.
fresh_x13_routine <- function(call = rlang::caller_env()) {
  path <- getNamespaceInfo("x13r", "DLLs")[["x13r"]][["path"]]
  if (is_x13_loaded()) {
    dyn.unload(path)
  }
  dll <- tryCatch(
    dyn.load(path),
    error = function(cnd) {
      cli::cli_abort(
        c(
          "Could not reload the X-13 library {.file {path}}.",
          "i" = "Check that x13r is still installed there, then try again."
        ),
        class = c("x13r_load_failed", "x13r_error"),
        call = call,
        parent = cnd
      )
    }
  )
  getNativeSymbolInfo("x13r_run", dll)
}

is_x13_loaded <- function() {
  "x13r" %in% names(getLoadedDLLs())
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
