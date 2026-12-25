# Copies a fixture into a temporary directory, points its spec at the local
# data file, and returns the spec path without the .spc extension.
local_fixture <- function(name, env = parent.frame()) {
  run_dir <- withr::local_tempdir(.local_envir = env)
  src <- test_path("fixtures", name)

  file.copy(file.path(src, "iofile.dta"), run_dir)
  spc <- readLines(file.path(src, "iofile.spc"))
  spc <- sub("@DATA@", file.path(run_dir, "iofile.dta"), spc, fixed = TRUE)
  writeLines(spc, file.path(run_dir, "iofile.spc"))

  file.path(run_dir, "iofile")
}

# Writes a spec with an inline monthly series into a temporary directory and
# returns its path without the .spc extension. `...` holds the other specs.
local_spec <- function(..., x = AirPassengers, env = parent.frame()) {
  run_dir <- withr::local_tempdir(.local_envir = env)
  spec <- file.path(run_dir, "inline")
  writeLines(c(series_spec(x), ...), paste0(spec, ".spc"))
  spec
}

series_spec <- function(x) {
  c(
    "series{",
    sprintf("  start = %d.%02d", start(x)[1], start(x)[2]),
    "  period = 12",
    "  data = (",
    strwrap(
      paste(format(as.numeric(x), trim = TRUE), collapse = " "),
      width = 70
    ),
    "  )",
    "}"
  )
}

read_x13_table <- function(path) {
  tbl <- utils::read.table(path, skip = 2, col.names = c("date", "value"))
  tbl$value
}

# Reads the .udg diagnostics, without the lines that change on every run.
read_diagnostics <- function(output) {
  lines <- readLines(paste0(output, ".udg"))
  grep("^(date|time|srsfile):", lines, value = TRUE, invert = TRUE)
}

expected_s11 <- function(name) {
  read_x13_table(test_path("fixtures", name, "expected.s11"))
}
