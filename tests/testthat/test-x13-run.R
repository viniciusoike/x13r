fixtures <- c("airpassengers", "pimpf", "metrosp-paulista")

fixed_arima <- c(
  "transform{ function = log }",
  "arima{ model = (3 1 3)(1 1 1) }",
  "seats{ noadmiss = yes save = (s11) }"
)

# Results ----------------------------------------------------------------------

test_that("in-process X-13 matches the seasonal binary", {
  for (name in fixtures) {
    output <- x13_run(local_fixture(name))

    expect_equal(
      read_x13_table(paste0(output, ".s11")),
      expected_s11(name),
      tolerance = 1e-8,
      label = name
    )
  }
})

test_that("the adjusted series does not depend on the previous run", {
  spec <- local_spec(
    "transform{ function = auto }",
    "regression{ aictest = (td easter) }",
    "outlier{ types = all }",
    "automdl{ }",
    "seats{ noadmiss = yes save = (s11) }"
  )

  x13_run(local_fixture("airpassengers"))
  after_automatic <- read_x13_table(paste0(x13_run(spec), ".s11"))

  x13_run(local_spec(fixed_arima))
  after_fixed <- read_x13_table(paste0(x13_run(spec), ".s11"))

  expect_identical(after_fixed, after_automatic)
})

test_that("diagnostics do not carry over from another series", {
  # SEATS computes no Durbin-Watson or Friedman statistic for this series, so
  # a leftover value from the previous run would show up in the diagnostics.
  noise <- withr::with_seed(
    1,
    ts(100 + rnorm(120), start = c(2000, 1), frequency = 12)
  )
  spec <- local_spec(
    "transform{ function = none }",
    "arima{ model = (0 0 0) }",
    "seats{ noadmiss = yes save = (s11) }",
    x = noise
  )

  x13_run(local_fixture("airpassengers"))
  after_air <- read_diagnostics(x13_run(spec))
  x13_run(local_fixture("metrosp-paulista"))
  after_metro <- read_diagnostics(x13_run(spec))

  expect_identical(after_air, after_metro)
})

test_that("the forecast spec can append forecasts to saved tables", {
  output <- x13_run(local_spec(
    "transform{ function = log }",
    "arima{ model = (0 1 1)(0 1 1) }",
    "forecast{ maxlead = 12 appendfcst = yes }",
    "x11{ save = (d10) }"
  ))

  # 144 observations plus 12 forecasts
  expect_length(read_x13_table(paste0(output, ".d10")), 156)
})

test_that("a sliding spans run does not change later results", {
  adjust_nottem <- function() {
    output <- x13_run(local_spec(
      "transform{ function = auto }",
      "regression{ aictest = (td easter) }",
      "outlier{ }",
      "automdl{ }",
      "x11{ save = (d11) }",
      x = nottem
    ))
    read_x13_table(paste0(output, ".d11"))
  }

  before <- adjust_nottem()
  x13_run(local_spec(
    "transform{ function = auto }",
    "arima{ model = (0 1 1)(0 1 1) }",
    "slidingspans{ }",
    "x11{ save = (d11) }"
  ))

  expect_identical(adjust_nottem(), before)
})

# Files ------------------------------------------------------------------------

test_that("each run writes to its own directory and leaves the spec's alone", {
  spec <- local_fixture("airpassengers")
  before <- list.files(dirname(spec))

  first <- x13_run(spec)
  second <- x13_run(spec)

  expect_false(dirname(first) == dirname(second))
  expect_true(file.exists(paste0(first, ".s11")))
  expect_true(file.exists(paste0(second, ".s11")))
  expect_setequal(list.files(dirname(spec)), before)
})

test_that("output files are complete when the run returns", {
  output <- x13_run(local_spec(
    "transform{ function = log }",
    "automdl{ savelog = automodel }",
    "x11{ save = (d11) }"
  ))

  expect_match(
    readLines(paste0(output, ".log")),
    "Automatic model",
    all = FALSE
  )
  expect_match(
    readLines(paste0(output, ".console")),
    "Execution complete",
    all = FALSE
  )
})

test_that("a long spec path leaves no stray files", {
  parent <- withr::local_tempdir()
  run_dir <- file.path(parent, strrep("a", 100), strrep("b", 80))
  dir.create(run_dir, recursive = TRUE)
  spec <- file.path(run_dir, "long")
  file.copy(paste0(local_spec(fixed_arima), ".spc"), paste0(spec, ".spc"))

  output <- x13_run(spec)

  expect_true(file.exists(paste0(output, ".s11")))
  expect_identical(basename(list.files(parent, recursive = TRUE)), "long.spc")
})

test_that("a failed run writes nothing to the working directory", {
  spec <- local_fixture("airpassengers")
  withr::local_dir(withr::local_tempdir())

  x13_run(spec)
  expect_error(x13_run(spec, flags = c("-n", "-s", "-z")), class = "x13r_error")

  # X-13 keeps parsing, and writing messages, after a line that is too long.
  long_line <- local_spec(paste0("# ", strrep("x", 200)))
  expect_error(x13_run(long_line), class = "x13r_error")

  expect_identical(list.files(), character())
})

test_that("X-13 prints nothing to the process stdout", {
  skip_if_not_installed_x13r()

  spec <- local_fixture("airpassengers")
  out <- run_in_new_session(
    dirname(system.file(package = "x13r")),
    sprintf("invisible(x13r:::x13_run(%s))", deparse(spec)),
    "writeLines('done')"
  )

  expect_identical(tail(out, 1), "done")
  expect_no_match(out, "X-13ARIMA-SEATS|Execution")
})

# Reloading --------------------------------------------------------------------

test_that("runs work again after the shared library could not be reloaded", {
  skip_if_not_installed_x13r()
  skip_on_os("windows") # a loaded library cannot be renamed there

  lib <- withr::local_tempdir()
  file.copy(system.file(package = "x13r"), lib, recursive = TRUE)
  out <- run_in_new_session(
    lib,
    sprintf("spec <- %s", deparse(local_fixture("airpassengers"))),
    "adjusts <- function() {",
    "  file.exists(paste0(x13r:::x13_run(spec), '.s11'))",
    "}",
    "library_file <- getLoadedDLLs()[['x13r']][['path']]",
    "hidden <- paste0(library_file, '.hidden')",
    "stopifnot(file.rename(library_file, hidden))",
    "err <- tryCatch(x13r:::x13_run(spec), error = identity)",
    "writeLines(paste('class:', class(err)[1]))",
    "options(warn = 2)",
    "unloadNamespace('x13r')",
    "writeLines('unloaded')",
    "stopifnot(file.rename(hidden, library_file))",
    "loadNamespace('x13r', lib.loc = lib)",
    "writeLines(paste('after loading again:', adjusts()))",
    "file.rename(library_file, hidden)",
    "try(x13r:::x13_run(spec), silent = TRUE)",
    "file.rename(hidden, library_file)",
    "writeLines(paste('after retrying:', adjusts()))"
  )

  expect_contains(
    out,
    c(
      "class: x13r_load_failed",
      "unloaded",
      "after loading again: TRUE",
      "after retrying: TRUE"
    )
  )
})

test_that("X-13 refuses to run on the memory of an earlier run", {
  spec <- local_fixture("airpassengers")
  output <- x13_run(spec)

  # Call the routine as x13_run() does, but without reloading the library.
  routine <- getNativeSymbolInfo("x13r_run", getLoadedDLLs()[["x13r"]])
  args <- c(paste0(output, ".console"), spec, "-n", "-s", "-o", output)
  expect_error(.Call(routine, args), "state of an earlier run")

  expect_true(file.exists(paste0(x13_run(spec), ".s11")))
})

# Errors -----------------------------------------------------------------------

test_that("an invalid spec raises an R error and keeps the session alive", {
  spec <- local_fixture("airpassengers")
  writeLines(c("series{", "  bogus = 1", "}"), paste0(spec, ".spc"))

  err <- expect_error(
    x13_run(spec),
    "\"bogus\" not found",
    class = "x13r_error"
  )
  expect_match(readLines(paste0(err$output, ".err")), "bogus", all = FALSE)

  output <- x13_run(local_fixture("airpassengers"))
  expect_equal(
    read_x13_table(paste0(output, ".s11")),
    expected_s11("airpassengers"),
    tolerance = 1e-8
  )
})

test_that("a run that produces no seasonal adjustment is an error", {
  spec <- local_spec(
    "transform{ function = log }",
    "arima{ model = (2 1 3)(1 1 0) }",
    "seats{ save = (s11) }"
  )

  err <- expect_error(x13_run(spec), "noadmiss", class = "x13r_no_adjustment")
  expect_true(file.exists(paste0(err$output, ".udg")))
})

test_that("a spec that asks for no seasonal adjustment succeeds", {
  output <- x13_run(local_spec(
    "transform{ function = log }",
    "arima{ model = (0 1 1)(0 1 1) }",
    "forecast{ maxlead = 12 save = (fct) }"
  ))

  expect_true(file.exists(paste0(output, ".fct")))
})

test_that("errors give the reason even when X-13 only prints it", {
  spec <- local_fixture("airpassengers")
  expect_error(
    x13_run(spec, flags = "-z"),
    "-z not defined",
    class = "x13r_error"
  )

  long_line <- local_spec(paste0("# ", strrep("x", 200)))
  expect_error(x13_run(long_line), "longer than limit", class = "x13r_error")
})

test_that("errors give the reason when X-13 does not label it as an error", {
  spec <- local_spec(
    "transform{ function = log }",
    "arima{ model = (4 1 1)(0 1 1) }",
    "seats{ }"
  )

  expect_error(x13_run(spec), "cannot process more than", class = "x13r_error")
})

test_that("errors include the lines that continue an X-13 message", {
  spec <- local_spec("automdl{ }", x = window(AirPassengers, end = c(1950, 6)))

  expect_error(x13_run(spec), "3 complete years", class = "x13r_error")
})

test_that("errors give each reason once, without progress messages", {
  spec <- local_spec("automdl{ }", x = window(AirPassengers, end = c(1950, 6)))

  err <- expect_error(x13_run(spec), class = "x13r_error")
  expect_length(grep("Series to be modelled", err$body), 1)
  expect_no_match(err$body, "Storing")
})

test_that("an error does not repeat the reason of an earlier run", {
  spec <- local_fixture("airpassengers")
  good <- readLines(paste0(spec, ".spc"))
  writeLines(c("series{", "  bogus = 1", "}"), paste0(spec, ".spc"))
  expect_error(x13_run(spec), "bogus")

  writeLines(good, paste0(spec, ".spc"))
  err <- expect_error(x13_run(spec, flags = "-z"), class = "x13r_error")
  expect_no_match(conditionMessage(err), "bogus")
})

test_that("paths too long for X-13 are rejected before the run", {
  spec <- file.path(tempdir(), strrep("a", 600), "iofile")
  expect_error(x13_run(spec), class = "x13r_path_too_long")

  spec <- local_fixture("airpassengers")
  expect_error(
    x13_run(spec, flags = strrep("-", 600)),
    class = "x13r_path_too_long"
  )

  # The spec path fits, but the output path would not.
  spec <- file.path(withr::local_tempdir(), strrep("a", 180))
  file.create(paste0(spec, ".spc"))
  expect_error(x13_run(spec), class = "x13r_path_too_long")
})
