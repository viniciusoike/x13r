fixtures <- c("airpassengers", "pimpf", "metrosp-paulista")

fixed_arima <- c(
  "transform{ function = log }",
  "arima{ model = (3 1 3)(1 1 1) }",
  "seats{ noadmiss = yes save = (s11) }"
)

# Results ----------------------------------------------------------------------

test_that("X-13 matches the seasonal binary", {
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

test_that("the spec path can contain spaces", {
  run_dir <- file.path(withr::local_tempdir(), "a folder")
  dir.create(run_dir)
  spec <- file.path(run_dir, "my spec")
  file.copy(paste0(local_spec(fixed_arima), ".spc"), paste0(spec, ".spc"))

  expect_true(file.exists(paste0(x13_run(spec), ".s11")))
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

# Crashes ----------------------------------------------------------------------

test_that("a crash of X-13 raises an R error and keeps the session alive", {
  spec <- local_spec(
    "transform{ function = log }",
    "arima{ model = (0 1 1)(0 1 1) }",
    "x11{ save = (d11) }"
  )
  graphs <- withr::local_tempdir()
  flags <- c("-n", "-s", "-g", graphs)
  x13_run(spec, flags)

  # X-13 cannot replace read-only files, and the Fortran runtime ends it.
  files <- list.files(graphs, full.names = TRUE)
  Sys.chmod(files, "444")
  skip_if(file.access(files[1], 2) == 0, "this user can write to any file")

  err <- expect_error(
    x13_run(spec, flags),
    "Fortran runtime error",
    class = "x13r_crash"
  )
  expect_s3_class(err, "x13r_error")
  expect_true(file.exists(paste0(err$output, ".console")))

  expect_true(file.exists(paste0(x13_run(spec), ".d11")))
})

test_that("X-13 stopping early is a crash, whatever its exit status", {
  skip_on_os("windows")
  spec <- local_fixture("airpassengers")

  # A Fortran STOP exits with status 0.
  local_program(c("echo 'STOP function ABORTA' >&2", "exit 0"))
  expect_error(x13_run(spec), "STOP function ABORTA", class = "x13r_crash")

  local_program("exit 1")
  expect_error(x13_run(spec), "status 1", class = "x13r_crash")

  local_program("kill -SEGV $$")
  expect_error(x13_run(spec), "Signal 11", class = "x13r_crash")
})

test_that("an error says when the X-13 program cannot start", {
  spec <- local_fixture("airpassengers")

  local_mocked_bindings(x13_program = function() "no-such-program")
  expect_error(x13_run(spec), "no-such-program", class = "x13r_start_failed")

  skip_on_os("windows")
  local_program("exit 0", mode = "644")
  expect_error(x13_run(spec), class = "x13r_start_failed")

  # Some systems start a process and only then find that they cannot run it.
  local_program("exit 127")
  expect_error(x13_run(spec), class = "x13r_start_failed")
})

test_that("runs in parallel processes give the same results", {
  skip_on_os("windows") # mclapply() cannot fork there
  specs <- vapply(rep(fixtures, 2), local_fixture, "", env = environment())
  read_s11 <- function(spec) read_x13_table(paste0(x13_run(spec), ".s11"))

  expect_identical(
    parallel::mclapply(specs, read_s11, mc.cores = 2),
    lapply(specs, read_s11)
  )
})
