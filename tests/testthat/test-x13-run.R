fixtures <- c("airpassengers", "pimpf", "metrosp-paulista")

test_that("in-process X-13 matches the seasonal binary", {
  for (name in fixtures) {
    spec <- local_fixture(name)
    x13_run(spec)

    expect_equal(
      read_x13_table(paste0(spec, ".s11")),
      expected_s11(name),
      tolerance = 1e-8,
      label = name
    )
  }
})

test_that("repeated runs in one session give the same result", {
  run_s11 <- function(name) {
    spec <- local_fixture(name)
    x13_run(spec)
    read_x13_table(paste0(spec, ".s11"))
  }

  first <- run_s11("airpassengers")
  run_s11("pimpf")
  run_s11("metrosp-paulista")
  second <- run_s11("airpassengers")

  expect_identical(second, first)
})

test_that("an invalid spec raises an R error and keeps the session alive", {
  spec <- local_fixture("airpassengers")
  writeLines(c("series{", "  bogus = 1", "}"), paste0(spec, ".spc"))

  expect_error(x13_run(spec), class = "x13r_error")

  spec <- local_fixture("airpassengers")
  x13_run(spec)
  expect_equal(
    read_x13_table(paste0(spec, ".s11")),
    expected_s11("airpassengers"),
    tolerance = 1e-8
  )
})

test_that("paths too long for X-13 are rejected before the run", {
  spec <- file.path(tempdir(), strrep("a", 600), "iofile")
  expect_error(x13_run(spec), class = "x13r_path_too_long")

  spec <- local_fixture("airpassengers")
  expect_error(x13_run(spec, flags = strrep("-", 600)), class = "x13r_path_too_long")
})

test_that("the forecast spec can append forecasts to saved tables", {
  spec <- local_fixture("airpassengers")
  writeLines(
    c(
      "series{",
      "  start = 1949.01",
      "  period = 12",
      "  data = (",
      strwrap(paste(AirPassengers, collapse = " "), width = 70),
      "  )",
      "}",
      "transform{ function = log }",
      "arima{ model = (0 1 1)(0 1 1) }",
      "forecast{ maxlead = 12 appendfcst = yes }",
      "x11{ save = (d10) }"
    ),
    paste0(spec, ".spc")
  )
  x13_run(spec)

  # 144 observations plus 12 forecasts
  expect_length(read_x13_table(paste0(spec, ".d10")), 156)
})

# X-13 Build 61 kept state from history and sliding spans runs, which shifted
# later results. The first run below must come before any run with those specs.
test_that("a sliding spans run does not change later results", {
  run_d11 <- function(x, spec_lines) {
    spec <- local_fixture("airpassengers")
    writeLines(
      c(
        "series{",
        paste0("  start = ", start(x)[1], ".01"),
        "  period = 12",
        "  data = (",
        strwrap(paste(x, collapse = " "), width = 70),
        "  )",
        "}",
        "transform{ function = auto }",
        spec_lines,
        "x11{ save = (d11) }"
      ),
      paste0(spec, ".spc")
    )
    x13_run(spec)
    read_x13_table(paste0(spec, ".d11"))
  }
  adjust_nottem <- function() {
    run_d11(nottem, c("regression{ aictest = (td easter) }", "outlier{ }", "automdl{ }"))
  }

  before <- adjust_nottem()
  run_d11(AirPassengers, c("arima{ model = (0 1 1)(0 1 1) }", "slidingspans{ }"))

  expect_identical(adjust_nottem(), before)
})
