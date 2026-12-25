# x13r

x13r runs the U.S. Census Bureau's
[X-13ARIMA-SEATS](https://www.census.gov/data/software/x13as.html) seasonal
adjustment program (Version 1.1, Build 62) from R. The package compiles the
Census Fortran source when it is installed, so there is nothing else to
download. Each run gets its own process, so runs do not affect each other. When
X-13 rejects a spec or crashes, the reason comes back as an R error.

The package is experimental and exports no functions yet. Its internal
function `x13_run()` runs an X-13 spec file, writes the usual X-13 output files
to a temporary directory, and returns their path.

## Installation

``` r
# install.packages("pak")
pak::pak("viniciusoike/x13r")
```

Building from source requires a C compiler, gfortran, and GNU make. On macOS,
the Xcode command line tools provide the C compiler and make, and gfortran
comes from <https://mac.r-project.org/tools/>. On x86-64 Windows, Rtools
provides all three.

## Example

``` r
spec <- file.path(tempdir(), "air")

writeLines(c(
  "series{",
  "  start = 1949.01",
  "  period = 12",
  "  data = (", strwrap(paste(AirPassengers, collapse = " "), width = 70), "  )",
  "}",
  "transform{ function = auto }",
  "regression{ aictest = (td easter) }",
  "outlier{ }",
  "automdl{ }",
  "x11{ save = (d11) }"
), paste0(spec, ".spc"))

output <- x13r:::x13_run(spec)

adjusted <- read.table(paste0(output, ".d11"), skip = 2, col.names = c("date", "value"))
head(adjusted, 3)
#>     date    value
#> 1 194901 121.7202
#> 2 194902 124.5235
#> 3 194903 125.3989
```

The messages that X-13 prints are in `<output>.console`.

## Limitations

- X-11 adjusts only monthly and quarterly series. SEATS also accepts some
  lower frequencies, such as bimonthly and half-yearly series.
- x13r cannot run in webR, which has no way to start another process.

## Relation to seasonal

[seasonal](https://github.com/christophsax/seasonal) and
[x13binary](https://github.com/x13org/x13binary) run the same Census program.
The x13r tests check that the final seasonally
adjusted series matches `seasonal::seas()` for several monthly series.

## License

The X-13ARIMA-SEATS Fortran source in `src/` is U.S. Government work
distributed under the Census Bureau's terms. The rest of the package is MIT.
See [LICENSE](LICENSE) and [inst/COPYRIGHTS](inst/COPYRIGHTS).
