# Next steps

Internal working notes. Last updated 2026-12-25.

## Where the package stands

x13r compiles the Census X-13ARIMA-SEATS source (Version 1.1, Build 62) and
runs it through `x13_run()`. `tools/import-x13-source.R` downloads the source,
applies the patches that this takes, and describes each one in its header.

The tests cover three fixtures: AirPassengers, PIM-PF (IBGE table 8888), and
monthly entries at Paulista station on Line 4 (`metrosp`). For all three, the
s11 table is byte-identical to `seasonal::seas()` output. An invalid spec
raises an `x13r_error`.

Each run is self-contained:

- `src/Makevars` links the Fortran into a program, `x13as`, and
  `src/install.libs.R` installs it in the package's `bin` directory. The shared
  library holds only the C code that starts it.
- `x13_run()` starts `x13as` in a new process for each run, with `posix_spawn()`
  on Unix and `system2()` on Windows. A new process has no state from earlier
  runs, a crash cannot end R, and X-13 cannot pick up the BLAS and LAPACK
  routines that R loads.
- `src/x13r_main.f` reports the result in the exit status: 3 for a complete
  run, 4 for a failure, and 5 if SEATS found no valid decomposition. Any other
  status raises `x13r_crash`, including 0, because a Fortran `STOP` exits
  with 0.
- Output goes to a new temporary directory, and `x13_run()` returns its path.
  What X-13 prints goes to `<output>.console`.

A PIM-PF run takes about 0.43 s, against 1.15 s before the `ddot.f` patch and
about 1.2 s through seasonal. Automatic model search still dominates the run
time.

## Known problems

- X-13 drops non-ASCII characters from spec files, so a data file path with
  accents fails. Spec lines longer than 133 characters also fail, which limits
  the length of data file paths.
- An interrupt sent only to R, as some IDEs do, waits until X-13 finishes.
  There is no timeout.
- X-13 results depend on how the Fortran is compiled. Built at `-O0`, the
  PIM-PF s11 table differs from the `-O2` build by up to 3%, because small
  floating-point differences flip X-13's discrete choices. `src/Makevars`
  pins `-O2` with a GNU make pattern rule. The compiler version and the chip
  matter too: the official x13binary programs for Intel and Apple Silicon
  differ by about as much on PIM-PF. The stored fixtures come from Apple
  Silicon, so the PIM-PF test can fail on x86-64.
- `R CMD check` reports three warnings: non-portable `PKG_FFLAGS`,
  non-standard file extensions in `src/`, and a clang header warning from the
  local toolchain.
- The fixtures come from seasonal with x13binary, which still runs Build 61.
  The s11 tables are byte-identical under Build 62, but a later x13binary
  or Census build could differ.

## Next steps, in order

1. Add macOS to the GitHub Actions `R CMD check`, which runs on Linux and
   Windows and fails on errors only. Then rename the include files to a
   standard extension in the import script, and find out which files
   actually need `-fallow-argument-mismatch`. Compare each platform's
   fixture output with the `seasonal` binary on the same platform, and
   decide which tolerance the tests should use.
2. Design the user-facing interface in a separate planning round. The
   priorities are setting regressors (trading days, Easter, Carnival,
   user-defined series), setting outliers by date and type, and replacing
   seasonal's list-of-specs syntax. Output should come back as tidy data
   frames instead of files.
3. Add fixtures for a quarterly series, an X-11 spec, a user-defined
   regressor, and a series where SEATS fails.
4. Publish to the EKIO r-universe once CI passes.
5. For batches of many series, run several X-13 processes at once.

## Out of scope

X-11 adjusts only monthly and quarterly series, and SEATS also accepts some
lower frequencies. Neither handles daily data. Daily series, such as the
`metrosp` station entries, need a different method, for example MSTL or
`rjd3highfreq`.

The package uses the Census ASCII source. seasonal uses the HTML build, which
differs only in the format of the main `.out` file.
