# Next steps

Internal working notes. Last updated 2026-12-25.

## Where the package stands

x13r compiles the Census X-13ARIMA-SEATS source (Version 1.1, Build 62) and
runs it in-process through `x13_run()`. `tools/import-x13-source.R` downloads
the source, applies the patches that this takes, and describes each one in
its header.
`src/x13r_init.c` applies gfortran's `-std=legacy` runtime settings when the
package loads. Without them, libgfortran rejects some runtime format strings
in `ansub4.f` and ends the R process.

The tests cover three fixtures: AirPassengers, PIM-PF (IBGE table 8888), and
monthly entries at Paulista station on Line 4 (`metrosp`). For all three, the
s11 table is byte-identical to `seasonal::seas()` output. An invalid spec
raises an `x13r_error`.

Each run is self-contained:

- `fresh_x13_routine()` reloads the shared library before each run, which
  clears X-13's static memory. This takes about 3 ms. The C code stops with an
  error if the memory was not cleared, which can happen on platforms where
  unloading a library does nothing, such as musl Linux and possibly webR.
- Output goes to a new temporary directory, and `x13_run()` returns its path.
- Console output goes to unit 90, connected to `<output>.console`.
- `x13rrun()` in `x13r_glue.f` closes every unit that X-13 leaves open.
- A SEATS run that finds no valid decomposition raises `x13r_no_adjustment`.

A PIM-PF run takes about 0.43 s, against 1.15 s before the `ddot.f` patch and
about 1.2 s through seasonal. Automatic model search still dominates the run
time.

## Known problems

- X-13 drops non-ASCII characters from spec files, so a data file path with
  accents fails. Spec lines longer than 133 characters also fail, which limits
  the length of data file paths.
- Two paths still end the R process. `ABORTA` in `polynom.f` calls `STOP`
  when internal polynomial or string buffers overflow, and any gfortran
  runtime error exits the process.
- Global `COMMON` state makes concurrent runs in one process unsafe.
- X-13 results depend on how the Fortran is compiled. Built at `-O0`, the
  PIM-PF s11 table differs from the `-O2` build by up to 3%, because small
  floating-point differences flip X-13's discrete choices. `src/Makevars`
  pins `-O2` with a GNU make pattern rule. Other platforms and compilers
  can still differ, for example x86_64 without fused multiply-add, so the
  byte-identical fixture comparison may fail on CI runners.
- `R CMD check` reports four warnings: Fortran I/O and a `STOP` call (in
  `polynom.o`) in compiled code, non-portable `PKG_FFLAGS`, non-standard
  file extensions in `src/`, and a clang header warning from the local
  toolchain.
- The fixtures come from seasonal with x13binary, which still runs Build 61.
  The s11 tables are byte-identical under Build 62, but a later x13binary
  or Census build could differ.

## Next steps, in order

1. Handle the remaining exit paths. Inspect each `ABORTA` caller and decide
   whether it can return safely through `abend`. If it cannot, give
   `x13_run()` an option to run in a child process.
2. Add Windows and macOS to the GitHub Actions `R CMD check`, which runs on
   Linux and fails on errors only. On Windows, R stops during the tests
   without a message. Then rename the include files to a standard extension
   in the import script, and find out which files actually need
   `-fallow-argument-mismatch`. Compare each platform's fixture output with
   the `seasonal` binary on the same platform, and decide which tolerance
   the tests should use.
3. Design the user-facing interface in a separate planning round. The
   priorities are setting regressors (trading days, Easter, Carnival,
   user-defined series), setting outliers by date and type, and replacing
   seasonal's list-of-specs syntax. Output should come back as tidy data
   frames instead of files.
4. Add fixtures for a quarterly series, an X-11 spec, a user-defined
   regressor, and a series where SEATS fails.
5. Publish to the EKIO r-universe once CI passes, then test the webR build.
6. For batches of many series, run X-13 in separate worker processes
   (`mirai` or `callr`), because the global state rules out threads.

## Out of scope

X-11 adjusts only monthly and quarterly series, and SEATS also accepts some
lower frequencies. Neither handles daily data. Daily series, such as the
`metrosp` station entries, need a different method, for example MSTL or
`rjd3highfreq`.

The package uses the Census ASCII source. seasonal uses the HTML build, which
differs only in the format of the main `.out` file.
