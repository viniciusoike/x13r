# Imports the US Census Bureau X-13ARIMA-SEATS Fortran source into src/ and
# applies the patches that x13_run() needs. Rerun this script to move to a new
# Census build: update `x13_build` and check that every patch still applies.
#
# Patches:
# 1. aaamain.f: PROGRAM x12a becomes SUBROUTINE x13main(Ifail). Every STOP
#    becomes a RETURN, and Ifail reports the number of failed series, so the
#    main program in x13r_main.f can pass the result to R.
# 2. ddot.f: UNDERFLOW() skips its three logarithms when both factors are at
#    least 1e-150 in absolute value, because their product cannot underflow.
#    The check runs for every term of every dot product.
# 3. x11ari.f: after the main SEATS run, x13rsa() records whether SEATS
#    produced a seasonally adjusted series.
# 4. abend.f: a fatal error no longer closes every file. X-13 can go on
#    writing after one, and each write to a closed unit would create a fort.N
#    file in the working directory. The files close when the program ends.
#
# The script copies and patches the source in a staging directory. It
# replaces the vendored files in src/ only after every step succeeds, so a
# failed import leaves src/ untouched.

x13_build <- "v1-1-b62"
x13_url <- paste0(
  "https://www2.census.gov/software/x-13arima-seats/x13as/unix-linux/",
  "program-archives/x13as_asciisrc-",
  x13_build,
  ".tar.gz"
)

src_dir <- here::here("src")
vendored_pattern <- "\\.(f|i|cmn|prm|var)$"

# Download and unpack ---------------------------------------------------------

download_dir <- withr::local_tempdir()
tarball <- file.path(download_dir, "x13as.tar.gz")
utils::download.file(x13_url, tarball, mode = "wb", quiet = TRUE)
utils::untar(tarball, exdir = download_dir)

# Some builds unpack into a subfolder, so locate the source by its makefile.
makefile_path <- list.files(
  download_dir,
  pattern = "^makefile\\.gf$",
  recursive = TRUE,
  full.names = TRUE
)
if (length(makefile_path) != 1) {
  cli::cli_abort(
    "Expected one {.file makefile.gf} in the archive, found {length(makefile_path)}."
  )
}
census_dir <- dirname(makefile_path)

# List the files the Census makefile builds -----------------------------------

makefile <- readLines(makefile_path, warn = FALSE)
objs_start <- grep("^OBJS", makefile)
objs_end <- grep("^SRCS", makefile) - 1
objects <- unlist(strsplit(makefile[objs_start:objs_end], "[[:space:]\\\\=]+"))
objects <- grep("\\.o$", objects, value = TRUE)
fortran_files <- sub("\\.o$", ".f", objects)

missing <- fortran_files[!file.exists(file.path(census_dir, fortran_files))]
if (length(missing) > 0) {
  cli::cli_abort(
    "The Census makefile lists sources missing from the archive: {.file {missing}}."
  )
}

include_files <- list.files(census_dir, pattern = "\\.(i|cmn|prm|var)$")

# Stage the source ------------------------------------------------------------

stage_dir <- withr::local_tempdir()
copied <- file.copy(
  file.path(census_dir, c(fortran_files, include_files)),
  stage_dir
)

if (!all(copied)) {
  cli::cli_abort("Failed to stage {sum(!copied)} file{?s}.")
}

# Patch helpers ---------------------------------------------------------------

# Some Census files have CRLF line endings and Latin-1 comments. The helpers
# keep both, so a patched file differs from the original only where patched.
read_staged <- function(file) {
  readLines(file.path(stage_dir, file), warn = FALSE)
}

write_staged <- function(lines, file) {
  path <- file.path(stage_dir, file)
  has_crlf <- as.raw(13) %in% readBin(path, "raw", file.size(path))
  con <- file(path, "wb")
  on.exit(close(con))
  writeLines(lines, con, sep = if (has_crlf) "\r\n" else "\n", useBytes = TRUE)
}

patch_file <- function(file, pattern, replacement, expected = 1) {
  lines <- read_staged(file)
  hits <- grep(pattern, lines, useBytes = TRUE)

  if (length(hits) != expected) {
    cli::cli_abort(
      "Patch for {.file {file}} expected {expected} match{?es} of {.code {pattern}}, found {length(hits)}."
    )
  }

  lines[hits] <- sub(pattern, replacement, lines[hits], useBytes = TRUE)
  write_staged(lines, file)
}

insert_after <- function(file, pattern, new_lines) {
  lines <- read_staged(file)
  hit <- grep(pattern, lines, useBytes = TRUE)

  if (length(hit) != 1) {
    cli::cli_abort("Expected one match of {.code {pattern}} in {.file {file}}.")
  }

  write_staged(append(lines, new_lines, after = hit), file)
}

# Patch 1: main program becomes a subroutine ----------------------------------

patch_file(
  "aaamain.f",
  "^      PROGRAM x12a$",
  "      SUBROUTINE x13main(Ifail)"
)

# The declaration must follow the IMPLICIT NONE that opens the unit.
lines <- read_staged("aaamain.f")
main_line <- grep("^      SUBROUTINE x13main\\(Ifail\\)$", lines)
if (lines[main_line + 1] != "      IMPLICIT NONE") {
  cli::cli_abort(
    "Expected IMPLICIT NONE to open the main program in {.file aaamain.f}."
  )
}
write_staged(
  append(lines, "      INTEGER Ifail", after = main_line + 1),
  "aaamain.f"
)

insert_after("aaamain.f", "^      Lfatal=F$", "      Ifail=0")
patch_file(
  "aaamain.f",
  "IF\\(Lfatal\\)STOP$",
  "IF(Lfatal)GOTO 30",
  expected = 2
)

# The first remaining STOP ends a normal run; the second follows the
# log-file error branch and falls through to the failure label.
lines <- read_staged("aaamain.f")
stops <- grep("^      STOP$", lines)
if (length(stops) != 2) {
  cli::cli_abort(
    "Expected two STOP statements in {.file aaamain.f}, found {length(stops)}."
  )
}
lines[stops] <- "      RETURN"
lines <- append(lines, "   30 Ifail=max(Ifail,1)", after = stops[2] - 1)
lines <- append(lines, "      Ifail=nfail", after = stops[1] - 1)
write_staged(lines, "aaamain.f")

# Patch 2: fast path in the underflow check -----------------------------------

insert_after(
  "ddot.f",
  "^      IF \\(x\\.eq\\.ZERO\\.or\\.y\\.eq\\.ZERO\\) RETURN$",
  c(
    "      IF (DABS(x).ge.1D-150.and.DABS(y).ge.1D-150) THEN",
    "       UNDERFLOW=.FALSE.",
    "       RETURN",
    "      END IF"
  )
)

# Patch 3: record whether SEATS adjusted the series ---------------------------

insert_after(
  "x11ari.f",
  "^\\*       write\\(\\*,\\*\\)'  enter seatad'$",
  "        IF(Issap.lt.2.and.Irev.lt.4)CALL x13rsa"
)

# Patch 4: keep files open after a fatal error --------------------------------

patch_file("abend.f", "^      CALL fstop\\(\\)$", "c     CALL fstop()")

# Replace the vendored files --------------------------------------------------

old_files <- list.files(src_dir, pattern = vendored_pattern, full.names = TRUE)
old_files <- old_files[!grepl("^x13r_", basename(old_files))]
file.remove(old_files)

staged <- list.files(stage_dir, full.names = TRUE)
# The file modes in the archive vary by build, so do not copy them.
if (!all(file.copy(staged, src_dir, copy.mode = FALSE))) {
  cli::cli_abort("Failed to copy the staged source into {.path {src_dir}}.")
}

cli::cli_alert_success(
  "Imported {length(fortran_files)} Fortran files and {length(include_files)} include files from X-13 build {x13_build}."
)
