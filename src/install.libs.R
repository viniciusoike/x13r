# R runs this script instead of copying the shared library itself.
copy_to <- function(files, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  if (!all(file.copy(files, dir, overwrite = TRUE))) {
    stop("Could not copy ", toString(files), " to ", dir)
  }
}
copy_to(
  paste0("x13r", SHLIB_EXT),
  file.path(R_PACKAGE_DIR, paste0("libs", R_ARCH))
)
copy_to(
  if (WINDOWS) "x13as.exe" else "x13as",
  file.path(R_PACKAGE_DIR, "bin")
)
