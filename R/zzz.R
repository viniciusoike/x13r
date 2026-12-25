.onUnload <- function(libpath) {
  # A failed reload in x13_run() leaves the library already unloaded.
  if (is_x13_loaded()) {
    library.dynam.unload("x13r", libpath)
  }
}
