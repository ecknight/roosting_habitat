require_earth_engine_python <- function() {
  required <- c("earthengine-api", "numpy")
  declared <- reticulate::py_require()$packages
  # Compare distribution names without version constraints or extras.
  declared.names <- sub("^[[:space:]]*([[:alnum:]_.-]+).*", "\\1", declared)
  declared.names <- gsub("[-_.]+", "-", tolower(declared.names))
  missing <- setdiff(required, declared.names)
  if (length(missing) > 0L) {
    reticulate::py_require(missing)
  }
  invisible(NULL)
}

initialize_earth_engine <- function(..., asset_home = Sys.getenv("GEE_ASSET_HOME", "ecknight")) {
  # rgee can receive an empty asset-root list for an existing legacy home.
  # Use the configured home during initialization, then restore discovery.
  root_check <- getFromNamespace("ee_check_root_folder", "rgee")
  assignInNamespace("ee_check_root_folder", function() asset_home, ns = "rgee")
  on.exit(assignInNamespace("ee_check_root_folder", root_check, ns = "rgee"), add = TRUE)
  rgee::ee_Initialize(...)
}
