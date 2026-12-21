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
