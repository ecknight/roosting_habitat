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

earth_engine_evi <- function(year) {
  rgee::ee$ImageCollection("LANDSAT/COMPOSITES/C02/T1_L2_8DAY_EVI")$
    filterDate(paste0(year, "-01-01"), paste0(year + 1L, "-01-01"))$
    select("EVI")
}

extract_earth_engine_points <- function(image, points, scale, bands) {
  # Call the image method directly. rgee::ee_extract passes an unsupported
  # named image argument to the current Earth Engine Python API.
  reducer <- rgee::ee$Reducer$mean()
  if (length(bands) == 1L) reducer <- reducer$setOutputs(as.list(bands))
  result <- image$reduceRegions(collection = points, reducer = reducer, scale = scale)$getInfo()
  properties <- lapply(result$features, "[[", "properties")
  values <- data.frame(ptIDn = vapply(properties, "[[", character(1), "ptIDn"))
  for (band in bands) {
    values[[band]] <- vapply(properties, function(feature) {
      value <- feature[[band]]
      if (is.null(value)) NA_real_ else as.numeric(value)
    }, numeric(1))
  }
  values
}

date_earth_engine_points <- function(points) {
  if (!nrow(points)) stop("The available-point file is empty.")
  used <- points[points$Type == "Used", c("ptID", "DateTime")]
  # A midnight fix may be written as a calendar date without a clock time.
  used$timestamp <- lubridate::ymd_hms(used$DateTime, truncated = 3, quiet = TRUE)
  if (anyNA(used$timestamp) || anyDuplicated(used$ptID) || anyNA(points$ptID) ||
      !all(points$ptID %in% used$ptID)) {
    stop("Each choice set needs one used point with a valid timestamp.")
  }
  points |>
    dplyr::select(-DateTime) |>
    dplyr::left_join(dplyr::select(used, ptID, timestamp), by = "ptID",
                     relationship = "many-to-one") |>
    dplyr::mutate(year = lubridate::year(timestamp),
                  timestamp = format(timestamp, "%Y-%m-%d %H:%M:%S", tz = "UTC"),
                  Date = sub(" ", "T", timestamp, fixed = TRUE))
}
