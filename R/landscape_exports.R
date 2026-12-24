landscape_export_plan <- function(points, scale, run.id, directory = "Interim/GEE") {
  batches <- dplyr::distinct(points, year, batch)
  products <- data.frame(product = c("EVIc2", "ALAN", "DW"),
                         folder = c("MCP3", "MCP3", "MCP4"))
  plan <- dplyr::cross_join(batches, products)
  plan$description <- paste0("CONI_", run.id, "_", plan$product, "_", scale, "_",
                            plan$year, "-", plan$batch)
  plan$file <- paste0(plan$description, ".csv")
  plan$filepath <- file.path(directory, plan$file)
  plan
}

landscape_python <- function() {
  python <- Sys.getenv("EARTHENGINE_PYTHON")
  if (!nzchar(python) || python == "managed") {
    # Resolve the managed interpreter in a clean R process as well.
    rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
    code <- paste('source("R/earth_engine.R")', "require_earth_engine_python()",
                  "cat(reticulate::py_config()$python)", sep = "\n")
    config <- processx::run(
      rscript, c("--vanilla", "-e", code), error_on_status = FALSE,
      env = c("current", R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
    )
    if (config$status != 0L) stop("Could not configure Earth Engine Python:\n", config$stderr)
    python <- trimws(config$stdout)
  }
  if (!nzchar(python) || !file.exists(python)) stop("Could not find the Earth Engine Python executable.")
  python
}

landscape_ee_call <- function(python, action, payload) {
  request <- tempfile("coni-ee-", fileext = ".json")
  on.exit(unlink(request), add = TRUE)
  jsonlite::write_json(payload, request, auto_unbox = TRUE, digits = NA)
  result <- processx::run(python, c("R/landscape_ee.py", action, request),
                          error_on_status = FALSE, cleanup_tree = TRUE)
  if (result$status != 0L) stop("Earth Engine ", action, " failed:\n", result$stderr)
  jsonlite::fromJSON(result$stdout, simplifyVector = FALSE)
}

landscape_task_states <- function(python, plan) {
  status <- landscape_ee_call(python, "status", list(descriptions = as.list(plan$description)))
  setNames(vapply(plan$description, function(name) {
    if (is.null(status[[name]])) NA_character_ else status[[name]]
  }, character(1)), plan$description)
}

retry_landscape_drive <- function(request) {
  transient <- c("curl_error_couldnt_resolve_proxy", "curl_error_couldnt_resolve_host",
                 "curl_error_couldnt_connect", "curl_error_partial_file",
                 "curl_error_operation_timedout", "curl_error_got_nothing",
                 "curl_error_send_error", "curl_error_recv_error",
                 "curl_error_http2", "curl_error_http2_stream")
  delays <- c(5, 10, 20, 40, 60)
  for (delay in delays) {
    result <- tryCatch(request(), error = identity)
    if (!inherits(result, "error")) return(result)
    if (!inherits(result, transient)) stop(result)
    message("Temporary Google Drive connection error. Retrying in ", delay, " seconds.")
    Sys.sleep(delay)
  }
  request()
}

landscape_drive_files <- function(prefix, plan) {
  listing <- retry_landscape_drive(function() {
    googledrive::drive_find(q = paste0("name contains '", prefix, "'"))
  })
  listing <- listing[listing$name %in% plan$file, ]
  if (anyDuplicated(listing$name)) {
    duplicates <- unique(listing$name[duplicated(listing$name)])
    stop("Multiple Drive files match the current landscape run: ", paste(duplicates, collapse = ", "))
  }
  listing
}

validate_landscape_export <- function(path, batch.points) {
  keys <- readr::read_csv(path, col_select = c("ptIDn", "timestamp"),
                          col_types = readr::cols(.default = readr::col_character()))
  expected <- as.numeric(lubridate::ymd_hms(batch.points$timestamp))
  actual <- as.numeric(lubridate::ymd_hms(keys$timestamp, truncated = 3))
  index <- match(keys$ptIDn, batch.points$ptIDn)
  if (nrow(keys) != nrow(batch.points) || anyNA(index) || anyDuplicated(index) ||
      anyNA(actual) || any(actual != expected[index])) {
    stop("Landscape export does not match the expected point IDs and timestamps: ", basename(path))
  }
  invisible(NULL)
}

download_landscape_export <- function(file, path, batch.points) {
  temporary <- tempfile("gee-download-", tmpdir = dirname(path), fileext = ".csv")
  on.exit(unlink(temporary), add = TRUE)
  retry_landscape_drive(function() {
    googledrive::drive_download(file, path = temporary, overwrite = TRUE)
  })
  validate_landscape_export(temporary, batch.points)
  if (!file.rename(temporary, path)) stop("Could not save the validated export to ", path)
}

wait_for_landscape_exports <- function(python, plan, points, prefix, poll.seconds = 30) {
  missing.polls <- integer(nrow(plan))
  blocked <- rep(NA_character_, nrow(plan))
  repeat {
    pending <- which(!file.exists(plan$filepath) & is.na(blocked))
    if (!length(pending)) break

    listing <- landscape_drive_files(prefix, plan[pending, ])
    for (k in pending[plan$file[pending] %in% listing$name]) {
      batch.points <- points[points$year == plan$year[k] & points$batch == plan$batch[k], ]
      download_landscape_export(listing[listing$name == plan$file[k], ], plan$filepath[k], batch.points)
    }

    pending <- which(!file.exists(plan$filepath) & is.na(blocked))
    if (!length(pending)) break
    states <- landscape_task_states(python, plan[pending, ])
    failed <- states %in% c("FAILED", "CANCELLED")
    blocked[pending[failed]] <- states[failed]
    waiting.for.file <- is.na(states) | states == "COMPLETED"
    missing.polls[pending] <- ifelse(waiting.for.file, missing.polls[pending] + 1L, 0L)
    blocked[pending[missing.polls[pending] >= 20L]] <- "missing from Drive"
    waiting <- sum(is.na(blocked[pending]))
    if (!waiting) break
    message(waiting, " landscape exports pending. Checking again in ", poll.seconds, " seconds.")
    Sys.sleep(poll.seconds)
  }
  if (any(!is.na(blocked))) {
    stop("Landscape exports still unavailable: ",
         paste0(plan$description[!is.na(blocked)], " (", blocked[!is.na(blocked)], ")", collapse = ", "),
         ". Review the Earth Engine Tasks tab and the signed-in Drive account.")
  }
  invisible(plan)
}
