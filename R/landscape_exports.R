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

landscape_task_states <- function(plan) {
  tasks <- rgee::ee$data$getTaskList()
  states <- setNames(rep(NA_character_, nrow(plan)), plan$description)
  created <- setNames(rep(-Inf, nrow(plan)), plan$description)
  for (task in tasks) {
    description <- task$description
    time <- if (is.null(task$creation_timestamp_ms)) 0 else task$creation_timestamp_ms
    if (length(description) && description %in% names(states) && time > created[[description]]) {
      states[[description]] <- task$state
      created[[description]] <- time
    }
  }
  states
}

landscape_drive_files <- function(prefix, plan) {
  listing <- googledrive::drive_find(q = paste0("name contains '", prefix, "'"))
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
  googledrive::drive_download(file, path = temporary)
  validate_landscape_export(temporary, batch.points)
  if (!file.rename(temporary, path)) stop("Could not save the validated export to ", path)
}

wait_for_landscape_exports <- function(plan, points, prefix, poll.seconds = 30) {
  missing.polls <- integer(nrow(plan))
  repeat {
    pending <- which(!file.exists(plan$filepath))
    if (!length(pending)) break

    listing <- landscape_drive_files(prefix, plan[pending, ])
    for (k in pending[plan$file[pending] %in% listing$name]) {
      batch.points <- points[points$year == plan$year[k] & points$batch == plan$batch[k], ]
      download_landscape_export(listing[listing$name == plan$file[k], ], plan$filepath[k], batch.points)
    }

    pending <- which(!file.exists(plan$filepath))
    if (!length(pending)) break
    states <- landscape_task_states(plan[pending, ])
    failed <- states %in% c("FAILED", "CANCELLED", "CANCEL_REQUESTED")
    if (any(failed)) {
      stop("Earth Engine exports failed or were cancelled: ", paste(names(states)[failed], collapse = ", "),
           ". See the Earth Engine Tasks tab for details.")
    }
    waiting.for.file <- is.na(states) | states == "COMPLETED"
    missing.polls[pending] <- ifelse(waiting.for.file, missing.polls[pending] + 1L, 0L)
    if (any(missing.polls[pending] >= 20L)) {
      stop("These exports did not appear in Drive after polling: ",
           paste(plan$file[pending][missing.polls[pending] >= 20L], collapse = ", "),
           ". Check that Drive is signed into the same account as Earth Engine.")
    }
    message(length(pending), " landscape exports pending. Checking again in ", poll.seconds, " seconds.")
    Sys.sleep(poll.seconds)
  }
  invisible(plan)
}
