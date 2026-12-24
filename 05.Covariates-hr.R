# ---
# title: CONI roost habitat selection - extracting landscape scale covariate with GEE
# author: Elly Knight
# created: November 9, 2021
# updated: June 9, 2025
# ---

# Preamble - load packages
library(tidyverse) # data wrangling
library(sf) # working with shps
library(data.table) # list handling
library(lubridate) # date manipulation

source("R/earth_engine.R")
source("R/landscape_exports.R")

#2. Settings---
# Buffer radius in metres. Include it in the export names to identify matching inputs.
rad <- 200
export.scale <- paste0("hr", rad, "m")
# Keep TRUE to finish the existing run. Set FALSE when you want to submit missing jobs.
resume.only <- TRUE

#4. Import data----
points.file <- "Interim/CONIMCP_Landscape.csv"
raw <- read.csv(points.file)
trackingdata <- raw |> 
  st_as_sf(coords = c('X','Y'), crs = 3857) |> 
  st_transform(crs=4326) |> 
  st_coordinates() |> 
  cbind(raw |> 
          dplyr::select(-X, -Y)) |> 
  date_earth_engine_points() |>
  arrange(ptID) |> 
  group_by(ptID) |> 
  mutate(ptIDn = paste0(ptID, "-", row_number())) |> 
  ungroup()
  
#6. Plan and resume Drive exports----
trackingdata <- trackingdata |>
  group_by(year) |>
  mutate(batch = (row_number() - 1L) %/% 1000L + 1L) |>
  ungroup()

# Give this exact availability file its own export names.
run.id <- substr(unname(tools::md5sum(points.file)), 1, 16)
prefix <- paste0("CONI_", run.id, "_")
plan <- landscape_export_plan(trackingdata, export.scale, run.id)
dir.create("Interim/GEE", recursive = TRUE, showWarnings = FALSE)

local <- file.exists(plan$filepath)
for (k in which(local)) {
  batch.points <- filter(trackingdata, year == plan$year[k], batch == plan$batch[k])
  validate_landscape_export(plan$filepath[k], batch.points)
}
pending <- plan[!local, ]
message("Validated ", sum(local), " of ", nrow(plan), " local landscape exports.")

if (nrow(pending)) {
  python <- landscape_python()
  googledrive::drive_auth(scopes = "https://www.googleapis.com/auth/drive.readonly")
  if (resume.only) {
    message("Resume-only mode. Checking and downloading existing exports.")
  } else {
    listing <- landscape_drive_files(prefix, pending)
    needs.drive <- pending[!pending$file %in% listing$name, ]
    if (nrow(needs.drive)) {
      states <- landscape_task_states(python, needs.drive)
      reusable <- states %in% c("READY", "RUNNING", "COMPLETED", "CANCEL_REQUESTED")
      submit <- needs.drive[!reusable, ]
      if (nrow(submit)) {
        batch.points <- trackingdata |>
          semi_join(submit, by = c("year", "batch")) |>
          select(year, batch, X, Y, ptIDn, timestamp)
        message("Submitting ", nrow(submit), " landscape exports.")
        submitted <- landscape_ee_call(python, "submit", list(
          jobs = select(submit, year, batch, product, folder, description),
          points = batch.points, radius = rad
        ))
        message("Submitted ", length(submitted), " landscape exports.")
      }
    }
  }

  wait_for_landscape_exports(python, pending, trackingdata, prefix)
}

#24. Import only the files expected for this availability run----
files.evi <- filter(plan, product == "EVIc2")
files.alan <- filter(plan, product == "ALAN")
files.dw <- filter(plan, product == "DW")

#25. Read Dynamic World values----
data.dw <- readr::read_csv(files.dw$filepath, col_types = readr::cols(timestamp = readr::col_character()),
                          show_col_types = FALSE) |>
  dplyr::select(ptIDn, timestamp, tree = trees, crop = crops, water) |>
  mutate(timestamp = ymd_hms(timestamp, truncated = 3))

#26. Import EVI data, pivot, remove nas, and filter to closest temporal match, randomly pick one if two closest dates----
data.evi <- data.frame()
for(i in seq_len(nrow(files.evi))){
  data.file <- read.csv(files.evi$filepath[i], check.names = FALSE) |>
    pivot_longer(cols=matches("^\\d{4}-?\\d{2}-?\\d{2}_EVI$"),
                 names_to="eviimagedate",
                 values_to="evi") |> 
    dplyr::filter(!is.na(evi)) |> 
    mutate(eviimagedate = ymd(str_extract(eviimagedate, "^\\d{4}-?\\d{2}-?\\d{2}")),
           date = ymd(str_sub(timestamp, 1, 10)),
           evidatediff = as.numeric(abs(date - eviimagedate))) |> 
    group_by(ptIDn) |> 
    mutate(evimindiff = min(evidatediff)) |> 
    dplyr::filter(evidatediff == evimindiff) |>
    sample_n(1) |> 
    ungroup() |> 
    dplyr::select(ptIDn, timestamp, evi, evidatediff) |>
    mutate(timestamp = ymd_hms(timestamp, truncated = 3))
  
  data.evi <- rbind(data.evi, data.file)
  
}

#27. Import ALAN data, pivot, remove nas, and filter to closest temporal match, randomly pick one if two closest dates----
data.alan <- data.frame()
for(i in seq_len(nrow(files.alan))){
  data.file <- read.csv(files.alan$filepath[i], check.names = FALSE) |>
    pivot_longer(cols=matches("^\\d{4}-?\\d{2}-?\\d{2}_avg_rad$"),
                 names_to="alanimagedate",
                 values_to="alan") |> 
    dplyr::filter(!is.na(alan)) |> 
    mutate(alanimagedate = ymd(str_extract(alanimagedate, "^\\d{4}-?\\d{2}-?\\d{2}")),
           date = ymd(str_sub(timestamp, 1, 10)),
           alandatediff = as.numeric(abs(date - alanimagedate))) |> 
    group_by(ptIDn) |> 
    mutate(alanmindiff = min(alandatediff, na.rm=TRUE)) |> 
    dplyr::filter(alandatediff == alanmindiff) |>
    sample_n(1) |> 
    ungroup() |> 
    dplyr::select(ptIDn, timestamp, alan, alandatediff) |>
    mutate(timestamp = ymd_hms(timestamp, truncated = 3))
  
  data.alan <- rbind(data.alan, data.file)
  
}

#28. Put all data sources together----
# The exported ID stays with its point even when Drive changes the row order.
point.key <- c("ptIDn", "timestamp")
data.join <- trackingdata |>
  mutate(timestamp = ymd_hms(timestamp)) |>
  left_join(data.evi, by = point.key, relationship = "one-to-one", unmatched = "error") |>
  left_join(data.dw, by = point.key, relationship = "one-to-one", unmatched = "error") |>
  left_join(data.alan, by = point.key, relationship = "one-to-one", unmatched = "error")

#29. Read roost metadata from the available-point step----
roost.metadata <- readRDS("Interim/CONIMCP_RoostMetadata.rds")

#30. Attach metadata to alternatives with complete covariates----
data.covs <- data.join |> 
  dplyr::filter(!is.na(tree),
                !is.na(evi),
                !is.na(alan)) |>
  inner_join(roost.metadata, by = c("ptID", "timestamp"),
             relationship = "many-to-one", unmatched = c("error", "drop")) |>
  dplyr::select(PinpointID, Sex, ptID, Radius, Type, timestamp, Season, Winter, X, Y, evidatediff, alandatediff, evi, alan, tree, crop, water)

#31. Take out points with less than n available points with covs or without a used point----
n <- 20

pt.n.0 <- table(data.covs$ptID, data.covs$Type) |> 
  data.frame() |> 
  rename(ptID=Var1, Type=Var2) |> 
  dplyr::filter(Type=="Available",
                Freq < n) 
table(pt.n.0$Freq)
nrow(pt.n.0)

pt.n.1 <- table(data.covs$ptID, data.covs$Type) |> 
  data.frame() |> 
  rename(ptID=Var1, Type=Var2) |> 
  dplyr::filter(Type=="Used",
                Freq < 1) 
table(pt.n.1$Freq)

data.n <- data.covs |> 
  dplyr::filter(!ptID %in% pt.n.0$ptID,
                !ptID %in% pt.n.1$ptID)

#32. Randomly sample to 25 available points per point----
set.seed(1234)
data.sub <- data.n |> 
  dplyr::filter(Type=="Available") |> 
  group_by(ptID) |> 
  sample_n(n) |> 
  ungroup() |> 
  rbind(data.n |> 
              dplyr::filter(Type=="Used")) |> 
  mutate(used = ifelse(Type=="Used", 1, 0))

#33. Write to csv----
write.csv(data.sub, "Interim/Covariates_landscape.csv", row.names=FALSE)
