# ---
# title: CONI roost habitat selection - extracting local scale covariate with GEE
# author: Elly Knight
# created: November 9, 2021
# updated: June 9, 2025
# ---

# Preamble - load packages
library(tidyverse) # data wrangling
library(sf) # working with shps
library(data.table) # list handling
library(lubridate) # date manipulation

# Declare Python dependencies before rgee initializes reticulate.
source("R/earth_engine.R")
require_earth_engine_python()
library(rgee) # connect to GEE

#1. Initialize rgee----
initialize_earth_engine()
ee_check()

#3. Import data----
trackingdata <- read.csv("Interim/CONIMCP_Local.csv", header = T) |> 
  rename(timestamp=DateTime) |> 
  arrange(ptID) |> 
  fill(timestamp, .direction="down") |> 
  group_by(ptID) |> 
  mutate(ptIDn = paste0(ptID,"-",row_number())) |> 
  ungroup()

#4. Wrangle data----
trackingdata$Date <- as.POSIXct(trackingdata$timestamp, format = "%Y-%m-%d %H:%M:%S", tz="UTC") 
trackingdata$Date <- as.factor(trackingdata$Date)
trackingdata$year <- year(ymd_hms(trackingdata$timestamp))
trackingdata$month <- month(ymd_hms(trackingdata$timestamp))
trackingdata$Date <- sub(" ", "T", trackingdata$Date) #Put in a format that can be read by javascript

#Sample a few points for testing----
#trackingdata <- trackingdata |> 
#  sample_n(1000)

#5. Set up loop to go through each year----
years <- unique(sort(trackingdata$year))

data.out <- list()
for(i in 1:length(years)){
  
  year.i <- years[i]
  
  data.i <- trackingdata |> 
    dplyr::filter(year==year.i) |> 
    arrange(X, Y) |> 
    mutate(row = row_number(),
           n = ceiling(row/1000))
  
  loops <- max(data.i$n)
  data.year <- list()

  # Reuse the year's raster stacks for all point batches.
  start <- paste0(year.i, "-01-01")
  end <- paste0(year.i + 1L, "-01-01")
  evi.image <- earth_engine_evi(year.i)$toBands()
  alan.image <- ee$ImageCollection("NOAA/VIIRS/DNB/MONTHLY_V1/VCMSLCFG")$
    filterDate(start, end)$select("avg_rad")$toBands()
  evi.bands <- unlist(evi.image$bandNames()$getInfo(), use.names = FALSE)
  alan.bands <- unlist(alan.image$bandNames()$getInfo(), use.names = FALSE)
  if (!length(evi.bands) || !length(alan.bands)) {
    stop("Missing EVI or ALAN images for ", year.i)
  }

  dw.start <- if (year.i %in% 2015:2017) "2015-06-23" else paste0(year.i - 2L, "-01-01")
  dw.end <- paste0(year.i + 2L, "-12-31")
  dw.bands <- c("trees", "crops", "water")
  dw.image <- ee$ImageCollection("GOOGLE/DYNAMICWORLD/V1")$
    filterDate(dw.start, dw.end)$select(as.list(dw.bands))$mean()

  for(j in 1:loops){
    
    start_time <- Sys.time()
    
    data.j <- data.i |> 
      dplyr::filter(n==j)
    
    #8. Create sf object----
    datasf <- data.j |>
      dplyr::select(ptIDn, X, Y) |>
      st_as_sf(coords = c("X", "Y"), crs = 3857) |>
      st_transform(crs=4326)
    points <- sf_as_ee(datasf)
    
    #12. Extract EVI point values----
    data.evi <- extract_earth_engine_points(evi.image, points, 30, evi.bands)
    
    #13. Pivot, remove nas, and filter to closest temporal match, randomly pick one if two closest dates----
    set.seed(1234)
    data.evi.p <- data.evi |> 
      left_join(dplyr::select(data.j, ptIDn, timestamp), by = "ptIDn") |>
      pivot_longer(cols=all_of(evi.bands),
                   names_to="eviimagedate",
                   values_to="EVI") |> 
      dplyr::filter(!is.na(EVI)) |> 
      mutate(eviimagedate = ymd(str_extract(eviimagedate, "^\\d{4}-?\\d{2}-?\\d{2}")),
             timestamp = ymd(str_sub(timestamp, 1, 10)),
             evidatediff = as.numeric(abs(timestamp - eviimagedate))) |> 
      group_by(ptIDn) |> 
      mutate(evimindiff = min(evidatediff, na.rm=TRUE)) |> 
      dplyr::filter(evidatediff == evimindiff) |>
      sample_n(1) |> 
      ungroup() |> 
      dplyr::select(-timestamp) |> 
      dplyr::select(-evimindiff)
    
    #15. Extract ALAN point values----
    data.alan <- extract_earth_engine_points(alan.image, points, 500, alan.bands)
    
    #16. Pivot, remove nas, and filter to closest temporal match, randomly pick one if two closest dates----
    set.seed(1234)
    data.alan.p <- data.alan |> 
      left_join(dplyr::select(data.j, ptIDn, timestamp), by = "ptIDn") |>
      pivot_longer(cols=all_of(alan.bands),
                   names_to="alanimagedate",
                   values_to="ALAN") |> 
      dplyr::filter(!is.na(ALAN)) |> 
      mutate(alanimagedate = ymd(str_extract(alanimagedate, "^\\d{4}-?\\d{2}-?\\d{2}")),
             timestamp = ymd(str_sub(timestamp, 1, 10)),
             alandatediff = as.numeric(abs(timestamp - alanimagedate))) |> 
      group_by(ptIDn) |> 
      mutate(alanmindiff = min(alandatediff, na.rm=TRUE)) |> 
      dplyr::filter(alandatediff == alanmindiff) |>
      sample_n(1) |> 
      ungroup() |> 
      dplyr::select(-timestamp) |> 
      dplyr::select(-alanmindiff)
    
    #21. Extract dynamic world point values----
    data.dw <- extract_earth_engine_points(dw.image, points, 10, dw.bands)

    #22. Put all data sources together----
    data.cov <- data.j |>
      left_join(data.evi.p, by = "ptIDn", relationship = "one-to-one") |>
      left_join(data.alan.p, by = "ptIDn", relationship = "one-to-one") |>
      left_join(data.dw, by = "ptIDn", relationship = "one-to-one")

    #23. Save to list----
    data.year[[j]] <- data.cov
    
    elapsed.minutes <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
    message("Finished loop ", j, " of ", loops, " for year ", year.i,
            " in ", round(elapsed.minutes, 2), " minutes")
    
  }
  
  data.out[[i]] <- rbindlist(data.year, fill=TRUE)
  
}

#24. Convert to dataframe & save----
data.all <- rbindlist(data.out, fill=TRUE) |> 
  mutate(doy = yday(ymd_hms(timestamp))) |> 
  right_join(trackingdata) |> 
  unique() |> 
  rename(tree = trees,
         crop = crops)

write.csv(data.all, "Interim/Covariates_local_raw.csv", row.names = FALSE)

#25. Inventory number of points per used point----
data.all <- read.csv("Interim/Covariates_local_raw.csv")

data.n <- table(data.all$ptID) |> 
  data.frame() |> 
  rename(ptID = Var1) |> 
  dplyr::filter(Freq > 1) |> 
  left_join(data.all)

#26. Read roost metadata from the available-point step----
roost.metadata <- readRDS("Interim/CONIMCP_RoostMetadata.rds")

#27. Attach metadata to alternatives with complete covariates----
data.covs <- data.all |> 
  rename(evi = EVI,
         alan = ALAN) |>
  dplyr::filter(!is.na(tree),
                !is.na(evi),
                !is.na(alan)) |>
  mutate(timestamp = ymd_hms(timestamp)) |>
  inner_join(roost.metadata, by = c("ptID", "timestamp"),
             relationship = "many-to-one", unmatched = c("error", "drop")) |>
  dplyr::select(PinpointID, Sex, ptID, Radius, Type, timestamp, Season, Winter, X, Y, evidatediff, alandatediff, evi, alan, tree, crop, water)

#28. Take out points with less than n available points with covs or without a used point----
n <- 20

pt.n.0 <- table(data.covs$ptID, data.covs$Type) |> 
  data.frame() |> 
  rename(ptID=Var1, Type=Var2) |> 
  dplyr::filter(Type=="Available",
                Freq < n) 
table(pt.n.0$Freq)

pt.n.1 <- table(data.covs$ptID, data.covs$Type) |> 
  data.frame() |> 
  rename(ptID=Var1, Type=Var2) |> 
  dplyr::filter(Type=="Used",
                Freq < 1) 
table(pt.n.1$Freq)

data.n <- data.covs |> 
  dplyr::filter(!ptID %in% pt.n.0$ptID,
                !ptID %in% pt.n.1$ptID)

#29. Randomly sample to n available points per point----
set.seed(1234)
data.sub <- data.n |> 
  dplyr::filter(Type=="Used") |> 
  rbind(data.n |> 
          dplyr::filter(Type=="Available") |> 
          group_by(ptID) |> 
          sample_n(n) |> 
          ungroup()) |> 
  mutate(used = ifelse(Type=="Used", 1, 0))

#30. Write to csv----
write.csv(data.sub, "Interim/Covariates_local.csv", row.names=FALSE)
