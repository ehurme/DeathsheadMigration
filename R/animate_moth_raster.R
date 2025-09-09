# animate rasters
library(tidyverse)
library(terra)
library(rnaturalearth)
library(av)
library(sf)

# Load Data
load("../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/moth_move2.robj") # moths[[1]]
raster_list <- readRDS('../../../Dropbox/MPI/Noctule/Data/ECMWF/ERA5_Hourly_2024_Europe_wrap.rds')
var_names <- c("u10", "v10", "u100", "v100", "tp", "t2m", "msl", "i10fg", "tcc")

r <- raster_list[[which(var_names == "msl")]] %>% unwrap()
dates <- terra::time(r)

start <- moths[[1]]$timestamp %>% min
end <- moths[[1]]$timestamp %>% max

time_idx <- which(dates < end & dates > start)
dates_r <- dates[time_idx]

terra::values(r[[time_idx[1]]]) <- terra::values(r[[time_idx[1]]])/100



buffer = 1
r[[time_idx[1]]] %>% plot(xlim = c(min(moths[[1]]$longitude)-buffer,
                                   max(moths[[1]]$longitude))+buffer,
                          ylim = c(min(moths[[1]]$latitude) - buffer,
                                   max(moths[[1]]$latitude) + buffer))
lines(rnaturalearth::ne_countries(scale = 10), col = "white")
contour(r[[time_idx[1]]], add = TRUE)


moth_idx <- which(moths[[1]]$timestamp < time(r[[time_idx[1]]]))
points()
