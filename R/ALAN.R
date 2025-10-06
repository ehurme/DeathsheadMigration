library(terra)
library(tidyterra)
library(tidyverse)

r <- terra::rast(x = "C:/Users/ehumre/Downloads/VIIRS_avg_rad_Europe_2025-03-01.tif")
plot(r, asp = 1)

