# extract environmental data for every location
# 2026-02-05

library(tidyverse)
library(move2)
library(terra)
library(sf)
library(units)
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
source("../SigfoxTagPrep/R/add_env_many_offsets.R")

raster_by_year <- list(
  "2022" = "../../../Dropbox/MPI/Noctule/Data/ECMWF/2022/ERA_2022.grib",
  "2023" = "../../../Dropbox/MPI/Noctule/Data/ECMWF/2023/ERA_2023.grib",
  "2024" = "../../../Dropbox/MPI/Noctule/Data/ECMWF/2024/ERA_2024.grib",
  "2025" = "../../../Dropbox/MPI/Noctule/Data/ECMWF/2025/ERA_2025.grib"
)
vars <- c("u10","v10","t2m",
          "msl","sp","tp",
          "u100","v100",
          "i10fg","tcc")

# bats_loc$individual_local_identifier %>% table()
days <- -2:2

res <- add_env_many_offsets(
  m = m, # %>% filter(individual_local_identifier == "Nnoc24_swiss_155_1210944"),
  offsets_days = days,
  raster_by_year = raster_by_year,
  var_names = vars,
  tz = "UTC",
  verbose = TRUE
)

res$m %>% summary()
try(m2_env <- res$m)

m2_env <- m2_env[,!grepl(pattern = "timestamp.", names(m2_env))]
m2_env <- m2_env[,!grepl(pattern = "individual_local_identifier.", names(m2_env))]
# m2_env$season <- ifelse(month(m2_env$timestamp) > 6, "Fall", "Spring")
# m2_env$season <- factor(m2_env$season, levels = c("Spring", "Fall"))

# calculate wind features
source("../SigfoxTagPrep/R/calculate_wind_features.R")
m2_wind <- calculate_wind_features(
  data = m2_env,
  u_col_base = "u10",
  v_col_base = "v10",
  distance_col = "distance",
  time_diff_col = "dt",
  bearing_col = "azimuth",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)
m2_wind <- calculate_wind_features(
  data = m2_wind,
  u_col_base = "u100",
  v_col_base = "v100",
  distance_col = "distance",
  time_diff_col = "dt",
  bearing_col = "azimuth",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)

save(m2_env, m2_wind, file = "../../../Dropbox/MPI/Moths/Data/rdata/m2_env.robj")

# # do we need to sort weather by time of previous message to correlate with speed?
# library(tidyverse)
# library(units)
# # as.numeric(m2_env$dt) %>% hist(xlim = c(2*3600, 4*3600), breaks = 20000)
ggplot(m2_wind %>% filter(as.numeric(dt) > 2.5*3600, as.numeric(dt) < 3.5 * 3600),
       aes(distance, ws10_0h))+
  geom_point()+
  ylab("Wind support (m/s)")
#
# plot(m2_env$distance/m2_env$dt_prev, m2_env$u100_0h)
# plot(m2_env$dist_prev/m2_env$dt_prev, m2_env$altitude_m)
#
# m2_wind$ws100_0h %>% hist()
# ggplot(m2_wind)+
#   geom_histogram(aes(ws100_0h), )+
#   facet_wrap(~species)
