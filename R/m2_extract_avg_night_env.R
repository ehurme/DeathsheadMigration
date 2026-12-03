library(tidyverse)
library(move2)
library(terra)
source("../SigfoxTagPrep/R/extract_avg_night_env.R")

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

load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")

avg_night <- data.frame(.row_id = NA, night_n = NA,
                        latitude = NA, longitude = NA,
                        ID = NA)
night_long <- data.frame(.row_id = NA, night_hour = NA,
                         latitude = NA, longitude = NA,
                         ID = NA, year = NA)
days <- -2:2

# filter for migrants
# add previous lat long locations
for(day in days){
  res <- extract_avg_night_env_from_year_stacks(
    timestamps = md$timestamp,
    latitudes  = md$lat_prev,
    longitudes = md$lon_prev,
    IDs        = md$individual_local_identifier,
    shift_hours = day*24,
    raster_by_year = raster_by_year,
    var_names = vars
  )
  avg_night <- full_join(avg_night, res$average_night_data,
                         by = c(".row_id", "night_n", "latitude", "longitude", "ID"))
  night_long <- full_join(night_long, res$night_data,
                          by = c(".row_id", "night_hour", "latitude", "longitude", "ID", "year"))
}

avg_night2 <- consolidate_avg_night(avg_night)

summary(avg_night2)
summary(night_long)

md_env <- add_avg_night_to_move2(
  m = md,
  avg_night_data = avg_night2
)

md_env %>% summary()

md_env <- md_env[,!grepl(pattern = "timestamp.", names(md_env))]
md_env <- md_env[,!grepl(pattern = "individual_local_identifier.", names(md_env))]
# md_env$season <- ifelse(month(md_env$timestamp) > 6, "Fall", "Spring")
# md_env$season <- factor(md_env$season, levels = c("Spring", "Fall"))

# calculate wind features
# dist_prev is in km; convert to metres so dist_prev_m / dt_prev (s) gives m/s
# matching ERA5 u/v units inside calculate_wind_features().
md_env$dist_prev_m <- as.numeric(md_env$dist_prev) * 1000
source("../SigfoxTagPrep/R/calculate_wind_features.R")
md_wind <- calculate_wind_features(
  data = md_env,
  u_col_base = "u10",
  v_col_base = "v10",
  distance_col = "dist_prev_m",
  time_diff_col = "dt_prev",
  bearing_col = "azimuth_prev",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)

md_wind <- calculate_wind_features(
  data = md_wind,
  u_col_base = "u100",
  v_col_base = "v100",
  distance_col = "dist_prev_m",
  time_diff_col = "dt_prev",
  bearing_col = "azimuth_prev",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)
summary(md_wind)

save(md, md_env, md_wind, avg_night, avg_night2, night_long,
     file = "../../../Dropbox/MPI/Moths/Data/rdata/moths_avg_night_prev_loc_env.robj")
# load("../../../Dropbox/MPI/Noctule/Data/rdata/move_leisleri_avg_night_env.robj")
#
# library(ggrain)
# md_wind$u100_0h
#
# md_wind$airspeed100_0h %>% hist(breaks = 100)
# ggplot(md_wind)+
#   geom_point(aes(vedba_sum, airspeed100_0h))
#
# ggplot(md_wind)+
#   geom_point(aes(dist_prev, airspeed100_0h))
#
# ggplot(md_wind %>% filter(dist_prev > 100))+
#   geom_point(aes(t2m_0h-272.15, dist_prev, col = yday(timestamp)))+
#   geom_smooth(aes(t2m_0h-272.15, dist_prev))
#
# # TODO which points are missing?
# missing <- md_wind[which(is.na(md_wind$ws100_0h)),]
# summary(missing)
# plot(missing$geometry)
# missing$timestamp %>% plot()
# missing$tag_type %>% table()
#
# plot(md_wind$timestamp, as.numeric(is.na(md_wind$ws100_0h)), col = rgb(0,0,0,.1))
# # add raster durations
