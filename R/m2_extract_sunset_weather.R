# extract environmental data at sunset
# 2026-02-16

library(tidyverse)
library(move2)
library(terra)
library(sf)
library(units)
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
source("../SigfoxTagPrep/R/extract_sunset_env.R")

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

# NOTE: removed stray `load("../../../Dropbox/MPI/Noctule/Data/rdata/move_icarus_bats.robj")`
# that previously overwrote the moth `md` object loaded on line 9.

md$.row_id <- seq_len(nrow(md))
md_sunset <- md
hours <- -2:2*24
for(hour in hours){
  sun1 <- extract_sunset_env(
    timestamps = md$timestamp,
    latitudes  = md$lat,
    longitudes = md$lon,
    IDs        = md$individual_local_identifier,
    shift_hours = hour,
    raster_by_year = raster_by_year,
    var_names = c("u10","v10","t2m","msl","sp","tp","u100","v100","i10fg","tcc"),
    tz = "UTC",
    verbose = TRUE
  )
  # join back by .row_id if you already have it; otherwise add one first
  md_sunset <- dplyr::left_join(md_sunset, sun1, by = ".row_id")
}
summary(md_sunset)

# calculate wind features
source("../SigfoxTagPrep/R/calculate_wind_features.R")
md_sunset <- calculate_wind_features(
  data = md_sunset,
  u_col_base = "u10",
  v_col_base = "v10",
  distance_col = "distance",
  time_diff_col = "dt_prev",
  bearing_col = "azimuth_prev",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)

md_sunset <- calculate_wind_features(
  data = md_sunset,
  u_col_base = "u100",
  v_col_base = "v100",
  distance_col = "distance",
  time_diff_col = "dt_prev",
  bearing_col = "azimuth_prev",
  offsets = -2:2,
  offset_units = "days",
  time_diff_units = "seconds"
)

# delta wind direction helper (degrees), result in [-180, 180]
circ_diff_deg <- function(to_deg, from_deg) {
  ((to_deg - from_deg + 180) %% 360) - 180
}

md_sunset <- md_sunset %>%
  mutate(
    # ---- scalar ERA5 variables ----
    dt2m_1d   = t2m_0h - `t2m_-24h`,
    dmsl_1d   = msl_0h - `msl_-24h`,
    dsp_1d    = sp_0h  - `sp_-24h`,
    dtp_1d    = tp_0h  - `tp_-24h`,
    dtcc_1d   = tcc_0h - `tcc_-24h`,

    # ---- wind magnitude/support etc. (pick your level, here "100") ----
    ## 10m
    dwindsp10_1d  = windsp10_0h - `windsp10_-24h`,
    dwinddir10_1d = circ_diff_deg(winddir10_0h, `winddir10_-24h`),

    dws10_1d      = ws10_0h - `ws10_-24h`,
    dcw10_1d      = cw10_0h - `cw10_-24h`,
    dairspeed10_1d = airspeed10_0h - `airspeed10_-24h`,
    ## 100m
    dwindsp100_1d  = windsp100_0h - `windsp100_-24h`,
    dwinddir100_1d = circ_diff_deg(winddir100_0h, `winddir100_-24h`),

    dws100_1d      = ws100_0h - `ws100_-24h`,
    dcw100_1d      = cw100_0h - `cw100_-24h`,
    dairspeed100_1d = airspeed100_0h - `airspeed100_-24h`
  )

summary(md_sunset)
save(md_sunset, file = "../../../Dropbox/MPI/Moths/Data/rdata/moths_sunset_env.robj")
load("../../../Dropbox/MPI/Moths/Data/rdata/moths_sunset_env.robj")

