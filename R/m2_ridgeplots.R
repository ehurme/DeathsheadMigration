# m2_ridgeplots
library(tidyverse)
library(move2)
library(ggridges)
library(ggpubr)

load("../../../Dropbox/MPI/Moths/Data/rdata/moths_avg_night_env.robj")

source("../SigfoxTagPrep/R/plot_variable_env_ridges.R")

# daily tolerance
tolerance <- 6

mig <- md_wind %>% as.data.frame() %>%
  filter(dt_prev > (24-tolerance)*3600, dt_prev < (24+tolerance) *3600,
         abs(d_displacement) > 20) # 95 rows


# Total Precipitation ----
r_tp <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "tp",
  env_component = "Total precipitation (log1p)",
  transform = "precip_log1p",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)

# Total Cloud Cover ----
r_tcc <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "tcc",
  env_component = "Total cloud cover",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)
r_tcc

# Temperature ----
r_t2m <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "t2m",
  env_component = "Total cloud cover",
  transform = "temp_C",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)


# Pressure ----
r_msl <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "msl",
  env_component = "Mean sea level pressure (hPa)",
  transform = "pressure_hPa",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)


# Wind speed ----
r_windsp <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "windsp100",
  env_component = "Wind speed (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)


# Wind support ----
r_ws <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "ws100",
  env_component = "Wind support (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)


# Air speed ----
r_airspeed <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "airspeed100",
  env_component = "Air speed (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)

