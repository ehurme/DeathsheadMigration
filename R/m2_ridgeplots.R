# m2_ridgeplots
library(tidyverse)
library(move2)
library(ggridges)
library(ggpubr)

load("../../../Dropbox/MPI/Moths/Data/rdata/moths_avg_night_prev_loc_env.robj")
load("../../../Dropbox/MPI/Moths/Data/rdata/moths_sunset_env.robj")

source("../SigfoxTagPrep/R/plot_variable_env_ridges.R")

# daily tolerance
tolerance <- 6

#md_wind$dist_prev %>% hist(breaks = 100, xlim = c(0, 200))

mig <- #md_wind %>%
  md_sunset %>%
  as.data.frame() %>%
  filter(dt_prev > (24-tolerance)*3600, dt_prev < (24+tolerance) *3600,
         dist_prev > 20) # 22 rows
         #abs(d_displacement) > 20) # 17 rows


# Total Precipitation ----
r_tp <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "tp",
  env_component = "Total precipitation (log1p)",
  transform = "precip_log1p",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "cyan"
)
r_tp

# Total Cloud Cover ----
# to do, fix ridge plot to have limits

r_tcc <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "tcc",
  env_component = "Total cloud cover",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "darkgrey"
)
r_tcc

# Temperature ----
r_t2m <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "t2m",
  env_component = "Temperature",
  transform = "temp_C",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "darkred"
)
r_t2m

# Pressure ----
r_msl <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "msl",
  env_component = "Mean sea level pressure (hPa)",
  transform = "pressure_hPa",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "purple"
)
r_msl

# Wind speed ----
r_windsp <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "windsp10",
  env_component = "Wind speed (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE
)

r_windsp

# Wind support ----
r_ws <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "ws100",
  env_component = "Wind support (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "gold"
)

r_ws

# cross wind ----
r_cw <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "cw100",
  env_component = "Cross wind (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "darkorange"
)

r_cw

# Air speed ----
r_airspeed <- plot_variable_env_ridges(
  data = mig,
  hours = c("-48h","-24h","0h","24h","48h"),
  env_name = "airspeed100",
  env_component = "Air speed (m/s)",
  transform = "none",
  p_adjust = "holm",
  show_ns = FALSE,
  verbose = TRUE,
  main_color = "darkgreen"
)

r_airspeed

# no obvious selection for migration night
ggarrange(r_msl$plot, r_t2m$plot,
          r_tcc$plot, r_ws$plot, nrow = 4)
ggsave(filename = "../../../Dropbox/MPI/Moths/Plots/env_daily_moth_migration.png",
       bg = "white")
ggarrange(r_windsp$plot, r_ws$plot,
          r_cw$plot, r_airspeed$plot,
          nrow = 4)
ggsave(filename = "../../../Dropbox/MPI/Moths/Plots/wind_daily_moth_migration.png",
       bg = "white")

