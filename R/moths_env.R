#######################################
# Script: 3_migration_steps_env_days.R
# Purpose: Extract and process environmental data during migration flights.
#######################################

# Consolidated Functions
source("./src/consolidated_functions.R")
source("./src/extract_environmental_data.R")  # Use the updated function
source("./src/calculate_wind_features.R")
source("./src/calculate_bearing_for_sequential_points.R")

# Load Required Libraries
library(pacman)
p_load(terra, dplyr, data.table, purrr, lubridate, tidyverse)

# Load Data
load("../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/moth_move2.robj") # moths[[1]]
m_df <- moths[[1]]

m_df <- calculate_bearing_for_sequential_points(m_df)

# Define Parameters
days <- 2
vpm_thresh <- 0  # Define your actual threshold value

# Load Pre-saved Raster Data
raster_list <- readRDS('../../../Dropbox/MPI/Noctule/Data/ECMWF/ERA5_Hourly_2024_Europe_wrap.rds')

# Define variable names (order must match raster_list)
var_names <- c("u10", "v10", "u100", "v100", "tp", "t2m", "msl", "i10fg", "tcc")

# Prepare Data for Environmental Extraction
# env_idx <- which(m_df$tag_fell_off == FALSE & m_df$vpm > vpm_thresh)
env_idx <- 1:nrow(m_df)

# Initialize empty list to store results for each day shift
all_env_data <- list()

# Extract Environmental Data for Multiple Days
for (day in -days:days) {
  message(sprintf("Processing day shift: %d", day))

  # Calculate shift in hours
  shift_hours <- 24 * day

  # Extract environmental data
  env_data <- extract_environmental_data(
    timestamps = m_df$timestamp[env_idx],
    latitudes = m_df$latitude[env_idx],
    longitudes = m_df$longitude[env_idx],
    shift_hours = shift_hours,
    raster_list = raster_list,
    var_names = var_names,
    parallel = FALSE,
    n_cores = 4
  )

  # Store results
  all_env_data[[as.character(day)]] <- env_data
}

# Combine all environmental data
env_combined <- reduce(all_env_data, full_join, by = c("timestamp", "latitude", "longitude"))

# Merge Environmental Data with Original Data
m_env <- m_df[env_idx, ] %>%
  left_join(env_combined, by = c("timestamp", "latitude", "longitude"))

# save(m_env, m_df, day, moths, file = "./../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/m_env.robj")
# load("./../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/m_env.robj")
m_env <- calculate_bearing_for_sequential_points(m_env)

# Calculate Wind Features
for (alt in c("10", "100")) {
  u_var <- paste0("u", alt)
  v_var <- paste0("v", alt)
  windsp_var <- paste0("windsp", alt)
  winddir_var <- paste0("winddir", alt)
  # Calculate for all day shifts
  for (day in -days:days) {
    shift_str <- ifelse(day < 0, paste0(".", abs(24*day)), as.character(24*day))
    u_shift <- paste0(u_var, "_", shift_str, "h")
    v_shift <- paste0(v_var, "_", shift_str, "h")

    if (u_shift %in% names(m_env) && v_shift %in% names(m_env)) {
      m_env <- calculate_wind_features(data = m_env,
                                       u_component_prefix = u_shift,
                                       v_component_prefix = v_shift
      )
    }
  }
}

m_env %>% summary()

library(mapview())
mapview(moths[[1]], zcol = "tag_id")+mapview(moths[[2]], zcol = "tag_id")

ggplot(m_env, aes(m_env$ws100_.48h, vpm, col = tag_id))+
  geom_point()+theme_bw()
ggplot(m_env, aes(m_env$ws100_.24h, vpm, col = tag_id))+
  geom_point()+theme_bw()
ggplot(m_env, aes(ws100_0h, vpm, col = tag_id))+
  geom_point()+theme_bw()
ggplot(m_env, aes(ws10_24h, vpm, col = tag_id))+
  geom_point()+theme_bw()
ggplot(m_env, aes(ws10_48h, vpm, col = tag_id))+
  geom_point()+theme_bw()

ggplot(m_env, aes(airspeed100_0h, vpm, col = tag_id))+
  geom_point()

# Save Processed Data
save(m_df, m_env, moths, days, file = "../../../Dropbox/MPI/Noctule/Data/rdata/moth_migration_steps_env_days.robj")
load("../../../Dropbox/MPI/Noctule/Data/rdata/moth_migration_steps_env_days.robj")

# Optional: Clean up large objects
rm(raster_list, all_env_data, env_combined)
gc()


m_env$ws100_.24h
ggplot(m_env %>% filter(timestamp < ymd("2024-09-25")),
       aes(timestamp, vpm, col = tag_id))+
  geom_point()+geom_path()

m_env$diff_time %>% hist()
ggplot(m_env %>% filter(timestamp < ymd("2024-09-25"), diff_time < 500, vpm > 5),
       aes(fill = tag_id))+
  geom_histogram(aes(ws100_.48h))

ggplot(m_env %>% filter(timestamp < ymd("2024-09-25"), diff_time < 500),
       aes(col= tag_id, fill = tag_id))+
  geom_point(aes(ws100_0h, vpm))+theme_bw()+
  xlab("Wind support (m/s)")+ylab("VeDBA")+xlim(c(-7,7))

ggplot(m_env %>% filter(timestamp < ymd("2024-09-25"), diff_time < 500),
       aes(col= tag_id, fill = tag_id))+
  geom_point(aes(ws100_0h, distance/1000))+theme_bw()+
  xlab("Wind support (m/s)")+ylab("Distance (km)")+xlim(c(-7,7))

ggplot(m_env %>% filter(timestamp < ymd("2024-09-25"), diff_time < 500),
       aes(col= tag_id, fill = tag_id))+
  geom_point(aes(ground_sp, airspeed100_0h))+theme_bw()+
  xlab("Ground speed (m/s)")+ylab("Air speed (m/s)")+ylim(c(0, 20))+
  geom_abline(slope = 1, intercept = 0, linetype = 2)

ggplot(m_env, aes(tcc_0h, ground_sp, col = tag_id))+geom_point()+
  xlab("Cloud Cover")+ylab("Ground Speed (m/s)")+theme_bw()

ggplot(m_env %>% filter(timestamp < ymd("2024-09-25"), diff_time < 500, vpm > 5),
       aes(fill = tag_id))+
  geom_histogram(aes(ws100_0h))

library(lme4)

fit <- lmer(vpm ~ distance+ws100_0h+(1|tag_id), data = m_env)
summary(fit)

