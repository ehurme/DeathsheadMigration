library(tidyverse)
library(move2)
library(units)
source("../SigfoxTagPrep/R/mt_add_start.R")

countries10 <- rnaturalearth::ne_countries(scale = 10)

move2::movebank_download_study_info(study_id = 4588350807)$sensor_type_ids
sensors <- movebank_retrieve(entity_type = "tag_type")
# print(sensors, n = 30)
sensor_types <- c("acceleration", "accessory-measurements", "barometer", "sigfox-geolocation", "derived")
sensor_selected <- sensors %>% filter(external_id %in% sensor_types)
sensor_selected$sensor_type <- c("VeDBA", "min.temp", "min.baro.pressure", "location", "avg.temp")

# df <- move2::movebank_download_study(study_id = 4588350807)
df_full <- move2::movebank_download_study(study_id = 4588350807, sensor_type_id = sensor_types)
save(df_full, sensors, sensor_types, sensor_selected,
     file = "../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")


df24 <-  df_full %>% filter(timestamp < ymd("2025-01-01"))
plot(df24$geometry)

# add sensor_type to data
df_full <- df_full %>%
  left_join(sensor_selected %>%
              dplyr::select(id, sensor_type, is_location_sensor),
            by = c("sensor_type_id" = "id"))
df_full$sensor_type %>% table()
df_full$comments %>% table()

# add vedba and temp sums to locations
source("../SigfoxTagPrep/R/add_vedba_temp_to_locations.R")
df_full <- add_vedba_temp_to_locations(
  df_full,
  track_col = individual_local_identifier,
  time_col  = timestamp
)

# add lat lon
coords <- st_coordinates(df_full)
df_full$longitude <- coords[,1]
df_full$latitude <- coords[,2]


df <- df_full %>% filter(sensor_type == "location")
ggplot()+
  geom_point(data = df, aes(avg_temp, vedba_sum,
                            col = individual_local_identifier))+
  theme_bw()+
  theme(legend.position = "none")

temp <- df_full %>% filter(sensor_type == "min.temp")
temp %>% summary()
temp$format_type %>% unique
temp$comments %>% table()
# derived = avg_temp# external temperature

t <- df_full %>% filter(sensor_type == "VeDBA") %>%
  dplyr::select(individual_local_identifier,
         timestamp,
         start_timestamp)

t <- table(paste(df_full$individual_local_identifier, df_full$timestamp))
t %>% hist()

df24 <- df %>% filter(timestamp < ymd("2025-01-01"))
df24$tinyfox_pressure_min_last_24h
df24$tinyfox_total_vedba
df24$barometric_pressure

# TODO calculate metrics


df_full25 <- df_full %>% filter(timestamp > ymd("2025-01-01"))
df_full25$barometric_pressure %>% summary()
df_full25$vedba %>% summary()

df_full25$sensor_type_id %>% table()

summary(df_full)



# barometric pressure
# - original data: 3367
# - df_full: # 2198
length(which(!is.na(df_full$barometric_pressure)))
# - baro: # 2198


plot(df$geometry, col = factor(df$individual_local_identifier))

data <- mt_track_data(df)

mt_track_id(df) <- "individual_local_identifier"


# add first location to each track
df_full <- mt_add_start(df_full)

# add speed and distance
df_loc <- df_full %>% filter(sensor_type == "location")
df_loc$comments %>% table()

df_loc <- df_loc %>% mutate(azimuth = mt_azimuth(.),
                            speed = mt_speed(., units = "km/hr"),
                            distance = mt_distance(., units = "km"),
                            dt = mt_time_lags(., "secs"))

# add previous metrics
source("../SigfoxTagPrep/R/mt_previous.R")
df_loc <- df_loc %>%
  mt_add_prev_metrics(dist_units = "km", speed_units = "km/hr", time_units = "secs")
df_loc$distance
df_loc$dist_prev

# calculate displacement
source("../SigfoxTagPrep/R/calc_displacement.R")
df_loc <- calc_displacement(df_loc)

df_loc$nsd
df_loc$dnsd %>% abs %>%  hist(breaks = 10000, xlim = c(0, 1e9))

# define migration?
ggplot(df_loc, aes(longitude, latitude, col = abs(dnsd) > 2e8))+
  geom_point()

(df_loc$dt_prev/3600) %>% hist(breaks = 3000, xlim = c(0, 6))

ggplot(df_loc, aes(abs(dnsd), vedba_sum))+geom_point()
ggplot(df_loc %>% filter(dt_prev > 2.9*3600, dt_prev < 3.1*3600),
       aes(dist_prev, vedba_sum))+
  geom_point(aes(col = displacement))+
  geom_smooth()+
  scale_color_viridis_c()+
  xlab("Distance (km)")+
  ylab("VeDBA (m/s2)")+
  theme_bw()

df_loc$tinyfox_total_vedba

track_summary <- df_loc %>%
  mt_track_lines(
    #region = unique(region),
    n = dplyr::n(), start = min(timestamp),
    end = max(timestamp),
    across(
      all_of(c("speed_prev", "vedba_sum")),
      list(
        mean = function(x) mean(x, na.rm = TRUE),
        sd = function(x) sd(x, na.rm = TRUE)
      )
    )
  ) %>%
  mutate(duration = as_units(end - start))




ggplot(df_loc)+
  geom_path(aes(timestamp, nsd))+
  geom_point(aes(timestamp, nsd, size = vedba_sum))+
  facet_wrap(~individual_local_identifier, scales = "free_x")

ggplot(df_loc[1:10,])+
  geom_point(aes(timestamp, vedba_sum))+
  geom_point(aes(timestamp, latitude))


# convert to daily summaries







df_loc$individual_local_identifier %>% table()
df_loc$speed[1:152]

## Calculate speed
swift <- swift %>% mutate(speed.wrong = mt_speed(.)) #speed in m/h; puts speed to the first event of the segment, but we want it placed to the second
swift$speed<- NA #creates a new empty column
swift <- swift %>% group_by()
swift$speed[2:nrow(swift)] <- swift$speed.wrong[1:(nrow(swift)-1)] #puts speed.wrong values one column down, so to the second event of the segment
swift$speed.wrong <- NULL #deletes speed.wrong column

## Claculate distance
swift <- swift  %>% mutate(distance.wrong = mt_distance(.)) #Distance in m;Distance and speed are a perfect correlation
swift$distance.s <- NA
swift <- swift %>% group_by()
swift$distance.s[2:nrow(swift)] <- swift$distance.wrong[1:(nrow(swift)-1)] #puts distance to the second event of the segment, but takes out unit at the same time
swift$distance.wrong <- NULL #remove column

## Calculate Azimuth
swift <- swift %>% mutate(azimuth.wrong = mt_azimuth(., as_units("degree"))) #first event
swift$azimuth.s <- NA
swift <- swift %>% group_by()
swift$azimuth.s[2:nrow(swift)] <- swift$azimuth.wrong[1:(nrow(swift)-1)]
swift$azimuth.wrong <- NULL


df_loc$distance[which(df_loc$comments == "start")]
hist(df_loc$speed, breaks = 500, xlim = c(0,30))
plot(df_loc$distance)

df_loc <- df_loc %>% group_by(individual_local_identifier) %>% mutate(displacement = cumsum(distance))
df_loc$displacement %>% plot()

ggplot()+
  geom_sf(data = rnaturalearth::ne_countries(scale = 10))+
  geom_path(data = df, aes(col = factor(individual_local_identifier)))+
  geom_sf(data = df, aes(col = factor(individual_local_identifier)))+
  xlim(c(0,20))+
  ylim(c(40,50))+
  theme(legend.position = "none")


library(move2)
source("../SigfoxTagPrep/R/mt_add_start.R")

# download sensor data from nanfox tags
move2::movebank_download_study_info(study_id = 4588350807)$sensor_type_ids
sensors <- movebank_retrieve(entity_type = "tag_type")
print(sensors, n = 30)
sensor_types <- c("acceleration", "accessory-measurements", "barometer", "sigfox-geolocation")
sensor_selected <- sensors %>% filter(external_id %in% sensor_types)
sensor_selected$sensor_type <- c("VeDBA", "avg.temp", "min.baro.pressure", "location")

df <- move2::movebank_download_study(study_id = 4588350807, sensor_type_id = sensor_types)
data <- mt_track_data(df)
# data$deploy_on_timestamp
# plot(df$geometry)

# add sensor_type to data
df <- df %>%
  left_join(sensor_selected %>%
              select(id, sensor_type, is_location_sensor),
            by = c("sensor_type_id" = "id"))
df$sensor_type %>% table()
df$comments %>% table()

v_sum <- df %>% group_by(timestamp, individual_local_identifier) %>%
  reframe(vedba_sum = sum(vedba, na.rm = TRUE))
v_sum$sensor_type = "location"

df <- df %>%
  left_join(v_sum %>%
              select(timestamp, individual_local_identifier, sensor_type, vedba_sum),
            by = c("timestamp", "individual_local_identifier", "sensor_type"))

df <- df %>% filter(sensor_type == "location")
summary(df$vedba_sum)

# add deployment location
df <- mt_add_start(df)

# add lat long
coords <- st_coordinates(df)
df$lon <- coords[,1]
df$lat <- coords[,2]

world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
extent_final <- terra::ext(df)
buffer_final <- 10

ggplot()+
  geom_sf(data = world, col = "black", fill = "lightgrey")+
  geom_path(data = df, aes(lon, lat, col = individual_local_identifier))+
  geom_sf(data = df, aes(col = individual_local_identifier))+
  xlab("Longitude")+ylab("Latitude") +
  coord_sf(xlim = c(extent_final[1]-buffer_final, extent_final[2]+buffer_final),
           ylim = c(extent_final[3]-buffer_final, extent_final[4]+buffer_final)) +
  theme_minimal()+
  theme(axis.text = element_text(size = 10, colour = 1),
        legend.text = element_text(size = 10, colour = 1),
        legend.title = element_text(size = 10, colour = 1),
        legend.position = "none")


