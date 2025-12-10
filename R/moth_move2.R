<<<<<<< HEAD
library(tidyverse)
library(move2)

move2::movebank_download_study_info(study_id = 4588350807)$sensor_type_ids
sensors <- movebank_retrieve(entity_type = "tag_type")
print(sensors, n = 30)
sensor_types <- c("acceleration", "accessory-measurements", "barometer", "sigfox-geolocation", "derived")
sensor_selected <- sensors %>% filter(external_id %in% sensor_types)
sensor_selected$sensor_type <- c("VeDBA", "min.temp", "min.baro.pressure", "location", "avg.temp")

# df <- move2::movebank_download_study(study_id = 4588350807)
df_full <- move2::movebank_download_study(study_id = 4588350807, sensor_type_id = sensor_types)
df24 <-  df_full %>% filter(timestamp < ymd("2025-01-01"))
plot(df24)

# add sensor_type to data
df_full <- df_full %>%
  left_join(sensor_selected %>%
              select(id, sensor_type, is_location_sensor),
            by = c("sensor_type_id" = "id"))
df_full$sensor_type %>% table()
df_full$comments %>% table()

df <- df_full %>% filter(sensor_type == "location")

temp <- df_full %>% filter(sensor_type == "min.temp")
temp %>% summary()
temp$format_type %>% unique
temp$comments %>% table()
# derived = avg_temp# external temperature

t <- df_full %>% filter(sensor_type == "VeDBA") %>% select(individual_local_identifier,
                                                              timestamp,
                                                              start_timestamp)
table(paste(t$individual_local_identifier, t$timestamp)) %>% hist()
# 5 vedba per timestamp
# but only 1 avg temp per timestamp.... why???

t <- table(paste(df_full$individual_local_identifier, df_full$timestamp))
t %>% hist()

df24 <- df %>% filter(timestamp < ymd("2025-01-01"))
df24$tinyfox_pressure_min_last_24h
df24$tinyfox_total_vedba
df24$barometric_pressure

df_full25 <- df_full %>% filter(timestamp > ymd("2025-01-01"))
df_full25$barometric_pressure %>% summary()
df_full25$vedba %>% summary()

df_full25$sensor_type_id %>% table()

df

summary(df_full)



# barometric pressure
# - original data: 3367
# - df_full: # 2198
length(which(!is.na(df_full$barometric_pressure)))
# - baro: # 2198
length(which(!is.na(extra$barometric_pressure)))



df
df %>% str


extra %>% summary()



plot(df$geometry)

data <- mt_track_data(df)

mt_track_id(df) <- "tag_id"


# add first location to each track


# add speed and distance

ggplot()+
  geom_sf(data = rnatural)
  geom_sf(data = df, aes(col = factor(deployment_id)))
=======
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


>>>>>>> e3500612d181b5920ea2eff83e727783a5380d3a
