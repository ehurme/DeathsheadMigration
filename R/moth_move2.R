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


