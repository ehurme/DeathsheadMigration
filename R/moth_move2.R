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
