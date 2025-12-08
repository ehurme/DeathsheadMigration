# animate moths

library(sf)
library(dplyr)
library(ggplot2)
library(gganimate)
library(maptiles)
library(lubridate)
library(tidyr)
library(terra)

# df <- read.csv("../../../Downloads/09_09_2025_records.csv", sep = ";") %>% clean_names()
df_jaman <- read.csv("../../../Dropbox/MPI/Moths/Data/wildcloud/jaman_09_09_2025_records.csv", sep = ";") %>% clean_names()
df_mog <- read.csv("../../../Dropbox/MPI/Moths/Data/wildcloud/Moeggingen_09_09_2025_records.csv", sep = ";") %>% clean_names()
df <- rbind(df_jaman, df_mog)

df$timestamp <- dmy_hms(df$time_utc)
df <- df[order(df$time_utc),]

df$latitude <- sapply(strsplit(df$position, ","), "[", 1) %>% as.numeric()
df$longitude <- sapply(strsplit(df$position, ","), "[", 2) %>% as.numeric()
df$tag_id <- df$device



tracks_sf <- st_as_sf(df[!is.na(df$latitude),],
                      coords = c("longitude", "latitude"),
                      crs = 4326)
tracks_sf$latitude <- sapply(strsplit(tracks_sf$position, ","), "[", 1) %>% as.numeric()
tracks_sf$longitude <- sapply(strsplit(tracks_sf$position, ","), "[", 2) %>% as.numeric()

# buffer amount (meters)
buf_dist <- 100000   # 100 km buffer
bbox <- st_bbox(tracks_sf)
buf <- st_buffer(x = tracks_sf, dist = buf_dist)
bbox_buf <- st_bbox(buf)

sat <- get_tiles(
  bbox_buf,
  provider = "Esri.WorldImagery",
  zoom = 8,     # increase for sharper imagery (12–15)
  crop = TRUE
)

plot_tiles(sat)

dt <- 3*60*60   # one location 3 hours for animation frames

tracks_interp <- tracks_sf %>%
  group_by(tag_id) %>%
  complete(timestamp = seq(min(timestamp), max(timestamp), by = dt)) %>%
  fill(geometry, .direction = "downup") %>%
  ungroup()

ggplot(tracks_interp)+
  geom_path(aes(longitude, latitude, col = tag_id))


ggplot() +
  geom_spatraster_rgb(
    data = sat) +
  geom_sf(data = tracks_sf,
          aes(color = tag_id)) +
  geom_path(data = tracks_interp,
            aes(longitude, latitude, col = tag_id))+
  labs(title = "Death's-head hawkmoth Migration",
       color = "Individual") +
  scale_fill_viridis_c(guide = "none") +
  coord_sf(expand = FALSE) +
  theme_void()+
  theme(legend.position = "none")


p <- ggplot() +
  geom_spatraster_rgb(data = sat) +
  geom_path(data = tracks_interp,
            aes(longitude, latitude, col = tag_id), linewidth = 2)+
  geom_sf(data = tracks_sf,
          aes(color = tag_id), size = 4) +
  labs(title = "Animal Movement — {frame_time}",
       color = "Individual") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 20, face = "bold")
  ) +
  transition_time(timestamp) +
  shadow_trail(max_frames = 20, alpha = 0.3)+
  ease_aes("linear")

animate(
  p,
  renderer = av_renderer("../../../Dropbox/MPI/Moths/Plots/animations/tracking_animation.mp4"),
  fps = 20,
  width = 1600,
  height = 1200,
  duration = 20
)

