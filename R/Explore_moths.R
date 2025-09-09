# Explore death's head hawk moth migration
# Edward Hurme
# 2024-12-09

# get some preliminary results for the MPI Seminar

# load data
load("../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/Death's-head hawkmoth migration SigFox MPIAB.robj")
tracks$tag_type <- "tinyfox"
moths <- sigfox_to_move2(tracks)

save(moths, file = "../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/moth_move2.robj")

ggplot()+
  geom_sf(data = moths[[1]], aes(col = factor(burst_id)))+
  geom_path(data = moths[[1]], aes(longitude, latitude, group = tag_id))

tags <- moths[[1]]$tag_id %>% unique
tag <- tags[4]
tag <- tags[5]

for(tag in tags){
 m <- moths[[1]] %>% filter(tag_id == tag)
 plot(m$timestamp, m$ground_sp, type = "o")
}
moths[[1]]$ground_sp

moths[[3]]$burst_id
ggplot(moths[[3]],
       aes(daily_distance, daily_vedba, size = activity/100*24))+
  geom_point()+
  scale_size(name = "time flying (h)", range = c(0.5,4))+
  xlab("Daily Distance (km)")+
  ylab("Daily VeDBA (g)")+
  theme_minimal()

View(moths[[1]])
View(moths[[3]])
hist(moths[[3]]$activity/100 *24, main = "", xlab = "Time flying (hrs)")




mm <- move2::movebank_download_study(study_id = 574659339, 'license-md5'='de275f39730074754df19db8f6eac40c')
coords <- st_coordinates(mm)
mm$longitude <- coords[,1]
mm$latitude <- coords[,2]



library(elevatr)
library(tidyterra)
library(terra)
library(ggplot2)

elevation <- NULL
coords <- st_coordinates(moths[[1]]) %>% as.data.frame()
elevation <- get_elev_point(locations = coords)
moths[[1]]$elevation <- NULL
moths[[1]]$x24h_min_pressure_mbar
moths[[1]]$altitude



alps <- get_elev_raster(moths[[1]], z = 10, expand = 1)
a <- terra::rast(alps)

elevation <- terra::extract(a, moths[[1]])
moths[[1]]$elevation <- elevation$filecbc5c227a08

plot(moths[[1]]$elevation, moths[[1]]$altitude)
abline(a = 0, b = 1)

ggplot(moths[[1]], aes(elevation, altitude, size = distance))+geom_point()

sf::st_linestring(moths[[1]] %>% filter(tag_id == tags[5]))
tag <- moths[[1]] %>% dplyr::filter(tag_id == tags[5])
line <- vect(cbind(tag$longitude, tag$latitude), "lines", crs = crs(a))

along <- terra::extractAlong(a, line)

plot(along$filecbc5c227a08, type = "l")

library(ggspatial)


ggplot()+
  geom_spatraster(data = a)+
  geom_spatvector(data = line, col = 2, size = 2)


ggplot()+
  geom_spatraster(data = a)+
  scale_fill_grass_c(palette = "grey", name = "Elevation (m)")+
  borders("world", col = "gray")+
  geom_sf(data = mm, col = "lightgray")+
  geom_path(data = mm, aes(longitude, latitude, group = individual_local_identifier), col = "white")+
  # geom_sf(data = moths[[1]], aes(colour = tag_id))+
  # geom_path(data = moths[[1]], aes(longitude, latitude, colour = tag_id), size = 1)+
  coord_sf(xlim = c(2, 10), ylim = c(45, 48))+
  theme_linedraw()+
  theme(strip.text = element_text(color = "white"),
         panel.background = element_rect(fill = "black", color = "black"),
         plot.background = element_rect(fill = "black", color = "black"),
         panel.grid = element_blank(),
         text = element_text(color = "white"),
         axis.text = element_text(color = "white"),
         axis.title = element_text(color = "white"),
         legend.background = element_rect(fill = "black"),
  )+
  xlab("Longitude")+
  ylab("Latitude")+
  ggspatial::annotation_scale(pad_x = unit(0.5, "cm"))



