# Explore death's head hawk moth migration
# Edward Hurme
# 2024-12-09

library(tidyverse)
library(move2)
library(janitor)
library(ggspatial)
library(tidyterra)

# get some preliminary results for the MPI Seminar

# load data
## 2024
load("../../../Dropbox/MPI/Moths/Data/rdata/Death's-head hawkmoth migration SigFox MPIAB.robj")
tracks$tag_type <- "tinyfox"
moths <- sigfox_to_move2(tracks)

save(moths, file = "../../../Dropbox/MPI/Moths/Data/rdata/moth_move2.robj")
load("../../../Dropbox/MPI/Moths/Data/rdata/moth_move2.robj")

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

# View(moths[[1]])
# View(moths[[3]])
hist(moths[[3]]$activity/100 *24, main = "", xlab = "Time flying (hrs)", breaks = 20)

mm <- move2::movebank_download_study(study_id = 574659339, 'license-md5'='de275f39730074754df19db8f6eac40c')
coords <- st_coordinates(mm)
mm$longitude <- coords[,1]
mm$latitude <- coords[,2]

## 2025
# df <- read.csv("../../../Downloads/09_09_2025_records.csv", sep = ";") %>% clean_names()
df_jaman <- read.csv("../../../Dropbox/MPI/Moths/Data/wildcloud/jaman_09_09_2025_records.csv", sep = ";") %>% clean_names()
df_mog <- read.csv("../../../Dropbox/MPI/Moths/Data/wildcloud/Moeggingen_09_09_2025_records.csv", sep = ";") %>% clean_names()
df <- rbind(df_jaman, df_mog)

df$timestamp <- dmy_hms(df$time_utc)
df <- df[order(df$time_utc),]

df$latitude <- sapply(strsplit(df$position, ","), "[", 1) %>% as.numeric()
df$longitude <- sapply(strsplit(df$position, ","), "[", 2) %>% as.numeric()
df$tag_id <- df$device
# plot(df$longitude, df$latitude)

library(elevatr)
library(tidyterra)
library(terra)
library(ggplot2)
library(sf)

elevation <- NULL
coords24 <- st_coordinates(moths[[1]]) %>% as.data.frame()
coords25 <- na.omit(df[,c("longitude", "latitude")])
names(coords25) <- c("x", "y")
names(coords24) <- c("x", "y")
coords <- rbind(coords24, coords25)

alps <- get_elev_raster(locations = coords, z = 8, expand = 1,
                        prj = "+proj=longlat +datum=WGS84 +no_defs")
plot(alps)
lines(rnaturalearth::ne_countries())
a <- terra::rast(alps)
a[values(a) < 0] <- NA

elevation <- terra::extract(a, moths[[1]])
names(elevation) <- c("ID", "elevation")
moths[[1]]$elevation <- elevation$elevation

plot(moths[[1]]$elevation, moths[[1]]$altitude)
abline(a = 0, b = 1)

ggplot(moths[[1]], aes(elevation, altitude, size = distance))+geom_point()

sf::st_linestring(moths[[1]] %>% filter(tag_id == tags[5]))
tag <- moths[[1]] %>% dplyr::filter(tag_id == tags[5])
line <- vect(cbind(tag$longitude, tag$latitude), "lines", crs = crs(a))

along <- terra::extractAlong(a, line)
names(along) <- c("ID", "elevation")

plot(along$elevation, type = "l")




ggplot()+
  geom_spatraster(data = a)+
  geom_spatvector(data = line, col = 2, size = 2)


ggplot()+
  geom_spatraster(data = a)+
  scale_fill_grass_c(palette = "grey", name = "Elevation (m)")+
  borders("world", col = "gray")+
  #geom_sf(data = mm, col = "lightgray")+
  #geom_path(data = mm, aes(longitude, latitude, group = individual_local_identifier), col = "white")+
  # geom_sf(data = moths[[1]], aes(colour = tag_id))+
  geom_path(data = moths[[1]], aes(longitude, latitude, colour = tag_id), size = 1)+
  geom_path(data = df, aes(longitude, latitude, col = tag_id), size = 1)+
  coord_sf(xlim = c(2, 13.5), ylim = c(41, 49))+
  theme_linedraw()+
  ggtitle("B. Death's-head hawkmoth migration")+
  theme(legend.position = "none",
        text = element_text(size = 18))+
  # theme(strip.text = element_text(color = "white"),
  #        panel.background = element_rect(fill = "black", color = "black"),
  #        plot.background = element_rect(fill = "black", color = "black"),
  #        panel.grid = element_blank(),
  #        text = element_text(color = "white"),
  #        axis.text = element_text(color = "white"),
  #        axis.title = element_text(color = "white"),
  #        legend.background = element_rect(fill = "black"),
  # )+
  xlab("Longitude")+
  ylab("Latitude")+
  ggspatial::annotation_scale(pad_x = unit(2.5, "cm"), text_cex = 1)



