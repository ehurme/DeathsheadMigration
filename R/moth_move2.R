library(tidyverse)
library(move2)
library(units)

source("../SigfoxTagPrep/R/import_nanofox_movebank.R")
moths <- import_nanofox_movebank(study_id = 4588350807)
m <- moths$full
ml <- moths$location
md <- moths$daily
data <- mt_track_data(m)
data$deploy_on_location

save(moths, m, ml, md,
     file = "../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")

ml$altitude_m %>% summary()
m$external_temperature %>% summary()
m$avg_temp %>% summary()
m$min_3h_pressure %>% summary()
m$vedba %>% summary()
m$vedba_sum %>% summary()
m$tinyfox_total_vedba %>% summary()

md$external_temperature %>% summary()
md$avg_temp %>% summary()
md$daily_total_vedba_24h %>% summary()

plot(as.numeric(ml$altitude_m), as.numeric(ml$avg_temp))

ggplot()+
  geom_path(data = ml, aes(lon, lat, group = individual_local_identifier))+
  geom_sf(data = ml, aes(col = individual_local_identifier))+
  theme(legend.position = "none")

world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
extent_final <- terra::ext(0,15,40,50) #terra::ext(bats_loc)
buffer_final <- 1

guides(
  color = guide_legend(
    override.aes = list(size = 3)  # only affects legend symbols
  )
)

ml$year <- year(ml$timestamp)
ggplot()+
  geom_sf(data = world, col = "black", fill = "darkgrey")+
  geom_path(data = ml, aes(lon, lat, group = individual_local_identifier),
            col = "black", linewidth = .3)+
  geom_sf(data = ml, aes(col = factor(year)), size = 2)+
  xlab("Longitude")+ylab("Latitude") +
  scale_color_viridis_d(name = "Year", begin = 0.1, end = 1)+
  guides(
    color = guide_legend(override.aes = list(size = 3))
  )+
  coord_sf(
    xlim = c(extent_final[1]-buffer_final, extent_final[2]+buffer_final),
    ylim = c(extent_final[3]-buffer_final, extent_final[4]+buffer_final)
  ) +
  theme_minimal()+
  theme(
    axis.text   = element_text(size = 10, colour = 1),
    legend.text = element_text(size = 10, colour = 1),
    legend.title= element_text(size = 10, colour = 1),
    legend.position = "bottom"
  )

ml |> sf::st_drop_geometry() |>
  group_by(individual_local_identifier) |>
  reframe(max_displacement = max(displacement, na.rm = TRUE),
          max_altitude = max(altitude_m, na.rm = TRUE)) -> m_displacement
m_displacement$max_displacement |> hist(breaks = 30)
m_displacement$max_altitude |> hist(breaks = 30)

ids <- m_displacement$individual_local_identifier[m_displacement$max_displacement > 100 &
                                                    as.numeric(m_displacement$max_altitude) < 7000]
ml$elevation[1:10]

ggplot(ml |> filter(individual_local_identifier %in% ids),
       aes(cum_dist_km, as.numeric(altitude_m)))+
  #geom_ribbon(aes(ymax = elevation, ymin = 0), fill = "darkgray")+
  geom_path()+
  facet_wrap(~individual_local_identifier)+
  ylab("Altitude (m asl)")+xlab("Displacement (km)")+
  theme_bw()
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_Migration_Altitude.pdf")
