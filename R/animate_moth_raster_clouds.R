# animate rasters
library(tidyverse)
library(terra)
library(tidyterra)
library(rnaturalearth)
library(av)
library(sf)
library(elevatr)

# Load Data
load("../../../Dropbox/MPI/Wingbeat/Moths/Data/rdata/moth_move2.robj") # moths[[1]]
m <- moths[[1]][order(moths[[1]]$timestamp),]

# # load elevation data
# e <- rast(elevatr::get_elev_raster(moths[[1]], z = 3))
# # plot(e)
# values(e)[values(e) <= 0] <- NA
# ggplot()+
#   geom_spatraster(data = e)+
#   geom_spatraster()

# raster_list <- readRDS('../../../Dropbox/MPI/Noctule/Data/ECMWF/ERA5_Hourly_2024_Europe_wrap.rds')
# var_names <- c("u10", "v10", "u100", "v100", "tp", "t2m", "msl", "i10fg", "tcc")
#
# r <- raster_list[[which(var_names == "tcc")]] %>% unwrap()

r <- tcc_24
dates <- terra::time(r)

start <- m$timestamp %>% min
end <- m$timestamp %>% max

time_idx <- which(dates < end & dates > start)
dates_r <- dates[time_idx]

all_tags <- unique(m$tag_id)
tag_colors <- scales::hue_pal()(length(all_tags))
names(tag_colors) <- all_tags

# Precompute plot limits
buffer <- 1
xlims <- c(min(m$longitude) - 2*buffer, max(m$longitude) + buffer)
ylims <- c(min(m$latitude) - buffer, max(m$latitude) + buffer)

i = 50
makeplot <- function(){
  for(i in 1:length(time_idx)){
    # Convert to hPa and crop to pressure range
    r_layer <- r[[time_idx[i]]]
    # values(r_layer) <- values(r_layer)/100
    # r_layer <- terra::clamp(r_layer, lower = 950, upper = 1030, values = FALSE)

    # moth_idx <- 1:max(which(m$timestamp < dates_r[i]))
    moth_idx <- min(which(m$timestamp > start)):max(which(m$timestamp <= dates_r[i]))
    moth_old_idx <- NULL
    if((i-24)>0){
      moth_old_idx <- min(which(m$timestamp > start)):max(which(m$timestamp <= dates_r[i-24]))
    }

    moth_old2_idx <- NULL
    if((i-48)>0){
      moth_old2_idx <- min(which(m$timestamp > start)):max(which(m$timestamp <= dates_r[i-48]))
    }

    p <-
      ggplot() +
      geom_spatraster(data = r_layer) +
      # geom_spatraster_contour(data = r_layer, col = "white", binwidth = 5) +
      scale_fill_hypso_c(
        name = "Total Cloud Cover",
        limits = c(0,1),  # Set pressure range
        na.value = "transparent", palette = "arctic_bathy"
      ) +
      # Basemap
      geom_sf(data = rnaturalearth::ne_countries(scale = 10),
              fill = NA, col = "gray30", linewidth = 0.5) +

      # Moth tracking data
      geom_path(
        data = m[moth_idx, ],
        aes(longitude, latitude, group = tag_id, color = tag_id),
        linewidth = 0.8
      ) +
      geom_point(
        data = m[moth_idx, ],
        aes(longitude, latitude, color = tag_id),
        size = 2.5
      ) +

      # mark 1 day old points
      geom_path(
        data = m[moth_old_idx, ],
        aes(longitude, latitude, group = tag_id), color = "gray",
        linewidth = 0.8
      ) +
      geom_point(
        data = m[moth_old_idx, ],
        aes(longitude, latitude), color = "gray",
        size = 2.5
      ) +

      # mark +2 day old points
      geom_path(
        data = m[moth_old2_idx, ],
        aes(longitude, latitude, group = tag_id), color = "gray10",
        linewidth = 0.8
      ) +
      geom_point(
        data = m[moth_old2_idx, ],
        aes(longitude, latitude), color = "gray10",
        size = 2.5
      ) +

      # Consistent tag coloring
      scale_color_manual(
        name = "Tag ID",
        values = tag_colors,
        breaks = all_tags,  # Maintain all levels
        limits = all_tags,   # Force all tags in legend
        drop = FALSE         # Keep unused factor levels
      ) +

      # Coordinate limits
      coord_sf(xlim = xlims, ylim = ylims, expand = FALSE) +

      # Title with timestamp
      ggtitle(format(dates_r[i], "%Y-%m-%d %H:%M UTC")) +

      # Theme adjustments
      theme_minimal() +
      theme(
        legend.position = "right",
        legend.box = "vertical",
        plot.title = element_text(size = 14, face = "bold")
      )

    print(p)
  }
}
video_file <- file.path('../../../Dropbox/MPI/Wingbeat/Moths/Plots/pressure_map.mp4')
av_capture_graphics(makeplot(), video_file, 1280, 720, res = 144, vfilter = 'framerate=fps=10')
av::av_media_info(video_file)

library(gifski)
save_gif( makeplot(), gif_file = '../../../Dropbox/MPI/Wingbeat/Moths/Plots/cloud_moth24_grayold.gif',
          width = 800, height = 600, delay = 1/12)
