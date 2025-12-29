library(moveVis)
library(move)
library(dplyr)
source("../../../Desktop/movebank_login.R")

mb <- move::movebankLogin(username = mb_login, password = mb_pass)
df <- move::getMovebankData(study = 4588350807, login = mb)

nlocs <- df %>% move::n.locs()
keep <- names(which(nlocs > 2))

df <- move::getMovebankData(study = 4588350807, login = mb, animalName = keep)

# align move_data to a uniform time scale
m <- align_move(df, res = 3, unit = "hours")
plot(m)


# create spatial frames with a OpenStreetMap watercolour map
frames <- {}
frames <- frames_spatial(m,
                         path_legend = FALSE,
                         path_size = 2,
                         tail_size = 0.5,
                         tail_length = 20,
                         tail_colour = "deeppink",
                         path_colours = rep("white", move::n.indiv(m)),
                         map_token = movevis_maptiler_token,
<<<<<<< HEAD
                         map_service = "maptiler", # mapbox", #"carto",
                         map_type = "satellite", # "dark",
                         alpha = 1,
                         margin_factor = 1.5,
=======
                         map_service = "maptiler", # "esri,  # mapbox", #"carto",
                         map_type = "satellite", # "dark",
                         alpha = 1,
                         margin_factor = 1.5, # zoom level - multiples of extent?
>>>>>>> 88c948279f7592010777fab46c3b95fdacf52e76
                         res = 1,
                         maxpixels = 2e6) %>%
  add_labels(x = "Longitude", y = "Latitude") %>% # add some customizations, such as axis labels
  # add_northarrow() %>%
  # add_scalebar(position = "bottomright", distance = 200) %>%
  # add_timestamps(type = "label") %>%
  add_progress()


frames[[110]]
# carto dark = country borders, ocean too white
# mapbox dark - too much text - can't expand extent
# esri world_dark_gray_base
get_maptypes()

get_maptypes()
# maptiler - backdrop - not bad

library(stringr)
for(i in 1:length(frames)){
   # preview one of the frames, e.g. the 100th frame
  ggsave(frames[[i]], filename = paste0("../../../Pictures/MothMap/moth_map_", str_pad(i, 3, pad = 0), ".png"),
         dpi = "retina", width = 10, height = 10)
}


# animate frame
animate_frames(frames, fps = 5, end_pause = 0, res = 300,
               overwrite = TRUE, width = 3000, height = 3000,
               out_file = #"../../../Dropbox/MPI/Noctule/Plots/animations/20250528_moveVis_fps5_satellite.gif")
<<<<<<< HEAD
                 "../../../Dropbox/MPI/Moths/Plots/animations/Full_res300_width3000_maxpix10000000_20251210_moveVismoths_hires_fps5_maptiler_satellite.mp4")
=======
                 "../../../Dropbox/MPI/Moths/Plots/animations/Full_res300_width3000_maxpix10000000_20251215_moveVismoths_hires_fps5_maptiler_satellite.mp4")
>>>>>>> 88c948279f7592010777fab46c3b95fdacf52e76



frames <- frames_spatial(m, path_legend = FALSE, path_size = 2, tail_size = 0.5, margin_factor = 2,
                         tail_length = 20,
                         tail_colour = "deeppink",
                         path_colours = rep("white", move::n.indiv(m)),
                         map_token = movevis_carto_token,
                         map_service = "carto",
                         map_type = "dark_no_labels",
                         alpha = 1,
                         res = 1,
                         maxpixels = 20000000) %>%
  add_labels(x = "Longitude", y = "Latitude") %>% # add some customizations, such as axis labels
  # add_northarrow() %>%
  # add_scalebar(position = "bottomright", distance = 200) %>%
  # add_timestamps(type = "label") %>%
  add_progress()

frames[[110]]


frames <- frames_spatial(m, path_legend = FALSE, path_size = 3, tail_size = 0.5, margin_factor = 1,
                         tail_length = 20,
                         tail_colour = "deeppink",
                         path_colours = rep("white", move::n.indiv(m)),
                         map_token = movevis_maptiler_token,
                         map_service = "maptiler",
                         map_type = "satellite",
                         alpha = 1,
                         res = 1,
                         maxpixels = 20000000) %>%
  add_labels(x = "Longitude", y = "Latitude") %>% # add some customizations, such as axis labels
  # add_northarrow() %>%
  # add_scalebar(position = "bottomright", distance = 200) %>%
  # add_timestamps(type = "label") %>%
  add_progress()

frames[[110]]
