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
palette.colors(palette = "Okabe-Ito")
#"#000000" "#E69F00" "#56B4E9" "#009E73" "#F0E442" "#0072B2" "#D55E00" "#CC79A7" "#999999"
viridisLite::rocket(33)
#"#03051AFF" "#2A1636FF" "#551E4FFF" "#841E5AFF" "#B41658FF" "#DD2C45FF" "#F06043FF" "#F5936AFF" "#F6C09EFF"
# [10] "#FAEBDDFF"
# "#00204DFF" "#575C6DFF" "#A69D75FF" "#FFEA46FF"
# "#000004FF"  "#ED6925FF" "#FCFFA4FF"

# create spatial frames with a OpenStreetMap watercolour map
frames <- {}
frames <- frames_spatial(m, path_legend = FALSE,
                         #path_colours = names$color,
                         map_token = movevis_token,
                         map_service = "esri", #"mapbox", #"carto",
                         map_type = "world_imagery", # "dark",
                         alpha = 0.9,
                         res = 1,
                         maxpixels = 500000) %>%
  add_labels(x = "Longitude", y = "Latitude") %>% # add some customizations, such as axis labels
  # add_northarrow() %>%
  add_scalebar(position = "bottomleft", distance = 200) %>%
  add_timestamps(type = "label") %>%
  add_progress()

frames[[20]] # preview one of the frames, e.g. the 100th frame

# animate frame
?animate_frames
animate_frames(frames, fps = 5, end_pause = 0, res = 500,
               overwrite = TRUE, width = 2000, height = 2000,
               out_file = #"../../../Dropbox/MPI/Noctule/Plots/animations/20250528_moveVis_fps5_satellite.gif")
                 "../../../Dropbox/MPI/Moths/Plots/animations/test_width2000_20251219_moveVismoths_hires_fps5_satellite.mp4")

