# install.packages("rinat")
library(rinat)
library(tidyverse)
library(gganimate)
library(data.table)

# Get data
<<<<<<< HEAD
inat <- fread("C:/Users/Edward/Dropbox/MPI/Moths/Data/GBIF/inat_20250729/observations-600248.csv")


moths <- get_inat_obs(taxon_name = "Acherontia atropos", quality = "research", maxresults = 1000)
=======
# moths <- get_inat_obs(taxon_name = "Acherontia atropos", quality = "research", maxresults = 1000)
moths <- fread("../../../Dropbox/MPI/Moths/Code/acherontia_atropos_observations.csv")
>>>>>>> 6268c85d0274af59f2d6b38d3f1d45989bdcf96a
moths

ggplot(data = moths, aes(x = longitude,
                         y = latitude,
                         colour = yday(observed_on))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 0.7, alpha = 0.5) +
  coord_fixed(xlim = range(moths$longitude, na.rm = TRUE),
              ylim = range(moths$latitude, na.rm = TRUE)) +
  theme_bw()

hist(yday(ymd_hms(moths$observed_on)), breaks = 100)
bounds <- c(40, -10, 60, 40)

moths_europe <- get_inat_obs(taxon_name = "Acherontia atropos",
                             bounds = bounds,
                             quality = "research", maxresults = 10000)
ggplot(data = moths_europe, aes(x = longitude,
                                y = latitude,
                                colour = yday(observed_on))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 0.7, alpha = 0.5) +
  coord_fixed(xlim = range(moths_europe$longitude, na.rm = TRUE),
              ylim = range(moths_europe$latitude, na.rm = TRUE)) +
  theme_bw()
hist(yday(ymd_hms(moths_europe$time_observed_at)), breaks = 100)



moths_europe$time <- ymd_hms(moths_europe$time_observed_at)

# animate map of moths over time in europe
moths_europe %>%
  ggplot(aes(x = longitude,
             y = latitude,
             colour = yday(time))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 0.7, alpha = 0.5) +
  coord_fixed(xlim = range(moths_europe$longitude, na.rm = TRUE),
              ylim = range(moths_europe$latitude, na.rm = TRUE)) +
  theme_bw() +
  transition_time(time) +
  labs(title = "Acherontia atropos in Europe: {frame_time}")
# save animation

# animate moths by day of year and color by year
moths_europe %>%
  ggplot(aes(x = longitude,
             y = latitude,
             colour = factor(year(time)))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 2, alpha = 0.75) +
  coord_fixed(xlim = range(moths_europe$longitude, na.rm = TRUE),
              ylim = range(moths_europe$latitude, na.rm = TRUE)) +
  theme_bw() +
  theme(legend.position = "none")+
  labs(title = "Acherontia atropos in Europe: {frame}") +
  transition_states(yday(time), transition_length = 3, state_length = 10)

<<<<<<< HEAD
# plot moth data as a heat map faceted by moth
# rasterize moth data by month



moths_europe %>%
  ggplot(aes(x = longitude,
             y = latitude)) +
=======
caterpillar_europe <- moths %>% filter(life_stage == "Larva", yday(observed_on) > 150,
                                       latitude > 35, longitude > -10, longitude < 20)
ggplot(data = caterpillar_europe, aes(x = longitude,
                                      y = latitude,
                                      colour = yday(observed_on))) +
>>>>>>> 6268c85d0274af59f2d6b38d3f1d45989bdcf96a
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
<<<<<<< HEAD
  geom_tile() +
  coord_fixed(xlim = range(moths_europe$longitude, na.rm = TRUE),
              ylim = range(moths_europe$latitude, na.rm = TRUE)) +
  facet_wrap(~month(time)) +
  theme_bw() +
  labs(title = "Acherontia atropos in Europe by month")
=======
  geom_point(size = 2, alpha = 0.5) +
  scale_color_viridis_c(name = "Day of the year")+
  coord_fixed(xlim = range(caterpillar_europe$longitude, na.rm = TRUE),
              ylim = range(caterpillar_europe$latitude, na.rm = TRUE)) +
  theme_bw()+
  facet_wrap(~month(observed_on))
>>>>>>> 6268c85d0274af59f2d6b38d3f1d45989bdcf96a

caterpillar_europe$observed_on %>% yday %>% hist(breaks = 100)

m7 <- ggplot(data = caterpillar_europe %>% filter(month(observed_on) == 7),
             aes(x = longitude,
                 y = latitude,
                 colour = mday(observed_on))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 2, alpha = 0.5) +
  scale_color_viridis_c(name = "Day of month")+
  coord_fixed(xlim = range(caterpillar_europe$longitude, na.rm = TRUE),
              ylim = range(caterpillar_europe$latitude, na.rm = TRUE)) +
  theme_bw()+
  facet_wrap(~month(observed_on))
m8 <- ggplot(data = caterpillar_europe %>% filter(month(observed_on) == 8),
             aes(x = longitude,
                 y = latitude,
                 colour = mday(observed_on))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 2, alpha = 0.5) +
  scale_color_viridis_c(name = "Day of month")+
  coord_fixed(xlim = range(caterpillar_europe$longitude, na.rm = TRUE),
              ylim = range(caterpillar_europe$latitude, na.rm = TRUE)) +
  theme_bw()+
  facet_wrap(~month(observed_on))
m9 <- ggplot(data = caterpillar_europe %>% filter(month(observed_on) == 9),
             aes(x = longitude,
                 y = latitude,
                 colour = mday(observed_on))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 2, alpha = 0.5) +
  scale_color_viridis_c(name = "Day of month")+
  coord_fixed(xlim = range(caterpillar_europe$longitude, na.rm = TRUE),
              ylim = range(caterpillar_europe$latitude, na.rm = TRUE)) +
  theme_bw()+
  facet_wrap(~month(observed_on))

library(ggpubr)
ggarrange(m7, m8, m9, common.legend = TRUE, ncol = 1)


ggplot(caterpillar_europe %>% filter(month(observed_on) > 5, month(observed_on) < 10),
       aes(x = latitude,
           #y = factor(month(observed_on)),
           fill = month(observed_on),
           group = month(observed_on)))+
  geom_histogram(binwidth = 0.5)


library(ggridges)
ggplot(caterpillar_europe,
       aes(x = latitude,
           y = factor(month(observed_on)),
          fill = month(observed_on)))+
           #group = month(observed_on)))+
  geom_density_ridges()+
  scale_fill_viridis_c(direction = -1)+
  theme_ridges()
?geom_density_ridges
