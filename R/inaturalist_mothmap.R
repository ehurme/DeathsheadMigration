install.packages("rinat")
library(rinat)
library(tidyverse)

# Get data
moths <- get_inat_obs(taxon_name = "Acherontia atropos", quality = "research", maxresults = 1000)
moths

ggplot(data = moths, aes(x = longitude,
                           y = latitude,
                           colour = yday(ymd_hms(time_observed_at)))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 0.7, alpha = 0.5) +
  coord_fixed(xlim = range(moths$longitude, na.rm = TRUE),
              ylim = range(moths$latitude, na.rm = TRUE)) +
  theme_bw()

hist(yday(ymd_hms(moths$time_observed_at)), breaks = 100)
bounds <- c(40, -10, 60, 40)

moths_europe <- get_inat_obs(taxon_name = "Acherontia atropos",
                             bounds = bounds,
                             quality = "research", maxresults = 10000)
ggplot(data = moths_europe, aes(x = longitude,
                         y = latitude,
                         colour = yday(ymd_hms(time_observed_at)))) +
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

caterpillar_europe <- get_inat_obs(taxon_name = "Acherontia atropos",
                                   query = "larva",
                                   bounds = bounds,
                                   quality = "research", maxresults = 1000)
ggplot(data = caterpillar_europe, aes(x = longitude,
                                       y = latitude,
                                       colour = yday(ymd_hms(time_observed_at)))) +
  geom_polygon(data = map_data("world"),
               aes(x = long, y = lat, group = group),
               fill = "grey95",
               color = "gray40",
               size = 0.1) +
  geom_point(size = 0.7, alpha = 0.5) +
  coord_fixed(xlim = range(caterpillar_europe$longitude, na.rm = TRUE),
              ylim = range(caterpillar_europe$latitude, na.rm = TRUE)) +
  theme_bw()
