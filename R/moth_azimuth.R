# plot flight directions

library(circular, quietly = TRUE)
library(units)
library(move2)
library(tidyverse)
source("../SigfoxTagPrep/R/mt_add_start.R")

load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
df_full <- df_full %>%
  left_join(sensor_selected %>%
              select(id, sensor_type, is_location_sensor),
            by = c("sensor_type_id" = "id"))

mt_track_id(df_full) <- "individual_local_identifier"
df_full$sensor_type %>% table()

# add first location to each track
df_full <- mt_add_start(df_full)

# add speed and distance
df_loc <- df_full %>% filter(sensor_type == "location")
df_loc$comments %>% table()

df_loc <- df_loc %>% mutate(azimuth.wrong = mt_azimuth(.),
                            speed.wrong = mt_speed(., units = "km/hr"),
                            distance.wrong = mt_distance(., units = "km"))
moth_azimuth_distributions <- df_loc %>%
  filter(speed > set_units(0.5, "km/hr")) %>%
  group_by(track_id = mt_track_id()) %>%
  filter(n() > 2) %>%
  summarise(azimuth_distribution = list(density(
    as.circular(
      drop_units(set_units(
        azimuth,
        "degrees"
      )),
      units = "degrees",
      modulo = "asis",
      zero = 0,
      template = "geographic", rotation = "clock", type = "angles"
    ),
    bw = 180, kernel = "vonmises"
  )))

# Load purrr for map function
library(purrr, quietly = TRUE)
# Load tidy r for unnest function
library(tidyr, quietly = TRUE)

moth_azimuth_distributions %>%
  mutate(
    x = map(azimuth_distribution, ~ as.numeric(.$x)),
    y = map(azimuth_distribution, ~ .$y)
  ) %>%
  select(-azimuth_distribution) %>%
  unnest(c(x, y)) %>%
  ggplot() +
  geom_path(aes(x = x, y = y)) +
  coord_polar(start = pi / 2) +
  theme_linedraw() +
  facet_wrap(~ factor(track_id)) +
  scale_x_continuous(
    name = NULL, breaks = (-2:1) * 90,
    labels = c("S", "W", "N", "E")
  ) +
  scale_y_continuous(name = NULL, limits = c(-0.8, 1.4), expand = c(0L, 0L))
