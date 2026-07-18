# =====================================================================
# moth_tracks_satellite_map.R
# Static map of Movebank-imported moth tracks (Acherontia atropos) on a
# MapTiler satellite basemap. Each deployment year gets its own colour
# gradient; individuals within a year get evenly spaced shades from that
# gradient. Paths only (no points). Legend shows year sample sizes only
# (one swatch per year, not per individual).
# =====================================================================

library(dplyr)
library(sf)
library(ggplot2)
library(maptiles)
library(tidyterra)
library(terra)
library(lubridate)
library(move2)
library(ggspatial)
library(ggnewscale)

source("../../../Desktop/movebank_login.R")  # defines movevis_maptiler_token

# ── 1. Load Movebank-imported tracks ──────────────────────────────────────
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260710.robj") # moths, m, ml, md

ml <- move2::mt_as_event_attribute(ml, "deploy_on_timestamp", .keep = TRUE)

tracks <- ml |>
  sf::st_drop_geometry() |>
  as.data.frame() |>          # drop move2's `[` method, which fights dplyr's column selection
  transmute(
    individual_local_identifier,
    lon, lat, timestamp,
    tag_year = year(deploy_on_timestamp)
  ) |>
  filter(!is.na(lon), !is.na(lat)) |>
  arrange(individual_local_identifier, timestamp)

# ── 2. Per-year colour palettes ───────────────────────────────────────────
# Each year gets its own two-colour gradient (cycled if there are more
# years than gradients); individuals within a year get evenly spaced
# shades along their year's gradient.
palette_endpoints <- list(
  c("#FFE45E", "#E8541A"),  # warm   (yellow -> red/orange)
  c("#5EE4FF", "#1A3AE8"),  # cool   (cyan -> blue)
  c("#D65EFF", "#6A1AE8"),  # violet
  c("#8CFF5E", "#1AE86A")   # green
)

years <- sort(unique(tracks$tag_year))
year_palette <- setNames(
  lapply(seq_along(years), function(i) palette_endpoints[[((i - 1) %% length(palette_endpoints)) + 1]]),
  years
)

indiv_colors <- tracks |>
  distinct(tag_year, individual_local_identifier) |>
  arrange(tag_year, individual_local_identifier) |>
  group_by(tag_year) |>
  mutate(
    colour = {
      ramp <- colorRampPalette(year_palette[[as.character(tag_year[1])]])
      if (n() == 1) ramp(3)[2] else ramp(n())
    }
  ) |>
  ungroup()

tracks <- tracks |> left_join(indiv_colors, by = c("tag_year", "individual_local_identifier"))

# Year legend: one representative (mid-gradient) colour per year, labelled
# with sample size only.
year_legend <- indiv_colors |>
  count(tag_year, name = "n") |>
  mutate(
    label  = paste0(tag_year, "  (n = ", n, ")"),
    colour = vapply(tag_year, function(yr)
      colorRampPalette(year_palette[[as.character(yr)]])(3)[2], character(1))
  )

# ── 3. MapTiler satellite basemap ─────────────────────────────────────────
zoom <- 7  # continental extent; increase (10-14) if you crop to a smaller area

tracks_sf <- sf::st_as_sf(tracks, coords = c("lon", "lat"), crs = 4326, remove = FALSE)
buffer_deg <- 1
bbox_buf <- sf::st_bbox(tracks_sf) + c(-buffer_deg, -buffer_deg, buffer_deg, buffer_deg)

maptiler_satellite <- list(
  src = "MapTiler.Satellite",
  q   = paste0("https://api.maptiler.com/tiles/satellite-v2/{z}/{x}/{y}.jpg?key=", movevis_maptiler_token),
  sub = NA,
  cit = "© MapTiler © OpenStreetMap contributors"
)

sat <- maptiles::get_tiles(bbox_buf, provider = maptiler_satellite, zoom = zoom, crop = TRUE)

# ── 4. Plot ────────────────────────────────────────────────────────────────
p <- ggplot() +
  tidyterra::geom_spatraster_rgb(data = sat, maxcell = 5e6) +
  geom_path(
    data = tracks,
    aes(lon, lat, group = individual_local_identifier, colour = colour),
    linewidth = 0.9, lineend = "round"
  ) +
  scale_colour_identity() +
  # Dummy layer purely to drive the year legend (sample sizes only, no
  # per-individual entries, no visible points on the map).
  ggnewscale::new_scale_colour() +
  geom_point(
    data = year_legend,
    aes(x = tracks$lon[1], y = tracks$lat[1], colour = label),
    alpha = 0, size = 0
  ) +
  scale_colour_manual(name = "Year", values = setNames(year_legend$colour, year_legend$label)) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 5, shape = 15))) +
  coord_sf(xlim = bbox_buf[c("xmin", "xmax")], ylim = bbox_buf[c("ymin", "ymax")], expand = FALSE) +
  ggspatial::annotation_scale(
    location = "bl", width_hint = 0.25,
    line_col = "white", text_col = "white", bar_cols = c("white", "black")
  ) +
  labs(x = "Longitude", y = "Latitude", title = "Death's-head hawkmoth migration tracks") +
  theme_minimal(base_size = 18) +
  theme(
    legend.position    = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c("left", "top"),
    legend.text        = element_text(colour = "white", size = 14),
    legend.title       = element_text(colour = "white", size = 16, face = "bold"),
    legend.background  = element_rect(fill = scales::alpha("black", 0.55), colour = "white", linewidth = 0.3),
    legend.key         = element_rect(fill = NA, colour = NA),
    # plot.background    = element_rect(fill = "black", colour = "black"),
    # panel.background   = element_rect(fill = "black"),
    panel.grid         = element_blank(),
    axis.text          = element_text(colour = "grey8", size = 13),
    axis.title         = element_text(colour = "grey8", size = 16),
    plot.title         = element_text(size = 20, face = "bold")
  )

p

ggsave(
  filename = "../../../Dropbox/MPI/Moths/Plots/moth_tracks_maptiler_satellite.png",
  plot = p, width = 10, height = 10, dpi = 300
)
ggsave(
  filename = "../../../Dropbox/MPI/Moths/Plots/moth_tracks_maptiler_satellite.svg",
  plot = p, width = 10, height = 10, dpi = 300
)
