# install.packages(c("moveVis", "move2", "sf", "dplyr", "ggshadow", "data.table"))

library(moveVis)
library(move2)
library(sf)
library(dplyr)
library(ggshadow)

make_trails_by_frame <- function(m, tail_n = 25) {
  # m_aligned should already be aligned with moveVis::align_move()
  df <- m %>% as.data.frame() %>%
    arrange(trackId, timestamp) %>%
    mutate(.id = as.character(trackId))
  df$x <- df$location_long
  df$y <- df$location_lat

  # frame index per individual
  df <- df %>%
    group_by(.id) %>%
    mutate(.frame = row_number()) %>%
    ungroup()

  n_frames <- max(df$.frame, na.rm = TRUE)

  trails <- vector("list", n_frames)

  for (k in seq_len(n_frames)) {
    sub <- df %>%
      filter(.frame <= k) %>%
      group_by(.id) %>%
      slice_tail(n = tail_n) %>%
      ungroup()

    # build one LINESTRING per individual (only if >= 2 points)
    lines <- sub %>%
      group_by(.id) %>%
      filter(sum(!is.na(x) & !is.na(y)) >= 2) %>%
      summarise(
        geometry = st_sfc(st_linestring(cbind(x, y))),
        .groups = "drop"
      ) %>%
      st_as_sf(crs = st_crs(df))

    trails[[k]] <- lines
  }

  trails
}

frames_spatial_neon <- function(m,
                                res = units::set_units(30, "min"),
                                dark_basemap = FALSE,
                                tail_n = 25,
                                glow = TRUE,
                                glow_colour = "deeppink",
                                glow_linewidth = 3.5,
                                glow_alpha = 0.7,
                                core_colour = "white",
                                core_linewidth = 1.0,
                                map_res = 1,
                                ...) {

  # 2) choose basemap
  # Use get_maptypes("esri") to confirm exact strings on your setup
  map_service <- "esri"
  map_type <- if (dark_basemap) "world_dark_gray_base" else "world_imagery"

  # 3) build base frames, but hide default moveVis path so we can draw our own glow path
  frames <- frames_spatial(
    m,
    path_legend = FALSE,
    tail_size = 0,
    tail_colour = "deeppink",
    path_colours = rep("white", move::n.indiv(m)),
    map_token = movevis_esri_token,
    alpha = 1,
    margin_factor = map_res,
    res = 1,
    maxpixels = 2e6,

    map_service = map_service,
    map_type = map_type,
    map_res = map_res,
    path_size = 0,        # hide default
    tail_length = 0,      # hide default tail
    trace_show = FALSE #,
    #...
  ) %>%
    add_labels(x = "Longitude", y = "Latitude")

  frames[[110]]
  # 4) precompute trail sf per frame
  trails <- make_trails_by_frame(m, tail_n = tail_n)

  # 5) add glow + core line to each frame
  if (isTRUE(glow)) {
    frames <- add_gg(
      frames,
      gg = rlang::expr(
        ggshadow::geom_glowpath(
          data = data,
          aes(geometry = geometry, group = .id),
          inherit.aes = FALSE,
          colour = glow_colour,
          linewidth = glow_linewidth,
          alpha = glow_alpha
        )
      ),
      data = trails
    )
  }

  # crisp core on top (keeps paths readable)
  frames <- add_gg(
    frames,
    gg = rlang::expr(
      geom_sf(
        data = data,
        aes(geometry = geometry, group = .id),
        inherit.aes = FALSE,
        colour = core_colour,
        linewidth = core_linewidth,
        lineend = "round",
        linejoin = "round"
      )
    ),
    data = trails
  )

  frames
}

# Neon on dark basemap
frames <- frames_spatial_neon(
  m = df,                 # your move2 object (aligned inside)
  dark_basemap = TRUE,
  tail_n = 35,
  map_res = 1
)

animate_frames(frames, out_file = "neon_tracks.mp4", fps = 25, width = 1920, height = 1080)
# or GIF:
# animate_frames(frames, out_file = "neon_tracks.gif", fps = 20, width = 1200, height = 900)

