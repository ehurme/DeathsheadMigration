# =============================================================================
# ctt_tracks.R
#
# Explore and map CTT tag detections of Acherontia atropos. CTT tags are
# picked up over Bluetooth by passing iOS devices (crowd-sourced), and each
# fix is the phone's own location. Bluetooth range is typically < 100 m, so
# fixes are close to GPS precision — far better than Sigfox. The catch is
# sampling: a fix only arrives when a phone happens to be in range, so gaps
# run from minutes to days and a gap says nothing about whether the moth
# moved. Everything below therefore treats the straight line between two
# fixes as a lower bound on distance flown, and dashes long gaps on maps.
#
# Inputs:  CTT detection exports   Data/*detections*.csv, Data/CTT/*detections*.csv,
#                                  and *detections*.csv inside Data/CTT/*.zip
#                                  (CTT portal exports, one file per project/order)
#          2026 tagging sheet      Data/Moth tagging 2026.xlsx (firmware == "CTT"),
#                                  plus ctt_extra_meta below for tags not yet on it
# Outputs: Data/rdata/ctt_2026_move2.robj and plots in Plots/CTT/
# =============================================================================

library(tidyverse)
library(readxl)
library(janitor)
library(sf)
library(move2)
library(geosphere)
library(suncalc)
library(rnaturalearth)
library(ggspatial)
library(ggrepel)
library(patchwork)

source("R/read_tagging_sheet.R")
source("R/shared.R")   # min_displacement_km, save_plot_retry

## ---- Config ------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
data_dir   <- file.path(dropbox_moths, "Data")
meta_file  <- file.path(data_dir, "Moth tagging 2026.xlsx")
ctt_dir    <- file.path(data_dir, "CTT")
# All exports are read and de-duplicated, so newer exports (loose CSVs or the
# portal's zip) can simply be dropped into Data/CTT/ alongside older ones.
ctt_pattern <- "detections.*\\.csv$"
ctt_files  <- list.files(c(data_dir, ctt_dir), pattern = ctt_pattern, full.names = TRUE)
ctt_zips   <- list.files(ctt_dir, pattern = "\\.zip$", full.names = TRUE)
out_dir    <- file.path(dropbox_moths, "Plots/CTT")
rdata_file <- file.path(data_dir, "rdata/ctt_2026_move2.robj")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

deploy_tz           <- "Europe/Berlin" # sheet times are local wall-clock; labelled "CET" but CEST applies in Aug/Sep
max_conf            <- Inf  # drop fixes with conf above this. conf behaves like an error radius in m (verify with CTT)
max_speed_ms        <- 20   # flag (not drop) steps implying a faster straight-line ground speed
long_gap_h          <- 12   # steps longer than this are dashed: the path between the fixes is unknown
map_buffer_deg      <- 0.8  # padding around the overview map

# Manual deployment times for tags whose sheet entry is date-only or wrong.
# 573B8D0E has only an Excel date (2026-09-29) in the sheet, yet was detected
# at its capture site from 2026-09-28 20:46 UTC, so those fixes currently
# count as pre-release. CTT's deployment table (upd021026) gives the release
# date as 2026-09-28 but no time. Once the release time is known, add e.g.
#   tibble(tag_id = "573B8D0E", deploy_time = as.POSIXct("2026-09-28 20:00", tz = deploy_tz))
deploy_overrides <- tibble(tag_id = character(), deploy_time = as.POSIXct(character(), tz = deploy_tz))

# Tags to exclude for now (Nantwich, UK captive-bred releases that moved little).
# Remove tags from this vector to include them again.
ignore_tags <- c(
  "4FAB2C3D", "1BA1B976", "9B8268B9", # Nantwich release 3 (30 Sep)
  "61EFBD4F", "69A9BAF5"              # Nantwich detections (5 Oct)
)

# CTT tags released but not (yet) on the tagging sheet. Values transcribed from
# CTT's deployment table (Data/CTT/DHM_deployment_table_upd021026.xlsx). Times
# are local wall-clock in each row's tz. Rows are ignored once the tag appears
# on the sheet, so moving them there is safe.
ctt_extra_meta <- tribble(
  ~tag_id,    ~contact, ~sex, ~weight, ~release_local,     ~tz,             ~deploy_lat, ~deploy_lon,
  # Nantwich, UK, release 3 (tagged 29 Sep by D. Kishkinev, released by A. Pakhomov)
  "4FAB2C3D", "Dmitry", "m",  3.3,     "2026-09-30 18:30", "Europe/London", 53.051459,   -2.511723,
  "1BA1B976", "Dmitry", "f",  2.5,     "2026-09-30 18:30", "Europe/London", 53.051459,   -2.511723,
  "9B8268B9", "Dmitry", "f",  2.67,    "2026-09-30 18:30", "Europe/London", 53.051459,   -2.511723
) |>
  mutate(
    deploy_time      = purrr::map2_vec(release_local, tz, \(t, z) with_tz(ymd_hm(t, tz = z), "UTC")),
    deploy_has_clock = TRUE,
    weight_with_tag  = weight + 0.2  # BluBat tag mass, g
  ) |>
  select(-release_local, -tz)

## ---- 0. Load CTT detections ---------------------------------------------
read_ctt_csv <- function(file) read_csv(file, col_types = cols(.default = "c"), show_col_types = FALSE)

# CSVs inside the portal zips are read in place, without extracting them
zip_tables <- ctt_zips |>
  purrr::map(\(z) {
    members <- unzip(z, list = TRUE)$Name
    members <- members[str_detect(basename(members), ctt_pattern)]
    purrr::map(members, \(m) read_ctt_csv(unz(z, m)))
  }) |>
  list_flatten()

message("Reading ", length(ctt_files), " CTT CSV(s) and ", length(zip_tables),
        " CSV(s) from ", length(ctt_zips), " zip(s)")
det_raw <- c(purrr::map(ctt_files, read_ctt_csv), zip_tables) |>
  list_rbind() |>
  mutate(
    tag_id    = toupper(tag_id),
    timestamp = ymd_hms(time_utc, tz = "UTC"),
    across(c(lat, lon, conf, rssi), as.numeric)
  )

# One message can be heard by several phones (and exports overlap), giving
# repeated tag/timestamp rows a few metres apart; keep the most precise one.
det <- det_raw |>
  filter(!is.na(lat), !is.na(lon), !is.na(timestamp),
         is.na(conf) | conf <= max_conf) |>
  arrange(tag_id, timestamp, conf) |>
  distinct(tag_id, timestamp, .keep_all = TRUE)

message("  ", nrow(det_raw), " rows -> ", nrow(det), " unique fixes from ",
        n_distinct(det$tag_id), " tag(s)")

if (length(ignored <- intersect(ignore_tags, det$tag_id))) {
  message("  Ignoring ", sum(det$tag_id %in% ignored), " fixes from ",
          length(ignored), " excluded tag(s): ", paste(ignored, collapse = ", "))
  det <- det |> filter(!tag_id %in% ignore_tags)
}

## ---- 1. Deployment metadata ---------------------------------------------
# 573B8D0E has no deployment coordinates, so the reader falls back to its
# capture site, which is also where it was first detected
meta <- read_tagging_sheet(meta_file, tz = deploy_tz, overrides = deploy_overrides) |>
  filter(firmware == "CTT") |>
  select(tag_id, contact, sex, weight, weight_with_tag,
         deploy_time, deploy_has_clock, deploy_lat, deploy_lon)

extra_used <- ctt_extra_meta |> filter(!tag_id %in% meta$tag_id, !tag_id %in% ignore_tags)
if (nrow(extra_used)) {
  message("  Release data from ctt_extra_meta (not on tagging sheet): ",
          paste(extra_used$tag_id, collapse = ", "))
  meta <- bind_rows(meta, extra_used)
}
meta <- meta |> filter(!tag_id %in% ignore_tags)

if (any(!meta$deploy_has_clock, na.rm = TRUE))
  warning("Date-only deployment time (local midnight used) for: ",
          paste(meta$tag_id[meta$deploy_has_clock %in% FALSE], collapse = ", "),
          ". Set the release time in deploy_overrides.")
no_deploy_time <- meta$tag_id[is.na(meta$deploy_time)]
if (length(no_deploy_time))
  warning("No deployment time in the tagging sheet, so all detections are dropped for: ",
          paste(no_deploy_time, collapse = ", "),
          ". Fill in the sheet or deploy_overrides.")
if (length(missing_meta <- setdiff(unique(det$tag_id), meta$tag_id)))
  warning("Detections without a CTT row in the tagging sheet (dropped): ",
          paste(missing_meta, collapse = ", "))
if (length(no_det <- setdiff(meta$tag_id, det$tag_id)))
  message("  No detections yet for: ", paste(no_det, collapse = ", "))

## ---- 2. Join, flag pre-release fixes, add release point -------------------
# Tags are switched on and tested before release, so detections before the
# deployment time are kept only for the diagnostic timeline.
# A release point is added only for tags heard at least once after release;
# a tag with nothing after release would be a one-point "track".
post_release <- det |>
  inner_join(meta |> select(tag_id, deploy_time), by = "tag_id") |>
  filter(timestamp >= deploy_time) |>
  distinct(tag_id) |>
  pull(tag_id)
if (length(no_post <- setdiff(intersect(meta$tag_id, det$tag_id), c(post_release, no_deploy_time))))
  message("  Only pre-release detections (left out of tracks) for: ",
          paste(no_post, collapse = ", "))

deploy_pts <- meta |>
  filter(!is.na(deploy_lat), !is.na(deploy_time), tag_id %in% post_release) |>
  transmute(tag_id, timestamp = deploy_time, lat = deploy_lat, lon = deploy_lon,
            source = "deployment")

all_pts <- det |>
  inner_join(meta |> select(tag_id, deploy_time), by = "tag_id") |>
  mutate(pre_deploy = timestamp < deploy_time) |>
  select(tag_id, timestamp, lat, lon, conf, source, pre_deploy) |>
  bind_rows(deploy_pts |> mutate(pre_deploy = FALSE)) |>
  mutate(is_deploy = source == "deployment") |>
  arrange(tag_id, timestamp)

# Sun position and a local-solar "night" (noon-to-noon) per fix. Tracks cross
# several time zones, so night is assigned in mean solar time, not UTC.
all_pts <- all_pts |>
  mutate(
    sun_alt_deg = getSunlightPosition(data = tibble(date = timestamp, lat, lon),
                                      keep = "altitude")$altitude * 180 / pi,
    period      = case_when(pre_deploy        ~ "pre-release",
                            sun_alt_deg < -6  ~ "night",
                            sun_alt_deg < 0   ~ "twilight",
                            TRUE              ~ "day"),
    night       = as.Date(timestamp + lon / 15 * 3600 - hours(12))
  )
all_pts$hours_since_sunset <- as.numeric(difftime(
  all_pts$timestamp,
  getSunlightTimes(data = tibble(date = all_pts$night, lat = all_pts$lat, lon = all_pts$lon),
                   keep = "sunset", tz = "UTC")$sunset,
  units = "hours"
))

message("  ", sum(all_pts$pre_deploy), " pre-release fixes set aside")

## ---- 3. Step metrics ----------------------------------------------------
# Distances and speeds are straight-line between consecutive fixes, i.e.
# lower bounds; with multi-hour gaps the real path may be much longer.
fixes <- all_pts |>
  filter(!pre_deploy) |>
  group_by(tag_id) |>
  mutate(
    dt_h                 = as.numeric(difftime(timestamp, lag(timestamp), units = "hours")),
    step_km              = distHaversine(cbind(lag(lon), lag(lat)), cbind(lon, lat)) / 1000,
    bearing              = bearing(cbind(lag(lon), lag(lat)), cbind(lon, lat)) %% 360,
    min_speed_ms         = step_km * 1000 / (dt_h * 3600),
    speed_flag           = !is.na(min_speed_ms) & min_speed_ms > max_speed_ms,
    cum_km               = cumsum(replace_na(step_km, 0)),
    disp_km              = distHaversine(cbind(first(lon), first(lat)), cbind(lon, lat)) / 1000,
    bearing_from_release = bearing(cbind(first(lon), first(lat)), cbind(lon, lat)) %% 360,
    days_since_deploy    = as.numeric(difftime(timestamp, first(timestamp), units = "days"))
  ) |>
  ungroup()

if (any(fixes$speed_flag))
  warning(sum(fixes$speed_flag), " step(s) exceed ", max_speed_ms,
          " m/s straight-line ground speed; inspect fixes |> filter(speed_flag)")

## ---- 4. Per-night and per-tag summaries -----------------------------------
# With irregular fixes, distance per night is measured from the last fix of
# the previous tracked night to the last fix of this one, and only credited
# to a single night when the two nights are consecutive.
nightly <- fixes |>
  group_by(tag_id, night) |>
  summarise(
    n_fixes   = sum(!is_deploy),
    first_fix = min(timestamp),
    last_fix  = max(timestamp),
    lon       = last(lon),
    lat       = last(lat),
    disp_km   = last(disp_km),
    .groups   = "drop_last"
  ) |>
  mutate(
    # the first night starts at the release point, so its distance is disp_km
    nights_since_prev = coalesce(as.numeric(night - lag(night)), 1),
    km_since_prev     = coalesce(distHaversine(cbind(lag(lon), lag(lat)), cbind(lon, lat)) / 1000,
                                 disp_km),
    km_per_night      = km_since_prev / nights_since_prev,
    migration_night   = nights_since_prev == 1 & km_since_prev >= min_displacement_km
  ) |>
  ungroup()

tag_summary <- fixes |>
  group_by(tag_id) |>
  summarise(
    n_fixes         = sum(!is_deploy),
    release         = first(timestamp),
    last_fix        = last(timestamp),
    days_tracked    = round(last(days_since_deploy), 1),
    median_gap_h    = round(median(dt_h, na.rm = TRUE), 2),
    max_gap_h       = round(max(dt_h, na.rm = TRUE), 1),
    median_conf     = median(conf, na.rm = TRUE),
    path_km         = round(last(cum_km)),
    final_disp_km   = round(last(disp_km)),
    final_bearing   = round(last(bearing_from_release)),
    .groups = "drop"
  ) |>
  left_join(nightly |> group_by(tag_id) |>
              summarise(migration_nights = sum(migration_night)), by = "tag_id")

print(tag_summary, width = Inf)
print(nightly |> filter(migration_night), n = Inf, width = Inf)

## ---- 5. move2 object + save ---------------------------------------------
ctt <- fixes |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  mt_as_move2(time_column = "timestamp", track_id_column = "tag_id")
ctt <- mt_set_track_data(ctt, left_join(mt_track_data(ctt), meta, by = "tag_id"))

if (!dir.exists(dirname(rdata_file))) dir.create(dirname(rdata_file), recursive = TRUE)
save(ctt, fixes, all_pts, nightly, tag_summary, meta, file = rdata_file)
message("Saved -> ", rdata_file)

## ---- 6. Plot helpers ----------------------------------------------------
tags     <- sort(unique(fixes$tag_id))
tag_cols <- setNames(rep_len(c("#E69F00", "#0072B2", "#009E73", "#CC79A7",
                               "#D55E00", "#56B4E9", "#F0E442"), length(tags)), tags)
gap_lab  <- c(paste0("up to ", long_gap_h, " h"), paste0("over ", long_gap_h, " h (path unknown)"))
world    <- ne_countries(scale = "medium", returnclass = "sf")

# One row per step, from each fix to the next
segs <- fixes |>
  group_by(tag_id) |>
  mutate(xend = lead(lon), yend = lead(lat), t_end = lead(timestamp),
         disp_end = lead(disp_km), gap_h = lead(dt_h)) |>
  ungroup() |>
  filter(!is.na(xend)) |>
  mutate(gap_class = factor(if_else(gap_h > long_gap_h, gap_lab[2], gap_lab[1]), levels = gap_lab))

gap_linetypes <- setNames(c("solid", "22"), gap_lab)

# conf drawn as a radius in metres around each fix (see max_conf note)
conf_buf <- fixes |>
  filter(!is_deploy, !is.na(conf)) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(3035)
conf_buf <- conf_buf |> st_buffer(dist = conf_buf$conf) |> st_transform(4326)

theme_ctt <- theme_minimal(base_size = 12) +
  theme(panel.grid = element_line(colour = "grey92", linewidth = 0.2),
        panel.background = element_rect(fill = "#EAF2F8", colour = NA),
        plot.title = element_text(face = "bold"))

## ---- 7. Overview map ------------------------------------------------------
last_fix <- fixes |> group_by(tag_id) |> slice_max(timestamp, n = 1) |> ungroup()

p_map <- ggplot() +
  geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
  geom_segment(data = segs,
               aes(lon, lat, xend = xend, yend = yend, colour = tag_id, linetype = gap_class),
               linewidth = 0.7, lineend = "round") +
  geom_point(data = filter(fixes, !is_deploy), aes(lon, lat, colour = tag_id), size = 1.3) +
  geom_point(data = deploy_pts, aes(lon, lat), shape = 23, fill = "white", size = 3) +
  geom_label_repel(data = last_fix,
                   aes(lon, lat, label = paste0(tag_id, "\n", format(timestamp, "%d %b %H:%M")),
                       colour = tag_id),
                   size = 3, show.legend = FALSE, min.segment.length = 0) +
  scale_colour_manual(values = tag_cols, name = "Tag") +
  scale_linetype_manual(values = gap_linetypes, name = "Gap between fixes", drop = FALSE) +
  coord_sf(xlim = range(fixes$lon) + c(-1, 1) * map_buffer_deg,
           ylim = range(fixes$lat) + c(-1, 1) * map_buffer_deg, expand = FALSE) +
  annotation_scale(location = "bl", width_hint = 0.25) +
  labs(x = NULL, y = NULL,
       title    = "CTT-tagged Death's-head hawkmoths, 2026",
       subtitle = "Diamonds = release sites; labels = latest fix (UTC)") +
  theme_ctt

p_map
save_plot_retry(file.path(out_dir, "ctt_overview_map.png"), p_map, width = 10, height = 8, dpi = 300)

## ---- 8. Per-individual maps -----------------------------------------------
# Each tag on its own extent, coloured by time since release; shaded circles
# show conf, which becomes visible when a track is zoomed in near the site.
max_days <- max(fixes$days_since_deploy)

plot_tag_map <- function(tag) {
  f        <- filter(fixes, tag_id == tag)
  s        <- filter(segs, tag_id == tag)
  sm       <- filter(tag_summary, tag_id == tag)
  # Square physical extent (accounting for cos(lat)) so narrow N-S or E-W
  # tracks fill their panel cleanly without colliding subtitles or axis ticks.
  lat_mid   <- mean(range(f$lat))
  cos_lat   <- cos(lat_mid * pi / 180)
  half_span <- max(0.02, max(diff(range(f$lat)), diff(range(f$lon)) * cos_lat) / 2 * 1.25)
  xlim      <- mean(range(f$lon)) + c(-1, 1) * (half_span / cos_lat)
  ylim      <- lat_mid + c(-1, 1) * half_span

  ggplot() +
    geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
    geom_sf(data = filter(conf_buf, tag_id == tag), fill = tag_cols[[tag]],
            colour = NA, alpha = 0.15) +
    # show.legend = TRUE draws both gap keys even when a tag has no long gaps,
    # so patchwork can merge the legends into one
    geom_segment(data = s, aes(lon, lat, xend = xend, yend = yend, linetype = gap_class),
                 colour = "grey30", linewidth = 0.5, show.legend = TRUE) +
    geom_point(data = filter(f, !is_deploy), aes(lon, lat, colour = days_since_deploy), size = 1.6) +
    geom_point(data = filter(f, is_deploy), aes(lon, lat), shape = 23, fill = "white", size = 3) +
    scale_colour_viridis_c(name = "Days since\nrelease", limits = c(0, max_days), option = "plasma") +
    scale_linetype_manual(values = gap_linetypes, name = "Gap between fixes", drop = FALSE) +
    scale_x_continuous(n.breaks = 4) +
    scale_y_continuous(n.breaks = 4) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.6, height = unit(0.15, "cm")) +
    labs(x = NULL, y = NULL, title = tag,
         subtitle = sprintf("%d fix%s, %.1f d, %d km",
                            sm$n_fixes, if (sm$n_fixes == 1) "" else "es",
                            sm$days_tracked, sm$final_disp_km)) +
    theme_ctt +
    theme(plot.title = element_text(size = 11, face = "bold"),
          plot.subtitle = element_text(size = 8.5),
          axis.text = element_text(size = 7))
}

n_cols <- ceiling(sqrt(length(tags)))
n_rows <- ceiling(length(tags) / n_cols)
p_tags <- wrap_plots(purrr::map(tags, plot_tag_map), ncol = n_cols) + plot_layout(guides = "collect")
p_tags
save_plot_retry(file.path(out_dir, "ctt_individual_maps.png"), p_tags,
                width = 4 * n_cols + 1.5, height = 4.2 * n_rows, dpi = 300)

## ---- 9. Exploration panel -------------------------------------------------
period_cols <- c("pre-release" = "grey65", "no metadata" = "grey35",
                 day = "#E69F00", twilight = "#CC79A7", night = "#0072B2")

# Include detections from tags not yet on the tagging sheet on the diagnostic
# timeline only (they remain excluded from tracks, summaries and move2 output).
timeline_pts <- bind_rows(
  filter(all_pts, !is_deploy) |> select(tag_id, timestamp, period),
  det |>
    filter(!tag_id %in% meta$tag_id) |>
    transmute(tag_id, timestamp, period = "no metadata")
)

# When detections arrive: irregular, and biased to wherever phones are
p_timeline <- ggplot(timeline_pts, aes(timestamp, tag_id)) +
  geom_point(aes(colour = period), size = 1.6, alpha = 0.8,
             position = position_jitter(height = 0.12, width = 0, seed = 1)) +
  geom_point(data = deploy_pts, shape = 124, size = 7) +
  scale_colour_manual(values = period_cols, name = NULL) +
  labs(x = NULL, y = NULL, title = "Detections through time",
       subtitle = "Vertical bars = release; sun altitude < -6° counted as night") +
  theme_ctt

# Distance from release; dashed where the gap is too long to know the path
p_disp <- ggplot(segs) +
  geom_segment(aes(timestamp, disp_km, xend = t_end, yend = disp_end,
                   colour = tag_id, linetype = gap_class), linewidth = 0.6) +
  geom_point(data = fixes, aes(timestamp, disp_km, colour = tag_id), size = 1.2) +
  scale_colour_manual(values = tag_cols, name = "Tag") +
  scale_linetype_manual(values = gap_linetypes, name = NULL, drop = FALSE) +
  labs(x = NULL, y = "Distance from release (km)", title = "Displacement") +
  theme_ctt

# Per-tag distributions (instead of pooled histograms) so tags with hundreds of
# stationary pings (e.g. 573B8D0E) do not swamp sparse tracks.
p_gap <- ggplot(filter(fixes, !is.na(dt_h), dt_h > 0), aes(dt_h, tag_id, colour = tag_id)) +
  geom_vline(xintercept = long_gap_h, linetype = "22", colour = "grey40") +
  geom_point(alpha = 0.55, size = 1.3,
             position = position_jitter(height = 0.18, width = 0, seed = 1)) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 5, colour = "black") +
  scale_x_log10(breaks = c(1/60, 0.1, 1, 6, 24, 72),
                labels = c("1m", "6m", "1h", "6h", "1d", "3d")) +
  scale_colour_manual(values = tag_cols, guide = "none") +
  labs(x = "Time since previous fix", y = NULL, title = "Gaps between fixes") +
  theme_ctt

p_sunset <- ggplot(filter(all_pts, !pre_deploy, !is_deploy),
                   aes(hours_since_sunset, tag_id, colour = tag_id)) +
  geom_vline(xintercept = 0, linetype = "22", colour = "grey40") +
  geom_point(alpha = 0.55, size = 1.3,
             position = position_jitter(height = 0.18, width = 0, seed = 1)) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 5, colour = "black") +
  scale_colour_manual(values = tag_cols, guide = "none") +
  labs(x = "Hours since sunset", y = NULL, title = "Time of detection") +
  theme_ctt +
  theme(axis.text.y = element_blank())

p_conf <- ggplot(filter(fixes, !is_deploy), aes(conf, tag_id, colour = tag_id)) +
  geom_vline(xintercept = median(fixes$conf, na.rm = TRUE), linetype = "22", colour = "grey40") +
  geom_point(alpha = 0.55, size = 1.3,
             position = position_jitter(height = 0.18, width = 0, seed = 1)) +
  stat_summary(fun = median, geom = "point", shape = 124, size = 5, colour = "black") +
  scale_colour_manual(values = tag_cols, guide = "none") +
  labs(x = "conf (assumed error radius, m)", y = NULL, title = "Fix precision") +
  theme_ctt +
  theme(axis.text.y = element_blank())

p_explore <- p_timeline / p_disp / (p_gap | p_sunset | p_conf) +
  plot_layout(heights = c(1.1, 1.2, 1))
p_explore
save_plot_retry(file.path(out_dir, "ctt_exploration.png"), p_explore, width = 13, height = 12, dpi = 300)

## ---- 10. Interactive check ------------------------------------------------
if (interactive()) {
  mapview::mapview(mt_track_lines(ctt), zcol = "tag_id", color = unname(tag_cols)) +
    mapview::mapview(ctt, zcol = "tag_id", col.regions = unname(tag_cols), cex = 3)
}
