# =============================================================================
# wildcloud_2026.R
#
# Import and combine the 2026 WildCloud (Sigfox) exports from all
# collaborators into one data set, whatever the tag firmware, then map and
# explore it. This is the WildCloud arm of the eventual combined
# Movebank + WildCloud + CTT import.
#
# Firmwares in use (firmware column of the tagging sheet):
#   30dayFSP  VeDBA sum + pressure every 36 min (5 per message, ~3-hourly
#             messages), plus min/max temperature over the last 3 h
#   10day     VeDBA sum + average temperature every 12 min (5 per message,
#             ~hourly messages), a categorical min temperature, the pressure
#             at transmission, and a per-message compression flag
# read_wildcloud_records() parses both from the headers; bind_rows() then
# gives the union of columns, NA where a firmware lacks a sensor.
#
# Sigfox positions are coarse (radius typically 2-10 km), so distances here
# are for orientation only — no speeds or step metrics.
#
# Inputs:  WildCloud records CSVs (wc_files) + Data/Moth tagging 2026.xlsx
# Outputs: Data/rdata/wildcloud_2026.robj and plots in Plots/wildcloud_2026/
# =============================================================================

library(tidyverse)
library(sf)
library(move2)
library(geosphere)
library(suncalc)
library(rnaturalearth)
library(ggspatial)
library(ggrepel)
library(patchwork)

source("R/read_tagging_sheet.R")
source("R/read_wildcloud_records.R")

save_plot_retry <- function(filename, plot, ..., max_tries = 6, wait_s = 3) {
  for (attempt in seq_len(max_tries)) {
    ok <- tryCatch({ ggsave(filename, plot, ...); TRUE },
                   error = function(e) {
                     if (attempt == max_tries) stop(e)
                     message("  ", basename(filename), " locked (attempt ", attempt,
                             "/", max_tries, "), retrying in ", wait_s, "s")
                     Sys.sleep(wait_s)
                     FALSE
                   })
    if (ok) break
  }
}

## ---- Config ------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
meta_file     <- file.path(dropbox_moths, "Data/Moth tagging 2026.xlsx")
out_dir       <- file.path(dropbox_moths, "Plots/wildcloud_2026")
rdata_file    <- file.path(dropbox_moths, "Data/rdata/wildcloud_2026.robj")
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# One export per collaborator. Temporary: switch to Movebank once the tracks
# are uploaded there. A tag appearing in more than one export is de-duplicated.
wc_dir   <- "C:/Users/ehurme/Dropbox/MPI/Noctule/Plots/Fall26"
wc_files <- c(
  Bretolet = file.path(wc_dir, "Bretolet/9_28_2026_records_Bretolet.csv"),
  Jaman    = file.path(wc_dir, "Jaman/15_09_2026_records_Jaman.csv"),
  Pyrenees = file.path(wc_dir, "Pyrenees/11_09_2026_records_Pyrenees.csv"),
  Denmark  = file.path(wc_dir, "Denmark/14_09_2026_records_Denmark.csv"),
  Konstanz = file.path(wc_dir, "Konstanz/9_10_2026_records_Konstanz.csv")
)

deploy_tz    <- "Europe/Berlin"            # sheet times are local wall-clock
season_start <- as.POSIXct("2026-08-01", tz = "UTC")  # used as release time when the sheet has none,
                                                      # to drop bench tests (Bretolet tags have Feb messages)
long_gap_h   <- 12                          # dash map segments across longer gaps

# Corrected release times, e.g. for tags with no or date-only sheet entries:
#   tibble(tag_id = "9EAEE4", deploy_time = as.POSIXct("2026-08-29 21:00", tz = deploy_tz))
deploy_overrides <- tibble(tag_id = character(), deploy_time = as.POSIXct(character(), tz = deploy_tz))

## ---- 0. Read and combine all exports ------------------------------------
wc_raw <- purrr::imap(wc_files, \(f, who) {
  message("Reading ", who, ": ", basename(f))
  r <- read_wildcloud_records(f)
  list(messages = mutate(r$messages, collaborator = who, .before = 1),
       sensors  = mutate(r$sensors,  collaborator = who, .before = 1))
})

# bind_rows() takes the union of columns, so firmware-specific fields are
# NA for tags that don't have them
wc_messages <- purrr::map(wc_raw, "messages") |>
  list_rbind() |>
  arrange(tag_id, timestamp, collaborator) |>
  distinct(tag_id, timestamp, seq_number, .keep_all = TRUE)

wc_sensors <- purrr::map(wc_raw, "sensors") |>
  list_rbind() |>
  distinct(tag_id, sample_time, variable, .keep_all = TRUE)

message("  ", nrow(wc_messages), " messages (", sum(!is.na(wc_messages$lat)),
        " with a position) and ", nrow(wc_sensors), " sensor samples from ",
        n_distinct(wc_messages$tag_id), " tags")

## ---- 1. Deployment metadata + firmware check ------------------------------
meta <- read_tagging_sheet(meta_file, tz = deploy_tz, overrides = deploy_overrides) |>
  filter(firmware != "CTT") |>
  mutate(
    deploy_time_source = case_when(is.na(deploy_time) ~ "season_start",
                                   deploy_has_clock   ~ "sheet",
                                   TRUE               ~ "sheet (date only)"),
    deploy_time        = coalesce(deploy_time, season_start)
  )

if (length(missing_meta <- setdiff(unique(wc_messages$tag_id), meta$tag_id)))
  warning("Tags in WildCloud exports but not in the tagging sheet (dropped): ",
          paste(missing_meta, collapse = ", "))
if (length(no_data <- setdiff(meta$tag_id, wc_messages$tag_id)))
  message("  Sheet tags with no WildCloud export: ", paste(no_data, collapse = ", "))
if (any(meta$deploy_time_source != "sheet"))
  warning("Release time missing or date-only for: ",
          paste0(meta$tag_id, " (", meta$deploy_time_source, ")")[meta$deploy_time_source != "sheet"] |>
            paste(collapse = ", "),
          ". Fill in the tagging sheet or deploy_overrides.")

# Each sheet firmware should map to exactly one export format
fw_check <- wc_messages |>
  distinct(tag_id, collaborator, wc_format) |>
  left_join(select(meta, tag_id, firmware), by = "tag_id")
print(dplyr::count(fw_check, firmware, wc_format, name = "n_tags"))
if (any(dplyr::count(distinct(fw_check, firmware, wc_format), firmware)$n > 1))
  warning("A sheet firmware maps to more than one WildCloud format; check fw_check")

tag_info <- fw_check |>
  group_by(tag_id) |>
  summarise(collaborator = paste(unique(collaborator), collapse = "/"),
            wc_format = first(wc_format), .groups = "drop") |>
  inner_join(select(meta, tag_id, firmware, contact, deploy_time, deploy_time_source,
                    deploy_lat, deploy_lon, sex, weight, weight_with_tag), by = "tag_id") |>
  mutate(tag_label = paste0(tag_id, " (", collaborator, ", ", firmware, ")"))

## ---- 2. Flag pre-release messages ---------------------------------------
wc_messages <- wc_messages |>
  inner_join(select(tag_info, tag_id, deploy_time, tag_label, firmware), by = "tag_id") |>
  mutate(pre_deploy = timestamp < deploy_time)

wc_sensors <- wc_sensors |>
  inner_join(select(tag_info, tag_id, deploy_time, tag_label, firmware), by = "tag_id") |>
  mutate(pre_deploy = sample_time < deploy_time)

message("  ", sum(wc_messages$pre_deploy), " pre-release messages set aside")

## ---- 3. Locations -------------------------------------------------------
deploy_pts <- tag_info |>
  filter(!is.na(deploy_lat)) |>
  transmute(tag_id, timestamp = deploy_time, lat = deploy_lat, lon = deploy_lon,
            tag_label, is_deploy = TRUE)

wc_locs <- wc_messages |>
  filter(!pre_deploy, !is.na(lat), !is.na(lon)) |>
  mutate(is_deploy = FALSE) |>
  bind_rows(deploy_pts) |>
  arrange(tag_id, timestamp) |>
  group_by(tag_id) |>
  mutate(
    dt_h              = as.numeric(difftime(timestamp, lag(timestamp), units = "hours")),
    # from the release point where known, otherwise from the first fix
    disp_km           = distHaversine(cbind(first(lon), first(lat)), cbind(lon, lat)) / 1000,
    days_since_deploy = as.numeric(difftime(timestamp, first(timestamp), units = "days"))
  ) |>
  ungroup() |>
  mutate(
    sun_alt_deg = getSunlightPosition(data = tibble(date = timestamp, lat, lon),
                                      keep = "altitude")$altitude * 180 / pi,
    night       = as.Date(timestamp + lon / 15 * 3600 - hours(12))   # local solar noon-to-noon
  )

wc <- wc_locs |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  mt_as_move2(time_column = "timestamp", track_id_column = "tag_id")
wc <- mt_set_track_data(wc, left_join(mt_track_data(wc), tag_info, by = "tag_id"))

## ---- 4. Sensors in wide form ----------------------------------------------
# One row per tag x sub-sample time; columns a firmware lacks are NA
wc_sensors_wide <- wc_sensors |>
  select(tag_id, collaborator, firmware, sample_time, pre_deploy, variable, value) |>
  pivot_wider(names_from = variable, values_from = value) |>
  arrange(tag_id, sample_time)

## ---- 5. Summary + save --------------------------------------------------
tag_summary <- wc_messages |>
  group_by(tag_id) |>
  summarise(
    n_msgs        = n(),
    n_pre_deploy  = sum(pre_deploy),
    n_located     = sum(!pre_deploy & !is.na(lat)),
    first_msg     = min(timestamp[!pre_deploy]),
    last_msg      = max(timestamp[!pre_deploy]),
    median_gap_h  = round(median(diff(as.numeric(sort(timestamp[!pre_deploy]))) / 3600), 2),
    median_radius = median(radius_m[!pre_deploy], na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(wc_locs |> group_by(tag_id) |>
              summarise(final_disp_km = round(last(disp_km))), by = "tag_id") |>
  left_join(select(tag_info, tag_id, collaborator, firmware, deploy_time_source), by = "tag_id") |>
  relocate(collaborator, firmware, .after = tag_id)

print(tag_summary, width = Inf)

if (!dir.exists(dirname(rdata_file))) dir.create(dirname(rdata_file), recursive = TRUE)
save(wc, wc_locs, wc_messages, wc_sensors, wc_sensors_wide, tag_info, tag_summary,
     file = rdata_file)
message("Saved -> ", rdata_file)

## ---- 6. Plot helpers ----------------------------------------------------
tags     <- sort(unique(wc_locs$tag_id))
tag_cols <- setNames(scales::hue_pal(l = 55)(length(tags)), tags)
gap_lab  <- c(paste0("up to ", long_gap_h, " h"), paste0("over ", long_gap_h, " h"))
gap_linetypes <- setNames(c("solid", "22"), gap_lab)
world    <- ne_countries(scale = "medium", returnclass = "sf")

segs <- wc_locs |>
  group_by(tag_id) |>
  mutate(xend = lead(lon), yend = lead(lat), gap_h = lead(dt_h)) |>
  ungroup() |>
  filter(!is.na(xend)) |>
  mutate(gap_class = factor(if_else(gap_h > long_gap_h, gap_lab[2], gap_lab[1]), levels = gap_lab))

theme_wc <- theme_minimal(base_size = 12) +
  theme(panel.grid = element_line(colour = "grey92", linewidth = 0.2),
        panel.background = element_rect(fill = "#EAF2F8", colour = NA),
        plot.title = element_text(face = "bold"))

## ---- 7. Overview map ------------------------------------------------------
last_fix <- wc_locs |> filter(!is_deploy) |> group_by(tag_id) |>
  slice_max(timestamp, n = 1, with_ties = FALSE) |> ungroup()

p_map <- ggplot() +
  geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
  geom_segment(data = segs, aes(lon, lat, xend = xend, yend = yend, colour = tag_id,
                                linetype = gap_class), linewidth = 0.5, alpha = 0.8) +
  geom_point(data = filter(wc_locs, !is_deploy), aes(lon, lat, colour = tag_id), size = 0.9) +
  geom_point(data = deploy_pts, aes(lon, lat), shape = 23, fill = "white", size = 3) +
  geom_label_repel(data = last_fix,
                   aes(lon, lat, colour = tag_id,
                       label = paste0(tag_id, "\n", format(timestamp, "%d %b"))),
                   size = 2.8, show.legend = FALSE, min.segment.length = 0, max.overlaps = Inf) +
  scale_colour_manual(values = tag_cols, name = "Tag") +
  scale_linetype_manual(values = gap_linetypes, name = "Gap between fixes", drop = FALSE) +
  coord_sf(xlim = range(wc_locs$lon) + c(-0.5, 0.5),
           ylim = range(wc_locs$lat) + c(-0.5, 0.5), expand = FALSE) +
  annotation_scale(location = "bl", width_hint = 0.25) +
  labs(x = NULL, y = NULL, title = "WildCloud (Sigfox) moth tracks, 2026",
       subtitle = "Diamonds = release sites; labels = latest fix") +
  theme_wc

p_map
save_plot_retry(file.path(out_dir, "wc_overview_map.png"), p_map, width = 10, height = 9, dpi = 300)

## ---- 8. Per-individual maps with Sigfox radius ------------------------------
radius_buf <- wc_locs |>
  filter(!is_deploy, !is.na(radius_m)) |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  st_transform(3035)
radius_buf <- radius_buf |> st_buffer(dist = radius_buf$radius_m) |> st_transform(4326)
max_days   <- max(wc_locs$days_since_deploy)

plot_tag_map <- function(tag) {
  f   <- filter(wc_locs, tag_id == tag)
  b   <- filter(radius_buf, tag_id == tag)
  bb  <- st_bbox(bind_rows(b, st_as_sf(f, coords = c("lon", "lat"), crs = 4326)))
  sm  <- filter(tag_summary, tag_id == tag)
  # pad the short side so every panel is roughly square on the ground;
  # otherwise north-south tracks shrink to slivers in the grid
  cx <- mean(bb[c("xmin", "xmax")]); cy <- mean(bb[c("ymin", "ymax")])
  k  <- cos(cy * pi / 180)
  half <- 0.55 * max((bb[["xmax"]] - bb[["xmin"]]) * k, bb[["ymax"]] - bb[["ymin"]])

  ggplot() +
    geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
    geom_sf(data = b, fill = tag_cols[[tag]], colour = NA, alpha = 0.04) +
    geom_segment(data = filter(segs, tag_id == tag),
                 aes(lon, lat, xend = xend, yend = yend, linetype = gap_class),
                 colour = "grey30", linewidth = 0.4, show.legend = TRUE) +
    geom_point(data = filter(f, !is_deploy), aes(lon, lat, colour = days_since_deploy), size = 1.2) +
    geom_point(data = filter(f, is_deploy), aes(lon, lat), shape = 23, fill = "white", size = 3) +
    scale_colour_viridis_c(name = "Days since\nrelease", limits = c(0, max_days), option = "plasma") +
    scale_linetype_manual(values = gap_linetypes, name = "Gap between fixes", drop = FALSE) +
    coord_sf(xlim = cx + c(-1, 1) * half / k, ylim = cy + c(-1, 1) * half, expand = FALSE) +
    annotation_scale(location = "bl", width_hint = 0.3, text_cex = 0.6, height = unit(0.15, "cm")) +
    labs(x = NULL, y = NULL, title = tag,
         subtitle = sprintf("%s, %s\n%d fixes; %d km from release",
                            sm$collaborator, sm$firmware, sm$n_located, sm$final_disp_km)) +
    theme_wc +
    theme(axis.text = element_text(size = 6), plot.subtitle = element_text(size = 9))
}

p_tags <- wrap_plots(purrr::map(tags, plot_tag_map), ncol = 4) + plot_layout(guides = "collect")
p_tags
save_plot_retry(file.path(out_dir, "wc_individual_maps.png"), p_tags, width = 16, height = 12, dpi = 300)

## ---- 9. Message timeline ------------------------------------------------
# From season_start only: earlier bench tests would stretch the axis
timeline <- wc_messages |>
  filter(timestamp >= season_start) |>
  mutate(status = case_when(pre_deploy  ~ "pre-release",
                            is.na(lat)  ~ "no position",
                            TRUE        ~ "located"))

p_timeline <- ggplot(timeline, aes(timestamp, tag_label, colour = status)) +
  geom_point(size = 1, alpha = 0.7, position = position_jitter(height = 0.15, width = 0, seed = 1)) +
  geom_point(data = tag_info, aes(deploy_time, tag_label), inherit.aes = FALSE, shape = 124, size = 6) +
  scale_colour_manual(values = c(located = "#0072B2", "no position" = "#E69F00", "pre-release" = "grey70"),
                      name = NULL) +
  labs(x = NULL, y = NULL, title = "WildCloud messages",
       subtitle = paste0("Vertical bars = release (season_start where the sheet has none); ",
                         sum(wc_messages$timestamp < season_start), " messages before ",
                         format(season_start, "%d %b"), " not shown")) +
  theme_wc

p_timeline
save_plot_retry(file.path(out_dir, "wc_timeline.png"), p_timeline, width = 12, height = 6, dpi = 300)

## ---- 10. Sensor time series (both firmwares on common panels) ---------------
# Message-level values (3-h min/max temperature, pressure at transmission) are
# added at the message time so both firmwares fill the same three panels.
sensor_panels <- c(
  vedba_sum         = "VeDBA sum (m/s\u00b2)",
  pressure_mbar     = "Pressure (mbar)",
  pressure_now_mbar = "Pressure (mbar)",
  temp_avg_c        = "Temperature (\u00b0C)",
  temp_min_3h_c     = "Temperature (\u00b0C)",
  temp_max_3h_c     = "Temperature (\u00b0C)"
)

sensor_plot_df <- bind_rows(
  wc_sensors |> filter(!pre_deploy) |> select(tag_label, time = sample_time, variable, value),
  wc_messages |>
    filter(!pre_deploy) |>
    select(tag_label, time = timestamp, any_of(names(sensor_panels))) |>
    pivot_longer(-c(tag_label, time), names_to = "variable", values_to = "value") |>
    filter(!is.na(value))
) |>
  mutate(panel = factor(sensor_panels[variable], levels = unique(sensor_panels))) |>
  # break lines across data gaps (> 6 h) instead of drawing straight across them
  arrange(tag_label, variable, time) |>
  group_by(tag_label, variable) |>
  mutate(run = cumsum(c(TRUE, diff(as.numeric(time)) > 6 * 3600))) |>
  ungroup()

p_sensors <- ggplot(sensor_plot_df, aes(time, value, colour = variable,
                                        group = interaction(variable, run))) +
  geom_line(linewidth = 0.3) +
  # facet_wrap rather than facet_grid so every panel gets its own y range
  facet_wrap(vars(tag_label, panel), ncol = 3, scales = "free_y",
             labeller = labeller(.multi_line = FALSE)) +
  scale_colour_manual(values = c(vedba_sum = "grey20", pressure_mbar = "#0072B2",
                                 pressure_now_mbar = "#56B4E9", temp_avg_c = "#D55E00",
                                 temp_min_3h_c = "#0072B2", temp_max_3h_c = "#D55E00"),
                      name = NULL) +
  labs(x = NULL, y = NULL, title = "Sensor data after release") +
  theme_wc +
  theme(strip.text = element_text(hjust = 0, size = 8),
        legend.position = "bottom")

p_sensors
save_plot_retry(file.path(out_dir, "wc_sensors.png"), p_sensors, width = 14, height = 16, dpi = 300)

## ---- 11. Firmware comparison ----------------------------------------------
# Are the firmwares on the same footing? VeDBA baselines differ (10day has
# a compression floor of ~3.06 where 30dayFSP reports 0).
p_vedba <- wc_sensors |>
  filter(!pre_deploy, variable == "vedba_sum") |>
  ggplot(aes(value + 1, fill = firmware)) +
  geom_histogram(bins = 40, colour = "white", linewidth = 0.1, position = "identity", alpha = 0.6) +
  scale_x_log10() +
  labs(x = "VeDBA sum + 1 (m/s\u00b2, log scale)", y = "Samples", title = "VeDBA by firmware") +
  theme_wc

p_radius <- wc_messages |>
  filter(!pre_deploy, !is.na(radius_m)) |>
  ggplot(aes(collaborator, radius_m / 1000, fill = firmware)) +
  geom_boxplot(outlier.size = 0.5) +
  labs(x = NULL, y = "Sigfox radius (km)", title = "Location radius") +
  theme_wc +
  theme(legend.position = "none")   # same firmware colours as the histograms' legend

p_interval <- wc_messages |>
  filter(!pre_deploy) |>
  arrange(tag_id, timestamp) |>
  group_by(tag_id) |>
  mutate(gap_h = as.numeric(difftime(timestamp, lag(timestamp), units = "hours"))) |>
  ungroup() |>
  filter(!is.na(gap_h), gap_h > 0) |>
  ggplot(aes(gap_h, fill = firmware)) +
  geom_histogram(bins = 40, colour = "white", linewidth = 0.1, position = "identity", alpha = 0.6) +
  scale_x_log10(breaks = c(0.5, 1, 3, 12, 24, 72), labels = c("30 min", "1 h", "3 h", "12 h", "1 d", "3 d")) +
  labs(x = "Time since previous message", y = "Messages", title = "Message interval") +
  theme_wc

p_fw <- (p_vedba | p_radius | p_interval) + plot_layout(guides = "collect")
p_fw
save_plot_retry(file.path(out_dir, "wc_firmware_check.png"), p_fw, width = 15, height = 5, dpi = 300)
