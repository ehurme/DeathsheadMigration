library(tidyverse)
library(move2)
library(units)
library(sf)
library(lubridate)
library(mclust)

source("../SigfoxTagPrep/R/import_nanofox_movebank.R")
source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/pressure_to_altitude_m.R")
source("../SigfoxTagPrep/R/scan_night_wind_profile.R")
source("../SigfoxTagPrep/R/lagerveld_flight_profile.R")
source("../SigfoxTagPrep/R/extract_elevation_segments.R")

# ── 0. Load ───────────────────────────────────────────────────────────────────
moths <- import_nanofox_movebank(study_id = 4588350807)
m <- moths$full; ml <- moths$location; md <- moths$daily
save(moths, m, ml, md,
     file = "../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260710.robj")
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260710.robj")

# Great-circle initial bearing, degrees CW from N
bearing_gc <- function(lon1, lat1, lon2, lat2) {
  r    <- pi / 180
  phi1 <- lat1 * r; phi2 <- lat2 * r; dl <- (lon2 - lon1) * r
  (atan2(sin(dl) * cos(phi2),
         cos(phi1)*sin(phi2) - sin(phi1)*cos(phi2)*cos(dl)) / r) %% 360
}

# ── 1. Promote track attributes; add event-level deploy timestamp ──────────────
# individual_local_identifier lives in event data; copy to track data so
# mt_track_data() exposes it for the deploy-on coordinate lookup below
m  <- move2::mt_as_track_attribute(m,  "individual_local_identifier", .keep = TRUE)
m  <- move2::mt_as_event_attribute(m,  "deploy_on_timestamp", .keep = TRUE)
ml <- move2::mt_as_event_attribute(ml, "deploy_on_timestamp", .keep = TRUE)
md <- move2::mt_as_event_attribute(md, "deploy_on_timestamp", .keep = TRUE)

track_info <- mt_track_data(m)

# Deploy-on coordinates for bearing computation only;
# displacement is already re-anchored to release point by the import function
deploy_coords <- track_info |>
  transmute(
    individual_local_identifier,
    deploy_lon = st_coordinates(deploy_on_location)[, "X"],
    deploy_lat = st_coordinates(deploy_on_location)[, "Y"]
  )

ml <- ml |>
  left_join(deploy_coords, by = "individual_local_identifier") |>
  mutate(
    tag_year            = year(deploy_on_timestamp),
    bearing_from_deploy = bearing_gc(deploy_lon, deploy_lat, lon, lat),
    bearing = bearing_gc(dplyr::lag(lon), dplyr::lag(lat), lon, lat), # orientation from previous location
    ground_speed = (dist_prev)/dt_prev*1000 # speed from previous location  
  )

ml$bearing |> hist()
ml$dist_prev |> hist()
ml$ground_speed |> hist(breaks = 1000)

m_df  <- m  |> sf::st_drop_geometry() |> mutate(tag_year = year(deploy_on_timestamp))
md_df <- md |> sf::st_drop_geometry() |> mutate(tag_year = year(deploy_on_timestamp))

# ── 2. Active window per individual ───────────────────────────────────────────
# Transmitter cessation is a censoring event, not evidence of motivational end
active_window <- ml |>
  sf::st_drop_geometry() |>
  group_by(individual_local_identifier) |>
  summarise(
    active_start = first(deploy_on_timestamp),
    active_end   = max(timestamp),
    active_days  = as.numeric(difftime(max(timestamp), first(deploy_on_timestamp),
                                       units = "days")),
    .groups = "drop"
  )

# ── 3. Classify individuals via GMM on net displacement ───────────────────────
SSW_MIN <- 157.5   # SSE  }
SSW_MAX <- 247.5   # WSW  } broadly SSW window

indiv_summary <- ml |>
  sf::st_drop_geometry() |>
  group_by(individual_local_identifier, tag_year) |>
  summarise(
    max_net_disp_km = max(displacement, na.rm = TRUE),
    bearing_at_max  = bearing_from_deploy[which.max(displacement)],
    max_altitude_m  = max(as.numeric(max_altitude_m), na.rm = TRUE),
    n_fixes         = n(),
    .groups = "drop"
  ) |>
  left_join(active_window |> select(individual_local_identifier, active_days),
            by = "individual_local_identifier")

# GMM on log1p(displacement) — BIC selects the number of components
fit_gmm        <- mclust::Mclust(data = log1p(indiv_summary$max_net_disp_km), G = 2:5, verbose = FALSE)
summary(fit_gmm)

non_mover_comp <- which.min(fit_gmm$parameters$mean)
mover_comps    <- setdiff(seq_len(fit_gmm$G), non_mover_comp)
# Adjacent mover component (lowest mean among movers) sets the lower boundary
mover_adj_comp <- mover_comps[which.min(fit_gmm$parameters$mean[mover_comps])]

# Midpoint of adjacent component means as the displacement threshold (log scale)
log_threshold     <- mean(fit_gmm$parameters$mean[c(non_mover_comp, mover_adj_comp)])
disp_threshold_km <- expm1(log_threshold)
message(sprintf("GMM displacement threshold: %.1f km  (%d components, model: %s)",
                disp_threshold_km, fit_gmm$G, fit_gmm$modelName))

indiv_summary <- indiv_summary |>
  mutate(
    gmm_component = fit_gmm$classification,
    p_mover       = rowSums(fit_gmm$z[, mover_comps, drop = FALSE]),
    # Directional filter is only meaningful for movers
    movement_class = case_when(
      p_mover <= 0.5                                             ~ "non-mover",
      bearing_at_max >= SSW_MIN & bearing_at_max <= SSW_MAX     ~ "migrant",
      TRUE                                                       ~ "partial-mover"
    )
  )

# ── 4. Segment flight bouts vs rest from VeDBA ────────────────────────────────

## 4a. 2025 — per-transmission-window VeDBA; single study-wide threshold
m_2025 <- m_df |>
  filter(tag_year == 2025) |>
  mutate(vedba_window = coalesce(vedba, vedba_sum))

vedba_thresh_2025 <- m_2025 |>
  filter(vedba_window > 0, !is.na(vedba_window)) |>
  summarise(th = median(vedba_window)) |>
  pull(th)

m_2025 <- m_2025 |>
  mutate(flight_bout = !is.na(vedba_window) & vedba_window >= vedba_thresh_2025)

## 4b. 2024 — daily summaries; normalise by actual gap because missed messages
## cause daily_total_vedba_24h to accumulate beyond one day
md_2024 <- md_df |>
  filter(tag_year == 2024) |>
  group_by(individual_local_identifier) |>
  arrange(timestamp) |>
  mutate(
    days_since_last = as.numeric(difftime(timestamp, lag(timestamp), units = "days")),
    vedba_per_day   = daily_total_vedba_24h / pmax(days_since_last, 1),
    act_pct_per_day = tinyfox_activity_percent_last_24h / pmax(days_since_last, 1)
  ) |>
  ungroup()
# md_2024$vedba_per_day |> plot()

vedba_thresh_2024 <- md_2024 |>
  filter(vedba_per_day > 0, !is.na(vedba_per_day)) |>
  summarise(th = median(vedba_per_day)) |>
  pull(th)


md_2024 <- md_2024 |>
  mutate(flight_bout = !is.na(vedba_per_day) & vedba_per_day >= vedba_thresh_2024)

# ── 5. Individual-night modelling unit ────────────────────────────────────────
# Night N = noon day N → noon day N+1; 12-h offset keeps nocturnal bouts intact
ml_night <- ml |>
  sf::st_drop_geometry() |>
  mutate(night = as.Date(timestamp - lubridate::hours(12)),
         net_displacement_km = displacement) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    n_fixes         = n(),
    disp_start_km   = net_displacement_km[which.min(timestamp)],
    disp_end_km     = net_displacement_km[which.max(timestamp)],
    nightly_disp_km = disp_end_km - disp_start_km,
    bearing_deg     = bearing_from_deploy[which.max(net_displacement_km)],
    max_altitude_m  = max(as.numeric(max_altitude_m), na.rm = TRUE),
    .groups = "drop"
  )

m_night <- m_df |>
  mutate(night = as.Date(timestamp - lubridate::hours(12))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    temp_min_c   = min(coalesce(tinyfox_temperature_min_last_24h, external_temperature),
                       na.rm = TRUE),
    temp_max_c   = max(coalesce(tinyfox_temperature_max_last_24h, external_temperature),
                       na.rm = TRUE),
    pressure_min = min(coalesce(tinyfox_pressure_min_last_24h, barometric_pressure),
                       na.rm = TRUE),
    # 2025: sum of per-window values; 2024: cumulative column — use md_2024 instead
    vedba_effort = sum(coalesce(vedba_sum, vedba), na.rm = TRUE),
    .groups = "drop"
  )

# Supplement 2024 effort from the normalised daily table
md_night_2024 <- md_2024 |>
  mutate(night = as.Date(timestamp - lubridate::hours(12))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    vedba_effort_2024 = sum(daily_total_vedba_24h, na.rm = TRUE),
    .groups = "drop"
  )

individual_night <- ml_night |>
  left_join(m_night, by = c("individual_local_identifier", "night")) |>
  left_join(md_night_2024, by = c("individual_local_identifier", "night")) |>
  left_join(
    indiv_summary |> select(individual_local_identifier, tag_year, movement_class),
    by = "individual_local_identifier"
  ) |>
  mutate(
    vedba_effort = if_else(tag_year == 2024L, vedba_effort_2024, vedba_effort)
  ) |>
  select(-vedba_effort_2024)

# TODO scan track
# library(move2)
# mt_track_id_column(moths)
# moths <- mt_as_track_attribute(moths, "deployment_id", .keep = TRUE)
# source("../SigfoxTagPrep/R/scantrack.R")
# scan_tracks(bats_full = moths, 
#   bats_daily = md,
#   bats_loc = ml, 
#   out_dir = "../../../Dropbox/MPI/Moths/Plots/ScanTrack/")


# ── 6. ERA5 weather annotation ────────────────────────────────────────────────
era5_dir <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
p_levels  <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)

# Acherontia atropos: Vmp ~ 4.5 m/s (Dreyer et al. 2021), Vmr = Vmp × 3^(1/4)
vmp_use <- 4.5
vmr_use <- vmp_use * 3^(1/4)
vmp_sd  <- 1.0
vmr_sd  <- 1.1
out_dir <- "../../../Dropbox/MPI/Moths/Plots/WindProfile/"
min_displacement_km <- 50 
# TODO how do we define this threshold? 
# TODO what was the minimum migration distance in the Menz paper? 

# Incremental cache: ERA5 annotation is the slow step (~minutes per year).
# Cached .rds files are checked before annotation; delete to force re-annotation.
cache_dir <- "cache"
if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

# ── Cache invalidation ──────────────────────────────────────────────────────
# Delete year caches here to force re-annotation (e.g. after adding individuals
# or changing the pre-filter).  Uncomment to force re-annotation.
# file.remove(file.path(cache_dir, "ml_era5_annotated_2024.rds"))
# file.remove(file.path(cache_dir, "ml_era5_annotated_2025.rds"))

# Helper: first candidate column present AND with at least one non-NA value
.first_valid_col <- function(data, candidates, label) {
  found <- Filter(function(col) col %in% names(data) && any(!is.na(data[[col]])),
                  candidates)
  if (length(found) == 0) { message("  No non-NA ", label, " column found."); return(NULL) }
  message("  ", label, ": ", found[1])
  found[1]
}

## ── 6a / 6b. Per-year column detection, pre-filter, and ERA5 annotation ───────
# Firmware differs between 2024 and 2025 (different pressure/VeDBA/temp column
# names), so each year is processed independently to ensure the correct columns
# are selected.  Results are recombined after annotation.

.annotate_year <- function(ml_yr, individual_night_yr, yr_label, cache_dir = NULL) {
  message("\n── ", yr_label, " ──")
  yr_df <- sf::st_drop_geometry(ml_yr)

  # ── [1/4] Column detection ──────────────────────────────────────────────────
  message("  [1/4] Detecting firmware columns")
  # Column priority is firmware-specific: 2024 uses tinyfox_ prefixed daily
  # aggregates; 2025 NanoFox uses per-message avg_temp / vedba_sum / min_pressure.
  # max_altitude_m is present for both years but assumes fixed sea-level pressure
  # (1013.25 hPa); annotate_era5() corrects this via ERA5 MSLP when available.
  if (yr_label == "2024") {
    press_cands <- c("tinyfox_pressure_min_last_24h", "min_pressure",
                     "barometric_pressure", "tag_pressure")
    alt_cands   <- c("max_altitude_m", "altitude_m", "altitude")
    vedba_cands <- c("tinyfox_total_vedba", "tinyfox_diff_vedba",
                     "tinyfox_vedba_rate", "vedba_sum", "vedba")
    temp_cands  <- c("tinyfox_temperature_min_last_24h",
                     "tinyfox_temperature_max_last_24h", "external_temperature")
  } else {
    press_cands <- c("min_pressure", "barometric_pressure", "min_3h_pressure",
                     "tag_pressure", "tinyfox_pressure_min_last_24h")
    alt_cands   <- c("max_altitude_m", "height_raw", "altitude_m")
    vedba_cands <- c("vedba_sum", "vedba", "tinyfox_total_vedba")
    temp_cands  <- c("avg_temp", "external_temperature", "temperature",
                     "tag_temperature", "ambient_temperature",
                     "tinyfox_temperature_max_last_24h",
                     "tinyfox_temperature_min_last_24h")
  }

  pressure_col <- .first_valid_col(yr_df, press_cands, "tag pressure")
  altitude_col <- .first_valid_col(yr_df, alt_cands,   "altitude")
  vedba_col    <- .first_valid_col(yr_df, vedba_cands,  "VeDBA")
  temp_col     <- .first_valid_col(yr_df, temp_cands,   "temperature")

  # ── [2/4] Pre-filter to candidate migration nights ──────────────────────────
  message("  [2/4] Pre-filtering to migration nights (>= ", min_displacement_km, " km)")
  mig_nights <- individual_night_yr |>
    filter(!is.na(nightly_disp_km), nightly_disp_km >= min_displacement_km) |>
    select(individual_local_identifier, night)

  message("        ", nrow(mig_nights), " candidate night(s) across ",
          length(unique(mig_nights$individual_local_identifier)), " individual(s)")

  if (nrow(mig_nights) == 0) {
    warning("No migration nights for ", yr_label, ". Annotating full year.")
    ml_mig <- ml_yr
  } else {
    keep_pairs <- mig_nights |>
      transmute(individual_local_identifier,
                dep_date = night, arr_date = night + 1L) |>
      tidyr::pivot_longer(c(dep_date, arr_date), values_to = "keep_date") |>
      select(individual_local_identifier, keep_date)

    ml_mig <- ml_yr |>
      mutate(.date = as.Date(timestamp)) |>
      dplyr::filter(
        paste(individual_local_identifier, .date) %in%
          paste(keep_pairs$individual_local_identifier, keep_pairs$keep_date)
      ) |>
      select(-.date)

    message("        Retained ", nrow(ml_mig), " / ", nrow(ml_yr), " rows for annotation")
  }
  print(ml_mig)

  # ── [3/4] ERA5 annotation ───────────────────────────────────────────────────
  cache_file <- if (!is.null(cache_dir))
    file.path(cache_dir, paste0("ml_era5_annotated_", yr_label, ".rds"))
  else NULL

  if (!is.null(cache_file) && file.exists(cache_file)) {
    message("  [3/4] Loading ERA5 annotation from cache")
    annotated <- readRDS(cache_file)
    message("        ", nrow(annotated), " rows  [", basename(cache_file), "]")
  } else {
    message("  [3/4] ERA5 annotation")
    annotated <- annotate_era5(
      data                 = ml_mig,
      era5_dir             = era5_dir,
      pressure_levels      = p_levels,
      altitude_col         = altitude_col,
      tag_pressure_col     = pressure_col,
      compute_wind_support = TRUE,
      verbose              = TRUE
    )
    if (!is.null(cache_file)) {
      saveRDS(annotated, cache_file)
      message("        Cached → ", cache_file)
    }
  }

  # ── [4/4] Done ──────────────────────────────────────────────────────────────
  message("  [4/4] Done — ", nrow(annotated), " rows annotated")

  list(
    annotated    = annotated,
    mig_nights   = mig_nights,
    yr_df        = yr_df,
    pressure_col = pressure_col,
    altitude_col = altitude_col,
    vedba_col    = vedba_col,
    temp_col     = temp_col
  )
}

res_2024 <- .annotate_year(
  ml |> dplyr::filter(tag_year == 2024),
  individual_night |> filter(tag_year == 2024),
  "2024", cache_dir
)
res_2025 <- .annotate_year(
  ml |> dplyr::filter(tag_year == 2025),
  individual_night |> filter(tag_year == 2025),
  "2025", cache_dir
)

# Recombine — ERA5 columns are name-consistent; firmware-specific columns fill NA
ml_annotated <- mt_stack(res_2024$annotated, res_2025$annotated,
                         .track_combine = "check_unique")
message("\nCombined annotated dataset: ", nrow(ml_annotated), " rows")
ml_annotated |> summary()

## ── Candidate migration nights overview plot ──────────────────────────────────
ml_df        <- sf::st_drop_geometry(ml)
mig_nights_df <- bind_rows(res_2024$mig_nights, res_2025$mig_nights)

dep_locs <- ml_df |>
  mutate(.date = as.Date(timestamp)) |>
  inner_join(mig_nights_df |> rename(.date = night),
             by = c("individual_local_identifier", ".date")) |>
  group_by(individual_local_identifier, .date) |>
  slice_max(timestamp, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(individual_local_identifier, dep_date = .date, dep_lon = lon, dep_lat = lat)

arr_locs <- ml_df |>
  mutate(.date = as.Date(timestamp)) |>
  inner_join(
    mig_nights_df |> transmute(individual_local_identifier, .date = night + 1L),
    by = c("individual_local_identifier", ".date")
  ) |>
  group_by(individual_local_identifier, .date) |>
  slice_min(timestamp, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(individual_local_identifier, arr_date = .date, arr_lon = lon, arr_lat = lat) |>
  mutate(dep_date = arr_date - 1L)

mig_events <- mig_nights_df |>
  left_join(dep_locs, by = c("individual_local_identifier", "night" = "dep_date")) |>
  left_join(arr_locs, by = c("individual_local_identifier", "night" = "dep_date"))

all_stops <- bind_rows(
  mig_events |> select(individual_local_identifier, date = night,    lon = dep_lon, lat = dep_lat),
  mig_events |> select(individual_local_identifier, date = arr_date, lon = arr_lon, lat = arr_lat)
) |>
  distinct(individual_local_identifier, date, lon, lat) |>
  arrange(individual_local_identifier, date) |>
  group_by(individual_local_identifier) |>
  mutate(stop_type = case_when(
    row_number() == 1   ~ "first_dep",
    row_number() == n() ~ "final_arr",
    TRUE                ~ "stop"
  )) |>
  ungroup()

world_cands <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
xlims_c <- range(ml_df$lon, na.rm = TRUE) + c(-1, 1)
ylims_c <- range(ml_df$lat, na.rm = TRUE) + c(-1, 1)

ts_window_start <- min(mig_events$night) - 1L
ts_window_end   <- max(mig_events$arr_date, na.rm = TRUE) + 1L

mig_shades <- mig_events |>
  transmute(xmin = as.POSIXct(night), xmax = as.POSIXct(arr_date + 1L))

.dark_ts_theme <- function() {
  theme_minimal() +
    theme(
      plot.background  = element_rect(fill = "black", color = "black"),
      panel.background = element_rect(fill = "grey10", color = NA),
      panel.grid       = element_line(colour = "grey25"),
      axis.text        = element_text(color = "grey70", size = 7),
      axis.title       = element_text(color = "grey70", size = 8),
      plot.title       = element_text(color = "white",  size = 9)
    )
}

.add_shades <- function(p) {
  if (nrow(mig_shades) > 0)
    p + geom_rect(data = mig_shades,
                  aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                  fill = "#4488FF", alpha = 0.12, inherit.aes = FALSE)
  else p
}

p_cand_map <- ggplot() +
  geom_sf(data = world_cands, fill = "grey20", col = "grey40", linewidth = 0.2) +
  geom_path(data = ml_df, aes(lon, lat, group = individual_local_identifier),
            col = "grey60", linewidth = 0.3, alpha = 0.5) +
  geom_segment(
    data = mig_events |> filter(!is.na(dep_lon), !is.na(arr_lon)),
    aes(x = dep_lon, y = dep_lat, xend = arr_lon, yend = arr_lat),
    col = "white", linewidth = 0.8, linetype = "dashed",
    arrow = arrow(length = unit(0.15, "cm"), type = "closed")
  ) +
  geom_point(data = all_stops |> filter(stop_type == "stop"),
             aes(lon, lat), col = "white", size = 2.5, shape = 21, fill = "grey40") +
  geom_point(data = all_stops |> filter(stop_type == "first_dep"),
             aes(lon, lat), col = "#4DAF4A", size = 4, shape = 16) +
  geom_point(data = all_stops |> filter(stop_type == "final_arr"),
             aes(lon, lat), col = "#FF7F00", size = 4, shape = 17) +
  geom_label(data = all_stops |> filter(!is.na(lon)),
             aes(lon, lat, label = format(date, "%m-%d")),
             size = 2.5, alpha = 0.75, fill = "black", color = "white",
             label.size = 0, nudge_y = 0.4) +
  coord_sf(xlim = xlims_c, ylim = ylims_c, expand = FALSE) +
  labs(title   = paste0(nrow(mig_events), " candidate migration night(s) — Acherontia atropos"),
       x = "Longitude", y = "Latitude",
       caption = "Green ● first dep  |  White ● stop  |  Orange ▲ final arr") +
  theme_minimal() +
  theme(
    plot.background  = element_rect(fill = "black", color = "black"),
    panel.background = element_rect(fill = "grey10", color = NA),
    panel.grid       = element_line(colour = "grey25"),
    axis.text        = element_text(color = "grey70", size = 8),
    axis.title       = element_text(color = "grey70"),
    plot.title       = element_text(color = "white"),
    plot.caption     = element_text(color = "grey60")
  )

# Sensor time-series panels built per year so each year uses its own firmware
# column — avoids cross-year NA artefacts from the combined dataset
.make_sensor_panels <- function(res, yr_label) {
  ts_yr <- res$yr_df |>
    filter(as.Date(timestamp) >= ts_window_start,
           as.Date(timestamp) <= ts_window_end)
  panels <- list()
  for (col_info in list(
    list(col = res$vedba_col,     col_y = "VeDBA",          colour = "#E69F00"),
    list(col = res$temp_col,      col_y = "Temp (°C)",      colour = "#56B4E9"),
    list(col = res$pressure_col,  col_y = "Pressure (hPa)", colour = "#009E73")
  )) {
    col <- col_info$col
    if (!is.null(col) && col %in% names(ts_yr)) {
      p <- ggplot(ts_yr |> filter(!is.na(.data[[col]])),
                  aes(as.POSIXct(timestamp), .data[[col]])) +
        geom_line(col = col_info$colour, linewidth = 0.6) +
        geom_point(col = col_info$colour, size = 1.2) +
        labs(x = NULL, y = paste0(col_info$col_y, " (", yr_label, ")")) +
        .dark_ts_theme()
      panels[[paste0(col_info$col_y, "_", yr_label)]] <- .add_shades(p)
    }
  }
  panels
}

sensor_panels <- c(
  .make_sensor_panels(res_2024, "2024"),
  .make_sensor_panels(res_2025, "2025")
)

if (length(sensor_panels) == 0) {
  print(p_cand_map)
} else {
  library(cowplot)
  ts_stack     <- cowplot::plot_grid(plotlist = sensor_panels, ncol = 1, align = "v")
  p_candidates <- cowplot::plot_grid(p_cand_map, ts_stack, ncol = 2, rel_widths = c(1.2, 1))
  print(p_candidates)
}

## ── Find qualifying migration nights (per year → combined) ────────────────────
# Run separately so each year passes the correct firmware pressure column to
# find_complete_nights(); pressure_col_used in the output is then correct per row.
good_nights_2024 <- find_complete_nights(
  data                = res_2024$annotated,
  pressure_levels     = p_levels,
  min_displacement_km = min_displacement_km,
  min_coverage        = 0.25,
  pressure_col        = res_2024$pressure_col,
  verbose             = TRUE
)
good_nights_2025 <- find_complete_nights(
  data                = res_2025$annotated,
  pressure_levels     = p_levels,
  min_displacement_km = min_displacement_km,
  min_coverage        = 0.25,
  pressure_col        = res_2025$pressure_col,
  verbose             = TRUE
)
good_nights <- bind_rows(good_nights_2024, good_nights_2025)
print(good_nights)

cat("\nQualifying nights by individual:\n")
print(table(good_nights$individual_local_identifier))

## ── Join nightly wind support to individual-night modelling unit ──────────────
wind_night <- ml_annotated |>
  sf::st_drop_geometry() |>
  mutate(night = as.Date(timestamp - hours(12))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    wind_support_flight_mean = mean(wind_support_flight, na.rm = TRUE),
    crosswind_flight_mean    = mean(crosswind_flight,    na.rm = TRUE),
    wind_speed_flight_mean   = mean(wind_speed_flight,   na.rm = TRUE),
    airspeed_flight_mean     = mean(airspeed_flight,     na.rm = TRUE),
    best_wind_support_mean   = mean(best_wind_support,   na.rm = TRUE),
    at_best_wind_pct         = mean(at_best_wind,        na.rm = TRUE),
    matched_pressure_mode    = {
      lv <- matched_pressure_level[!is.na(matched_pressure_level)]
      if (length(lv) > 0)
        as.numeric(names(sort(table(lv), decreasing = TRUE)[1]))
      else NA_real_
    },
    .groups = "drop"
  )

individual_night <- individual_night |>
  left_join(wind_night, by = c("individual_local_identifier", "night"))

saveRDS(individual_night, file.path(cache_dir, "individual_night_wind.rds"))
saveRDS(good_nights,      file.path(cache_dir, "good_nights.rds"))
message("Saved individual_night + good_nights to cache/")

## ── Generate wind-profile plots for qualifying nights ─────────────────────────
# pressure_col_used is returned by find_complete_nights — correct per year
pb_plots <- utils::txtProgressBar(min = 0, max = nrow(good_nights), style = 3)
for (i in seq_len(nrow(good_nights))) {
  night_i <- good_nights[i, ]
  message(
    "\n[", i, "/", nrow(good_nights), "] ",
    night_i$individual_local_identifier, "  ",
    night_i$night_date,
    "  (", night_i$displacement_km, " km, ",
    round(night_i$era5_coverage * 100), "% ERA5 coverage)"
  )
  try({
    scan_night_wind_profile(
      data            = ml_annotated,
      individual_id   = night_i$individual_local_identifier,
      t_dep           = night_i$t_dep,
      t_arr           = night_i$t_arr,
      pressure_levels = p_levels,
      pressure_col    = night_i$pressure_col_used,
      vmp_sl_ms       = vmp_use,
      vmr_sl_ms       = vmr_use,
      vmp_sd_ms       = vmp_sd,
      vmr_sd_ms       = vmr_sd,
      species_label   = "Acherontia atropos",
      elev_z          = 6,
      buffer_deg      = 1.5,
      out_path        = out_dir,
      theme_dark      = FALSE,
      verbose         = TRUE
    )
  })
  utils::setTxtProgressBar(pb_plots, i)
}
close(pb_plots)

## ── Wind-selection summary per individual ─────────────────────────────────────
ml_annotated |>
  sf::st_drop_geometry() |>
  filter(!is.na(at_best_wind)) |>
  group_by(individual_local_identifier) |>
  summarise(
    n_fixes           = n(),
    pct_at_best_wind  = round(mean(at_best_wind,        na.rm = TRUE) * 100, 1),
    mean_ws_flight    = round(mean(wind_support_flight, na.rm = TRUE), 2),
    mean_cw_flight    = round(mean(crosswind_flight,    na.rm = TRUE), 2),
    mean_spd_flight   = round(mean(wind_speed_flight,   na.rm = TRUE), 2),
    mean_ws_best      = round(mean(best_wind_support,   na.rm = TRUE), 2),
    mean_airspeed     = round(mean(airspeed_flight,     na.rm = TRUE), 2),
    .groups = "drop"
  ) |>
  arrange(desc(pct_at_best_wind)) |>
  print()

## ── Wind selectivity: overall multi-night summary plot ───────────────────────
# Compare wind support at (a) random level, (b) actual flight level, (c) best level.
# Null expectation = mean across all available pressure levels per fix.
if (nrow(good_nights) > 0 && !is.null(ml_annotated) && nrow(ml_annotated) > 0) {
  ws_lvl_cols <- paste0("wind_support_", p_levels)
  df_annotated <- as.data.frame(sf::st_drop_geometry(ml_annotated))
  ws_lvl_cols  <- ws_lvl_cols[ws_lvl_cols %in% names(df_annotated)]

  # ── Diagnostics ──
  message("ws_lvl_cols found: ", paste(ws_lvl_cols, collapse = ", "))
  if (length(ws_lvl_cols) > 0)
    message("class of ", ws_lvl_cols[1], ": ", class(df_annotated[[ws_lvl_cols[1]]]),
            "  range: ", paste(round(range(df_annotated[[ws_lvl_cols[1]]], na.rm = TRUE), 2), collapse = " – "))
  message("wind_support_flight class: ", class(df_annotated$wind_support_flight),
          "  range: ", paste(round(range(as.numeric(df_annotated$wind_support_flight), na.rm = TRUE), 2), collapse = " – "))
  message("best_wind_support class: ", class(df_annotated$best_wind_support),
          "  range: ", paste(round(range(as.numeric(df_annotated$best_wind_support), na.rm = TRUE), 2), collapse = " – "))
  message("at_best_wind: ", sum(!is.na(df_annotated$at_best_wind)), " non-NA / ", nrow(df_annotated), " total",
          "  class: ", class(df_annotated$at_best_wind))
  message("good_nights rows: ", nrow(good_nights),
          "  t_dep class: ", class(good_nights$t_dep))
  # ── End diagnostics ──

  mig_fixes <- lapply(seq_len(nrow(good_nights)), function(i) {
    ni <- good_nights[i, ]
    df_annotated |>
      filter(
        individual_local_identifier == ni$individual_local_identifier,
        timestamp >= ni$t_dep,
        timestamp <= ni$t_arr
      ) |>
      mutate(night_date = ni$night_date)
  }) |> bind_rows()

  message("mig_fixes rows: ", nrow(mig_fixes))

  if (nrow(mig_fixes) > 0 && length(ws_lvl_cols) > 0) {
    null_mat <- as.matrix(mig_fixes[, ws_lvl_cols, drop = FALSE])
    message("null_mat range: ", paste(round(range(null_mat, na.rm = TRUE), 2), collapse = " – "))
    mig_fixes$ws_null <- rowMeans(null_mat, na.rm = TRUE)

    ws_night <- mig_fixes |>
      filter(!is.na(wind_support_flight)) |>
      group_by(individual_local_identifier, night_date) |>
      summarise(
        ws_flight   = mean(wind_support_flight, na.rm = TRUE),
        ws_best     = mean(best_wind_support,   na.rm = TRUE),
        ws_null     = mean(ws_null,             na.rm = TRUE),
        at_best_pct = mean(at_best_wind,        na.rm = TRUE) * 100,
        n_fixes     = n(),
        .groups     = "drop"
      )

    ws_long <- ws_night |>
      select(individual_local_identifier, night_date,
             `Random\n(mean levels)` = ws_null,
             `Observed\n(flight level)` = ws_flight,
             `Best available` = ws_best) |>
      pivot_longer(-c(individual_local_identifier, night_date),
                   names_to = "source", values_to = "ws_ms") |>
      mutate(source = factor(source,
                             levels = c("Random\n(mean levels)",
                                        "Observed\n(flight level)",
                                        "Best available")))

    p_ws_comp <- ggplot(ws_long, aes(source, ws_ms)) +
      geom_line(aes(group = paste(individual_local_identifier, night_date)),
                col = "grey70", linewidth = 0.5) +
      geom_boxplot(aes(fill = source), alpha = 0.6, width = 0.4, outlier.shape = NA) +
      geom_jitter(aes(col = individual_local_identifier), width = 0.07, size = 2.5) +
      geom_hline(yintercept = 0, linetype = "dashed", col = "grey40") +
      scale_fill_manual(values = c("grey70", "#E69F00", "#009E73"), guide = "none") +
      labs(
        title    = expression(italic("Acherontia atropos") ~ "— wind support during migration"),
        subtitle = sprintf("%d qualifying nights, %d individuals",
                           nrow(ws_night),
                           length(unique(ws_night$individual_local_identifier))),
        x = NULL, y = "Mean nightly wind support (m/s)",
        col = "Individual"
      ) +
      theme_bw(base_size = 12)

    # Panel B: % of fixes at optimal pressure level vs chance
    # (only available when flight pressure is recorded; NanoFox 2025 omits it)
    at_best_data <- ws_night |> filter(!is.nan(at_best_pct) & !is.na(at_best_pct))

    library(cowplot)
    if (nrow(at_best_data) > 0) {
      chance_pct <- 100 / length(p_levels)

      p_at_best <- ggplot(at_best_data,
                          aes(x = reorder(individual_local_identifier, at_best_pct),
                              y = at_best_pct,
                              fill = individual_local_identifier)) +
        geom_col(alpha = 0.8, show.legend = FALSE) +
        geom_hline(yintercept = chance_pct, linetype = "dashed", col = "grey40") +
        annotate("text", x = 0.6, y = chance_pct,
                 label = sprintf("Chance (%.0f%%)", chance_pct),
                 hjust = 0, vjust = -0.4, col = "grey40", size = 3.5) +
        scale_fill_viridis_d() +
        coord_flip() +
        labs(
          title = "% fixes at optimal wind level",
          x     = NULL,
          y     = "% of migration-night fixes at best pressure level"
        ) +
        theme_bw(base_size = 12)

      p_selectivity <- cowplot::plot_grid(p_ws_comp, p_at_best,
                                          ncol = 2, rel_widths = c(1.6, 1),
                                          labels = c("A", "B"))
    } else {
      message("at_best_wind all NA (no flight pressure recorded) — saving panel A only")
      p_selectivity <- p_ws_comp
    }
    print(p_selectivity)
    ggsave(file.path(out_dir, "wind_selectivity_summary.pdf"),
           p_selectivity, width = 14, height = 6)
    message(sprintf("Saved: %s", file.path(out_dir, "wind_selectivity_summary.pdf")))

    # Simple Wilcoxon test: is observed wind support greater than random?
    if (nrow(ws_night) >= 3) {
      wt <- wilcox.test(ws_night$ws_flight, ws_night$ws_null,
                        paired = TRUE, alternative = "greater")
      message(sprintf(
        "Wilcoxon signed-rank (observed > random): V = %.0f, p = %.4f, n = %d nights",
        wt$statistic, wt$p.value, nrow(ws_night)
      ))
    }
  }
}

# ── 7. Visualisation ──────────────────────────────────────────────────────────
world        <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
extent_final <- terra::ext(0, 15, 40, 50)
buffer_final <- 1

# Tracks coloured by year
ggplot() +
  geom_sf(data = world, col = "black", fill = "darkgrey") +
  geom_path(data = ml, aes(lon, lat, group = individual_local_identifier),
            col = "black", linewidth = .3) +
  geom_sf(data = ml, aes(col = factor(tag_year)), size = 2) +
  xlab("Longitude") + ylab("Latitude") +
  scale_color_viridis_d(name = "Year", begin = 0.1, end = 1) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  coord_sf(
    xlim = c(extent_final[1] - buffer_final, extent_final[2] + buffer_final),
    ylim = c(extent_final[3] - buffer_final, extent_final[4] + buffer_final)
  ) +
  theme_minimal() +
  theme(
    axis.text    = element_text(size = 10, colour = 1),
    legend.text  = element_text(size = 10, colour = 1),
    legend.title = element_text(size = 10, colour = 1),
    legend.position = "bottom"
  )

# Net displacement histogram by movement class
indiv_summary |>
  ggplot(aes(max_net_disp_km, fill = movement_class)) +
  geom_histogram(bins = 30) +
  geom_vline(xintercept = disp_threshold_km, linetype = "dashed") +
  scale_fill_viridis_d() +
  xlab("Max net displacement from release (km)") +
  theme_bw()

# Altitude profile for migrants
ggplot(
  ml |> filter(individual_local_identifier %in%
    indiv_summary$individual_local_identifier[indiv_summary$movement_class == "migrant"]),
  aes(displacement, as.numeric(max_altitude_m))
) +
  geom_path() +
  facet_wrap(~individual_local_identifier) +
  ylab("Altitude (m asl)") + xlab("Net displacement from release (km)") +
  theme_bw()
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_Migration_Altitude.pdf")


# Does total nightly altitude above ground predict distance traveled?
ml$max_altitude_m |> summary(na.rm = TRUE)
md$altitude_m |> summary(na.rm = TRUE)
md$daily_alt_night_max_m |> summary()
plot(md$daily_alt_night_max_m)