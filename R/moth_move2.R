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
# moths <- import_nanofox_movebank(study_id = 4588350807)
# m <- moths$full; ml <- moths$location; md <- moths$daily
# save(moths, m, ml, md,
#      file = "../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")
load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2.robj")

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
    bearing_from_deploy = bearing_gc(deploy_lon, deploy_lat, lon, lat)
  )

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

# ── 6. ERA5 weather annotation ────────────────────────────────────────────────
era5_dir <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
p_levels <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)

# NanoFox reports tinyfox_pressure_min_last_24h; no GPS altitude column
press_candidates <- c("barometric_pressure", "min_3h_pressure",
                      "tag_pressure", "tinyfox_pressure_min_last_24h")
pressure_col <- press_candidates[press_candidates %in% names(ml)][1]
if (is.na(pressure_col)) {
  pressure_col <- NULL
  message("No tag pressure column found.")
} else {
  message("Using tag pressure column: ", pressure_col)
}

ml_annotated <- annotate_era5(
  data                 = ml,
  era5_dir             = era5_dir,
  pressure_levels      = p_levels,
  altitude_col         = NULL,
  tag_pressure_col     = pressure_col,
  compute_wind_support = TRUE,
  verbose              = TRUE
)

# ── Find qualifying migration nights ──────────────────────────────────────────
# min_displacement_km = 50: moths fly 50–200 km per night (lower than bats)
good_nights <- find_complete_nights(
  data                = ml_annotated,
  pressure_levels     = p_levels,
  min_displacement_km = 50,
  min_coverage        = 0.5,
  pressure_col        = pressure_col,
  verbose             = TRUE
)
print(good_nights)

cat("\nQualifying nights by individual:\n")
print(table(good_nights$individual_local_identifier))

# ── Join nightly wind support to individual-night modelling unit ──────────────
wind_night <- ml_annotated |>
  sf::st_drop_geometry() |>
  mutate(night = as.Date(timestamp - hours(12))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    wind_support_flight_mean = mean(wind_support_flight, na.rm = TRUE),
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

# ── Generate wind-profile plots for qualifying nights ─────────────────────────
# Acherontia atropos: large hawkmoth; Vmp ~ 4.5 m/s (Dreyer et al. 2021,
# Science Advances), Vmr = Vmp × 3^(1/4) ≈ 5.9 m/s
vmp_use <- 4.5
vmr_use <- vmp_use * 3^(1/4)

out_dir <- "../../../Dropbox/MPI/Moths/Plots/WindProfile/"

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
      pressure_col    = pressure_col,
      vmp_sl_ms       = vmp_use,
      vmr_sl_ms       = vmr_use,
      species_label   = "Acherontia atropos",
      elev_z          = 6,
      buffer_deg      = 1.5,
      out_path        = out_dir,
      theme_dark      = FALSE,
      verbose         = TRUE
    )
  })
}

# ── Wind-selection summary per individual ─────────────────────────────────────
ml_annotated |>
  sf::st_drop_geometry() |>
  filter(!is.na(at_best_wind)) |>
  group_by(individual_local_identifier) |>
  summarise(
    n_fixes          = n(),
    pct_at_best_wind = round(mean(at_best_wind,        na.rm = TRUE) * 100, 1),
    mean_ws_flight   = round(mean(wind_support_flight, na.rm = TRUE), 2),
    mean_ws_best     = round(mean(best_wind_support,   na.rm = TRUE), 2),
    mean_airspeed    = round(mean(airspeed_flight,     na.rm = TRUE), 2),
    .groups = "drop"
  ) |>
  arrange(desc(pct_at_best_wind)) |>
  print()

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
