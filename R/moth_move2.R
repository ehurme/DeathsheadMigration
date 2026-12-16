# .libPaths("C:/Program Files/R/R-4.6.1/library")
library(tidyverse)
library(move2)
library(units)
library(sf)
library(lubridate)
library(mclust)
library(elevatr)
library(tidyterra)
library(viridisLite)

source("../SigfoxTagPrep/R/import_nanofox_movebank.R")
source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/pressure_to_altitude_m.R")
source("../SigfoxTagPrep/R/scan_night_wind_profile.R")
source("../SigfoxTagPrep/R/lagerveld_flight_profile.R")
source("../SigfoxTagPrep/R/extract_elevation_segments.R")
source("R/shared.R")   # thresholds, flight speeds, safe_min/max, save_plot_retry

# ── 0. Load ───────────────────────────────────────────────────────────────────
# Downloads only when the snapshot is missing, so a full run never overwrites
# a dated snapshot with newer data. For a new download, change the date here
# (and in the scripts that load this snapshot).
snapshot_file <- "../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260828.robj"
if (!file.exists(snapshot_file)) {
  moths <- import_nanofox_movebank(study_id = 4588350807)
  m <- moths$full; ml <- moths$location; md <- moths$daily
  save(moths, m, ml, md, file = snapshot_file)
}
load(snapshot_file)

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
  arrange(individual_local_identifier, timestamp) |>
  group_by(individual_local_identifier) |>
  mutate(
    tag_year            = year(deploy_on_timestamp),
    bearing_from_deploy = bearing_gc(deploy_lon, deploy_lat, lon, lat),
    bearing             = bearing_gc(dplyr::lag(lon), dplyr::lag(lat), lon, lat),
    ground_speed        = dist_prev / dt_prev * 1000
  ) |>
  ungroup()

ml$bearing |> hist()
ml$dist_prev |> hist()
ml$ground_speed |> hist(breaks = 1000)

m_df  <- m  |> sf::st_drop_geometry() |> mutate(tag_year = year(deploy_on_timestamp))
md_df <- md |> sf::st_drop_geometry() |> mutate(tag_year = year(deploy_on_timestamp))

mlines <- ml |> 
  move2::mt_track_lines(
    id = first(individual_local_identifier))

mapview::mapview(mlines, zcol = "id", 
color = viridisLite::turbo(n = 36))+
  mapview::mapview(ml) #, zcol = "individual_local_identifier")


# ---- Individual scan-track plots ----
source("../SigfoxTagPrep/R/scantrack.R")
m$tag_fell_off |> table()
ml$tag_fell_off |> table()
md$tag_fell_off |> table()

# All individuals — 
res_serial <- scan_tracks(
  bats_full = m,
  bats_loc = ml,
  bats_daily = md,
  # tags = test_tag,
  parallel = TRUE,
  workers = 4,
  overwrite = FALSE,   # skip existing PNGs; set TRUE after the data or plot code change
  out_dir = "../../../Dropbox/MPI/Moths/Plots/ScanTrack/",
  elev_z = 5
)
# Filter out fixes flagged as tag_fell_off == TRUE before downstream analyses
# (kept unfiltered above for diagnostic scan_tracks plots)
if ("tag_fell_off" %in% names(ml)) {
  n_drop_ml <- sum(ml$tag_fell_off %in% TRUE)
  if (n_drop_ml > 0) {
    message("Dropping ", n_drop_ml, " location fix(es) flagged tag_fell_off == TRUE")
    ml <- ml |> filter(is.na(tag_fell_off) | !tag_fell_off)
  }
}
if ("tag_fell_off" %in% names(m_df)) {
  n_drop_m <- sum(m_df$tag_fell_off %in% TRUE)
  if (n_drop_m > 0) {
    message("Dropping ", n_drop_m, " full-sensor row(s) flagged tag_fell_off == TRUE")
    m_df <- m_df |> filter(is.na(tag_fell_off) | !tag_fell_off)
  }
}
if ("tag_fell_off" %in% names(md_df)) {
  md_df <- md_df |> filter(is.na(tag_fell_off) | !tag_fell_off)
}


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
active_window24 <- m |>
  sf::st_drop_geometry() |>
  group_by(individual_local_identifier) |>
  # tag_fell_off already encodes activity via tinyfox_vedba_rate_threshold = 2440
  # (see .detect_tag_fell_off_loc() in import_nanofox_movebank.R) — an extra ad
  # hoc VeDBA cutoff here would double-filter on a different, undocumented value
  filter(tag_fell_off == FALSE) |>
  summarise(
    active_start = first(deploy_on_timestamp),
    active_end   = max(timestamp),
    active_days  = as.numeric(difftime(max(timestamp), first(deploy_on_timestamp),
                                       units = "days")),
    .groups = "drop"
  )
plot(m$tag_fell_off, m$tinyfox_vedba_rate)

  
# ── 3. Classify individuals via GMM on net displacement ───────────────────────
# SSW_MIN / SSW_MAX (broadly SSW heading window): R/shared.R

indiv_summary <- ml |>
  sf::st_drop_geometry() |>
  group_by(individual_local_identifier, tag_year) |>
  summarise(
    max_net_disp_km = max(displacement, na.rm = TRUE),
    bearing_at_max  = bearing_from_deploy[which.max(displacement)],
    max_altitude_m  = safe_max(as.numeric(max_altitude_m)),
    n_fixes         = n(),
    .groups = "drop"
  ) |>
  left_join(active_window |> select(individual_local_identifier, active_days),
            by = "individual_local_identifier")

# GMM on max net displacement (km) — BIC selects the number of components
fit_gmm        <- mclust::Mclust(data = indiv_summary$max_net_disp_km, G = 2:5, verbose = FALSE)
summary(fit_gmm)

non_mover_comp <- which.min(fit_gmm$parameters$mean)
mover_comps    <- setdiff(seq_len(fit_gmm$G), non_mover_comp)
# Adjacent mover component (lowest mean among movers) sets the lower boundary
mover_adj_comp <- mover_comps[which.min(fit_gmm$parameters$mean[mover_comps])]

# Midpoint of adjacent component means as the displacement threshold (km)
disp_threshold_km     <- mean(fit_gmm$parameters$mean[c(non_mover_comp, mover_adj_comp)])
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

## ── GMM diagnostic plot: fitted components vs observed displacement ──────────
disp       <- indiv_summary$max_net_disp_km
gmm_x      <- seq(min(disp), max(disp), length.out = 512)
sigmasq    <- fit_gmm$parameters$variance$sigmasq
sigmasq    <- rep_len(sigmasq, fit_gmm$G)   # single value when model shares variance across components

gmm_dens <- lapply(seq_len(fit_gmm$G), function(k) {
  data.frame(disp  = gmm_x,
    density   = fit_gmm$parameters$pro[k] *
      dnorm(gmm_x, mean = fit_gmm$parameters$mean[k], sd = sqrt(sigmasq[k])),
    component = factor(k, levels = seq_len(fit_gmm$G),
                       labels = if (k == non_mover_comp) "non-mover" else paste0("mover ", k))
  )
}) |> bind_rows()

p_gmm <- ggplot() +
  geom_histogram(data = indiv_summary,
                 aes(x = max_net_disp_km, y = after_stat(density)),
                 bins = 30, fill = "grey80", col = "white") +
  geom_line(data = gmm_dens, aes(
  disp, density, col = component), linewidth = 1) +
  geom_vline(xintercept = disp_threshold_km, linetype = "dashed", col = "black") +
  annotate("text", x = disp_threshold_km, y = Inf, label = sprintf("  %.1f km", disp_threshold_km),
           hjust = 0, vjust = 1.5, size = 3.5) +
  scale_color_viridis_d(name = "GMM component") +
  labs(
    title    = sprintf("GMM on net displacement: %d components (model %s)",
                       fit_gmm$G, fit_gmm$modelName),
    subtitle = "Dashed line = classification threshold (midpoint of non-mover / adjacent mover means)",
    x = "Max net displacement from release (km)", y = "Density"
  ) +
  theme_bw()
print(p_gmm)

# ── 4. Segment flight bouts vs rest from VeDBA ────────────────────────────────
# Normalize both tag types to mean VEDBA per one-second accelerometer burst
# before thresholding or comparing activity. See the VEDBA calculation guide in
# SigfoxTagPrep/claude/vedba_calculation_guide.md for column definitions.
NANOFOX_BURSTS_PER_WINDOW <- 18L   # one 36-min window = 18 two-minute bursts
NANOFOX_WINDOWS_PER_MSG   <- 5L    # vedba1:vedba5 in each full message
NANOFOX_BURSTS_PER_MSG    <- NANOFOX_BURSTS_PER_WINDOW * NANOFOX_WINDOWS_PER_MSG  # 90

## 4a. 2025 — Nanofox VEDBA normalised to per-burst (per sample)
# import_nanofox_movebank() auto-corrects Nanofox Movebank exports from
# per-sample scaling (÷504) to per-burst scaling (÷18).
# Sensor rows (`vedba`) are single 36-min windows (18 bursts), whereas location
# rows (`vedba_sum`) are rolling 3-h sums of five 36-min windows (90 bursts).
# Divide each by its own burst count so 36-min sensor rows are not under-scaled
# by 5x, and compute thresholds on the 36-min sensor rows (avoiding double-
# counting the same bursts via both `vedba` and `vedba_sum`).
m_2025 <- m_df |>
  filter(tag_year == 2025) |>
  mutate(
    vedba_per_sample = case_when(
      !is.na(vedba)     ~ vedba / NANOFOX_BURSTS_PER_WINDOW,
      !is.na(vedba_sum) ~ vedba_sum / NANOFOX_BURSTS_PER_MSG,
      TRUE              ~ NA_real_
    )
  )

vedba_thresh_2025 <- m_2025 |>
  filter(!is.na(vedba), vedba_per_sample > 0) |>
  summarise(th = median(vedba_per_sample)) |>
  pull(th)
if (!is.finite(vedba_thresh_2025)) {
  vedba_thresh_2025 <- m_2025 |>
    filter(vedba_per_sample > 0, !is.na(vedba_per_sample)) |>
    summarise(th = median(vedba_per_sample)) |>
    pull(th)
}

m_2025 <- m_2025 |>
  mutate(flight_bout = !is.na(vedba_per_sample) & vedba_per_sample >= vedba_thresh_2025)

## 4b. 2024 — TinyfoxBatt daily VEDBA normalised to per sample
# daily_total_vedba_24h is the 24-hour sum of the four transmitted intervals.
# daily_total_vedba_24h_n is the number of one-second bursts in that day.
# Divide the daily total by the burst count to obtain mean VEDBA per burst;
# do not rescale by days_since_last because the daily variables are already
# aggregated to a 24-hour window.
md_2024 <- md_df |>
  filter(tag_year == 2024) |>
  group_by(individual_local_identifier) |>
  arrange(timestamp) |>
  mutate(
    days_since_last = as.numeric(difftime(timestamp, lag(timestamp), units = "days")),
    vedba_per_sample = daily_total_vedba_24h / pmax(daily_total_vedba_24h_n, 1),
    act_pct_per_day = tinyfox_activity_percent_last_24h / pmax(days_since_last, 1)
  ) |>
  ungroup()
# md_2024$vedba_per_sample |> plot()

vedba_thresh_2024 <- md_2024 |>
  filter(vedba_per_sample > 0, !is.na(vedba_per_sample)) |>
  summarise(th = median(vedba_per_sample)) |>
  pull(th)

md_2024 <- md_2024 |>
  mutate(flight_bout = !is.na(vedba_per_sample) & vedba_per_sample >= vedba_thresh_2024)

# ── 5. Individual-night modelling unit ────────────────────────────────────────
# Night N = local solar noon day N → local solar noon day N+1; Haversine
# displacement from end of consecutive previous night (or start of this night)
# avoids underestimating perpendicular flights and captures TinyFox/1-fix nights.
ml_night <- ml |>
  sf::st_drop_geometry() |>
  arrange(individual_local_identifier, timestamp) |>
  mutate(
    night = as.Date(as.POSIXct(
      as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
      origin = "1970-01-01", tz = "UTC"
    )),
    net_displacement_km = displacement
  ) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    n_fixes         = n(),
    lon_start       = first(lon),
    lat_start       = first(lat),
    lon_end         = last(lon),
    lat_end         = last(lat),
    disp_start_km   = first(net_displacement_km),
    disp_end_km     = last(net_displacement_km),
    radial_disp_km  = disp_end_km - disp_start_km,
    bearing_deg     = bearing_from_deploy[which.max(net_displacement_km)],
    max_altitude_m  = safe_max(as.numeric(max_altitude_m)),
    .groups = "drop_last"
  ) |>
  arrange(night, .by_group = TRUE) |>
  mutate(
    is_consec       = !is.na(lag(night)) & as.integer(night - lag(night)) == 1L,
    ref_lon         = if_else(is_consec, lag(lon_end), lon_start),
    ref_lat         = if_else(is_consec, lag(lat_end), lat_start),
    nightly_disp_km = geosphere::distHaversine(cbind(ref_lon, ref_lat), cbind(lon_end, lat_end)) / 1000
  ) |>
  ungroup() |>
  select(-is_consec, -ref_lon, -ref_lat)

m_night <- m_df |>
  mutate(
    night = as.Date(as.POSIXct(
      as.numeric(timestamp) + coalesce(lon, 0) / 15 * 3600 - 12 * 3600,
      origin = "1970-01-01", tz = "UTC"
    ))
  ) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    temp_min_c   = safe_min(coalesce(tinyfox_temperature_min_last_24h, external_temperature)),
    temp_max_c   = safe_max(coalesce(tinyfox_temperature_max_last_24h, external_temperature)),
    pressure_min = safe_min(coalesce(tinyfox_pressure_min_last_24h, barometric_pressure)),
    # 2025 (Nanofox): mean VEDBA per one-second burst. Prefer 36-min sensor rows
    # (÷18 bursts) when present, falling back to 3-h location sums (÷90 bursts)
    # without mixing or double-counting the two.
    vedba_effort = if (any(!is.na(vedba))) {
      mean(vedba / NANOFOX_BURSTS_PER_WINDOW, na.rm = TRUE)
    } else if (any(!is.na(vedba_sum))) {
      mean(vedba_sum / NANOFOX_BURSTS_PER_MSG, na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  )

# vedba_effort is now mean VEDBA per one-second burst for both years
ggplot(m_night, aes(factor(year(night)), vedba_effort))+geom_violin()



# Supplement 2024 effort from the normalised daily table
md_night_2024 <- md_2024 |>
  mutate(night = as.Date(as.POSIXct(
    as.numeric(timestamp) + coalesce(lon, 0) / 15 * 3600 - 12 * 3600,
    origin = "1970-01-01", tz = "UTC"
  ))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    # 2024 (TinyfoxBatt): mean VEDBA per one-second burst.
    vedba_effort_2024 = mean(vedba_per_sample, na.rm = TRUE),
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
# moths <- mt_as_track_attribute(m, "deployment_id", .keep = TRUE)
source("../SigfoxTagPrep/R/scantrack.R")
scan_tracks(bats_full = m,
  bats_daily = md,
  bats_loc = ml,
  out_dir = "../../../Dropbox/MPI/Moths/Plots/ScanTrack/")
# 9EB5BA - missing vedba

# ── 6. ERA5 weather annotation ────────────────────────────────────────────────
era5_dir <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
p_levels  <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)

# vmp_use / vmr_use / vmp_sd / vmr_sd and min_displacement_km: R/shared.R
out_dir <- "../../../Dropbox/MPI/Moths/Plots/WindProfile/"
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
                prev_date = night - 1L, dep_date = night, arr_date = night + 1L) |>
      tidyr::pivot_longer(c(prev_date, dep_date, arr_date), values_to = "keep_date") |>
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
    if (!setequal(paste(annotated$individual_local_identifier, annotated$timestamp),
                  paste(ml_mig$individual_local_identifier, ml_mig$timestamp)))
      warning("Cached ERA5 annotation for ", yr_label, " does not match the current ",
              "candidate-night fixes (", nrow(annotated), " cached vs ", nrow(ml_mig),
              "). Delete ", cache_file, " to re-annotate.")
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

# Departure / arrival fixes: reuse md's daily solar-noon thinned fix ─────────
# night N spans noon(N) → noon(N+1) (see `night = as.Date(timestamp - hours(12))`
# upstream in individual_night). md (mt_thin_daily_solar_noon) already holds
# one fix per individual per calendar day, chosen nearest solar noon — the
# roost location right before/after that night's flight — so no need to
# re-derive nearest-to-noon from ml. Picking the calendar day's last/first ml
# fix instead would mis-split a single nocturnal flight that crosses local
# midnight.
md_noon <- md_df |>
  select(individual_local_identifier, date, timestamp, lon, lat)

dep_locs <- mig_nights_df |>
  left_join(md_noon, by = c("individual_local_identifier", "night" = "date")) |>
  transmute(individual_local_identifier, dep_date = night,
            dep_time = timestamp, dep_lon = lon, dep_lat = lat)

arr_locs <- mig_nights_df |>
  mutate(arr_date = night + 1L) |>
  left_join(md_noon, by = c("individual_local_identifier", "arr_date" = "date")) |>
  transmute(individual_local_identifier, dep_date = night, arr_date,
            arr_time = timestamp, arr_lon = lon, arr_lat = lat)

mig_events <- mig_nights_df |>
  left_join(dep_locs, by = c("individual_local_identifier", "night" = "dep_date")) |>
  left_join(arr_locs, by = c("individual_local_identifier", "night" = "dep_date"))

all_stops <- bind_rows(
  mig_events |> select(individual_local_identifier, date = night,    time = dep_time, lon = dep_lon, lat = dep_lat),
  mig_events |> select(individual_local_identifier, date = arr_date, time = arr_time, lon = arr_lon, lat = arr_lat)
) |>
  distinct(individual_local_identifier, date, time, lon, lat) |>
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
             aes(lon, lat, label = format(time, "%m-%d %H:%M")),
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
  mutate(night = as.Date(as.POSIXct(
    as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
    origin = "1970-01-01", tz = "UTC"
  ))) |>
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

  ## ── Heading distribution during migration flights (circular plot) ─────────
  if (nrow(mig_fixes) > 0 && "bearing" %in% names(mig_fixes)) {
    heading_df <- mig_fixes |> filter(!is.na(bearing))

    if (nrow(heading_df) > 0) {
      bin_width <- 10
      p_heading_rose <- ggplot(heading_df, aes(x = bearing)) +
        geom_histogram(breaks = seq(0, 360, by = bin_width),
                       fill = "#4C72B0", col = "white", linewidth = 0.2) +
        geom_vline(xintercept = c(SSW_MIN, SSW_MAX), linetype = "dashed",
                   col = "grey30") +
        coord_polar(start = 0) +
        scale_x_continuous(limits = c(0, 360), breaks = seq(0, 315, by = 45),
                           labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
        labs(
          title    = expression(italic("Acherontia atropos") ~ "— heading during migration flights"),
          subtitle = sprintf("%d fixes across %d qualifying night(s)  |  dashed = SSW window",
                             nrow(heading_df), nrow(good_nights)),
          x = NULL, y = "Count"
        ) +
        theme_bw(base_size = 12) +
        theme(axis.text.y = element_text(size = 7))
      print(p_heading_rose)
      ggsave(file.path(out_dir, "migration_heading_rose.pdf"),
             p_heading_rose, width = 7, height = 7)
      message(sprintf("Saved: %s", file.path(out_dir, "migration_heading_rose.pdf")))
    }
  }

  ## ── Flight speed distribution during migration flights ────────────────────
  if (nrow(mig_fixes) > 0 && "ground_speed" %in% names(mig_fixes)) {
    speed_df <- mig_fixes |>
      filter(!is.na(ground_speed), is.finite(ground_speed), ground_speed >= 0)

    if (nrow(speed_df) > 0) {
      med_speed <- median(speed_df$ground_speed, na.rm = TRUE)
      # View clipped to the 99th percentile so rare GPS/Sigfox noise spikes
      # don't compress the real distribution — no data is dropped, just the
      # displayed range.
      p99_speed <- quantile(speed_df$ground_speed, 0.99, na.rm = TRUE)

      p_speed_hist <- ggplot(speed_df, aes(ground_speed)) +
        geom_histogram(bins = 40, fill = "#DD8452", col = "white", linewidth = 0.2) +
        geom_vline(xintercept = med_speed, linetype = "dashed", col = "grey30") +
        coord_cartesian(xlim = c(0, p99_speed)) +
        labs(
          title    = expression(italic("Acherontia atropos") ~ "— flight speed during migration flights"),
          subtitle = sprintf("%d fixes  |  median %.1f m/s  |  view clipped at 99th pct (%.1f m/s)",
                             nrow(speed_df), med_speed, p99_speed),
          x = "Ground speed (m/s)", y = "Count"
        ) +
        theme_bw(base_size = 12)
      print(p_speed_hist)
      ggsave(file.path(out_dir, "migration_speed_histogram.pdf"),
             p_speed_hist, width = 7, height = 5)
      message(sprintf("Saved: %s", file.path(out_dir, "migration_speed_histogram.pdf")))
    }
  }

  if (nrow(mig_fixes) > 0 && length(ws_lvl_cols) > 0) {
    # Terrain-aware null: mask below-ground pressure levels using ERA5 surface
    # pressure (era5_sp, Pa -> hPa), matching annotate_era5().
    null_mat <- vapply(ws_lvl_cols, function(cn) as.numeric(mig_fixes[[cn]]),
                       numeric(nrow(mig_fixes)))
    null_mat <- matrix(null_mat, nrow = nrow(mig_fixes), ncol = length(ws_lvl_cols))
    ws_lvls_num <- as.numeric(sub("^wind_support_", "", ws_lvl_cols))
    if ("era5_sp" %in% names(mig_fixes)) {
      sp_hpa <- as.numeric(mig_fixes$era5_sp) / 100
      mlvl   <- if ("matched_pressure_level" %in% names(mig_fixes)) as.numeric(mig_fixes$matched_pressure_level) else rep(NA_real_, nrow(mig_fixes))
      p_floor <- ifelse(is.finite(sp_hpa) & is.finite(mlvl), pmax(sp_hpa, mlvl),
                        ifelse(is.finite(sp_hpa), sp_hpa, NA_real_))
      below_g <- outer(p_floor, ws_lvls_num, function(pf, lv) is.finite(pf) & lv > pf)
      null_mat[below_g] <- NA_real_
    }
    message("null_mat range: ", paste(round(range(null_mat, na.rm = TRUE), 2), collapse = " – "))
    mig_fixes$ws_null   <- rowMeans(null_mat, na.rm = TRUE)
    mig_fixes$n_lvls_ag <- rowSums(!is.na(null_mat))

    ws_night <- mig_fixes |>
      filter(!is.na(wind_support_flight)) |>
      group_by(individual_local_identifier, night_date) |>
      summarise(
        ws_flight   = mean(wind_support_flight, na.rm = TRUE),
        ws_best     = mean(best_wind_support,   na.rm = TRUE),
        ws_null     = mean(ws_null,             na.rm = TRUE),
        at_best_pct = mean(at_best_wind,        na.rm = TRUE) * 100,
        chance_pct  = mean(ifelse(n_lvls_ag > 0, 100 / n_lvls_ag, NA_real_), na.rm = TRUE),
        n_fixes     = n(),
        .groups     = "drop"
      )

    ws_long <- ws_night |>
      select(individual_local_identifier, night_date,
             `Random\n(above ground)` = ws_null,
             `Observed\n(flight level)` = ws_flight,
             `Best available` = ws_best) |>
      pivot_longer(-c(individual_local_identifier, night_date),
                   names_to = "source", values_to = "ws_ms") |>
      mutate(source = factor(source,
                             levels = c("Random\n(above ground)",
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

    # Panel B: % of fixes at optimal pressure level vs terrain-aware chance
    # Aggregate per individual so multiple nights do not stack past 100%.
    at_best_indiv <- mig_fixes |>
      filter(!is.na(at_best_wind)) |>
      group_by(individual_local_identifier) |>
      summarise(
        at_best_pct = mean(at_best_wind, na.rm = TRUE) * 100,
        n_nights    = n_distinct(night_date),
        n_fixes     = n(),
        .groups     = "drop"
      )

    library(cowplot)
    if (nrow(at_best_indiv) > 0) {
      chance_pct <- mean(ws_night$chance_pct, na.rm = TRUE)
      if (!is.finite(chance_pct)) chance_pct <- 100 / length(p_levels)

      p_at_best <- ggplot(at_best_indiv,
                          aes(x = reorder(individual_local_identifier, at_best_pct),
                              y = at_best_pct,
                              fill = individual_local_identifier)) +
        geom_col(alpha = 0.8, show.legend = FALSE) +
        geom_hline(yintercept = chance_pct, linetype = "dashed", col = "grey40") +
        annotate("text", x = 0.6, y = chance_pct,
                 label = sprintf("Chance (%.0f%%)", chance_pct),
                 hjust = 0, vjust = -0.4, col = "grey40", size = 3.5) +
        scale_fill_viridis_d() +
        coord_flip(ylim = c(0, 100)) +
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

    # Paired Wilcoxon tests: night-level and individual-mean (avoids pseudoreplication)
    if (sum(complete.cases(ws_night$ws_flight, ws_night$ws_null)) >= 3) {
      wt <- wilcox.test(ws_night$ws_flight, ws_night$ws_null,
                        paired = TRUE, alternative = "greater")
      message(sprintf(
        "Wilcoxon signed-rank (nights, observed > random): V = %.0f, p = %.4f, n = %d nights",
        wt$statistic, wt$p.value, nrow(ws_night)
      ))
    }
    ws_indiv <- ws_night |>
      group_by(individual_local_identifier) |>
      summarise(ws_flight = mean(ws_flight, na.rm = TRUE),
                ws_null   = mean(ws_null,   na.rm = TRUE), .groups = "drop")
    if (sum(complete.cases(ws_indiv$ws_flight, ws_indiv$ws_null)) >= 3) {
      wt_ind <- wilcox.test(ws_indiv$ws_flight, ws_indiv$ws_null,
                            paired = TRUE, alternative = "greater")
      message(sprintf(
        "Wilcoxon signed-rank (individuals, observed > random): V = %.0f, p = %.4f, n = %d individuals",
        wt_ind$statistic, wt_ind$p.value, nrow(ws_indiv)
      ))
    }
  }
}

# ── 7. Visualisation ──────────────────────────────────────────────────────────
world        <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
extent_final <- terra::ext(0, 15, 40, 50)
buffer_final <- 1

# Elevation basemap (SRTM via AWS terrain tiles, z = 6 balances resolution vs
# download size for this ~17x12 degree extent)
elev_bbox <- sf::st_sf(geometry = sf::st_as_sfc(sf::st_bbox(
  c(xmin = as.numeric(extent_final[1]) - buffer_final,
    xmax = as.numeric(extent_final[2]) + buffer_final,
    ymin = as.numeric(extent_final[3]) - buffer_final,
    ymax = as.numeric(extent_final[4]) + buffer_final),
  crs = 4326
)))
elev_rast <- elevatr::get_elev_raster(locations = elev_bbox, z = 6, clip = "bbox") |>
  terra::rast()
elev_rast[values(elev_rast) < 0] <- NA_real_  # mask below sea level  
# Tracks coloured by individual, hue family per year (year = hue, individual = shade)
year_hues <- c(`2024` = 220, `2025` = 30)   # blue family / orange family

indiv_years <- ml |>
  sf::st_drop_geometry() |>
  tibble::as_tibble() |>
  distinct(individual_local_identifier, tag_year) |>
  arrange(tag_year, individual_local_identifier) |>
  group_by(tag_year) |>
  mutate(
    colour = {
      n_i   <- n()
      l_seq <- if (n_i > 1) seq(30, 85, length.out = n_i) else 55
      grDevices::hcl(h = year_hues[as.character(tag_year[1])], c = 80, l = l_seq[row_number()])
    }
  ) |>
  ungroup()

indiv_pal <- setNames(indiv_years$colour, indiv_years$individual_local_identifier)

# Tracks coloured by year, over elevation raster
# grass "grey" ramp is black -> white across `limits` (in raster units, i.e.
# metres) — not a 0-1 fraction. Pushing the lower limit below the true min
# elevation keeps the darkest cells from bottoming out at pure black.
elev_vals  <- terra::values(elev_rast, na.rm = TRUE)
elev_range <- range(elev_vals)
elev_floor <- elev_range[1] - 0.3 * diff(elev_range)

ggplot() +
  tidyterra::geom_spatraster(data = elev_rast) +
  tidyterra::scale_fill_grass_c(name = "Elevation (m)", na.value = NA,
                                 palette = "grey", limits = c(elev_floor, elev_range[2])) +
  geom_sf(data = world, col = "black", fill = NA, linewidth = 0.3) +
  geom_path(data = ml, aes(lon, lat, group = individual_local_identifier),
            col = "black", linewidth = .3) +
  geom_sf(data = ml, aes(col = individual_local_identifier), size = 2) +
  xlab("Longitude") + ylab("Latitude") +
  scale_color_manual(name   = "Individual\n(hue = year, shade = individual)",
                      values = indiv_pal,
                      breaks = indiv_years$individual_local_identifier) +
  guides(color = guide_legend(override.aes = list(size = 3), ncol = 2)) +
  coord_sf(
    xlim = c(extent_final[1] - buffer_final, extent_final[2] + buffer_final),
    ylim = c(extent_final[3] - buffer_final, extent_final[4] + buffer_final)
  ) +
  theme_minimal() +
  theme(
    axis.text    = element_text(size = 10, colour = 1),
    legend.text  = element_text(size = 10, colour = 1),
    legend.title = element_text(size = 10, colour = 1),
    legend.position = "none"
  )
# TODO add deployment locations
# Maybe color the path line by year as well
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_Migration_Tracks.pdf")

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

# model migration night
# can we detect an environmental predictors for migration nights?
# Use ERA5 data to see if there are any patterns in the weather that predict migration nights.
# migration ~ daily_temperature + change_in_daily_temperature + min_pressure + avg_nightly_wind_support + avg_nightly_crosswind + best_wind_support + at_best_wind_pct + matched_pressure_mode


# model migration distance
# include days since tagged, since moths likely can't feed, so distance or energy levels may decrease with time
# eg. distance ~ max_altitude_m + daily_alt_night_max_m + days_since_tagged + wind_support_flight_mean + crosswind_flight_mean + best_wind_support_mean + at_best_wind_pct + matched_pressure_mode

# ── 7. Cloud cover, wind-following, and visual-cue navigation ─────────────────
# Central question: are moths passively wind-borne, or do they use visual cues
# (moon/stars, obscured by cloud) to hold a course and to select flight
# altitude? tcc (ERA5 total cloud cover, 0-1) is the proxy for visual-cue
# availability; era5_tcc lives on ml_annotated (per-fix), so it's aggregated to
# one nightly mean per (individual, night) here, alongside the directional
# concentration (r) of that night's fix-to-fix bearings — r -> 1 means a tight,
# consistent heading (consistent with steering via a stable external cue); r
# -> 0 means bearings are scattered (consistent with passive wind drift or
# heading correction with no compass).
library(lme4)

cloud_night <- ml_annotated |>
  sf::st_drop_geometry() |>
  mutate(night = as.Date(as.POSIXct(
    as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
    origin = "1970-01-01", tz = "UTC"
  ))) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    tcc_night_mean = mean(era5_tcc, na.rm = TRUE),
    n_bearing      = sum(!is.na(bearing)),
    track_r        = if (sum(!is.na(bearing)) >= 3) {
      theta <- bearing[!is.na(bearing)] * pi / 180
      sqrt(mean(cos(theta))^2 + mean(sin(theta))^2)
    } else NA_real_,
    .groups = "drop"
  ) |>
  mutate(sky_class = case_when(
    tcc_night_mean < 0.3 ~ "clear",
    tcc_night_mean > 0.7 ~ "overcast",
    TRUE                 ~ "mixed"
  ))

individual_night <- individual_night |>
  left_join(cloud_night, by = c("individual_local_identifier", "night"))

## A. Flight altitude vs cloud cover — do moths fly higher on clear nights
## (consistent with a celestial altitude/compass cue) or does cloud cover make
## no difference (consistent with altitude being set by wind profile alone)?
alt_cloud <- individual_night |>
  filter(!is.na(max_altitude_m), !is.na(tcc_night_mean), is.finite(max_altitude_m))

fit_alt_cloud <- lmer(max_altitude_m ~ tcc_night_mean + (1 | individual_local_identifier),
                      data = alt_cloud)
summary(fit_alt_cloud)

p_alt_cloud <- ggplot(alt_cloud |> filter(sky_class != "mixed"),
                      aes(sky_class, max_altitude_m, fill = sky_class)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.5) +
  scale_fill_manual(values = c(clear = "#FDB863", overcast = "#5E3C99"), guide = "none") +
  labs(x = NULL, y = "Max altitude (m asl)",
       title = "Flight altitude: clear vs overcast nights (tcc < 0.3 / > 0.7)") +
  theme_bw()
p_alt_cloud
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_CloudCover_Altitude.pdf",
       p_alt_cloud, width = 6, height = 5)

## B. Wind-optimal altitude selection vs cloud cover — if visual cues aren't
## available, do moths fall back on riding the best available wind layer more
## often (higher at_best_wind_pct), i.e. lean more on wind support and less on
## active navigation when overcast?
wind_cloud <- individual_night |>
  filter(!is.na(at_best_wind_pct), !is.na(tcc_night_mean))

fit_wind_cloud <- lmer(at_best_wind_pct ~ tcc_night_mean + (1 | individual_local_identifier),
                       data = wind_cloud)
summary(fit_wind_cloud)

p_wind_cloud <- ggplot(wind_cloud, aes(tcc_night_mean, at_best_wind_pct)) +
  geom_point(aes(col = individual_local_identifier)) +
  geom_smooth(method = "lm", col = "black") +
  labs(x = "Nightly mean cloud cover (tcc)", y = "% time at best-wind altitude",
       title = "Wind-optimal altitude selection vs cloud cover") +
  theme_bw() + theme(legend.position = "none")
p_wind_cloud
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_CloudCover_WindSelection.pdf",
       p_wind_cloud, width = 6, height = 5)

# summarize navigation capacity of the moths
# - how similar are trajectories from one migration night to the next?
# - calculate straightness index (SI) for each migration night, and compare SI across nights for the same individual

## C. Track straightness (directional concentration r) vs cloud cover — the
## direct test of visual-cue-aided navigation: r should be higher on clear
## nights if moths hold a steadier course using a celestial/visual compass,
## and lower on overcast nights if course-holding degrades without it.
straight_cloud <- individual_night |>
  filter(!is.na(track_r), !is.na(tcc_night_mean))

fit_straight_cloud <- if (sum(table(straight_cloud$individual_local_identifier) >= 2) >= 3) {
  lmer(track_r ~ tcc_night_mean + (1 | individual_local_identifier), data = straight_cloud)
} else {
  lm(track_r ~ tcc_night_mean, data = straight_cloud)
}
summary(fit_straight_cloud)

p_straight_cloud <- ggplot(straight_cloud, aes(tcc_night_mean, track_r)) +
  geom_point(aes(col = individual_local_identifier)) +
  geom_smooth(method = "lm", col = "black") +
  ylim(0, 1) +
  labs(x = "Nightly mean cloud cover (tcc)", y = "Track directional concentration (r)",
       title = "Directional precision vs cloud cover: visual-cue navigation test") +
  theme_bw() + theme(legend.position = "none")
p_straight_cloud
ggsave("../../../Dropbox/MPI/Moths/Plots/Moth_CloudCover_Straightness.pdf",
       p_straight_cloud, width = 6, height = 5)

