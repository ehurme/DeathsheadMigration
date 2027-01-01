# =============================================================================
# moth_flight_energetics_altitude.R
#
# Step 3 of the moth tag-sensor analysis (adapted from ExploreTinyFox Parts 2,
# 3, 4, 5.1 & 8.6 to Acherontia atropos sample sizes and autumn-only phenology):
#   3.1 Flight energetics: Cost of Transport (VeDBA/km), hourly flight power
#       (VeDBA/h) vs. tailwind & temperature, and 36-min nocturnal choreography
#   3.2 3D vertical altitude choice (conditional logit over 9 above-ground ERA5
#       levels), cloud-base height (CBH) avoidance, and high-altitude local flights
#   3.3 Topography & mountain crossings (DEM elevation profiles, terrain-following
#       slope, ridge clearance, and real 36-min 30dayFSP Alpine crossing traces)
#   3.4 5-day synoptic pressure fronts (-48h to +48h), weather/cloud departure
#       gating (glmer), and 3D flight-altitude vs. 100 m wind navigation check
#
# Input:   cache/moth_sensors_prep.rds (from R/prep_moth_sensors.R)
#          D:/ERA5_EnvData (for 5-day synoptic MSLP & sunset weather on all nights)
# Outputs: cache/moth_step3_env.rds
#          cache/sensor_analysis/tab_s3_*.csv
#          Plots/SensorAnalysis/fig_04..07*.png
# =============================================================================

library(tidyverse)
library(sf)
library(terra)
library(elevatr)
library(geosphere)
library(suncalc)
library(lme4)
library(survival)
library(patchwork)
library(ggrepel)

source("R/shared.R")
source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/pressure_to_altitude_m.R")

safe_min  <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max  <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_med  <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)
to_celsius <- function(x) ifelse(!is.na(x) & x > 150, x - 273.15, x)

# Signed wind component along target azimuth (deg CW from N; positive = tailwind)
proj_tailwind <- function(u, v, az_deg) {
  rad <- az_deg * pi / 180
  u * sin(rad) + v * cos(rad)
}
proj_crosswind <- function(u, v, az_deg) {
  rad <- az_deg * pi / 180
  u * cos(rad) - v * sin(rad)
}
ang_diff_deg <- function(a, b) ((a - b + 180) %% 360) - 180

## ---- Config ----------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
prep_rds      <- "cache/moth_sensors_prep.rds"
env_cache_rds <- "cache/moth_step3_env.rds"
tab_dir       <- "cache/sensor_analysis"
out_dir       <- file.path(dropbox_moths, "Plots/SensorAnalysis")
for (d in c(tab_dir, out_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

era5_local <- "D:/ERA5_EnvData"
era5_share <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
era5_dir   <- if (dir.exists(era5_local)) era5_local else era5_share
p_levels   <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)
SSW_GOAL   <- 202.5  # seasonal autumn migration axis (SSW)

prep           <- readRDS(prep_rds)
moth_meta      <- prep$moth_meta
fix_sensors    <- prep$fix_sensors
sensor_windows <- prep$sensor_windows
moth_nights    <- prep$moth_nights

fw_cols <- c(
  TinyFox_V14P       = "#0072B2",
  NanoFox_V7_30Day   = "#D55E00",
  WildCloud_30dayFSP = "#009E73",
  WildCloud_10day    = "#6EE7B7",
  CTT_BluBat         = "#7C3AED"
)
fw_short <- c(
  TinyFox_V14P       = "2024 TinyFox (24 h)",
  NanoFox_V7_30Day   = "2025 NanoFox (3 h)",
  WildCloud_30dayFSP = "2026 30dayFSP (36 m)",
  WildCloud_10day    = "2026 10day (1 h)",
  CTT_BluBat         = "2026 CTT"
)

theme_s3 <- theme_minimal(base_size = 11.5) +
  theme(
    plot.title       = element_text(face = "bold", size = 12.2),
    plot.subtitle    = element_text(colour = "grey35", size = 9.2),
    plot.caption     = element_text(colour = "grey45", size = 8.4, hjust = 0),
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold", size = 9.5),
    plot.background  = element_rect(fill = "white", colour = NA)
  )

## ---- 0. Prepare moving legs & extract DEM + 5-day synoptic ERA5 ------------
# Moving within-night legs: dt <= 12 h, dist >= 5 km (with >= 10 km flag)
legs_base <- fix_sensors |>
  filter(!is.na(dist_prev), !is.na(dt_prev), !is.na(lon_prev), !is.na(lat_prev),
         dt_prev > 0, dt_prev <= 12 * 3600, dist_prev >= 5) |>
  mutate(
    leg_id       = row_number(),
    dt_h         = dt_prev / 3600,
    speed_kmh    = dist_prev / dt_h,
    baro_tier    = case_when(
      firmware == "WildCloud_30dayFSP" ~ "36-min instant (30dayFSP)",
      firmware == "WildCloud_10day"    ~ "1-h instant (10day)",
      firmware == "NanoFox_V7_30Day"   ~ "3-h peak (NanoFox)",
      firmware == "TinyFox_V14P"       ~ "24-h peak (TinyFox)",
      TRUE                             ~ NA_character_
    ),
    tw100_track  = proj_tailwind(era5_u100, era5_v100, bearing),
    cw100_track  = proj_crosswind(era5_u100, era5_v100, bearing)
  )

message("Prepared ", nrow(legs_base), " within-night moving legs >= 5 km (",
        sum(legs_base$dist_prev >= 10), " legs >= 10 km)")

# Fast multi-offset single-level ERA5 extraction helper
extract_era5_points_fast <- function(pts_df, time_col, lon_col, lat_col,
                                     vars_keep, era5_dir, verbose = TRUE) {
  var_pos <- .era5_single_var_positions()[vars_keep]
  grib_files <- list.files(file.path(era5_dir, "single_levels"),
                           pattern = "\\.grib$", full.names = TRUE)
  ts <- pts_df[[time_col]]
  needed_yms <- .era5_needed_year_months(ts, pad_months = 1)
  keep <- Reduce(`|`, lapply(needed_yms, \(ym) grepl(paste0("_", ym, "\\.grib$"), grib_files)))
  grib_files <- sort(grib_files[keep])

  out <- matrix(NA_real_, nrow = nrow(pts_df), ncol = length(vars_keep),
                dimnames = list(NULL, vars_keep))
  if (length(grib_files) == 0) return(as_tibble(out))

  coords_xy <- as.matrix(pts_df[, c(lon_col, lat_col)])
  obs_ym    <- format(ts, "%Y_%m")
  obs_num   <- as.numeric(ts)

  for (fi in seq_along(grib_files)) {
    f  <- grib_files[fi]
    ym <- str_extract(basename(f), "\\d{4}_\\d{2}")
    rows_f <- which(obs_ym == ym)
    if (length(rows_f) == 0) next

    r   <- terra::rast(f, md = FALSE)
    rt  <- terra::time(r)
    n_v <- sum(rt == rt[1])
    ut  <- as.numeric(rt[seq(1L, length(rt), by = n_v)])
    nearest_t <- vapply(obs_num[rows_f], \(t) which.min(abs(ut - t)), integer(1))
    u_t <- unique(nearest_t)
    if (verbose) message("    [ERA5 ", fi, "/", length(grib_files), "] ",
                         basename(f), ": ", length(rows_f), " pts / ", length(u_t), " hrs")
    for (ti in u_t) {
      idx_local <- which(nearest_t == ti)
      rows_ti   <- rows_f[idx_local]
      lyr_idxs  <- (ti - 1L) * n_v + unname(var_pos)
      ex <- terra::extract(r[[lyr_idxs]], coords_xy[rows_ti, , drop = FALSE])
      for (k in seq_along(vars_keep)) out[rows_ti, k] <- ex[[k]]
    }
    rm(r); gc(verbose = FALSE)
  }
  as_tibble(out)
}

if (file.exists(env_cache_rds)) {
  message("Loading cached DEM + 5-day synoptic ERA5 -> ", env_cache_rds)
  env3 <- readRDS(env_cache_rds)
} else {
  ## 0a. DEM elevation profiles (25 pts along each leg + +-25 km flanking corridors)
  message("Downloading European DEM raster (elevatr z = 6) for ", nrow(legs_base), " legs ...")
  bbox_sf <- st_as_sf(
    tibble(
      lon = c(min(c(legs_base$lon_prev, legs_base$lon)) - 0.8,
              max(c(legs_base$lon_prev, legs_base$lon)) + 0.8),
      lat = c(min(c(legs_base$lat_prev, legs_base$lat)) - 0.8,
              max(c(legs_base$lat_prev, legs_base$lat)) + 0.8)
    ),
    coords = c("lon", "lat"), crs = 4326
  )
  dem_r <- terra::rast(elevatr::get_elev_raster(locations = bbox_sf, z = 6, clip = "bbox"))
  dem_r <- terra::clamp(dem_r, lower = 0, values = TRUE)  # ocean clamped to 0 m

  n_pts_prof <- 25L
  fracs <- seq(0, 1, length.out = n_pts_prof)

  # Vectorise all leg profile points + +-25 km perpendicular flanks in one extract()
  leg_prof_pts <- purrr::map(seq_len(nrow(legs_base)), \(i) {
    r <- legs_base[i, ]
    lons <- r$lon_prev + fracs * (r$lon - r$lon_prev)
    lats <- r$lat_prev + fracs * (r$lat - r$lat_prev)
    # Perpendicular unit offset (~25 km)
    b_perp1 <- (r$bearing + 90) %% 360
    b_perp2 <- (r$bearing - 90) %% 360
    mid_lon <- mean(c(r$lon_prev, r$lon))
    mid_lat <- mean(c(r$lat_prev, r$lat))
    p_left  <- geosphere::destPoint(c(mid_lon, mid_lat), b_perp1, 25000)
    p_right <- geosphere::destPoint(c(mid_lon, mid_lat), b_perp2, 25000)
    tibble(
      leg_id = r$leg_id,
      kind   = c(rep("track", n_pts_prof), "flank_l", "flank_r"),
      frac   = c(fracs, 0.5, 0.5),
      lon    = c(lons, p_left[1], p_right[1]),
      lat    = c(lats, p_left[2], p_right[2])
    )
  }) |> list_rbind()

  leg_prof_pts$elev_m <- terra::extract(dem_r, as.matrix(leg_prof_pts[, c("lon", "lat")]))[[1]]
  leg_prof_pts$elev_m[is.na(leg_prof_pts$elev_m)] <- 0

  leg_dem_sum <- leg_prof_pts |>
    group_by(leg_id) |>
    summarise(
      elev_start_m = elev_m[kind == "track"][1],
      elev_end_m   = elev_m[kind == "track"][n_pts_prof],
      elev_mean_m  = mean(elev_m[kind == "track"], na.rm = TRUE),
      elev_max_m   = max(elev_m[kind == "track"], na.rm = TRUE),
      elev_sd_m    = sd(elev_m[kind == "track"], na.rm = TRUE),
      flank_elev_m = mean(elev_m[kind != "track"], na.rm = TRUE),
      .groups      = "drop"
    ) |>
    mutate(valley_offset_m = elev_mean_m - flank_elev_m)

  # Also extract DEM elevation at each 36-min 30dayFSP window for Alpine case studies
  fsp_wins <- sensor_windows |>
    filter(firmware == "WildCloud_30dayFSP", !is.na(lon), !is.na(lat))
  fsp_wins$dem_elev_m <- terra::extract(dem_r, as.matrix(fsp_wins[, c("lon", "lat")]))[[1]]
  fsp_wins$dem_elev_m[is.na(fsp_wins$dem_elev_m)] <- 0

  ## 0b. Sunset weather + 5-day synoptic pressure (-48h..+48h) for all moth_nights
  message("Extracting sunset weather + 5-day synoptic MSLP for ", nrow(moth_nights), " moth-nights ...")
  nights_sun <- moth_nights |>
    filter(!is.na(lon_start), !is.na(lat_start), !is.na(night)) |>
    mutate(night_row_id = row_number())
  ss <- getSunlightTimes(
    data = tibble(date = nights_sun$night, lat = nights_sun$lat_start, lon = nights_sun$lon_start),
    keep = "sunset", tz = "UTC"
  )$sunset
  nights_sun$t_sunset <- ss + hours(1)  # sunset + 1 h departure decision window

  vars_sunset <- c("era5_u100", "era5_v100", "era5_t2m", "era5_msl", "era5_sp",
                   "era5_tp", "era5_tcc", "era5_cbh")
  ss_era5 <- extract_era5_points_fast(nights_sun, "t_sunset", "lon_start", "lat_start",
                                      vars_sunset, era5_dir, verbose = TRUE)

  # 5-day MSLP offsets (-48h, -24h, +24h, +48h)
  syn_offsets <- c(-48, -24, 24, 48)
  syn_cols <- purrr::map(syn_offsets, \(oh) {
    tmp <- nights_sun |> mutate(t_q = t_sunset + hours(oh))
    ex  <- extract_era5_points_fast(tmp, "t_q", "lon_start", "lat_start",
                                    c("era5_msl"), era5_dir, verbose = FALSE)
    nm  <- if (oh < 0) paste0("msl_m", abs(oh), "h") else paste0("msl_p", oh, "h")
    tibble(!!nm := ex$era5_msl / 100)
  }) |> list_cbind()

  nights_synoptic <- nights_sun |>
    select(individual_local_identifier, night, t_sunset) |>
    bind_cols(
      transmute(ss_era5,
                ss_u100     = era5_u100,
                ss_v100     = era5_v100,
                ss_ws100    = sqrt(era5_u100^2 + era5_v100^2),
                ss_tw100    = proj_tailwind(era5_u100, era5_v100, SSW_GOAL),
                ss_cw100    = abs(proj_crosswind(era5_u100, era5_v100, SSW_GOAL)),
                ss_t2m_c    = to_celsius(era5_t2m),
                msl_0h      = era5_msl / 100,
                ss_sp_hpa   = era5_sp / 100,
                ss_tp_mm    = era5_tp * 1000,
                ss_tcc      = era5_tcc,
                ss_cbh_m    = era5_cbh),
      syn_cols
    ) |>
    mutate(
      dp_past24 = msl_0h - msl_m24h,
      dp_next24 = msl_p24h - msl_0h,
      dp_past48 = msl_0h - msl_m48h
    )

  env3 <- list(
    leg_dem_sum     = leg_dem_sum,
    leg_prof_pts    = leg_prof_pts,
    fsp_dem_elev    = fsp_wins |> select(individual_local_identifier, win_time, dem_elev_m),
    nights_synoptic = nights_synoptic
  )
  saveRDS(env3, env_cache_rds)
  message("Cached DEM + synoptic ERA5 -> ", env_cache_rds)
}

legs <- legs_base |>
  left_join(env3$leg_dem_sum, by = "leg_id") |>
  mutate(
    dem_clearance_m = alt_asl_m - elev_max_m,
    dem_agl_mean_m  = alt_asl_m - elev_mean_m,
    terrain_band    = factor(case_when(
      elev_max_m < 400 ~ "Lowlands\n(< 400 m)",
      elev_max_m < 900 ~ "Hills / Uplands\n(400-900 m)",
      TRUE             ~ "Mountains\n(>= 900 m)"
    ), levels = c("Lowlands\n(< 400 m)", "Hills / Uplands\n(400-900 m)", "Mountains\n(>= 900 m)"))
  )

nights_full <- moth_nights |>
  left_join(env3$nights_synoptic, by = c("individual_local_identifier", "night")) |>
  mutate(
    depart_30 = !is.na(nightly_disp_km) & nightly_disp_km >= 30,
    depart_50 = !is.na(nightly_disp_km) & nightly_disp_km >= 50,
    sky_tier  = factor(case_when(
      is.na(ss_tcc)                                ~ NA_character_,
      ss_tp_mm >= 0.2                              ~ "Rain\n(>= 0.2 mm/h)",
      ss_tcc < 0.3                                 ~ "Clear sky\n(< 30% cloud)",
      ss_tcc < 0.7                                 ~ "Broken cloud\n(30-70%)",
      !is.na(ss_cbh_m) & ss_cbh_m < 1000           ~ "Low cloud / fog\n(< 1,000 m)",
      TRUE                                         ~ "High overcast\n(>= 1,000 m)"
    ), levels = c("Clear sky\n(< 30% cloud)", "Broken cloud\n(30-70%)",
                  "High overcast\n(>= 1,000 m)", "Low cloud / fog\n(< 1,000 m)",
                  "Rain\n(>= 0.2 mm/h)"))
  )

## ---- 3.1 Flight Energetics: Cost of Transport & 36-min Choreography --------
# Active moving legs with VeDBA & realistic speed (<= 25 m/s).
# Exclude WildCloud_10day resting-floor packets (exact 3.06 / 12-min = 15.3/h floor from QA-2).
cot_df <- legs |>
  filter(firmware %in% c("NanoFox_V7_30Day", "WildCloud_30dayFSP", "WildCloud_10day"),
         !is.na(vedba_per_h), vedba_per_h > 0,
         !(firmware == "WildCloud_10day" & vedba_per_h <= 25),
         !is.na(wind_support_flight), !is.na(era5_t2m_c),
         ground_speed > 0.2, ground_speed <= 25) |>
  mutate(
    # Normalise 2026 WildCloud VeDBA by firmware factor (4.0x from QA-2) for visual
    # display ONLY; mixed models include firmware fixed effect directly so slopes
    # are invariant to any constant scaling multiplier!
    vedba_h_norm = if_else(str_starts(firmware, "WildCloud"), vedba_per_h / 4.0, vedba_per_h),
    cot_raw      = vedba_per_h / speed_kmh,
    cot_norm     = vedba_h_norm / speed_kmh,
    log_cot      = log(cot_raw),
    log_vedba_h  = log(vedba_per_h),
    ws_used      = wind_support_flight
  )

m_cot   <- lmer(log_cot     ~ ws_used + era5_t2m_c + firmware + (1 | individual_local_identifier), data = cot_df)
m_power <- lmer(log_vedba_h ~ ws_used + era5_t2m_c + firmware + (1 | individual_local_identifier), data = cot_df)
m_speed <- lmer(log(ground_speed) ~ ws_used + era5_t2m_c + firmware + (1 | individual_local_identifier), data = cot_df)

extract_pct_row <- function(mod, term, outcome, driver) {
  b  <- fixef(mod)[[term]]
  se <- sqrt(vcov(mod)[term, term])
  tval <- b / se
  tibble(
    outcome = outcome, driver = driver,
    pct_change = round((exp(b) - 1) * 100, 2),
    ci90_lo    = round((exp(b - 1.645 * se) - 1) * 100, 2),
    ci90_hi    = round((exp(b + 1.645 * se) - 1) * 100, 2),
    t_value    = round(tval, 2),
    n_legs     = nobs(mod),
    n_moths    = n_distinct(model.frame(mod)$individual_local_identifier)
  )
}

tab_cot <- bind_rows(
  extract_pct_row(m_cot,   "ws_used",    "Cost of Transport (VeDBA/km)", "Flight-level tailwind (+1 m/s)"),
  extract_pct_row(m_power, "ws_used",    "Hourly flight power (VeDBA/h)", "Flight-level tailwind (+1 m/s)"),
  extract_pct_row(m_speed, "ws_used",    "Ground speed (m/s)",           "Flight-level tailwind (+1 m/s)"),
  extract_pct_row(m_cot,   "era5_t2m_c", "Cost of Transport (VeDBA/km)", "Air temperature (+1 degC)"),
  extract_pct_row(m_power, "era5_t2m_c", "Hourly flight power (VeDBA/h)", "Air temperature (+1 degC)"),
  extract_pct_row(m_speed, "era5_t2m_c", "Ground speed (m/s)",           "Air temperature (+1 degC)")
)
write_csv(tab_cot, file.path(tab_dir, "tab_s3_01_cot_energetics.csv"))
cat("\n=== Table S3-1: Flight Energetics & Cost of Transport ===\n")
print(tab_cot, width = Inf)

# 36-min nocturnal choreography (hours since sunset on migratory >=30 km vs local <=10 km nights)
win_choreo <- sensor_windows |>
  filter(firmware %in% c("NanoFox_V7_30Day", "WildCloud_30dayFSP"),
         !is.na(vedba_per_h)) |>
  left_join(moth_nights |> select(individual_local_identifier, night, nightly_disp_km),
            by = c("individual_local_identifier", "night")) |>
  mutate(
    night_type = case_when(
      !is.na(nightly_disp_km) & nightly_disp_km >= 30 ~ "Migratory night (>= 30 km)",
      !is.na(nightly_disp_km) & nightly_disp_km <= 10 ~ "Local night (<= 10 km)",
      TRUE                                            ~ NA_character_
    ),
    vedba_h_norm = if_else(str_starts(firmware, "WildCloud"), vedba_per_h / 4.0, vedba_per_h)
  ) |>
  filter(!is.na(night_type))

ss_win <- getSunlightTimes(
  data = tibble(date = win_choreo$night, lat = win_choreo$lat, lon = win_choreo$lon),
  keep = "sunset", tz = "UTC"
)$sunset
win_choreo <- win_choreo |>
  mutate(
    hrs_since_sunset = as.numeric(difftime(win_time, ss_win, units = "hours")),
    hr_bin           = floor(hrs_since_sunset)
  ) |>
  filter(hr_bin >= -1, hr_bin <= 12)

choreo_sum <- win_choreo |>
  group_by(night_type, hr_bin) |>
  summarise(
    n          = n(),
    pct_active = mean(vedba_active, na.rm = TRUE) * 100,
    mean_vh    = mean(vedba_h_norm, na.rm = TRUE),
    se_vh      = sd(vedba_h_norm, na.rm = TRUE) / sqrt(n()),
    .groups    = "drop"
  )

# Figure 4: Flight Energetics & Choreography
cot_tw_pct <- tab_cot$pct_change[1]; cot_tw_t <- tab_cot$t_value[1]
pwr_tw_pct <- tab_cot$pct_change[2]; pwr_tw_t <- tab_cot$t_value[2]
cot_t_pct  <- tab_cot$pct_change[4]; spd_t_pct <- tab_cot$pct_change[6]

p4a <- ggplot(cot_df, aes(ws_used, cot_norm, colour = firmware)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(alpha = 0.75, size = 2.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.9) +
  scale_y_log10(labels = scales::comma) +
  scale_colour_manual(values = fw_cols, labels = fw_short, name = NULL) +
  labs(title    = "A. Mechanical Cost of Transport vs. tailwind",
       subtitle = sprintf("Mixed model: %+.1f%% per +1 m/s tailwind (t = %.2f, n = %d legs, %d moths)",
                          cot_tw_pct, cot_tw_t, nrow(cot_df), n_distinct(cot_df$individual_local_identifier)),
       x = "Flight-altitude wind support (m/s; + = tailwind)",
       y = "Cost of Transport (scaled VeDBA / km, log)") +
  theme_s3 + theme(legend.position = "bottom")

p4b <- ggplot(cot_df, aes(ws_used, vedba_h_norm, colour = firmware)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(alpha = 0.75, size = 2.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.9) +
  scale_y_log10(labels = scales::comma) +
  scale_colour_manual(values = fw_cols, labels = fw_short, name = NULL) +
  labs(title    = "B. Hourly flapping power vs. tailwind",
       subtitle = sprintf("Mixed model: %+.1f%% per +1 m/s tailwind (t = %.2f; constant effort?)",
                          pwr_tw_pct, pwr_tw_t),
       x = "Flight-altitude wind support (m/s; + = tailwind)",
       y = "Hourly flapping power (scaled VeDBA / h, log)") +
  theme_s3 + theme(legend.position = "bottom")

p4c <- ggplot(cot_df, aes(era5_t2m_c, ground_speed, colour = firmware)) +
  geom_hline(yintercept = 4.5, linetype = "dotted", colour = "#1D4ED8", linewidth = 0.7) +
  geom_point(alpha = 0.75, size = 2.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.9) +
  scale_colour_manual(values = fw_cols, labels = fw_short, name = NULL) +
  labs(title    = "C. Ground speed vs. ambient temperature",
       subtitle = sprintf("Speed: %+.1f%%/°C | COT: %+.1f%%/°C (dotted = 4.5 m/s still-air speed)",
                          spd_t_pct, cot_t_pct),
       x = "ERA5 2 m air temperature (°C)", y = "Ground speed (m/s)") +
  theme_s3 + theme(legend.position = "bottom")

p4d <- ggplot(choreo_sum, aes(hr_bin + 0.5, pct_active, colour = night_type, fill = night_type)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.4) +
  scale_x_continuous(breaks = seq(0, 12, by = 2)) +
  scale_colour_manual(values = c("Migratory night (>= 30 km)" = "#059669",
                                 "Local night (<= 10 km)"     = "#64748B"), name = NULL) +
  scale_fill_manual(values = c("Migratory night (>= 30 km)" = "#059669",
                               "Local night (<= 10 km)"     = "#64748B"), name = NULL) +
  labs(title    = "D. 36-min nocturnal flight choreography",
       subtitle = sprintf("Active 36-min windows after sunset (n = %d windows across NanoFox & 30dayFSP)",
                          nrow(win_choreo)),
       x = "Hours since sunset (0 = sunset)", y = "% of 36-min windows active") +
  theme_s3 + theme(legend.position = "bottom")

fig4 <- (p4a | p4b) / (p4c | p4d) +
  plot_annotation(
    title    = "Hawkmoth flight energetics, wind subsidy, and nocturnal choreography",
    subtitle = "Moving legs (>= 5 km, dt <= 12 h) across 2025 NanoFox and 2026 WildCloud tags; mixed models control for firmware and individual moth",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.2),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_04_moth_cot_and_energetics.png"), fig4,
                width = 13.5, height = 10.5, dpi = 300, bg = "white")

## ---- 3.2 3D Vertical Altitude Choice, Cloud Base Height & Local Flights ----
# Build discrete-choice dataset over above-ground ERA5 pressure levels for all
# barometric moving legs >= 10 km
baro_legs <- legs |>
  filter(dist_prev >= 10, !is.na(matched_pressure_level),
         !is.na(era5_sp_hpa), !is.na(wind_support_flight))

choice_long <- purrr::map(seq_len(nrow(baro_legs)), \(i) {
  r <- baro_legs[i, ]
  p_floor <- max(r$era5_sp_hpa, r$matched_pressure_level, na.rm = TRUE)
  lvls_ag <- p_levels[p_levels <= p_floor]
  if (length(lvls_ag) < 2) return(NULL)
  ws_v <- vapply(lvls_ag, \(lv) as.numeric(r[[paste0("wind_support_", lv)]]), numeric(1))
  cw_v <- vapply(lvls_ag, \(lv) abs(as.numeric(r[[paste0("crosswind_", lv)]])), numeric(1))
  if (all(is.na(ws_v))) return(NULL)
  alt_agl_lv <- pmax(0, pressure_to_altitude_m(lvls_ag, p0_hpa = r$era5_sp_hpa))
  overcast   <- !is.na(r$era5_tcc) & r$era5_tcc >= 0.7 & !is.na(r$era5_cbh_m)
  tibble(
    leg_id        = r$leg_id,
    individual_local_identifier = r$individual_local_identifier,
    firmware      = r$firmware,
    baro_tier     = r$baro_tier,
    level_hpa     = lvls_ag,
    chosen        = as.integer(lvls_ag == r$matched_pressure_level),
    wind_support  = ws_v,
    abs_crosswind = cw_v,
    alt_km_agl    = alt_agl_lv / 1000,
    above_cbh     = as.integer(overcast & alt_agl_lv > r$era5_cbh_m)
  )
}) |> list_rbind() |>
  filter(!is.na(wind_support))

# Conditional logit with cluster-robust SE by individual moth
# (1 chosen level per stratum -> no ties, so approximate == exact likelihood)
clog_full <- clogit(chosen ~ wind_support + abs_crosswind + alt_km_agl + above_cbh +
                      strata(leg_id),
                    data = choice_long, method = "approximate",
                    cluster = individual_local_identifier)
clog_sum  <- summary(clog_full)$coefficients

tab_vert <- tibble(
  predictor = c("Tailwind aloft (+1 m/s)", "Crosswind aloft (+1 m/s)",
                "Climb height (+1 km AGL)", "Above overcast cloud base"),
  term      = c("wind_support", "abs_crosswind", "alt_km_agl", "above_cbh"),
  log_or    = round(clog_sum[term, "coef"], 3),
  robust_se = round(clog_sum[term, "robust se"], 3),
  or        = round(exp(clog_sum[term, "coef"]), 3),
  or_lo90   = round(exp(clog_sum[term, "coef"] - 1.645 * clog_sum[term, "robust se"]), 3),
  or_hi90   = round(exp(clog_sum[term, "coef"] + 1.645 * clog_sum[term, "robust se"]), 3),
  p_value   = round(clog_sum[term, "Pr(>|z|)"], 4),
  n_legs    = n_distinct(choice_long$leg_id),
  n_moths   = n_distinct(choice_long$individual_local_identifier)
)
write_csv(tab_vert, file.path(tab_dir, "tab_s3_02_vertical_choice_clogit.csv"))
cat("\n=== Table S3-2: 3D Vertical Altitude Choice (Conditional Logit) ===\n")
print(tab_vert, width = Inf)

# Observed vs random above-ground vs best tailwind across barometric legs by tier
leg_ws_bench <- choice_long |>
  group_by(leg_id, individual_local_identifier, baro_tier) |>
  summarise(
    ws_random = mean(wind_support, na.rm = TRUE),
    ws_chosen = wind_support[chosen == 1][1],
    ws_best   = max(wind_support, na.rm = TRUE),
    .groups   = "drop"
  ) |>
  filter(!is.na(ws_chosen))

wt_legs <- wilcox.test(leg_ws_bench$ws_chosen, leg_ws_bench$ws_random,
                       paired = TRUE, alternative = "greater")
message(sprintf("Barometric legs (>=10 km) chosen vs random tailwind: med %.2f vs %.2f m/s (Wilcoxon p = %.4f, n = %d)",
                median(leg_ws_bench$ws_chosen), median(leg_ws_bench$ws_random),
                wt_legs$p.value, nrow(leg_ws_bench)))

# Cloud base height check on overcast vs clear legs
cbh_legs <- baro_legs |>
  filter(!is.na(era5_cbh_m), !is.na(alt_agl_m), !is.na(era5_tcc),
         alt_agl_m >= -200, alt_agl_m <= 3000, era5_cbh_m <= 3500) |>
  mutate(
    cloud_regime = case_when(
      era5_tcc < 0.3                   ~ "Clear sky (<30%)",
      era5_tp_mm >= 0.2                ~ "Rainy cloud (>=0.2 mm)",
      era5_tcc >= 0.7                  ~ "Dry overcast (>=70%)",
      TRUE                             ~ "Broken cloud (30-70%)"
    ),
    above_cbh = alt_agl_m > era5_cbh_m
  )
cbh_sum <- cbh_legs |>
  group_by(cloud_regime) |>
  summarise(n = n(), pct_above_cbh = round(mean(above_cbh) * 100, 1),
            med_alt = round(median(alt_agl_m)), med_cbh = round(median(era5_cbh_m)),
            .groups = "drop")
cat("\n=== Cloud Base Height vs Flight Altitude ===\n")
print(cbh_sum)

# High-altitude local nights (nightly_disp_km <= 10 km): calm-night test.
# Use true within-night barometric climb (max - min alt_asl_m on multi-fix nights)
# to avoid 31 km ERA5 surface-pressure elevation offsets in the Alps.
night_climb <- fix_sensors |>
  filter(!is.na(alt_asl_m), !is.na(night)) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    n_alt_fixes = n(),
    alt_climb_m = max(alt_asl_m) - min(alt_asl_m),
    .groups     = "drop"
  )

local_nights <- nights_full |>
  left_join(night_climb, by = c("individual_local_identifier", "night")) |>
  filter(!is.na(nightly_disp_km), nightly_disp_km <= 10,
         !is.na(alt_climb_m), n_alt_fixes >= 2,
         !is.na(ss_ws100), !is.na(ss_t2m_c)) |>
  mutate(
    high_local_300 = as.integer(alt_climb_m >= 300),
    ws_z   = as.numeric(scale(ss_ws100)),
    temp_z = as.numeric(scale(ss_t2m_c)),
    rain_z = as.numeric(scale(log1p(pmax(0, ss_tp_mm))))
  )

local_mod <- glmer(high_local_300 ~ ws_z + temp_z + rain_z + (1 | individual_local_identifier),
                   data = local_nights, family = binomial,
                   control = glmerControl(optimizer = "bobyqa"))
loc_coef <- summary(local_mod)$coefficients
tab_local <- tibble(
  predictor = c("Wind speed 100 m (+1 SD)", "Air temperature (+1 SD)", "Rain (+1 SD log mm)"),
  term      = c("ws_z", "temp_z", "rain_z"),
  log_or    = round(loc_coef[term, "Estimate"], 3),
  se        = round(loc_coef[term, "Std. Error"], 3),
  or        = round(exp(loc_coef[term, "Estimate"]), 2),
  p_value   = round(loc_coef[term, "Pr(>|z|)"], 4),
  n_nights  = nrow(local_nights),
  n_high    = sum(local_nights$high_local_300)
)
write_csv(tab_local, file.path(tab_dir, "tab_s3_03_high_local_flights.csv"))
cat("\n=== Table S3-3: High-Altitude Local Flights (>= 300 m climb on <= 10 km nights) ===\n")
print(tab_local, width = Inf)

# Figure 5: Vertical Altitude Choice, Cloud Base & High Local Flights
p5a <- ggplot(tab_vert, aes(or, fct_rev(predictor))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = or_lo90, xmax = or_hi90), orientation = "y", width = 0.2, linewidth = 0.9, colour = "#0F766E") +
  geom_point(size = 3.4, colour = "#0F766E") +
  geom_text(aes(label = sprintf("OR %.2f (p=%.3f)", or, p_value)),
            vjust = -1.0, size = 3.0, colour = "grey20") +
  scale_x_log10() +
  labs(title    = "A. 3D vertical altitude choice (conditional logit)",
       subtitle = sprintf("9 above-ground ERA5 levels across %d barometric legs (%d moths, cluster-robust 90%% CI)",
                          n_distinct(choice_long$leg_id), n_distinct(choice_long$individual_local_identifier)),
       x = "Odds ratio for choosing an altitude layer (log scale; > 1 = selected)", y = NULL) +
  theme_s3 + theme(panel.grid.major.y = element_blank())

ws_bench_long <- leg_ws_bench |>
  pivot_longer(c(ws_random, ws_chosen, ws_best), names_to = "scenario", values_to = "ws_ms") |>
  mutate(scenario = factor(scenario,
                           levels = c("ws_random", "ws_chosen", "ws_best"),
                           labels = c("Random\naloft", "Moth's\naltitude", "Best\naloft")))

p5b <- ggplot(ws_bench_long, aes(scenario, ws_ms, fill = scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_boxplot(alpha = 0.65, width = 0.5, outlier.alpha = 0.3, outlier.size = 1.2) +
  facet_wrap(~baro_tier, ncol = 2) +
  scale_fill_manual(values = c("grey78", "#F59E0B", "#10B981"), guide = "none") +
  labs(title    = "B. Chosen vs. available wind support by sensor tier",
       subtitle = sprintf("All barometric legs >= 10 km (n = %d; paired Wilcoxon chosen > random p = %.3f)",
                          nrow(leg_ws_bench), wt_legs$p.value),
       x = NULL, y = "Wind support (m/s; + = tailwind)") +
  theme_s3

p5c <- ggplot(cbh_legs, aes(era5_cbh_m, alt_agl_m, colour = cloud_regime)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
  geom_point(alpha = 0.75, size = 2.3) +
  annotate("text", x = 2500, y = 2650, label = "Above cloud base",
           size = 3.0, colour = "grey35", angle = 38, hjust = 1) +
  scale_colour_manual(values = c("Clear sky (<30%)" = "#F59E0B",
                                 "Broken cloud (30-70%)" = "#60A5FA",
                                 "Dry overcast (>=70%)" = "#475569",
                                 "Rainy cloud (>=0.2 mm)" = "#DC2626"), name = NULL) +
  coord_cartesian(xlim = c(0, 3200), ylim = c(-150, 2600)) +
  labs(title    = "C. Flight height vs. ERA5 Cloud Base Height (CBH)",
       subtitle = sprintf("n = %d barometric legs; dashed = cloud base ceiling", nrow(cbh_legs)),
       x = "ERA5 Cloud Base Height (m AGL)", y = "Barometric flight altitude (m AGL)") +
  theme_s3 + theme(legend.position = "bottom") +
  guides(colour = guide_legend(nrow = 2))

p5d <- ggplot(local_nights, aes(ss_ws100, alt_climb_m, colour = factor(high_local_300))) +
  geom_hline(yintercept = 300, linetype = "dashed", colour = "grey40") +
  geom_point(alpha = 0.7, size = 2.1) +
  geom_smooth(aes(group = 1), method = "loess", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.8) +
  scale_colour_manual(values = c("0" = "#94A3B8", "1" = "#0284C7"),
                      labels = c("0" = "< 300 m climb", "1" = ">= 300 m climb"), name = NULL) +
  coord_cartesian(ylim = c(0, NA)) +
  labs(title    = "D. High-altitude local nights (<= 10 km)",
       subtitle = sprintf("%d/%d multi-fix local nights >= 300 m climb | Wind OR = %.2f (p=%.2f), Temp OR = %.2f (p=%.2f)",
                          sum(local_nights$high_local_300), nrow(local_nights),
                          tab_local$or[1], tab_local$p_value[1],
                          tab_local$or[2], tab_local$p_value[2]),
       x = "Sunset 100 m wind speed (m/s)", y = "Within-night barometric climb (m)") +
  theme_s3 + theme(legend.position = "bottom")

fig5 <- (p5a | p5b) / (p5c | p5d) +
  plot_annotation(
    title    = "3D vertical altitude choice, cloud ceilings, and local high-altitude flight",
    subtitle = "Conditional vertical selection over 9 ERA5 layers across 2024-2026 barometric moth tracks",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.2),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_05_moth_vertical_altitude_and_clouds.png"), fig5,
                width = 13.8, height = 10.8, dpi = 300, bg = "white")

## ---- 3.3 Topography & Mountain Crossings -----------------------------------
topo_df <- legs |>
  filter(dist_prev >= 10, !is.na(alt_asl_m), !is.na(elev_mean_m),
         alt_asl_m >= -100, alt_asl_m <= 4000)

m_topo <- lmer(alt_asl_m ~ elev_mean_m + elev_sd_m + firmware +
                 (1 | individual_local_identifier), data = topo_df)
t_mean_b  <- fixef(m_topo)[["elev_mean_m"]]
t_mean_se <- sqrt(vcov(m_topo)["elev_mean_m", "elev_mean_m"])
t_sd_b    <- fixef(m_topo)[["elev_sd_m"]]
t_sd_se   <- sqrt(vcov(m_topo)["elev_sd_m", "elev_sd_m"])

tab_topo <- topo_df |>
  group_by(terrain_band) |>
  summarise(
    n_legs          = n(),
    n_moths         = n_distinct(individual_local_identifier),
    med_alt_asl     = round(median(alt_asl_m)),
    max_alt_asl     = round(max(alt_asl_m)),
    med_elev_max    = round(median(elev_max_m)),
    pct_clear_crest = round(mean(dem_clearance_m > 0) * 100, 1),
    med_clearance   = round(median(dem_clearance_m)),
    med_valley_off  = round(median(valley_offset_m)),
    .groups         = "drop"
  )
write_csv(tab_topo, file.path(tab_dir, "tab_s3_04_topography_by_band.csv"))
cat("\n=== Table S3-4: Topography & Mountain Crossing Summary ===\n")
cat(sprintf("Mixed-model terrain slope: +%.2f ± %.2f m ASL / m terrain | ruggedness SD: +%.2f ± %.2f m/m\n",
            t_mean_b, t_mean_se, t_sd_b, t_sd_se))
print(tab_topo, width = Inf)

# Two real 36-minute WildCloud 30dayFSP Alpine crossing case studies
plot_fsp_case <- function(moth_id, night_d, title_txt) {
  w <- sensor_windows |>
    filter(individual_local_identifier == moth_id, night == as.Date(night_d),
           !is.na(alt_asl_m)) |>
    left_join(env3$fsp_dem_elev, by = c("individual_local_identifier", "win_time")) |>
    arrange(win_time)
  if (nrow(w) < 2) return(ggplot() + theme_void() + labs(title = paste(title_txt, "(no data)")))
  w <- w |> mutate(vedba_k = vedba_per_h / 1000)

  ggplot(w, aes(win_time)) +
    geom_ribbon(aes(ymin = 0, ymax = dem_elev_m), fill = "#94A3B8", alpha = 0.55) +
    geom_line(aes(y = dem_elev_m), colour = "#475569", linewidth = 0.7) +
    geom_line(aes(y = alt_asl_m), colour = "grey25", linewidth = 0.9) +
    geom_point(aes(y = alt_asl_m, colour = vedba_k), size = 3.0) +
    scale_colour_viridis_c(option = "inferno", name = "VeDBA\n(k/h)", end = 0.9) +
    scale_x_datetime(date_labels = "%H:%M") +
    labs(title    = title_txt,
         subtitle = sprintf("Peak %.0f m ASL | 36-min barometric trace over DEM terrain (grey)",
                            max(w$alt_asl_m, na.rm = TRUE)),
         x = "Time (UTC)", y = "Altitude (m ASL)") +
    theme_s3 + theme(legend.position = "right")
}

p6a <- ggplot(topo_df, aes(elev_mean_m, alt_asl_m, colour = firmware)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey30") +
  geom_point(alpha = 0.8, size = 2.4) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, colour = "grey15", fill = "grey80", linewidth = 0.9) +
  annotate("text", x = 1400, y = 1280, label = "Ground surface (1:1)",
           size = 3.0, colour = "grey35", angle = 26) +
  scale_colour_manual(values = fw_cols, labels = fw_short, name = NULL) +
  labs(title    = "A. Terrain-following flight altitude across Europe",
       subtitle = sprintf("Mixed-model slope: %+.2f ± %.2f m ASL / m terrain | ruggedness: %+.2f ± %.2f (n = %d legs)",
                          t_mean_b, t_mean_se, t_sd_b, t_sd_se, nrow(topo_df)),
       x = "Mean DEM terrain elevation along leg (m ASL)", y = "Barometric flight altitude (m ASL)") +
  theme_s3 + theme(legend.position = "bottom")

p6b <- ggplot(topo_df, aes(terrain_band, dem_clearance_m, fill = terrain_band)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "#B91C1C", linewidth = 0.7) +
  geom_boxplot(alpha = 0.7, width = 0.5, outlier.alpha = 0.35) +
  geom_text(data = tab_topo,
            aes(x = terrain_band, y = Inf,
                label = sprintf("%d%% clear crest\n(med %+d m, n=%d)",
                                round(pct_clear_crest), med_clearance, n_legs)),
            inherit.aes = FALSE, vjust = 1.15, size = 2.9, colour = "grey20", lineheight = 0.95) +
  scale_fill_manual(values = c("#93C5FD", "#FCD34D", "#FCA5A5"), guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(title    = "B. Straight-line ridge clearance by terrain class",
       subtitle = "Altitude minus highest DEM peak along leg (< 0 = valley/pass routing)",
       x = NULL, y = "Clearance above highest ridge (m)") +
  theme_s3

p6c <- plot_fsp_case("Ach_atr_2026_9EB221",  "2026-09-16", "C. 36-min Alpine climb: 9EB221 (16 Sep 2026)")
p6d <- plot_fsp_case("Ach_atr_2026_12132BA", "2026-09-12", "D. 36-min Alpine descent: 12132BA (12 Sep 2026)")

fig6 <- (p6a | p6b) / (p6c | p6d) +
  plot_annotation(
    title    = "Topography, mountain barriers, and 36-minute Alpine crossing profiles",
    subtitle = "AWS Terrarium DEM profiles across 112 barometric moving legs (>= 10 km) and 2026 WildCloud 30dayFSP Alpine flights",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.2),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_06_moth_topography_and_alpine_crossings.png"), fig6,
                width = 13.8, height = 10.5, dpi = 300, bg = "white")

## ---- 3.4 Synoptic Fronts, Departure Gating & 3D vs 100 m Wind Navigation ---
# 3.4a 5-day MSLP trajectories (-48h..+48h)
syn_long <- nights_full |>
  filter(!is.na(msl_0h), !is.na(nightly_disp_km)) |>
  mutate(group = case_when(
    nightly_disp_km >= 50 ~ "Migration (>= 50 km)",
    nightly_disp_km >= 30 ~ "Moderate flight (30-50 km)",
    TRUE                  ~ "Stationary / local (< 30 km)"
  )) |>
  select(individual_local_identifier, night, group, msl_m48h, msl_m24h, msl_0h, msl_p24h, msl_p48h) |>
  pivot_longer(starts_with("msl_"), names_to = "offset", values_to = "msl_hpa") |>
  filter(!is.na(msl_hpa)) |>
  mutate(hour_off = recode(offset, msl_m48h = -48, msl_m24h = -24, msl_0h = 0,
                           msl_p24h = 24, msl_p48h = 48))

syn_sum <- syn_long |>
  filter(group != "Moderate flight (30-50 km)") |>
  group_by(group, hour_off) |>
  summarise(n = n(), mean_msl = mean(msl_hpa), se_msl = sd(msl_hpa) / sqrt(n()), .groups = "drop")

# 3.4b Mixed-effects logistic regression of departure (>= 30 km) across all ERA5 nights
dep_df <- nights_full |>
  filter(!is.na(depart_30), !is.na(ss_tw100), !is.na(ss_t2m_c),
         !is.na(ss_tp_mm), !is.na(ss_tcc), !is.na(dp_past24), !is.na(dp_next24)) |>
  mutate(
    tw_z      = as.numeric(scale(ss_tw100)),
    temp_z    = as.numeric(scale(ss_t2m_c)),
    rain_z    = as.numeric(scale(log1p(pmax(0, ss_tp_mm)))),
    cloud_z   = as.numeric(scale(ss_tcc)),
    dp_past_z = as.numeric(scale(dp_past24)),
    dp_next_z = as.numeric(scale(dp_next24))
  )

m_dep30 <- glmer(depart_30 ~ tw_z + temp_z + rain_z + cloud_z + dp_past_z + dp_next_z +
                   (1 | individual_local_identifier),
                 data = dep_df, family = binomial,
                 control = glmerControl(optimizer = "bobyqa"))
dc <- summary(m_dep30)$coefficients

tab_dep <- tibble(
  predictor = c("SSW tailwind at 100 m (+1 SD)", "Air temperature (+1 SD)",
                "Rain (+1 SD log mm)", "Total cloud cover (+1 SD)",
                "Past-24 h pressure rise (+1 SD)", "Next-24 h pressure rise (+1 SD)"),
  term      = c("tw_z", "temp_z", "rain_z", "cloud_z", "dp_past_z", "dp_next_z"),
  log_or    = round(dc[term, "Estimate"], 3),
  se        = round(dc[term, "Std. Error"], 3),
  or        = round(exp(dc[term, "Estimate"]), 2),
  or_lo90   = round(exp(dc[term, "Estimate"] - 1.645 * dc[term, "Std. Error"]), 2),
  or_hi90   = round(exp(dc[term, "Estimate"] + 1.645 * dc[term, "Std. Error"]), 2),
  p_value   = round(dc[term, "Pr(>|z|)"], 4),
  n_nights  = nrow(dep_df),
  n_depart  = sum(dep_df$depart_30)
)
write_csv(tab_dep, file.path(tab_dir, "tab_s3_05_departure_synoptic_glmer.csv"))
cat("\n=== Table S3-5: Migration Departure (>= 30 km) Weather & Synoptic Model ===\n")
print(tab_dep, width = Inf)

# 3.4c Departure rate by sky / cloud-ceiling regime
sky_dep <- nights_full |>
  filter(!is.na(sky_tier), !is.na(depart_30)) |>
  group_by(sky_tier) |>
  summarise(
    n_nights = n(),
    pct_dep30 = mean(depart_30) * 100,
    pct_dep50 = mean(depart_50) * 100,
    .groups   = "drop"
  )
write_csv(sky_dep, file.path(tab_dir, "tab_s3_06_departure_by_sky_tier.csv"))
cat("\n=== Table S3-6: Departure rate by sky/cloud ceiling ===\n")
print(sky_dep)

# 3.4d 3D flight-altitude wind vs 100 m surface wind on crosswind drift
nav_df <- baro_legs |>
  filter(!is.na(bearing), !is.na(crosswind_flight), !is.na(cw100_track)) |>
  mutate(
    dev_ssw_deg = ang_diff_deg(bearing, SSW_GOAL),
    cw_100_ssw  = proj_crosswind(era5_u100, era5_v100, SSW_GOAL),
    # Flight-altitude wind components at matched_pressure_level
    u_flt = map2_dbl(seq_len(n()), matched_pressure_level, \(i, lv) as.numeric(baro_legs[[paste0("era5_u", lv)]][i])),
    v_flt = map2_dbl(seq_len(n()), matched_pressure_level, \(i, lv) as.numeric(baro_legs[[paste0("era5_v", lv)]][i])),
    cw_3d_ssw = proj_crosswind(u_flt, v_flt, SSW_GOAL),
    tw_3d_ssw = proj_tailwind(u_flt, v_flt, SSW_GOAL),
    tw_100_ssw = proj_tailwind(era5_u100, era5_v100, SSW_GOAL)
  ) |>
  filter(!is.na(cw_3d_ssw), abs(dev_ssw_deg) <= 135)

m_drift_100 <- lmer(dev_ssw_deg ~ cw_100_ssw + (1 | individual_local_identifier), data = nav_df, REML = FALSE)
m_drift_3d  <- lmer(dev_ssw_deg ~ cw_3d_ssw  + (1 | individual_local_identifier), data = nav_df, REML = FALSE)
tab_nav <- tibble(
  wind_source = c("100 m surface wind", "3D flight-altitude wind"),
  drift_deg_per_ms = round(c(fixef(m_drift_100)[["cw_100_ssw"]], fixef(m_drift_3d)[["cw_3d_ssw"]]), 2),
  se               = round(c(sqrt(vcov(m_drift_100)["cw_100_ssw", "cw_100_ssw"]),
                             sqrt(vcov(m_drift_3d)["cw_3d_ssw", "cw_3d_ssw"])), 2),
  aic              = round(c(AIC(m_drift_100), AIC(m_drift_3d)), 1),
  r_pearson        = round(c(cor(nav_df$dev_ssw_deg, nav_df$cw_100_ssw),
                             cor(nav_df$dev_ssw_deg, nav_df$cw_3d_ssw)), 3),
  n_legs           = nrow(nav_df)
)
write_csv(tab_nav, file.path(tab_dir, "tab_s3_07_wind_drift_3d_vs_100m.csv"))
cat("\n=== Table S3-7: 3D Flight-Altitude vs 100 m Wind Drift ===\n")
print(tab_nav, width = Inf)

# Figure 7: Synoptic Fronts, Departure Gating & 3D Drift
p7a <- ggplot(syn_sum, aes(hour_off, mean_msl, colour = group, fill = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey35") +
  geom_ribbon(aes(ymin = mean_msl - 1.96 * se_msl, ymax = mean_msl + 1.96 * se_msl),
              alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.6) +
  scale_x_continuous(breaks = c(-48, -24, 0, 24, 48),
                     labels = c("-48 h", "-24 h", "Night 0", "+24 h", "+48 h")) +
  scale_colour_manual(values = c("Migration (>= 50 km)"         = "#059669",
                                 "Stationary / local (< 30 km)" = "#64748B"), name = NULL) +
  scale_fill_manual(values = c("Migration (>= 50 km)"         = "#059669",
                               "Stationary / local (< 30 km)" = "#64748B"), name = NULL) +
  labs(title    = "A. 5-day synoptic pressure around departure nights",
       subtitle = "Mean ERA5 sea-level pressure ± 95% SE (autumn 2024-2026)",
       x = "Time relative to departure evening", y = "Mean sea-level pressure (hPa)") +
  theme_s3 + theme(legend.position = "bottom")

p7b <- ggplot(tab_dep, aes(or, fct_rev(predictor))) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
  geom_errorbar(aes(xmin = or_lo90, xmax = or_hi90), orientation = "y", width = 0.22, linewidth = 0.9, colour = "#1D4ED8") +
  geom_point(size = 3.2, colour = "#1D4ED8") +
  geom_text(aes(label = sprintf("OR %.2f (p=%.3f)", or, p_value)),
            vjust = -0.9, size = 2.9, colour = "grey20") +
  scale_x_log10() +
  labs(title    = "B. Weather & synoptic triggers of departure (>= 30 km)",
       subtitle = sprintf("Mixed logistic model across %d moth-nights (%d departures, 90%% CI)",
                          nrow(dep_df), sum(dep_df$depart_30)),
       x = "Odds ratio per +1 SD (log scale; > 1 = boosts departure)", y = NULL) +
  theme_s3 + theme(panel.grid.major.y = element_blank())

p7c <- ggplot(sky_dep, aes(sky_tier, pct_dep30, fill = sky_tier)) +
  geom_col(alpha = 0.85, width = 0.62) +
  geom_text(aes(label = sprintf("%.0f%%\n(n=%d)", pct_dep30, n_nights)),
            vjust = -0.25, size = 3.0, colour = "grey20", lineheight = 0.95) +
  scale_fill_manual(values = c("#F59E0B", "#60A5FA", "#64748B", "#334155", "#DC2626"), guide = "none") +
  scale_y_continuous(limits = c(0, max(sky_dep$pct_dep30) * 1.28),
                     labels = \(x) paste0(x, "%")) +
  labs(title    = "C. Departure rate (>= 30 km) by sky & cloud ceiling",
       subtitle = "Raw departure probability across sunset cloud-base & rain tiers",
       x = NULL, y = "% of moth-nights departing") +
  theme_s3 + theme(panel.grid.major.x = element_blank())

drift_plot_df <- nav_df |>
  select(individual_local_identifier, dev_ssw_deg, `100 m surface wind` = cw_100_ssw,
         `3D flight-altitude wind` = cw_3d_ssw) |>
  pivot_longer(c(`100 m surface wind`, `3D flight-altitude wind`),
               names_to = "wind_source", values_to = "cw_ssw")

p7d <- ggplot(drift_plot_df, aes(cw_ssw, dev_ssw_deg, colour = wind_source)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey45") +
  geom_point(alpha = 0.45, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.95) +
  scale_colour_manual(values = c("100 m surface wind" = "#64748B",
                                 "3D flight-altitude wind" = "#059669"), name = NULL) +
  labs(title    = "D. Crosswind drift: 3D flight-altitude vs. 100 m wind",
       subtitle = sprintf("3D slope %+.1f°/(m/s) (r=%.2f, AIC=%.0f) vs 100 m %+.1f° (r=%.2f, AIC=%.0f)",
                          tab_nav$drift_deg_per_ms[2], tab_nav$r_pearson[2], tab_nav$aic[2],
                          tab_nav$drift_deg_per_ms[1], tab_nav$r_pearson[1], tab_nav$aic[1]),
       x = "Crosswind relative to SSW axis (m/s)", y = "Heading deviation from SSW (°)") +
  theme_s3 + theme(legend.position = "bottom")

fig7 <- (p7a | p7b) / (p7c | p7d) +
  plot_annotation(
    title    = "Synoptic pressure fronts, weather departure gates, and 3D wind drift",
    subtitle = "Autumn migration triggers across 323 ERA5-annotated moth-nights (2024-2026) and barometric legs",
    theme    = theme(plot.title = element_text(face = "bold", size = 14.5),
                     plot.subtitle = element_text(colour = "grey30", size = 10.2),
                     plot.background = element_rect(fill = "white", colour = NA))
  )
save_plot_retry(file.path(out_dir, "fig_07_moth_synoptic_departure_and_fronts.png"), fig7,
                width = 13.8, height = 10.5, dpi = 300, bg = "white")

message("\nStep 3 complete!")
message("  Figures -> ", out_dir)
message("  Tables  -> ", tab_dir)
