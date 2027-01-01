# =============================================================================
# prep_moth_sensors.R
#
# Build a unified, ERA5-annotated multi-sensor dataset for Acherontia atropos
# across 2024-2026 (Movebank TinyFox V14P, Movebank NanoFox V7_30Day,
# WildCloud 2026 30dayFSP & 10day, and CTT 2026), keeping every sensor tier
# explicit and harmonised:
#
#   1. moth_meta       One row per tracked individual (n = 51) with body mass,
#                      tag mass, relative tag loading (%), sex, firmware, and
#                      track/migration summaries.
#   2. fix_sensors     All post-deploy location fixes with packet-level VeDBA,
#                      pressure, fixed 2025 36-min external_temperature packet
#                      aggregates, and full 9-level ERA5 weather + wind support.
#   3. sensor_windows  Fine-scale sub-packet windows (2025 V7_30Day 36-min
#                      VeDBA + external_temperature; 2026 30dayFSP 36-min
#                      instantaneous pressure + VeDBA; 2026 10day 12-min
#                      temp + VeDBA) annotated with hourly ERA5 single-level
#                      weather and solar position.
#   4. moth_nights     All tracked moth-nights enriched with nightly sensor,
#                      weather, and morphometric summaries.
#
# Inputs (read-only):
#   Data/movebank/moths24_25_move2_20260828.robj
#   Data/rdata/wildcloud_2026.robj
#   Data/rdata/ctt_2026_move2.robj
#   Data/rdata/moth_all_tracks.robj
#   Data/CaptureSheets/Deathshead2025.xlsx
#   Data/Moth tagging 2026.xlsx
#   D:/ERA5_EnvData (fallback: MPI network share)
#
# Outputs:
#   cache/moth_sensors_prep.rds
#   cache/sensor_qa/moth_meta.csv
#   cache/sensor_qa/moth_nights_sensors.csv
# =============================================================================

library(tidyverse)
library(sf)
library(move2)
library(readxl)
library(janitor)
library(suncalc)
library(terra)

source("R/shared.R")
source("R/read_tagging_sheet.R")
source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/pressure_to_altitude_m.R")

safe_min  <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max  <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
safe_mean <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
safe_med  <- function(x) if (all(is.na(x))) NA_real_ else median(x, na.rm = TRUE)

to_celsius <- function(x) ifelse(!is.na(x) & x > 150, x - 273.15, x)

## ---- Config ----------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
movebank_file <- file.path(dropbox_moths, "Data/movebank/moths24_25_move2_20260828.robj")
wc_file       <- file.path(dropbox_moths, "Data/rdata/wildcloud_2026.robj")
ctt_file      <- file.path(dropbox_moths, "Data/rdata/ctt_2026_move2.robj")
all_file      <- file.path(dropbox_moths, "Data/rdata/moth_all_tracks.robj")
sheet_2025    <- file.path(dropbox_moths, "Data/CaptureSheets/Deathshead2025.xlsx")
sheet_2026    <- file.path(dropbox_moths, "Data/Moth tagging 2026.xlsx")

era5_local <- "D:/ERA5_EnvData"
era5_share <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
era5_dir   <- if (dir.exists(era5_local)) era5_local else era5_share
p_levels   <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)

cache_dir   <- "cache"
qa_dir      <- file.path(cache_dir, "sensor_qa")
era5_fix_rds <- file.path(cache_dir, "moth_sensors_era5_fixes.rds")
era5_win_rds <- file.path(cache_dir, "moth_sensors_era5_windows.rds")
prep_rds     <- file.path(cache_dir, "moth_sensors_prep.rds")
for (d in c(cache_dir, qa_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

message("Using ERA5 directory: ", era5_dir)

## ---- 0. Load source datasets (read-only) -----------------------------------
mb_env  <- new.env(); load(movebank_file, envir = mb_env)
wc_env  <- new.env(); load(wc_file,       envir = wc_env)
ctt_env <- new.env(); load(ctt_file,      envir = ctt_env)
all_env <- new.env(); load(all_file,      envir = all_env)

locs_all    <- all_env$locs
indiv_sum   <- all_env$indiv_summary
indiv_night <- all_env$individual_night
tracked_ids <- sort(unique(locs_all$individual_local_identifier))

message("Loaded ", length(tracked_ids), " tracked individuals across ",
        nrow(indiv_night), " moth-nights")

## ---- 1. Harmonised individual metadata & tag-mass loading ------------------
td_mb <- mt_track_data(mb_env$ml) |>
  as_tibble() |>
  transmute(
    tag_id            = toupper(as.character(tag_local_identifier)),
    mb_firmware       = as.character(tag_firmware),
    mb_tag_mass_g     = as.numeric(tag_mass_total),
    mb_release_site   = as.character(main_location)
  ) |>
  distinct(tag_id, .keep_all = TRUE)

meta_2025 <- read_excel(sheet_2025) |>
  clean_names() |>
  filter(!is.na(tag_id)) |>
  transmute(
    tag_id          = toupper(str_squish(as.character(tag_id))),
    sex_25          = toupper(str_squish(as.character(sex))),
    body_mass_25    = as.numeric(mass_g),
    mass_w_tag_25   = as.numeric(mass_w_tag_g),
    release_site_25 = as.character(release_location)
  ) |>
  mutate(sex_25 = if_else(sex_25 %in% c("F", "M"), sex_25, NA_character_)) |>
  distinct(tag_id, .keep_all = TRUE)

meta_2026_sheet <- read_tagging_sheet(sheet_2026) |>
  transmute(
    tag_id        = toupper(tag_id),
    firmware_26   = as.character(firmware),
    sex_26        = toupper(str_squish(as.character(sex))),
    body_mass_26  = as.numeric(weight),
    mass_w_tag_26 = as.numeric(weight_with_tag),
    contact_26    = as.character(contact)
  ) |>
  mutate(sex_26 = if_else(sex_26 %in% c("F", "M"), sex_26, NA_character_)) |>
  distinct(tag_id, .keep_all = TRUE)

# Night counts per moth
night_counts <- indiv_night |>
  group_by(individual_local_identifier) |>
  summarise(
    n_nights          = n(),
    n_mig_nights_50km = sum(!is.na(nightly_disp_km) & nightly_disp_km >= 50),
    n_mig_nights_30km = sum(!is.na(nightly_disp_km) & nightly_disp_km >= 30),
    n_mig_nights_10km = sum(!is.na(nightly_disp_km) & nightly_disp_km >= 10),
    max_nightly_km    = safe_max(nightly_disp_km),
    .groups = "drop"
  )

id_lookup <- locs_all |>
  distinct(individual_local_identifier, tag_id, tag_year, source, tag_system) |>
  mutate(tag_id = toupper(tag_id))

moth_meta <- indiv_sum |>
  left_join(id_lookup, by = c("individual_local_identifier", "tag_year", "source")) |>
  left_join(td_mb,           by = "tag_id") |>
  left_join(meta_2025,       by = "tag_id") |>
  left_join(meta_2026_sheet, by = "tag_id") |>
  left_join(night_counts,    by = "individual_local_identifier") |>
  mutate(
    firmware = case_when(
      source == "Movebank Tinyfox"        ~ "TinyFox_V14P",
      source == "Movebank Nanofox"        ~ "NanoFox_V7_30Day",
      source == "WildCloud 30dayFSP"      ~ "WildCloud_30dayFSP",
      source == "WildCloud 10day"         ~ "WildCloud_10day",
      source == "CTT"                     ~ "CTT_BluBat",
      TRUE                                ~ coalesce(firmware_26, mb_firmware, source)
    ),
    sex          = coalesce(sex_25, sex_26),
    body_mass_g  = coalesce(body_mass_25, body_mass_26),
    mass_w_tag_g = coalesce(mass_w_tag_25, mass_w_tag_26),
    tag_mass_g   = case_when(
      !is.na(mass_w_tag_g) & !is.na(body_mass_g) & (mass_w_tag_g > body_mass_g) ~
        round(mass_w_tag_g - body_mass_g, 2),
      source == "CTT"                     ~ 0.2,
      source == "Movebank Tinyfox"        ~ coalesce(mb_tag_mass_g, 1.2),
      source == "Movebank Nanofox"        ~ coalesce(mb_tag_mass_g, 1.0),
      str_starts(source, "WildCloud")     ~ 1.0,
      TRUE                                ~ NA_real_
    ),
    tag_load_pct = if_else(!is.na(body_mass_g) & body_mass_g > 0,
                           100 * tag_mass_g / body_mass_g, NA_real_),
    release_site = coalesce(release_site_25, contact_26, mb_release_site)
  ) |>
  select(individual_local_identifier, tag_id, tag_year, source, tag_system, firmware,
         sex, body_mass_g, tag_mass_g, mass_w_tag_g, tag_load_pct, release_site,
         max_net_disp_km, bearing_at_max, movement_class, n_fixes, active_days,
         n_nights, n_mig_nights_10km, n_mig_nights_30km, n_mig_nights_50km, max_nightly_km)

message("Morphometrics available: body_mass_g for ", sum(!is.na(moth_meta$body_mass_g)),
        "/", nrow(moth_meta), " moths; sex for ", sum(!is.na(moth_meta$sex)),
        "/", nrow(moth_meta), " moths")

## ---- 2. Fine-scale sensor windows (36-min & 12-min) ------------------------
# 2a. 2025 Movebank NanoFox (V7_30Day): join 36-min VeDBA & 36-min external_temperature
m_clean <- as.data.frame(st_drop_geometry(mb_env$m)) |>
  as_tibble() |>
  filter(individual_local_identifier %in% tracked_ids,
         is.na(tag_fell_off) | !tag_fell_off)

ml_clean <- as.data.frame(st_drop_geometry(mb_env$ml)) |>
  as_tibble() |>
  filter(individual_local_identifier %in% tracked_ids,
         is.na(tag_fell_off) | !tag_fell_off,
         !(comments %in% "start"))

nf_loc_pkt <- ml_clean |>
  filter(tag_type == "Nanofox") |>
  transmute(
    individual_local_identifier,
    packet_time    = timestamp,
    lon, lat,
    packet_press_hpa = coalesce(min_pressure, min_3h_pressure)
  ) |>
  distinct(individual_local_identifier, packet_time, .keep_all = TRUE)

nf_vedba <- m_clean |>
  filter(tag_type == "Nanofox", sensor_type == "VeDBA", !is.na(start_timestamp)) |>
  group_by(individual_local_identifier, packet_time = timestamp,
           start_timestamp, end_timestamp) |>
  summarise(vedba_raw = safe_mean(as.numeric(vedba)), .groups = "drop")

nf_temp <- m_clean |>
  filter(tag_type == "Nanofox", sensor_type == "min.temp", !is.na(start_timestamp)) |>
  group_by(individual_local_identifier, packet_time = timestamp,
           start_timestamp, end_timestamp) |>
  summarise(temp_c = safe_mean(as.numeric(external_temperature)), .groups = "drop")

win_nf_2025 <- full_join(
  nf_temp, nf_vedba,
  by = c("individual_local_identifier", "packet_time", "start_timestamp", "end_timestamp")
) |>
  left_join(nf_loc_pkt, by = c("individual_local_identifier", "packet_time")) |>
  mutate(
    tag_id        = sub("^Ach_atr_\\d{4}_", "", individual_local_identifier),
    tag_year      = 2025L,
    firmware      = "NanoFox_V7_30Day",
    window_min    = round(as.numeric(difftime(end_timestamp, start_timestamp, units = "mins"))),
    window_min    = if_else(is.na(window_min) | window_min <= 0, 36, window_min),
    win_time      = start_timestamp + minutes(round(window_min / 2)),
    pressure_hpa  = packet_press_hpa,
    pressure_tier = "3h_min",
    temp_tier     = "36min_inst",
    vedba_per_h   = vedba_raw * (60 / window_min),
    vedba_active  = if_else(is.na(vedba_raw), NA, vedba_raw > 0)
  ) |>
  select(individual_local_identifier, tag_id, tag_year, firmware, packet_time, win_time,
         window_min, lon, lat, temp_c, temp_tier, pressure_hpa, pressure_tier,
         vedba_raw, vedba_per_h, vedba_active)

# 2b. 2026 WildCloud (30dayFSP: 36-min pressure + VeDBA; 10day: 12-min temp + VeDBA)
wc_loc_pkt <- wc_env$wc_locs |>
  filter(!pre_deploy, !is_deploy) |>
  transmute(
    tag_id = toupper(tag_id),
    packet_time = timestamp,
    lon, lat,
    packet_press_hpa = as.numeric(pressure_now_mbar),
    temp_min_3h_c    = as.numeric(temp_min_3h_c),
    temp_max_3h_c    = as.numeric(temp_max_3h_c)
  ) |>
  distinct(tag_id, packet_time, .keep_all = TRUE)

wc_sens_wide <- wc_env$wc_sensors |>
  filter(!pre_deploy) |>
  mutate(tag_id = toupper(tag_id)) |>
  select(tag_id, firmware, packet_time = msg_time, win_time = sample_time,
         window_min, variable, value) |>
  pivot_wider(names_from = variable, values_from = value, values_fn = mean) |>
  left_join(wc_loc_pkt, by = c("tag_id", "packet_time")) |>
  mutate(
    individual_local_identifier = paste0("Ach_atr_2026_", tag_id),
    tag_year      = 2026L,
    firmware      = if_else(firmware == "30dayFSP", "WildCloud_30dayFSP", "WildCloud_10day"),
    temp_c        = if ("temp_avg_c" %in% names(pick(everything()))) as.numeric(temp_avg_c) else NA_real_,
    temp_tier     = if_else(firmware == "WildCloud_10day", "12min_avg", NA_character_),
    pressure_hpa  = if_else(firmware == "WildCloud_30dayFSP",
                            as.numeric(pressure_mbar), packet_press_hpa),
    pressure_tier = if_else(firmware == "WildCloud_30dayFSP", "36min_inst", "1h_inst"),
    vedba_raw     = as.numeric(vedba_sum),
    vedba_per_h   = vedba_raw * (60 / window_min),
    # 10day firmware has a resting floor of ~3.1 m/s^2 (never reports exact 0)
    vedba_active  = case_when(
      is.na(vedba_raw)              ~ NA,
      firmware == "WildCloud_10day" ~ vedba_raw > 5,
      TRUE                          ~ vedba_raw > 0
    )
  ) |>
  filter(individual_local_identifier %in% tracked_ids) |>
  select(individual_local_identifier, tag_id, tag_year, firmware, packet_time, win_time,
         window_min, lon, lat, temp_c, temp_tier, pressure_hpa, pressure_tier,
         vedba_raw, vedba_per_h, vedba_active)

sensor_windows <- bind_rows(win_nf_2025, wc_sens_wide) |>
  filter(!is.na(win_time), !is.na(lon), !is.na(lat)) |>
  arrange(individual_local_identifier, win_time)

# Solar altitude & local solar night for every fine window
sun_pos <- getSunlightPosition(
  data = tibble(date = sensor_windows$win_time, lat = sensor_windows$lat, lon = sensor_windows$lon),
  keep = "altitude"
)
sensor_windows <- sensor_windows |>
  mutate(
    sun_alt_deg = sun_pos$altitude * 180 / pi,
    is_day      = sun_alt_deg > 0,
    period      = case_when(sun_alt_deg < -6 ~ "night",
                            sun_alt_deg <= 0 ~ "twilight",
                            TRUE             ~ "day"),
    night       = as.Date(as.POSIXct(
      as.numeric(win_time) + lon / 15 * 3600 - 12 * 3600,
      origin = "1970-01-01", tz = "UTC"
    ))
  )

message("Fine-scale sensor_windows: ", nrow(sensor_windows), " rows across ",
        n_distinct(sensor_windows$individual_local_identifier), " moths")
print(sensor_windows |> count(firmware, window_min, name = "n_windows"))

## ---- 3. Fix-level sensor table (fixes 2025 NanoFox missing temperature) ----
# Aggregate 2025 NanoFox 36-min temp & VeDBA to packet level
nf_pkt_agg <- win_nf_2025 |>
  group_by(individual_local_identifier, timestamp = packet_time) |>
  summarise(
    nf_temp_min_c  = safe_min(temp_c),
    nf_temp_max_c  = safe_max(temp_c),
    nf_temp_mean_c = safe_mean(temp_c),
    nf_vedba_sum   = if (all(is.na(vedba_raw))) NA_real_ else sum(vedba_raw, na.rm = TRUE),
    nf_vedba_per_h = safe_mean(vedba_per_h),
    nf_n_active    = sum(vedba_active, na.rm = TRUE),
    .groups = "drop"
  )

# Aggregate 2026 WildCloud sub-window VeDBA & temp to packet level
wc_pkt_agg <- wc_sens_wide |>
  group_by(individual_local_identifier, timestamp = packet_time) |>
  summarise(
    wc_temp_mean_c = safe_mean(temp_c),
    wc_vedba_sum   = if (all(is.na(vedba_raw))) NA_real_ else sum(vedba_raw, na.rm = TRUE),
    wc_vedba_per_h = safe_mean(vedba_per_h),
    wc_n_active    = sum(vedba_active, na.rm = TRUE),
    .groups = "drop"
  )

# 2024 TinyFox 24-h VeDBA rate
tf_pkt_agg <- ml_clean |>
  filter(tag_type == "Tinyfox") |>
  transmute(
    individual_local_identifier, timestamp,
    tf_vedba_rate_24h = as.numeric(tinyfox_vedba_rate)
  ) |>
  distinct(individual_local_identifier, timestamp, .keep_all = TRUE)

fix_sensors <- locs_all |>
  filter(!is_deploy) |>
  left_join(moth_meta |> select(individual_local_identifier, firmware, sex,
                                body_mass_g, tag_mass_g, tag_load_pct),
            by = "individual_local_identifier") |>
  left_join(nf_pkt_agg, by = c("individual_local_identifier", "timestamp")) |>
  left_join(wc_pkt_agg, by = c("individual_local_identifier", "timestamp")) |>
  left_join(tf_pkt_agg, by = c("individual_local_identifier", "timestamp")) |>
  mutate(
    temp_min_c    = coalesce(temp_min_c, nf_temp_min_c),
    temp_max_c    = coalesce(temp_max_c, nf_temp_max_c),
    # Do not average TinyFox 24 h min + daytime max into a single mean
    temp_mean_c   = coalesce(nf_temp_mean_c, wc_temp_mean_c,
                             if_else(firmware == "WildCloud_30dayFSP",
                                     (temp_min_c + temp_max_c) / 2, NA_real_)),
    vedba_pkt_sum = coalesce(nf_vedba_sum, wc_vedba_sum, tf_vedba_rate_24h),
    vedba_per_h   = coalesce(nf_vedba_per_h, wc_vedba_per_h, tf_vedba_rate_24h / 24),
    n_active_win  = coalesce(nf_n_active, wc_n_active)
  ) |>
  select(-starts_with("nf_"), -starts_with("wc_"), -tf_vedba_rate_24h)

sun_fix <- getSunlightPosition(
  data = tibble(date = fix_sensors$timestamp, lat = fix_sensors$lat, lon = fix_sensors$lon),
  keep = "altitude"
)
fix_sensors <- fix_sensors |>
  mutate(
    sun_alt_deg = sun_fix$altitude * 180 / pi,
    is_day      = sun_alt_deg > 0
  )

message("Fix-level table: ", nrow(fix_sensors), " post-deploy fixes (",
        sum(!is.na(fix_sensors$temp_mean_c)), " with tag temp, ",
        sum(!is.na(fix_sensors$tag_pressure_hpa)), " with pressure, ",
        sum(!is.na(fix_sensors$vedba_per_h)), " with VeDBA)")

## ---- 4. ERA5 extraction for all fixes & all fine-scale windows -------------
# Fast single-level ERA5 extractor (reads each monthly GRIB once and batches
# all timestamps per file, rather than looping layer-by-layer across thousands
# of windows).
extract_era5_single_fast <- function(df, time_col, era5_dir, verbose = TRUE) {
  var_pos <- .era5_single_var_positions()
  grib_files <- list.files(file.path(era5_dir, "single_levels"),
                           pattern = "\\.grib$", full.names = TRUE)
  ts <- df[[time_col]]
  needed_yms <- .era5_needed_year_months(ts, pad_months = 0)
  keep <- Reduce(`|`, lapply(needed_yms, \(ym) grepl(paste0("_", ym, "\\.grib$"), grib_files)))
  grib_files <- sort(grib_files[keep])

  for (nm in names(var_pos)) df[[nm]] <- NA_real_
  df$.era5_gap_h <- NA_real_

  if (length(grib_files) == 0) {
    warning("No matching single-level ERA5 GRIBs in ", era5_dir)
    return(df)
  }

  coords_xy <- as.matrix(df[, c("lon", "lat")])
  obs_ym    <- format(ts, "%Y_%m")
  obs_num   <- as.numeric(ts)

  for (fi in seq_along(grib_files)) {
    f <- grib_files[fi]
    ym <- str_extract(basename(f), "\\d{4}_\\d{2}")
    rows_f <- which(obs_ym == ym)
    if (length(rows_f) == 0) next

    r <- terra::rast(f, md = FALSE)
    rt <- terra::time(r)
    n_v <- sum(rt == rt[1])
    ut  <- as.numeric(rt[seq(1L, length(rt), by = n_v)])

    nearest_t <- vapply(obs_num[rows_f], \(t) which.min(abs(ut - t)), integer(1))
    df$.era5_gap_h[rows_f] <- abs(ut[nearest_t] - obs_num[rows_f]) / 3600

    # Group rows by unique hourly timestep to minimise extract() calls
    u_t <- unique(nearest_t)
    if (verbose) message("  [single ", fi, "/", length(grib_files), "] ",
                         basename(f), ": ", length(rows_f), " rows across ",
                         length(u_t), " hourly steps")

    for (ti in u_t) {
      idx_local <- which(nearest_t == ti)
      rows_ti   <- rows_f[idx_local]
      lyr_idxs  <- (ti - 1L) * n_v + unname(var_pos)
      valid_pos <- which(lyr_idxs <= nlyr(r))
      ex <- terra::extract(r[[lyr_idxs[valid_pos]]], coords_xy[rows_ti, , drop = FALSE])
      for (k in seq_along(valid_pos)) {
        df[[names(var_pos)[valid_pos[k]]]][rows_ti] <- ex[[k]]
      }
    }
    rm(r); gc(verbose = FALSE)
  }
  df
}

# 4a. All 2,136 post-deploy fixes: single-level + 9-level winds via annotate_era5()
if (file.exists(era5_fix_rds)) {
  message("Loading cached fix-level ERA5 -> ", era5_fix_rds)
  fix_era5 <- readRDS(era5_fix_rds)
} else {
  message("Extracting full ERA5 (single + 9 pressure levels) for ", nrow(fix_sensors), " fixes ...")
  fix_sf <- fix_sensors |>
    st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
    mt_as_move2(time_column = "timestamp", track_id_column = "individual_local_identifier")

  # Annotate year-by-year so each call only opens that year's GRIBs
  fix_years <- sort(unique(fix_sensors$tag_year))
  fix_ann_list <- purrr::map(fix_years, \(yr) {
    message("  ERA5 fixes for ", yr, " ...")
    sub <- filter(fix_sf, tag_year == yr)
    annotate_era5(
      data                 = sub,
      era5_dir             = era5_dir,
      pressure_levels      = p_levels,
      altitude_col         = "max_altitude_m",
      tag_pressure_col     = "tag_pressure_hpa",
      compute_wind_support = TRUE,
      verbose              = TRUE
    ) |>
      st_drop_geometry() |>
      as.data.frame() |>
      as_tibble()
  })
  fix_era5 <- list_rbind(fix_ann_list)
  saveRDS(fix_era5, era5_fix_rds)
  message("Cached fix-level ERA5 -> ", era5_fix_rds)
}

# Standardise ERA5 units and barometric altitudes on fix_sensors
fix_sensors <- fix_era5 |>
  mutate(
    # Never average TinyFox 24 h min + daytime max into a single mean
    temp_mean_c  = if_else(firmware == "TinyFox_V14P", NA_real_, temp_mean_c),
    era5_t2m_c   = to_celsius(era5_t2m),
    era5_sp_hpa  = as.numeric(era5_sp) / 100,
    era5_msl_hpa = as.numeric(era5_msl) / 100,
    era5_ws10    = sqrt(era5_u10^2 + era5_v10^2),
    era5_ws100   = sqrt(era5_u100^2 + era5_v100^2),
    era5_tp_mm   = as.numeric(era5_tp) * 1000,
    era5_cbh_m   = as.numeric(era5_cbh),
    dt_tag_amb_c = temp_mean_c - era5_t2m_c,
    alt_asl_m    = pressure_to_altitude_m(tag_pressure_hpa,
                                          p0_hpa = ifelse(is.finite(era5_msl_hpa) & era5_msl_hpa > 0,
                                                          era5_msl_hpa, 1013.25)),
    alt_agl_m    = pressure_to_altitude_m(tag_pressure_hpa,
                                          p0_hpa = ifelse(is.finite(era5_sp_hpa) & era5_sp_hpa > 0,
                                                          era5_sp_hpa, NA_real_))
  )

# 4b. All fine-scale sensor windows: fast single-level ERA5
if (file.exists(era5_win_rds)) {
  message("Loading cached window-level ERA5 -> ", era5_win_rds)
  sensor_windows <- readRDS(era5_win_rds)
} else {
  message("Extracting single-level ERA5 for ", nrow(sensor_windows), " fine-scale windows ...")
  sensor_windows <- extract_era5_single_fast(sensor_windows, "win_time", era5_dir, verbose = TRUE) |>
    mutate(
      era5_t2m_c   = to_celsius(era5_t2m),
      era5_sp_hpa  = as.numeric(era5_sp) / 100,
      era5_msl_hpa = as.numeric(era5_msl) / 100,
      era5_ws10    = sqrt(era5_u10^2 + era5_v10^2),
      era5_ws100   = sqrt(era5_u100^2 + era5_v100^2),
      era5_tp_mm   = as.numeric(era5_tp) * 1000,
      era5_cbh_m   = as.numeric(era5_cbh),
      dt_tag_amb_c = temp_c - era5_t2m_c,
      alt_asl_m    = pressure_to_altitude_m(pressure_hpa,
                                            p0_hpa = ifelse(is.finite(era5_msl_hpa) & era5_msl_hpa > 0,
                                                            era5_msl_hpa, 1013.25)),
      alt_agl_m    = pressure_to_altitude_m(pressure_hpa,
                                            p0_hpa = ifelse(is.finite(era5_sp_hpa) & era5_sp_hpa > 0,
                                                            era5_sp_hpa, NA_real_))
    )
  saveRDS(sensor_windows, era5_win_rds)
  message("Cached window-level ERA5 -> ", era5_win_rds)
}

# Ensure firmware-aware vedba_active preserves NA when VeDBA sensor is absent
sensor_windows <- sensor_windows |>
  mutate(
    vedba_active = case_when(
      is.na(vedba_raw)              ~ NA,
      firmware == "WildCloud_10day" ~ vedba_raw > 5,
      TRUE                          ~ vedba_raw > 0
    )
  )

# Roost-calibrated baseline pressure per moth (median daytime inactive pressure,
# fallback to 85th percentile pressure for tags without daytime inactive windows)
roost_base_win <- sensor_windows |>
  filter(!is.na(pressure_hpa)) |>
  group_by(individual_local_identifier) |>
  summarise(
    p_day_rest = safe_med(pressure_hpa[is_day & (vedba_active %in% FALSE)]),
    p_q85      = as.numeric(quantile(pressure_hpa, 0.85, na.rm = TRUE)),
    roost_base_hpa = coalesce(p_day_rest, p_q85),
    .groups = "drop"
  ) |>
  select(individual_local_identifier, roost_base_hpa)

roost_base_fix <- fix_sensors |>
  filter(!is.na(tag_pressure_hpa)) |>
  group_by(individual_local_identifier) |>
  summarise(roost_base_fix_hpa = as.numeric(quantile(tag_pressure_hpa, 0.85, na.rm = TRUE)),
            .groups = "drop")

roost_base <- full_join(roost_base_win, roost_base_fix, by = "individual_local_identifier") |>
  mutate(roost_base_hpa = coalesce(roost_base_hpa, roost_base_fix_hpa)) |>
  select(individual_local_identifier, roost_base_hpa)

fix_sensors <- fix_sensors |>
  left_join(roost_base, by = "individual_local_identifier") |>
  mutate(alt_rel_roost_m = pressure_to_altitude_m(tag_pressure_hpa, p0_hpa = roost_base_hpa))

sensor_windows <- sensor_windows |>
  left_join(roost_base, by = "individual_local_identifier") |>
  mutate(alt_rel_roost_m = pressure_to_altitude_m(pressure_hpa, p0_hpa = roost_base_hpa))

## ---- 5. Moth-night summary table (all 330 nights) --------------------------
night_fix_agg <- fix_sensors |>
  group_by(individual_local_identifier, night) |>
  summarise(
    n_era5_fixes     = sum(!is.na(era5_t2m_c)),
    tag_temp_min_c   = safe_min(temp_min_c),
    tag_temp_max_c   = safe_max(temp_max_c),
    tag_temp_mean_c  = safe_mean(temp_mean_c),
    vedba_per_h_mean = safe_mean(vedba_per_h),
    vedba_per_h_max  = safe_max(vedba_per_h),
    alt_asl_max_m    = safe_max(alt_asl_m),
    alt_agl_max_m    = safe_max(alt_agl_m),
    alt_roost_max_m  = safe_max(alt_rel_roost_m),
    era5_t2m_mean_c  = safe_mean(era5_t2m_c),
    era5_ws10_mean   = safe_mean(era5_ws10),
    era5_ws100_mean  = safe_mean(era5_ws100),
    era5_tcc_mean    = safe_mean(era5_tcc),
    era5_tp_sum_mm   = if (all(is.na(era5_tp_mm))) NA_real_ else sum(era5_tp_mm, na.rm = TRUE),
    era5_cbh_min_m   = safe_min(era5_cbh_m),
    ws_flight_mean   = safe_mean(wind_support_flight),
    ws_best_mean     = safe_mean(best_wind_support),
    at_best_pct      = safe_mean(at_best_wind) * 100,
    .groups = "drop"
  )

moth_nights <- indiv_night |>
  select(-any_of(c("temp_min_c", "temp_max_c"))) |>
  left_join(night_fix_agg, by = c("individual_local_identifier", "night")) |>
  left_join(moth_meta |> select(individual_local_identifier, firmware, sex,
                                body_mass_g, tag_mass_g, tag_load_pct, release_site),
            by = "individual_local_identifier")

## ---- 6. Save unified prep bundle -------------------------------------------
prep <- list(
  moth_meta      = moth_meta,
  fix_sensors    = fix_sensors,
  sensor_windows = sensor_windows,
  moth_nights    = moth_nights,
  created_utc    = Sys.time()
)
saveRDS(prep, prep_rds)
write_csv(moth_meta,   file.path(qa_dir, "moth_meta.csv"))
write_csv(moth_nights, file.path(qa_dir, "moth_nights_sensors.csv"))

message("\nSaved unified sensor prep -> ", prep_rds)
message("  moth_meta:      ", nrow(moth_meta), " moths (",
        sum(!is.na(moth_meta$tag_load_pct)), " with tag_load_pct)")
message("  fix_sensors:    ", nrow(fix_sensors), " fixes (",
        sum(!is.na(fix_sensors$era5_t2m_c)), " with ERA5 t2m)")
message("  sensor_windows: ", nrow(sensor_windows), " fine windows (",
        sum(!is.na(sensor_windows$era5_t2m_c)), " with ERA5 t2m)")
message("  moth_nights:    ", nrow(moth_nights), " moth-nights (",
        sum(!is.na(moth_nights$era5_t2m_mean_c)), " with ERA5 weather)")
