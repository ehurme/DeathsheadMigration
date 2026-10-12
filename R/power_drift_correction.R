# =============================================================================
# power_drift_correction.R
#
# Power analysis by simulation for the planned model: do Acherontia atropos
# correct on night n+1 for the crosswind drift they experienced on night n?
#
#   heading deviation on night n+1 (deg from the seasonal direction)
#     ~ crosswind displacement on night n (km) + (1 | individual)
#
# Steps
#   1. Load the harmonised 2024-2026 tracks (moth_all_tracks.R sections 0-4).
#   2. Split tracks into nights (local sunset to sunrise). Each night runs from
#      the error-weighted mean daytime roost before it to the one after it.
#      Classify migratory nights on net displacement and straightness, with a
#      threshold sensitivity table.
#   3. ERA5 u/v at the barometric flight level along each candidate night. No
#      ERA5 for a year -> an ecmwfr request is written but not sent unless
#      run_era5_download = TRUE.
#   4. Track, heading (track minus wind), signed crosswind displacement.
#   5. Fit the planned model to the real data if there are enough consecutive
#      migratory nights; report the angular spread.
#   6. Estimate simulation inputs from the real data (fallbacks are flagged).
#   7-8. Simulate the planned design (existing moths + 3 seasons x 90 tags) for
#      each yield scenario and correction slope; sensitivity runs.
#   9-10. Power curves (PNG + PDF), CSV tables, grant text and data flags.
#
# Run from the repo root. Sections 7-8 take ~1.5 h on 12 cores; results
# cache to cache/power_drift_sims.rds and rerun automatically when inputs change.
# =============================================================================

library(lme4)
library(circular)
library(tidyverse)
library(sf)
library(move2)
library(geosphere)
library(suncalc)
library(terra)
library(future)
library(furrr)

## ---- Config ------------------------------------------------------------
set.seed(20261008)

dropbox_moths <- "../../../Dropbox/MPI/Moths"
# Harmonised tracks built by R/moth_all_tracks.R sections 0-4 from:
tracks_robj       <- file.path(dropbox_moths, "Data/rdata/moth_all_tracks.robj")
movebank_study_id <- 4588350807    # 2024 TinyFox + 2025 NanoFox (moth_move2.R section 0)
ctt_csv           <- file.path(dropbox_moths, "Data/2026-3508_detections_export290626.csv")  # 2026 BluBat (ctt_tracks.R)

# ERA5 u/v on pressure levels, GRIB or NetCDF; nights are matched to whichever
# file covers them. Every .nc in era5_download_dir is used too.
era5_files <- c(
  "../../../Dropbox/MPI/Noctule/Data/ECMWF/2024/ERA_2024_pressurelevels.grib",     # Mar-Oct 2024, 20-06 UTC
  "../../../Dropbox/MPI/Noctule/Data/ECMWF/2025/ERA5_2025fall_pressurelevels.grib"  # Aug-Oct 2025, 20-06 UTC
)
era5_download_dir <- file.path(dropbox_moths, "Data/ERA5")
run_era5_download <- FALSE        # sends the requests in section 3; check their size first

out_dir   <- file.path(dropbox_moths, "Plots/PowerAnalysis")
cache_dir <- "cache"
for (d in c(out_dir, cache_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# Night classification (min_disp_km matches min_displacement_km in moth_move2.R)
min_disp_km      <- 50
min_straightness <- 0.7
disp_grid_km     <- c(20, 30, 50, 75, 100)
straight_grid    <- c(0, 0.5, 0.7, 0.8, 0.9)
default_seasonal_dir <- 202.5     # SSW, used only if < 5 migratory nights

# Flight level and duration from tag pressure
fix_interval_h     <- 3           # Sigfox schedule
dp_flight_hpa      <- 5           # fix pressure this far below the roost (~40 m) = flying
t_sources          <- c("Movebank Nanofox", "WildCloud 30dayFSP", "WildCloud 10day")  # pressure per 3-h message
default_flight_hpa <- 950
default_flight_h   <- 6
p_levels_era5      <- c(650, 700, 750, 800, 850, 900, 950, 1000)
max_era5_gap_h     <- 3           # ERA5 files hold 20-06 UTC only; sunset is ~17-18 UTC
min_pairs_fit      <- 10          # consecutive night pairs needed to fit the real-data model

# Assumptions without data behind them (listed in the grant text)
era5_wind_sd_ms        <- 1.5     # ERA5 vs true wind at flight level, per component
airspeed_default       <- c(mean = 4.5, sd = 1.0)   # Vmp as in moth_all_tracks.R
icc_assumed            <- 0.3     # share of heading variance between individuals
sd_floor_deg           <- 10      # minimum process SD after removing measurement error
wind_default           <- c(along_mean = 2, along_sd = 4, lat_mean = 0, lat_sd = 4)  # m/s
alt_mismatch_default   <- 2       # m/s per component, BluBat tags without a barometer
extra_pairs_default    <- 0.5     # Poisson mean of extra pairs per yielding moth
max_pairs              <- 6       # ~1-week tracks

# Planned design
n_seasons         <- 3
sigfox_per_season <- 40
blubat_per_season <- 50
yield_scenarios   <- c(0.3, 0.5, 0.7)   # observed yield is added in section 6
slopes_main <- c(0, 0.25, 0.5, 0.75, 1)
slopes_fine <- round(seq(0, 1, by = 0.05), 2)
slopes_sens <- c(0, 0.1, 0.25, 0.5, 0.75, 1)
n_sim        <- 1000
alpha        <- 0.05
target_power <- 0.8
n_workers    <- max(1, parallel::detectCores() - 2)
sim_cache    <- file.path(cache_dir, "power_drift_sims.rds")

flags <- character()
flag  <- function(...) {
  msg <- paste0(...)
  flags <<- c(flags, msg)
  message("FLAG: ", msg)
}

rad <- function(x) x * pi / 180
deg <- function(x) x * 180 / pi
wrap180     <- function(x) (x + 180) %% 360 - 180
circ_mean   <- function(x) deg(atan2(mean(sin(rad(x))), mean(cos(rad(x))))) %% 360
circ_R      <- function(x) sqrt(mean(sin(rad(x)))^2 + mean(cos(rad(x)))^2)
circ_sd_deg <- function(x) deg(sqrt(-2 * log(circ_R(x))))
draw <- function(x, n) x[sample.int(length(x), n, replace = TRUE)]

## ---- 1. Load tracks ------------------------------------------------------
if (!file.exists(tracks_robj))
  stop("Missing ", tracks_robj, "\n  Run R/moth_all_tracks.R sections 0-4 first.")
trk_env <- new.env(); load(tracks_robj, envir = trk_env)

locs <- trk_env$locs |>
  mutate(tag_class = if_else(tag_system == "Sigfox", "Sigfox", "BluBat")) |>
  arrange(individual_local_identifier, timestamp)
n_existing <- n_distinct(locs$individual_local_identifier)
message("Tracks: ", n_existing, " moths, ", sum(!locs$is_deploy), " fixes")
print(locs |> distinct(individual_local_identifier, tag_year, tag_class) |>
        dplyr::count(tag_year, tag_class))

## ---- 2. Nights: roost to roost, sunset to sunrise -------------------------
solar <- function(date, lat, lon)
  getSunlightTimes(data = data.frame(date = date, lat = lat, lon = lon),
                   keep = c("sunrise", "sunset"), tz = "UTC")

# Day d = sunrise(d)..sunset(d); night d = sunset(d)..sunrise(d + 1)
d0  <- as.Date(locs$timestamp)
sun <- purrr::map(-1:1, \(k) solar(d0 + k, locs$lat, locs$lon))
phase <- rep(NA_character_, nrow(locs)); roost_day <- as.Date(rep(NA, nrow(locs)))
for (k in 1:3) {
  is_day <- locs$timestamp >= sun[[k]]$sunrise & locs$timestamp <= sun[[k]]$sunset
  phase[is_day] <- "day"; roost_day[is_day] <- (d0 + k - 2)[is_day]
}
for (k in 1:2) {
  is_night <- locs$timestamp > sun[[k]]$sunset & locs$timestamp < sun[[k + 1]]$sunrise
  phase[is_night] <- "night"; roost_day[is_night] <- (d0 + k - 2)[is_night]
}

# A release after dark becomes the start "roost" of that night
err_fill <- locs |> group_by(tag_class) |>
  summarise(err_med = median(location_error_m, na.rm = TRUE))
locs <- locs |>
  mutate(phase = if_else(is_deploy, "day", .env$phase), roost_day = .env$roost_day) |>
  left_join(err_fill, by = "tag_class") |>
  mutate(err_m = case_when(is_deploy ~ 10,
                           TRUE      ~ coalesce(location_error_m, err_med))) |>
  select(-err_med)

# Roost = inverse-variance weighted mean of the day's fixes (moths assumed
# stationary in daylight)
roosts <- locs |>
  filter(phase == "day") |>
  group_by(id = individual_local_identifier, roost_day) |>
  summarise(
    tag_year  = first(tag_year), source = first(source), tag_class = first(tag_class),
    lon       = sum(lon / err_m^2) / sum(1 / err_m^2),
    lat       = sum(lat / err_m^2) / sum(1 / err_m^2),
    k_fixes   = sum(!is_deploy),
    roost_p   = median(tag_pressure_hpa[!is_deploy], na.rm = TRUE),
    .groups   = "drop"
  )

night_fixes <- locs |>
  filter(phase == "night", !is_deploy) |>
  group_by(id = individual_local_identifier, night = roost_day) |>
  arrange(timestamp, .by_group = TRUE) |>
  summarise(n_night_fixes = n(), fix_lon = list(lon), fix_lat = list(lat),
            fix_p = list(tag_pressure_hpa), .groups = "drop")

path_length_km <- function(lon0, lat0, fl, fb, lon1, lat1) {
  x <- c(lon0, fl, lon1); y <- c(lat0, fb, lat1)
  sum(distHaversine(cbind(head(x, -1), head(y, -1)), cbind(x[-1], y[-1]))) / 1000
}

nights <- roosts |>
  group_by(id) |>
  arrange(roost_day, .by_group = TRUE) |>
  mutate(next_day = lead(roost_day), lon1 = lead(lon), lat1 = lead(lat), k1 = lead(k_fixes)) |>
  ungroup() |>
  filter(!is.na(next_day), next_day == roost_day + 1) |>
  rename(night = roost_day, lon0 = lon, lat0 = lat, k0 = k_fixes) |>
  left_join(night_fixes, by = c("id", "night")) |>
  mutate(
    n_night_fixes = coalesce(n_night_fixes, 0L),
    sunset   = solar(night, lat0, lon0)$sunset,
    sunrise  = solar(night + 1, lat1, lon1)$sunrise,
    night_h  = as.numeric(difftime(sunrise, sunset, units = "hours")),
    D_km     = distHaversine(cbind(lon0, lat0), cbind(lon1, lat1)) / 1000,
    track_deg = geosphere::bearing(cbind(lon0, lat0), cbind(lon1, lat1)) %% 360,
    path_km  = pmap_dbl(list(lon0, lat0, fix_lon, fix_lat, lon1, lat1), path_length_km),
    straightness = if_else(path_km > 0, D_km / path_km, NA_real_),
    # flight = night fixes clearly above the roost; 3-h minimum pressure ->
    # each flying fix stands for one fix interval of flight
    p_fly = map2(fix_p, roost_p, \(p, rp)
                 if (is.null(p) || is.na(rp)) numeric(0) else p[!is.na(p) & p < rp - dp_flight_hpa]),
    n_fly        = lengths(p_fly),
    flight_hpa   = map_dbl(p_fly, \(p) if (length(p)) median(p) else NA_real_),
    flight_h_est = if_else(source %in% t_sources & n_fly > 0,
                           pmin(night_h, n_fly * fix_interval_h), NA_real_)
  )
message(nrow(nights), " nights with roosts on both sides, from ", n_distinct(nights$id), " moths")

classify_nights <- function(nt, dmin, smin) {
  nt |>
    mutate(migratory = D_km >= dmin & coalesce(straightness, 1) >= smin) |>
    group_by(id) |>
    arrange(night, .by_group = TRUE) |>
    mutate(pair_start = migratory & coalesce(lead(migratory) & lead(night) == night + 1, FALSE)) |>
    ungroup()
}

threshold_sensitivity <- expand_grid(min_disp_km = disp_grid_km, min_straightness = straight_grid) |>
  mutate(res = map2(min_disp_km, min_straightness, \(dm, sm) {
    m <- classify_nights(nights, dm, sm)
    tibble(migratory_nights     = sum(m$migratory),
           moths_with_mig_night = n_distinct(m$id[m$migratory]),
           consecutive_pairs    = sum(m$pair_start),
           moths_with_pair      = n_distinct(m$id[m$pair_start]),
           yield_pct            = 100 * moths_with_pair / n_existing)
  })) |>
  unnest(res)
print(threshold_sensitivity, n = Inf)
write_csv(threshold_sensitivity, file.path(out_dir, "threshold_sensitivity.csv"))

nights <- classify_nights(nights, min_disp_km, min_straightness)
mig <- filter(nights, migratory)
message(sprintf("Default thresholds (>= %g km, straightness >= %.2f): %d migratory nights, %d moths, %d consecutive pairs",
                min_disp_km, min_straightness, nrow(mig), n_distinct(mig$id), sum(nights$pair_start)))
message(sprintf("  %d of %d migratory nights have no night fix, so straightness is undefined (counted as straight)",
                sum(mig$n_night_fixes == 0), nrow(mig)))

mu_deg <- if (nrow(mig) >= 5) circ_mean(mig$track_deg) else default_seasonal_dir
message(sprintf("Seasonal direction: %.1f deg (R = %.2f, n = %d migratory nights)",
                mu_deg, if (nrow(mig)) circ_R(mig$track_deg) else NA, nrow(mig)))

## ---- 3. ERA5 wind at flight level -----------------------------------------
# Flight level and duration: own estimate where the tag has pressure, else the
# median of the candidate nights
cand <- filter(nights, D_km >= min(disp_grid_km))
p_pop <- if (sum(!is.na(cand$flight_hpa)) >= 3) median(cand$flight_hpa, na.rm = TRUE) else default_flight_hpa
t_pop <- if (sum(!is.na(cand$flight_h_est)) >= 3) median(cand$flight_h_est, na.rm = TRUE) else default_flight_h
nights <- nights |>
  mutate(flight_hpa_use = coalesce(flight_hpa, p_pop),
         flight_h_use   = coalesce(flight_h_est, t_pop))
cand <- filter(nights, D_km >= min(disp_grid_km))
message(sprintf("Flight level: own pressure on %d/%d candidate nights (population median %.0f hPa); duration estimated on %d (median %.1f h)",
                sum(!is.na(cand$flight_hpa)), nrow(cand), p_pop, sum(!is.na(cand$flight_h_est)), t_pop))

era5_index <- function(file) {
  file <- normalizePath(file)
  if (grepl("\\.nc$", file)) {
    # CDS NetCDF (u, v on longitude x latitude x pressure_level x valid_time)
    nc <- ncdf4::nc_open(file); on.exit(ncdf4::nc_close(nc))
    tn <- intersect(c("valid_time", "time"), names(nc$dim))[1]
    tu <- nc$dim[[tn]]$units
    t0 <- as.POSIXct(sub(".*since ", "", tu), tz = "UTC")
    list(type = "nc", file = file,
         times  = t0 + nc$dim[[tn]]$vals * if (grepl("^hours", tu)) 3600 else 1,
         levels = nc$dim[[intersect(c("pressure_level", "level"), names(nc$dim))[1]]]$vals,
         lon    = nc$dim$longitude$vals, lat = nc$dim$latitude$vals)
  } else {
    d <- terra::describe(file)
    b <- grep("^Band \\d+", d)
    meta_val <- function(key) {
      i <- grep(paste0("^\\s+", key, "="), d)
      out <- rep(NA_character_, length(b))
      out[findInterval(i, b)] <- trimws(sub(".*=", "", d[i]))
      out
    }
    idx <- tibble(layer = seq_along(b),
                  var   = tolower(meta_val("GRIB_ELEMENT")),
                  level = as.numeric(sub("-ISBL", "", meta_val("GRIB_SHORT_NAME"))),
                  time  = as.POSIXct(as.numeric(sub("\\s.*", "", meta_val("GRIB_VALID_TIME"))),
                                     origin = "1970-01-01", tz = "UTC")) |>
      filter(var %in% c("u", "v"))
    offsets <- grib1_offsets(file)
    if (length(offsets) != length(b)) stop("GRIB message count does not match GDAL bands: ", file)
    list(type = "grib", file = file, index = idx, offsets = offsets, times = sort(unique(idx$time)))
  }
}

# GDAL reads single bands of these multi-thousand-message GRIB files very slowly
# (minutes per band), so fields are decoded directly: GRIB edition 1, simple
# packing, regular lat/lon grid, no bitmap (the CDS ERA5 pressure-level format).
# Message k is GDAL band k, so the describe() index above still applies.
grib1_offsets <- function(file) {
  con <- file(file, "rb"); on.exit(close(con))
  size <- file.size(file); off <- numeric(0); pos <- 0
  while (pos < size) {
    seek(con, pos); h <- readBin(con, "raw", 8)
    if (length(h) < 8 || rawToChar(h[1:4]) != "GRIB") break
    if (as.integer(h[8]) != 1) stop("Only GRIB edition 1 is supported: ", file)
    off <- c(off, pos)
    pos <- pos + sum(as.integer(h[5:7]) * c(65536, 256, 1))
  }
  off
}

grib1_field <- function(con, offset) {
  u <- function(b) sum(as.numeric(as.integer(b)) * 256^((length(b) - 1):0))
  s <- function(b) { v <- u(b); top <- 2^(8 * length(b) - 1); if (v >= top) -(v - top) else v }
  seek(con, offset); h <- readBin(con, "raw", 8)
  m <- c(h, readBin(con, "raw", u(h[5:7]) - 8))
  p <- 9; pds_len <- u(m[p + 0:2]); flag <- as.integer(m[p + 7]); D <- s(m[p + 26:27])
  if (!bitwAnd(flag, 128) || bitwAnd(flag, 64)) stop("GRIB1 message without grid or with bitmap")
  g <- p + pds_len; gds_len <- u(m[g + 0:2])
  ni <- u(m[g + 6:7]); nj <- u(m[g + 8:9])
  la1 <- s(m[g + 10:12]) / 1000; lo1 <- s(m[g + 13:15]) / 1000
  la2 <- s(m[g + 17:19]) / 1000; lo2 <- s(m[g + 20:22]) / 1000
  b <- g + gds_len; bds_len <- u(m[b + 0:2])
  if (bitwAnd(as.integer(m[b + 3]), 0xF0)) stop("GRIB1 packing other than simple grid-point")
  E  <- s(m[b + 4:5]); r4 <- as.integer(m[b + 6:9])        # reference value: IBM float
  R  <- (if (r4[1] >= 128) -1 else 1) * (r4[2] * 65536 + r4[3] * 256 + r4[4]) / 2^24 * 16^(bitwAnd(r4[1], 127) - 64)
  nbits <- as.integer(m[b + 10]); dat <- m[(b + 11):(b + bds_len - 1)]; n <- ni * nj
  X <- if (nbits == 16) readBin(dat, "integer", n = n, size = 2, signed = FALSE, endian = "big") else {
    bits <- matrix(as.integer(rawToBits(dat)), 8)[8:1, ]
    colSums(matrix(bits[seq_len(n * nbits)], nbits) * 2^((nbits - 1):0))
  }
  list(values = matrix((R + X * 2^E) / 10^D, nrow = nj, ncol = ni, byrow = TRUE),   # row 1 = la1
       lon = seq(lo1, lo2, length.out = ni), lat = seq(la1, la2, length.out = nj))
}

# u/v at every level for query points q (qid, lon, lat, time), nearest cell and hour
era5_extract <- function(src, q) {
  tn <- as.numeric(src$times)
  ti <- vapply(as.numeric(q$time), \(t) which.min(abs(tn - t)), 1L)
  q  <- q |> mutate(t_era5 = src$times[ti], gap_h = abs(tn[ti] - as.numeric(time)) / 3600) |>
    filter(gap_h <= max_era5_gap_h)
  if (!nrow(q)) return(NULL)
  if (src$type == "grib") {
    con <- file(src$file, "rb"); on.exit(close(con))
    q |> group_by(t_era5) |> group_modify(\(g, key) {
      lay <- filter(src$index, time == key$t_era5)
      purrr::map(seq_len(nrow(lay)), \(k) {
        fld <- grib1_field(con, src$offsets[lay$layer[k]])
        ij  <- cbind(vapply(g$lat, \(y) which.min(abs(fld$lat - y)), 1L),
                     vapply(g$lon, \(x) which.min(abs(fld$lon - x)), 1L))
        tibble(qid = g$qid, gap_h = g$gap_h, var = lay$var[k], level = lay$level[k],
               value = fld$values[ij])
      }) |> list_rbind()
    }) |> ungroup() |> select(-t_era5) |>
      pivot_wider(names_from = var, values_from = value)
  } else {
    nc <- ncdf4::nc_open(src$file); on.exit(ncdf4::nc_close(nc))
    purrr::map(seq_len(nrow(q)), \(i) {
      get_var <- function(v) {
        dn <- vapply(nc$var[[v]]$dim, \(x) x$name, "")
        st <- setNames(rep(1L, length(dn)), dn); ct <- st
        st[["longitude"]] <- which.min(abs(src$lon - q$lon[i]))
        st[["latitude"]]  <- which.min(abs(src$lat - q$lat[i]))
        st[[intersect(c("valid_time", "time"), dn)[1]]] <- which(src$times == q$t_era5[i])
        ct[[intersect(c("pressure_level", "level"), dn)[1]]] <- -1L
        as.vector(ncdf4::ncvar_get(nc, v, start = st, count = ct))
      }
      tibble(qid = q$qid[i], gap_h = q$gap_h[i], level = src$levels,
             u = get_var("u"), v = get_var("v"))
    }) |> list_rbind()
  }
}

interp_logp <- function(level, x, p) approx(log(level), x, log(p), rule = 2)$y

era5_paths <- c(era5_files[file.exists(era5_files)],
                list.files(era5_download_dir, "\\.nc$", full.names = TRUE))
wind_cache <- file.path(cache_dir, "power_night_wind.rds")
night_key  <- paste(cand$id, cand$night, round(cand$flight_h_use, 2), round(cand$flight_hpa_use))

if (file.exists(wind_cache) && identical(readRDS(wind_cache)$key, night_key)) {
  night_wind <- readRDS(wind_cache)$wind
  message("ERA5 night wind loaded from ", wind_cache)
} else {
  # hourly points along the straight roost-to-roost line, from sunset for the flight duration
  cand_n <- filter(nights, D_km >= min(disp_grid_km))
  q_all <- cand_n |>
    mutate(nid = row_number(),
           hrs = map(flight_h_use, \(t) seq(0.5, max(t, 1), by = 1))) |>
    select(nid, id, night, lon0, lat0, lon1, lat1, sunset, flight_h_use, hrs) |>
    unnest(hrs) |>
    mutate(frac = pmin(1, hrs / flight_h_use),
           lon  = lon0 + frac * (lon1 - lon0), lat = lat0 + frac * (lat1 - lat0),
           time = sunset + hrs * 3600, qid = row_number())
  srcs <- purrr::map(era5_paths, \(f) { message("Indexing ", basename(f)); era5_index(f) })
  prof <- purrr::map(srcs, \(s) {
    rng <- range(s$times) + c(-1, 1) * max_era5_gap_h * 3600
    q_s <- filter(q_all, time >= rng[1], time <= rng[2])
    if (nrow(q_s)) { message("Extracting ", nrow(q_s), " points from ", basename(s$file)); era5_extract(s, q_s) }
  }) |> list_rbind()
  if (!nrow(prof)) prof <- tibble(qid = integer(), gap_h = numeric(), level = numeric(), u = numeric(), v = numeric())
  prof <- prof |> group_by(qid) |> filter(gap_h == min(gap_h)) |> ungroup()   # one source per point

  night_wind <- prof |>
    left_join(select(q_all, qid, nid), by = "qid") |>
    left_join(select(mutate(cand_n, nid = row_number()), nid, flight_hpa_use), by = "nid") |>
    group_by(nid, qid, gap_h) |>
    summarise(u_fl  = interp_logp(level, u, first(flight_hpa_use)),
              v_fl  = interp_logp(level, v, first(flight_hpa_use)),
              u_pop = interp_logp(level, u, p_pop),
              v_pop = interp_logp(level, v, p_pop), .groups = "drop") |>
    group_by(nid) |>
    summarise(across(c(u_fl, v_fl, u_pop, v_pop), mean), n_wind_pts = n(),
              mean_gap_h = mean(gap_h), .groups = "drop") |>
    right_join(select(mutate(cand_n, nid = row_number()), nid, id, night), by = "nid") |>
    select(-nid)
  saveRDS(list(key = night_key, wind = night_wind), wind_cache)
}

nights <- left_join(nights, night_wind, by = c("id", "night"))
cand   <- filter(nights, D_km >= min(disp_grid_km))
message(sprintf("ERA5 wind for %d/%d candidate nights (mean ERA5 time offset %.1f h)",
                sum(!is.na(cand$u_fl)), nrow(cand), mean(cand$mean_gap_h, na.rm = TRUE)))

# ecmwfr requests for candidate nights without ERA5 (sent only if run_era5_download)
need <- filter(cand, is.na(u_fl))
era5_requests <- list()
if (nrow(need)) {
  bb <- c(N = ceiling(max(need$lat0, need$lat1)) + 1, W = floor(min(need$lon0, need$lon1)) - 1,
          S = floor(min(need$lat0, need$lat1)) - 1,   E = ceiling(max(need$lon0, need$lon1)) + 1)
  era5_requests <- need |>
    transmute(d0 = night, d1 = night + 1) |>
    pivot_longer(everything(), values_to = "date") |>
    distinct(date) |>
    mutate(ym = format(date, "%Y-%m")) |>
    group_by(ym) |>
    group_map(\(g, key) list(
      dataset_short_name = "reanalysis-era5-pressure-levels",
      product_type    = "reanalysis",
      variable        = c("u_component_of_wind", "v_component_of_wind"),
      year            = substr(key$ym, 1, 4),
      month           = substr(key$ym, 6, 7),
      day             = sprintf("%02d", sort(unique(mday(g$date)))),
      time            = sprintf("%02d:00", c(15:23, 0:7)),
      pressure_level  = as.character(p_levels_era5),
      data_format     = "netcdf",
      download_format = "unarchived",
      area            = unname(bb),
      target          = paste0("era5_wind_pl_", key$ym, ".nc")))
  n_fields <- sum(map_int(era5_requests, \(r) length(r$day))) * 17 * length(p_levels_era5) * 2
  message(sprintf("%d candidate nights lack ERA5 (%s). %d ecmwfr request(s) prepared: %d fields, %.0f x %.0f deg box",
                  nrow(need), paste(sort(unique(need$tag_year)), collapse = ", "),
                  length(era5_requests), n_fields, bb[["E"]] - bb[["W"]], bb[["N"]] - bb[["S"]]))
  if (run_era5_download) {
    library(ecmwfr)   # needs the CDS key set once with wf_set_key(); never stored in the repo
    if (!dir.exists(era5_download_dir)) dir.create(era5_download_dir, recursive = TRUE)
    for (req in era5_requests) wf_request(request = req, path = era5_download_dir, transfer = TRUE)
    message("Downloaded. Re-run from section 3 to use the new files.")
  }
}

## ---- 4. Track, heading and crosswind displacement --------------------------
# Axis frame: `along` = seasonal direction mu, `lat` = 90 deg clockwise of it
# (to the right of travel; for SSW that is WNW). Angles are clockwise positive.
ax <- c(e = sin(rad(mu_deg)), n = cos(rad(mu_deg)))
rt <- c(e = cos(rad(mu_deg)), n = -sin(rad(mu_deg)))
km_per_ms <- function(h) h * 3.6      # km moved per m/s over h hours

nights <- nights |>
  mutate(
    g_e = D_km * sin(rad(track_deg)), g_n = D_km * cos(rad(track_deg)),
    g_lat   = g_e * rt[["e"]] + g_n * rt[["n"]],          # realised lateral displacement (km)
    w_lat   = u_fl * rt[["e"]] + v_fl * rt[["n"]],        # crosswind (m/s)
    w_along = u_fl * ax[["e"]] + v_fl * ax[["n"]],        # tailwind (m/s)
    drift_km = w_lat * km_per_ms(flight_h_use),           # wind-driven lateral displacement (km)
    a_e = g_e - u_fl * km_per_ms(flight_h_use),
    a_n = g_n - v_fl * km_per_ms(flight_h_use),
    heading_deg = deg(atan2(a_e, a_n)) %% 360,
    airspeed_ms = sqrt(a_e^2 + a_n^2) / km_per_ms(flight_h_use),
    dev_track   = wrap180(track_deg - mu_deg),
    dev_heading = wrap180(heading_deg - mu_deg)
  )
mig  <- filter(nights, migratory)
cand <- filter(nights, D_km >= min(disp_grid_km))

pairs_real <- nights |>
  group_by(id) |>
  arrange(night, .by_group = TRUE) |>
  mutate(y_heading = lead(dev_heading), y_track = lead(dev_track),
         y_rel = wrap180(lead(track_deg) - track_deg)) |>
  ungroup() |>
  filter(pair_start) |>
  select(id, tag_year, tag_class, night, D_km, x_drift = drift_km, x_lat = g_lat,
         y_heading, y_track, y_rel)
write_csv(pairs_real, file.path(out_dir, "real_consecutive_pairs.csv"))

## ---- 5. Real data: angular spread and the planned model --------------------
spread <- tibble(
  measure = c("track", "heading"),
  n       = c(sum(!is.na(mig$dev_track)), sum(!is.na(mig$dev_heading))),
  R       = c(circ_R(mig$dev_track), circ_R(na.omit(mig$dev_heading))),
  circ_sd_deg = c(circ_sd_deg(mig$dev_track), circ_sd_deg(na.omit(mig$dev_heading))),
  pct_beyond_90 = c(100 * mean(abs(mig$dev_track) > 90), 100 * mean(abs(na.omit(mig$dev_heading)) > 90))
)
print(spread)
if (any(spread$circ_sd_deg > 45 & spread$n > 0, na.rm = TRUE))
  flag(sprintf("Angular spread is wide (circular SD %s deg for track/heading on migratory nights; %s%% beyond +/-90 deg). Signed angles near +/-180 wrap, so a linear model on them is only an approximation; the circular-linear check matters.",
               paste(round(spread$circ_sd_deg), collapse = "/"), paste(round(spread$pct_beyond_90), collapse = "/")))

lmm_ctrl <- lmerControl(calc.derivs = FALSE, check.nobs.vs.nlev = "ignore",
                        check.nobs.vs.nRE = "ignore", check.conv.singular = "ignore")

# Slope test: Wald t on n - 2 df. With fewer than 5 moths contributing >= 2 pairs
# the random intercept cannot be told apart from the residual (lmer then
# understates the slope SE and the type I error inflates), so lm is used.
fit_lmm <- function(d) {
  d <- filter(d, is.finite(y), is.finite(x))
  if (nrow(d) < 4) return(c(est = NA, se = NA, p = NA, singular = NA))
  fit <- if (sum(table(d$id) >= 2) < 5) NULL else
    tryCatch(suppressMessages(suppressWarnings(lmer(y ~ x + (1 | id), data = d, control = lmm_ctrl))),
             error = function(e) NULL)
  if (is.null(fit)) {
    co <- summary(lm(y ~ x, d))$coefficients
    return(c(est = co["x", 1], se = co["x", 2], p = co["x", 4], singular = NA))
  }
  co <- coef(summary(fit))
  c(est = co["x", "Estimate"], se = co["x", "Std. Error"],
    p = 2 * pt(-abs(co["x", "t value"]), df = nrow(d) - 2), singular = isSingular(fit))
}

# Circular-linear check (Fisher & Lee 1992): y ~ von Mises(mu + 2 atan(beta x), kappa),
# no random effect. mu and kappa are profiled out and beta is tested by likelihood
# ratio. Written here because circular::lm.circular(type = "c-l") iterates without
# a cap and can hang in a simulation loop.
fit_circ <- function(d) {
  d <- filter(d, is.finite(y), is.finite(x))
  if (nrow(d) < 4 || sd(d$x) == 0) return(c(est_circ = NA, p_circ = NA))
  y <- rad(d$y); xs <- (d$x - mean(d$x)) / sd(d$x); n <- length(y)
  prof_ll <- function(b) {
    r <- y - 2 * atan(b * xs)
    rbar <- min(sqrt(mean(cos(r))^2 + mean(sin(r))^2), 0.999)
    k <- circular::A1inv(rbar)
    n * (k * rbar - (log(besselI(k, 0, expon.scaled = TRUE)) + k))
  }
  grid <- seq(-3, 3, by = 0.25)
  b0   <- grid[which.max(vapply(grid, prof_ll, 1))]
  opt  <- optimize(prof_ll, c(b0 - 0.25, b0 + 0.25), maximum = TRUE)
  lr   <- max(0, 2 * (opt$objective - prof_ll(0)))
  c(est_circ = opt$maximum, p_circ = pchisq(lr, 1, lower.tail = FALSE))
}

real_fit <- NULL
if (nrow(pairs_real) >= min_pairs_fit && n_distinct(pairs_real$id) >= 3) {
  real_fit <- expand_grid(response = c("y_heading", "y_track", "y_rel"),
                          predictor = c("x_drift", "x_lat")) |>
    mutate(res = map2(response, predictor, \(r, p) {
      d <- tibble(id = pairs_real$id, y = pairs_real[[r]], x = pairs_real[[p]])
      as_tibble(as.list(c(fit_lmm(d), fit_circ(d), n_pairs = sum(is.finite(d$y) & is.finite(d$x)))))
    })) |>
    unnest(res)
  print(real_fit)
  write_csv(real_fit, file.path(out_dir, "real_data_model.csv"))
} else {
  flag(sprintf("Only %d consecutive migratory night pair(s) from %d moth(s) at the default thresholds (>= %g km, straightness >= %.2f); the model needs >= %d pairs from >= 3 moths, so it was not fitted to the real data. Even at 20 km and no straightness filter there are %d pairs from %d moths.",
               nrow(pairs_real), n_distinct(pairs_real$id), min_disp_km, min_straightness, min_pairs_fit,
               threshold_sensitivity$consecutive_pairs[threshold_sensitivity$min_disp_km == min(disp_grid_km) &
                                                         threshold_sensitivity$min_straightness == 0],
               threshold_sensitivity$moths_with_pair[threshold_sensitivity$min_disp_km == min(disp_grid_km) &
                                                       threshold_sensitivity$min_straightness == 0]))
}
if (nrow(pairs_real) && any(is.na(pairs_real$x_drift)))
  flag(sprintf("%d of %d real pairs lack ERA5 wind for night n (no ERA5 file for %s yet).",
               sum(is.na(pairs_real$x_drift)), nrow(pairs_real),
               paste(sort(unique(pairs_real$tag_year[is.na(pairs_real$x_drift)])), collapse = ", ")))

## ---- 6. Simulation inputs from the real data -------------------------------
par_rows <- list()
add_par <- function(name, value, source, n = NA, note = "") {
  par_rows[[length(par_rows) + 1]] <<- tibble(parameter = name, value = value, source = source, n = n, note = note)
  invisible(value)
}

# Position error per axis: scatter of daytime fixes around their roost mean
roost_scatter <- locs |>
  filter(phase == "day", !is_deploy) |>
  group_by(individual_local_identifier, roost_day) |>
  filter(n() >= 3) |>
  mutate(e_km = (lon - mean(lon)) * 111.32 * cos(rad(mean(lat))),
         n_km = (lat - mean(lat)) * 110.57) |>
  ungroup()
sigma_axis <- function(cls) {
  s <- filter(roost_scatter, tag_class == cls)
  n_groups <- n_distinct(paste(s$individual_local_identifier, s$roost_day))
  if (n_groups < 5) return(c(NA, n_groups))
  c(sqrt(sum(s$e_km^2 + s$n_km^2) / (2 * (nrow(s) - n_groups))), n_groups)
}
sf_emp <- sigma_axis("Sigfox"); bb_emp <- sigma_axis("BluBat")
err_radius_km <- err_fill |> mutate(err_med = err_med / 1000) |> deframe()
sigma_sigfox <- if (!is.na(sf_emp[1])) add_par("sigma_pos_sigfox_km", sf_emp[1], "empirical: daytime fix scatter", sf_emp[2],
                                              sprintf("median reported radius %.1f km", err_radius_km[["Sigfox"]])) else
  add_par("sigma_pos_sigfox_km", err_radius_km[["Sigfox"]], "median reported error radius", NA)
sigma_blubat <- if (!is.na(bb_emp[1])) add_par("sigma_pos_blubat_km", bb_emp[1], "empirical: daytime fix scatter", bb_emp[2]) else
  add_par("sigma_pos_blubat_km", err_radius_km[["BluBat"]], "median reported conf (assumed 1 SD)", NA,
          "fewer than 5 BluBat roost-days with >= 3 fixes")

k_pool <- roosts |> filter(k_fixes > 0) |> split(~tag_class) |> map(\(x) x$k_fixes)
add_par("fixes_per_roost_sigfox", mean(k_pool$Sigfox), "empirical (mean; resampled)", length(k_pool$Sigfox))
add_par("fixes_per_roost_blubat", mean(k_pool$BluBat), "empirical (mean; resampled)", length(k_pool$BluBat))

# Winds on migratory nights (axis frame); fall back to all candidate nights
wind_src <- filter(mig, !is.na(w_lat))
wind_note <- "migratory nights"
if (nrow(wind_src) < 10) {
  wind_src  <- filter(nights, D_km >= min(disp_grid_km), !is.na(w_lat))
  wind_note <- sprintf("all nights >= %g km (too few migratory nights with ERA5)", min(disp_grid_km))
  flag(sprintf("Fewer than 10 migratory nights with ERA5 wind; the wind distribution comes from %d nights >= %g km.",
               nrow(wind_src), min(disp_grid_km)))
}
wind_pool <- if (nrow(wind_src) >= 10) {
  select(wind_src, w_lat, w_along)
} else {
  flag("Fewer than 10 nights with ERA5 wind; a normal wind distribution with assumed SDs is used.")
  tibble(w_lat = rnorm(5000, wind_default[["lat_mean"]], wind_default[["lat_sd"]]),
         w_along = rnorm(5000, wind_default[["along_mean"]], wind_default[["along_sd"]]))
}
add_par("crosswind_mean_ms", mean(wind_pool$w_lat), if (nrow(wind_src) >= 10) "empirical ERA5 (resampled)" else "assumption", nrow(wind_src), wind_note)
add_par("crosswind_sd_ms", sd(wind_pool$w_lat), if (nrow(wind_src) >= 10) "empirical ERA5 (resampled)" else "assumption", nrow(wind_src), wind_note)
add_par("tailwind_mean_ms", mean(wind_pool$w_along), if (nrow(wind_src) >= 10) "empirical ERA5 (resampled)" else "assumption", nrow(wind_src), wind_note)

t_est <- na.omit(cand$flight_h_est)
flight_h_pool <- if (length(t_est) >= 5) as.numeric(t_est) else default_flight_h
add_par("flight_h_mean", mean(flight_h_pool), if (length(t_est) >= 5) "empirical: tag pressure (resampled)" else "assumption",
        length(t_est), "true duration = resampled value + uniform +/- half a fix interval")
add_par("flight_hpa_population", p_pop, if (sum(!is.na(cand$flight_hpa)) >= 3) "empirical: median tag pressure in flight" else "assumption",
        sum(!is.na(cand$flight_hpa)))

alt_src <- filter(cand, !is.na(flight_hpa), !is.na(u_fl))
alt_mismatch <- if (nrow(alt_src) >= 5) {
  add_par("wind_sd_alt_mismatch_ms", sqrt((var(alt_src$u_fl - alt_src$u_pop) + var(alt_src$v_fl - alt_src$v_pop)) / 2),
          "empirical ERA5: own vs population flight level", nrow(alt_src), "added for BluBat (no barometer)")
} else add_par("wind_sd_alt_mismatch_ms", alt_mismatch_default, "assumption", nrow(alt_src), "added for BluBat (no barometer)")
add_par("wind_sd_era5_ms", era5_wind_sd_ms, "assumption", NA, "ERA5 vs true wind, per component")

as_src <- filter(cand, migratory, !is.na(flight_h_est), !is.na(airspeed_ms))
va <- if (nrow(as_src) >= 5 && between(median(as_src$airspeed_ms), 2, 12)) {
  c(add_par("airspeed_mean_ms", median(as_src$airspeed_ms), "empirical: |track - wind| / duration", nrow(as_src)),
    add_par("airspeed_sd_ms", mad(as_src$airspeed_ms), "empirical (MAD)", nrow(as_src)))
} else {
  c(add_par("airspeed_mean_ms", airspeed_default[["mean"]], "assumption (Vmp, moth_all_tracks.R)", nrow(as_src)),
    add_par("airspeed_sd_ms", airspeed_default[["sd"]], "assumption", nrow(as_src)))
}

# Yield and pairs per moth at the default thresholds
pairs_per_moth <- nights |> group_by(id, tag_class) |>
  summarise(n_mig = sum(migratory), n_pairs = sum(pair_start), .groups = "drop")
existing_yielding <- filter(pairs_per_moth, n_pairs > 0) |> select(tag_class, n_pairs)
yield_obs <- add_par("yield_observed", nrow(existing_yielding) / n_existing, "empirical", n_existing,
                     "moths with >= 1 consecutive migratory pair / all tagged moths")
add_par("migratory_nights_per_moth", sum(pairs_per_moth$n_mig) / n_existing, "empirical", n_existing, "all tagged moths")
add_par("migratory_nights_per_migrating_moth", mean(pairs_per_moth$n_mig[pairs_per_moth$n_mig > 0]), "empirical",
        sum(pairs_per_moth$n_mig > 0))
extra_lambda <- if (nrow(existing_yielding) >= 3) {
  add_par("extra_pairs_lambda", mean(existing_yielding$n_pairs - 1), "empirical", nrow(existing_yielding),
          "pairs per yielding moth = 1 + Poisson(lambda)")
} else {
  add_par("extra_pairs_lambda", extra_pairs_default, "assumption", nrow(existing_yielding),
          "pairs per yielding moth = 1 + Poisson(lambda); too few yielding moths to estimate")
}
if (yield_obs < min(yield_scenarios))
  flag(sprintf("Observed yield of moths with >= 2 consecutive migratory nights is %.0f%% (%d of %d), %.0f times below the lowest planned scenario (%.0f%%). An 'observed yield' scenario is included.",
               100 * yield_obs, nrow(existing_yielding), n_existing, min(yield_scenarios) / max(yield_obs, 1e-9),
               100 * min(yield_scenarios)))

# Heading variance between and within individuals (observed scale)
dev_var  <- if (sum(!is.na(mig$dev_heading)) >= 8) "dev_heading" else "dev_track"
dev_src  <- tibble(id = mig$id, y = mig[[dev_var]]) |> filter(!is.na(y))
multi_n  <- sum(table(dev_src$id) >= 2)
sd_total <- sd(dev_src$y)
if (multi_n >= 5) {
  vc <- as.data.frame(VarCorr(lmer(y ~ 1 + (1 | id), data = dev_src, control = lmm_ctrl)))
  sd_b_obs <- vc$sdcor[vc$grp == "id"]; sd_w_obs <- vc$sdcor[vc$grp == "Residual"]
  var_note <- sprintf("lmer on %s, %d moths with >= 2 migratory nights", dev_var, multi_n)
} else {
  sd_b_obs <- sd_total * sqrt(icc_assumed); sd_w_obs <- sd_total * sqrt(1 - icc_assumed)
  var_note <- sprintf("total SD of %s split by assumed ICC = %.1f", dev_var, icc_assumed)
  flag(sprintf("Only %d moths have >= 2 migratory nights, so between- and within-individual heading variance cannot be separated; total SD (%.0f deg, n = %d nights) was split with an assumed ICC of %.1f.",
               multi_n, sd_total, nrow(dev_src), icc_assumed))
}
if (dev_var == "dev_track")
  flag("Heading needs ERA5 wind; too few migratory nights have it, so heading variance was taken from track directions (includes wind drift, so likely overestimated).")

## ---- 7. Simulation model ---------------------------------------------------
pars <- list(
  sigma_pos = c(Sigfox = sigma_sigfox, BluBat = sigma_blubat),
  k_pool    = k_pool,
  wind_pool = wind_pool,
  flight_h_pool = flight_h_pool, flight_h_pop = t_pop,
  wind_sd   = c(Sigfox = era5_wind_sd_ms, BluBat = sqrt(era5_wind_sd_ms^2 + alt_mismatch^2)),
  airspeed_mean = va[1], airspeed_sd = va[2],
  extra_lambda  = extra_lambda,
  existing      = existing_yielding,
  sd_between = sd_b_obs, sd_within = sd_w_obs
)

# One simulated dataset: consecutive migratory nights for each yielding moth.
# Night n+1 heading turns by the angle that cancels beta x the wind-driven lateral
# displacement of night n over that night's air distance.
simulate_pairs <- function(beta, yield, pars, n_sigfox, n_blubat,
                           interval_h = 3, response = "heading", include_existing = TRUE) {
  new <- tibble(tag_class = rep(c("Sigfox", "BluBat"), c(n_sigfox, n_blubat)))
  new <- new[runif(nrow(new)) < yield, ]
  new$n_pairs <- pmin(1 + rpois(nrow(new), pars$extra_lambda), max_pairs)
  moths <- bind_rows(if (include_existing) pars$existing, new)
  if (!nrow(moths)) return(NULL)
  nn  <- moths$n_pairs + 1
  id  <- rep(seq_len(nrow(moths)), nn)
  cls <- rep(moths$tag_class, nn)
  j   <- sequence(nn)
  N   <- length(id)
  sig <- pars$sigma_pos[cls]

  wi      <- sample.int(nrow(pars$wind_pool), N, replace = TRUE)
  w_lat   <- pars$wind_pool$w_lat[wi]
  w_along <- pars$wind_pool$w_along[wi]
  t_h  <- pmin(pmax(draw(pars$flight_h_pool, N) + runif(N, -1.5, 1.5), 1), 12)
  km   <- t_h * 3.6
  va   <- pmax(rnorm(N, pars$airspeed_mean, pars$airspeed_sd), 1.5)

  drift      <- w_lat * km
  drift_prev <- if_else(j > 1, lag(drift, default = 0), 0)
  corr  <- -deg(asin(pmax(-1, pmin(1, beta * drift_prev / (va * km)))))
  theta <- rnorm(nrow(moths), 0, pars$sd_between)[id] + rnorm(N, 0, pars$sd_within) + corr
  g_lat   <- va * km * sin(rad(theta)) + drift
  g_along <- va * km * cos(rad(theta)) + w_along * km

  # roost error: SD / sqrt(fixes averaged); Sigfox fix count scales with interval
  draw_k <- function() {
    k <- if_else(cls == "Sigfox", draw(pars$k_pool$Sigfox, N), draw(pars$k_pool$BluBat, N))
    if_else(cls == "Sigfox", pmax(1, round(k * 3 / interval_h)), k)
  }
  sd_end <- sig / sqrt(draw_k()); sd_start <- sig / sqrt(draw_k())
  e_end_lat <- rnorm(N, 0, sd_end); e_end_al <- rnorm(N, 0, sd_end)
  e_st_lat  <- if_else(j == 1, rnorm(N, 0, sd_start), lag(e_end_lat, default = 0))
  e_st_al   <- if_else(j == 1, rnorm(N, 0, sd_start), lag(e_end_al, default = 0))
  gh_lat   <- g_lat + e_end_lat - e_st_lat
  gh_along <- g_along + e_end_al - e_st_al

  # what we would estimate: ERA5 wind (+ altitude mismatch without barometer)
  # and flight duration (fix-interval resolution, or population median)
  sw <- pars$wind_sd[cls]
  wh_lat   <- w_lat + rnorm(N, 0, sw)
  wh_along <- w_along + rnorm(N, 0, sw)
  th  <- if_else(cls == "Sigfox", pmax(interval_h, interval_h * round(t_h / interval_h)), pars$flight_h_pop)
  kmh <- th * 3.6
  x_hat <- wh_lat * kmh
  y <- if (response == "heading") deg(atan2(gh_lat - wh_lat * kmh, gh_along - wh_along * kmh))
       else deg(atan2(gh_lat, gh_along))

  tibble(id, j, y, x = lag(x_hat)) |> filter(j > 1)
}

# Measurement-only spread of heading deviation (no process variance), used to
# turn the observed SDs into process SDs
meas_sd <- {
  p0 <- pars; p0$sd_between <- 0; p0$sd_within <- 0
  d0 <- simulate_pairs(0, 1, p0, n_sigfox = 20000, n_blubat = 0, include_existing = FALSE)
  sd(d0$y)
}
pars$sd_within  <- add_par("heading_sd_within_deg", sqrt(max(sd_w_obs^2 - meas_sd^2, sd_floor_deg^2)),
                           "observed minus simulated measurement SD", nrow(dev_src),
                           sprintf("%s; observed %.1f, measurement %.1f", var_note, sd_w_obs, meas_sd))
pars$sd_between <- add_par("heading_sd_between_deg", sd_b_obs, if (multi_n >= 5) "empirical" else "assumed ICC",
                           nrow(dev_src), var_note)
add_par("seasonal_direction_deg", mu_deg, if (nrow(mig) >= 5) "empirical circular mean" else "assumption (SSW)", nrow(mig))

sim_params <- bind_rows(par_rows)
print(sim_params, n = Inf, width = Inf)
write_csv(sim_params, file.path(out_dir, "simulation_parameters.csv"))

## ---- 8. Run scenarios ------------------------------------------------------
yields <- c(yield_obs, yield_scenarios)
yield_labels <- c(sprintf("Observed (%.0f%%)", 100 * yield_obs), paste0(100 * yield_scenarios, "%"))

scenarios <- tribble(
  ~scenario,          ~scenario_label,                              ~n_sig, ~n_blu, ~interval_h, ~response, ~slopes,     ~sd_scale, ~wind_err_scale,
  "baseline",         "Planned: 40 Sigfox + 50 BluBat, 3-h fixes",  40,     50,     3,           "heading", slopes_fine, 1,         1,
  "sigfox_only",      "Sigfox only: 90 Sigfox per season",          90,     0,      3,           "heading", slopes_sens, 1,         1,
  "interval_1h",      "Sigfox fixes every 1 h",                     40,     50,     1,           "heading", slopes_sens, 1,         1,
  "interval_6h",      "Sigfox fixes every 6 h",                     40,     50,     6,           "heading", slopes_sens, 1,         1,
  "track_response",   "Response = track instead of heading",        40,     50,     3,           "track",   slopes_sens, 1,         1,
  "heading_sd_half",  "Heading SDs x 0.5",                          40,     50,     3,           "heading", slopes_sens, 0.5,       1,
  "heading_sd_qtr",   "Heading SDs x 0.25",                         40,     50,     3,           "heading", slopes_sens, 0.25,      1,
  "era5_error_half",  "ERA5 wind error x 0.5",                      40,     50,     3,           "heading", slopes_sens, 1,         0.5
) |>
  mutate(n_sig = n_sig * n_seasons, n_blu = n_blu * n_seasons)

sim_grid <- scenarios |>
  unnest(slopes) |>
  rename(beta = slopes) |>
  cross_join(tibble(yield = yields, yield_label = factor(yield_labels, levels = yield_labels))) |>
  mutate(do_circ = scenario == "baseline" & beta %in% slopes_main)

run_cell <- function(beta, yield, n_sig, n_blu, interval_h, response, sd_scale, wind_err_scale, do_circ) {
  p_cell <- pars
  p_cell$sd_between <- pars$sd_between * sd_scale
  p_cell$sd_within  <- pars$sd_within * sd_scale
  p_cell$wind_sd    <- pars$wind_sd * wind_err_scale
  purrr::map(seq_len(n_sim), \(s) {
    d <- simulate_pairs(beta, yield, p_cell, n_sig, n_blu, interval_h, response)
    if (is.null(d) || nrow(d) < 4)
      return(tibble(sim = s, est = NA, se = NA, p = NA, singular = NA, est_circ = NA, p_circ = NA,
                    n_pairs = if (is.null(d)) 0L else nrow(d), n_ids = 0L))
    as_tibble(as.list(c(sim = s, fit_lmm(d), if (do_circ) fit_circ(d) else c(est_circ = NA, p_circ = NA),
                        n_pairs = nrow(d), n_ids = n_distinct(d$id))))
  }) |> list_rbind()
}

sim_key <- list(pars = pars, grid = select(sim_grid, -yield_label), n_sim = n_sim, alpha = alpha)
if (file.exists(sim_cache) && identical(readRDS(sim_cache)$key, sim_key)) {
  sims <- readRDS(sim_cache)$sims
  message("Simulations loaded from ", sim_cache)
} else {
  message(sprintf("Running %d cells x %d simulations on %d workers ...", nrow(sim_grid), n_sim, n_workers))
  plan(multisession, workers = n_workers)
  t0 <- Sys.time()
  sims <- sim_grid |>
    mutate(res = future_pmap(list(beta, yield, n_sig, n_blu, interval_h, response, sd_scale, wind_err_scale, do_circ), run_cell,
                             .options = furrr_options(seed = TRUE, packages = c("lme4", "circular", "dplyr", "tibble", "purrr")),
                             .progress = FALSE))
  plan(sequential)
  message("Done in ", format(round(Sys.time() - t0, 1)))
  saveRDS(list(key = sim_key, sims = sims), sim_cache)
}

## ---- 9. Power, minimum detectable slope, figures ---------------------------
power_tbl <- sims |>
  select(scenario, scenario_label, yield, yield_label, beta, res) |>
  unnest(res) |>
  group_by(scenario, scenario_label, yield_label, yield, beta) |>
  summarise(
    n_sim        = n(),
    fit_failed   = mean(is.na(p)),
    power        = mean(p < alpha, na.rm = TRUE),
    mcse         = sqrt(power * (1 - power) / sum(!is.na(p))),
    power_circ   = if (all(is.na(p_circ))) NA_real_ else mean(p_circ < alpha, na.rm = TRUE),
    mean_slope_deg_per_km = mean(est, na.rm = TRUE),
    singular_pct = 100 * mean(singular == 1, na.rm = TRUE),
    mean_pairs   = mean(n_pairs),
    mean_moths   = mean(n_ids),
    .groups = "drop"
  )

mde <- function(beta, power) {
  o <- order(beta); beta <- beta[o]; power <- power[o]
  i <- which(power >= target_power & beta > 0)[1]
  if (is.na(i)) return(NA_real_)
  approx(power[(i - 1):i], beta[(i - 1):i], target_power)$y
}
mde_tbl <- power_tbl |>
  group_by(scenario, scenario_label, yield_label, yield) |>
  summarise(type1_error   = power[beta == 0],
            mean_pairs    = mean(mean_pairs),
            mean_moths    = mean(mean_moths),
            min_slope_80  = mde(beta, power),
            power_at_full = power[beta == 1],
            .groups = "drop") |>
  mutate(min_slope_80_label = if_else(is.na(min_slope_80), "> 1 (not reached)", sprintf("%.2f", min_slope_80)))
print(mde_tbl, n = Inf, width = Inf)

write_csv(power_tbl, file.path(out_dir, "power_summary.csv"))
write_csv(mde_tbl,   file.path(out_dir, "min_detectable_slope.csv"))

# Ordinal blue ramp (yield is ordered), shape as a second cue, direct labels
yield_cols   <- setNames(c("#6da7ec", "#2a78d6", "#1c5cab", "#0d366b"), yield_labels)
yield_shapes <- setNames(c(16, 17, 15, 18), yield_labels)

power_plot <- function(dat, direct_labels = TRUE) {
  # end-of-line labels, pushed apart so none sit closer than 4 % of the axis
  ends <- dat |> group_by(scenario_label, yield_label) |> slice_max(beta, n = 1) |> ungroup() |>
    arrange(power) |>
    mutate(label_y = accumulate(power, \(prev, p) max(p, prev + 0.04)))
  ggplot(dat, aes(beta, power, colour = yield_label, shape = yield_label)) +
    geom_hline(yintercept = target_power, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_hline(yintercept = alpha, linetype = "dotted", colour = "grey55", linewidth = 0.4) +
    geom_line(linewidth = 0.7) +
    geom_point(data = filter(dat, beta %in% slopes_main), size = 2.4) +
    { if (direct_labels) geom_text(data = ends, aes(y = label_y, label = yield_label), hjust = 0,
                                   nudge_x = 0.03, size = 3.2, colour = "grey20", show.legend = FALSE) } +
    scale_colour_manual(values = yield_cols, name = "Moths with >= 2\nconsecutive\nmigratory nights") +
    scale_shape_manual(values = yield_shapes, name = "Moths with >= 2\nconsecutive\nmigratory nights") +
    scale_x_continuous(breaks = slopes_main, labels = c("0\nnone", "0.25", "0.5", "0.75", "1\nfull"),
                       expand = expansion(mult = c(0.02, if (direct_labels) 0.22 else 0.04))) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2), labels = scales::percent) +
    labs(x = "Correction slope (share of night-n crosswind drift corrected on night n+1)",
         y = sprintf("Power (alpha = %.2f)", alpha)) +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = 0.3),
          legend.position = "right", plot.title = element_text(face = "bold"))
}

p_power <- power_plot(filter(power_tbl, scenario == "baseline")) +
  labs(title = "Power to detect next-night drift correction",
       subtitle = sprintf("Existing %d moths + %d tagged over %d seasons (%d Sigfox, %d BluBat per season); %d simulations per point",
                          n_existing, n_seasons * (sigfox_per_season + blubat_per_season), n_seasons,
                          sigfox_per_season, blubat_per_season, n_sim),
       caption = "Dashed line: 80% power. Dotted line: alpha.")
ggsave(file.path(out_dir, "power_curve_drift_correction.png"), p_power, width = 9, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "power_curve_drift_correction.pdf"), p_power, width = 9, height = 5.5)

p_sens <- power_plot(mutate(power_tbl, scenario_label = factor(scenario_label, levels = scenarios$scenario_label)),
                     direct_labels = FALSE) +
  facet_wrap(~scenario_label, ncol = 2) +
  labs(title = "Sensitivity of power to tag mix, fix interval, response and error assumptions")
ggsave(file.path(out_dir, "power_curve_sensitivity.png"), p_sens, width = 11, height = 10, dpi = 300, bg = "white")
ggsave(file.path(out_dir, "power_curve_sensitivity.pdf"), p_sens, width = 11, height = 10)

## ---- 10. Grant text and data flags ----------------------------------------
base_mde <- filter(mde_tbl, scenario == "baseline")
mde_at <- function(y) base_mde$min_slope_80[base_mde$yield == y]
pct    <- function(x) if (is.na(x)) "more than 100%" else sprintf("%.0f%%", 100 * x)

# heading change implied by the MDE after a typical (median absolute) drift
typ_drift_km <- median(abs(pars$wind_pool$w_lat)) * mean(pars$flight_h_pool) * 3.6
typ_air_km   <- pars$airspeed_mean * mean(pars$flight_h_pool) * 3.6
turn_deg <- function(b) if (is.na(b)) NA else deg(asin(min(1, b * typ_drift_km / typ_air_km)))

if (any(base_mde$type1_error > 0.07))
  flag(sprintf("Empirical type I error reaches %.3f (target %.2f) in at least one baseline scenario.",
               max(base_mde$type1_error), alpha))
if (era5_wind_sd_ms >= 0.8 * sd(pars$wind_pool$w_lat))
  flag(sprintf("The assumed ERA5 wind error (%.1f m/s) is close to the spread of crosswinds on the nights moths flew (SD %.1f m/s), so the drift predictor is measured with large error and the slope is attenuated; see the 'ERA5 wind error x 0.5' scenario.",
               era5_wind_sd_ms, sd(pars$wind_pool$w_lat)))
circ_vs_lmm <- power_tbl |> filter(!is.na(power_circ)) |> summarise(d = mean(power_circ - power)) |> pull(d)

methods_text <- paste0(
  "We assessed power by simulation in R (lme4). Tracks were split into nights running from local sunset to sunrise, ",
  "and each night's displacement was measured between the error-weighted mean daytime roost positions before and after it. ",
  sprintf("A night was classed as migratory if its net displacement was at least %g km and its straightness (net displacement over the path through the night's fixes) was at least %.1f. ",
          min_disp_km, min_straightness),
  sprintf("For each migratory night we derived the track direction, the heading (track minus the ERA5 wind vector at the tag's barometric flight level over the estimated flight duration) and the crosswind displacement perpendicular to the seasonal direction (%.0f degrees). ", mu_deg),
  sprintf("Simulated moths flew runs of consecutive migratory nights with headings scattered around the seasonal direction (between-individual SD %.0f degrees, within-individual SD %.0f degrees), ",
          pars$sd_between, pars$sd_within),
  sprintf("nightly winds resampled from %d tracked nights with ERA5 data, an airspeed of %.1f m/s (SD %.1f) and flight durations resampled from tag pressure records. ",
          nrow(wind_src), pars$airspeed_mean, pars$airspeed_sd),
  "On night n+1 each moth turned its heading to cancel a proportion (the correction slope) of the crosswind displacement it experienced on night n, from 0 (no correction) to 1 (full correction). ",
  sprintf("We added position error (Sigfox %.1f km, BluBat %.2f km per axis, averaged over the daytime fixes of each roost), ERA5 wind error (%.1f m/s per component), an extra %.1f m/s for BluBat tags, which carry no barometer, and flight-duration error set by the fix interval. ",
          sigma_sigfox, sigma_blubat, era5_wind_sd_ms, alt_mismatch),
  sprintf("Each simulated dataset combined the %d moths already tracked with %d moths per season (%d Sigfox, %d BluBat) over %d seasons, of which 30%%, 50%% or 70%% yielded at least two consecutive migratory nights. ",
          n_existing, sigfox_per_season + blubat_per_season, sigfox_per_season, blubat_per_season, n_seasons),
  sprintf("We fitted a linear mixed model of the next-night heading deviation on the previous night's crosswind displacement with a random intercept per individual, tested the slope at alpha = %.2f (two-sided) and ran %d simulated datasets per scenario. ",
          alpha, n_sim),
  "Sensitivity runs used Sigfox tags only, Sigfox fix intervals of 1 and 6 h, the track instead of the heading as response, heading scatter at half and a quarter of the estimate, and half the ERA5 wind error. ",
  "A circular-linear regression (von Mises errors, likelihood-ratio test) served as a check."
)

mde_lab <- function(sc, y = 0.5) {
  r <- filter(mde_tbl, scenario == sc, yield == y)
  if (is.na(r$min_slope_80)) sprintf("not reached (power %.0f%% at full correction)", 100 * r$power_at_full)
  else sprintf("%.2f", r$min_slope_80)
}
pw_full <- function(y) 100 * base_mde$power_at_full[base_mde$yield == y]

effect_text <- if (!is.na(mde_at(0.5))) {
  sprintf("With 50%% of tagged moths yielding at least two consecutive migratory nights, the planned design would detect correction of %s or more of the previous night's crosswind drift with 80%% power (%s at 70%% yield, %s at 30%% yield), which corresponds to a heading change of about %.0f degrees after a typical drift of %.0f km.",
          pct(mde_at(0.5)), pct(mde_at(0.7)), pct(mde_at(0.3)), turn_deg(mde_at(0.5)), typ_drift_km)
} else {
  sprintf("With the heading scatter estimated from the existing tracks, the planned design would not reach 80%% power even if moths fully corrected the previous night's crosswind drift (power %.0f%%, %.0f%% and %.0f%% at 30%%, 50%% and 70%% yield), because the wind-driven drift on the nights moths flew was small (typically %.0f km) relative to the night-to-night scatter in heading.",
          pw_full(0.3), pw_full(0.5), pw_full(0.7), typ_drift_km)
}
sens_text <- sprintf(
  "At 50%% yield, the minimum slope detectable with 80%% power is %s with heading scatter at half the current estimate, %s at a quarter, and %s with half the assumed ERA5 wind error.",
  mde_lab("heading_sd_half"), mde_lab("heading_sd_qtr"), mde_lab("era5_error_half"))

assumptions <- c(
  "Moths stay at the roost during daylight, so daytime fixes can be averaged into one roost position.",
  "Each night is one flight from the evening roost to the morning roost; the flight starts at sunset and follows a straight line.",
  sprintf("Flight level is the tag's pressure in flight; without it (BluBat, some Sigfox nights) the population median of %.0f hPa is used.", p_pop),
  sprintf("Flight duration is %d h per flying fix (3-h minimum pressure); without it the median of %.1f h is used.", fix_interval_h, t_pop),
  sprintf("ERA5 wind error is %.1f m/s per component (assumed); ERA5 hours are matched within %d h because the local files hold 20-06 UTC only.", era5_wind_sd_ms, max_era5_gap_h),
  "Correction responds to the wind-driven drift of the previous night only, through a change of heading; airspeed does not change.",
  "Winds on consecutive nights are drawn independently (real winds are autocorrelated, which matters for the track-based response).",
  "Heading deviations are normally distributed on the linear scale, with no season effect and no effect of tag type on behaviour.",
  sprintf("Pairs per yielding moth are 1 + Poisson(%.2f), capped at %d.", extra_lambda, max_pairs),
  "Existing moths contribute the consecutive pairs they actually produced; BluBat position error is taken as the reported confidence radius.",
  "The model is tested with lm instead of lmer when fewer than 5 moths contribute two or more pairs, because the random intercept is then not identifiable."
)

grant_md <- c(
  "# Power analysis: next-night drift correction", "",
  "## Methods", "", methods_text, "",
  "## Detectable effect", "", effect_text, "", sens_text, "",
  "## Assumptions", "", paste("-", assumptions), "",
  "## Data flags", "", if (length(flags)) paste("-", flags) else "- None.", "",
  "## Minimum slope detectable with 80% power", "",
  knitr::kable(select(mde_tbl, scenario_label, yield_label, type1_error, mean_pairs, mean_moths, min_slope_80_label),
               digits = 3, col.names = c("Scenario", "Yield", "Type I error", "Mean pairs", "Mean moths", "Min. slope (80% power)")),
  "", sprintf("Circular-linear check: mean power difference (circular minus linear) %+.3f across baseline cells.", circ_vs_lmm)
)
writeLines(grant_md, file.path(out_dir, "grant_text_power.md"))
writeLines(grant_md)
message("Outputs written to ", normalizePath(out_dir))
