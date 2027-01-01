# =============================================================================
# moth_all_tracks.R
#
# Combine every Acherontia atropos track — Movebank (2024 TinyFox, 2025
# NanoFox), 2026 WildCloud (Sigfox) and 2026 CTT (Bluetooth) — into one
# location table, map them together, and run the moth_move2.R movement
# classification and ERA5 weather / wind analyses on the whole set.
#
# Upstream (sourced here if their .robj is missing):
#   moth_move2.R section 0  -> Data/movebank/moths24_25_move2_<date>.robj
#   wildcloud_2026.R        -> Data/rdata/wildcloud_2026.robj
#   ctt_tracks.R            -> Data/rdata/ctt_2026_move2.robj
#
# Harmonised location table `locs` (one row per fix, release points included):
#   individual_local_identifier, tag_id, tag_year, source, tag_system,
#   timestamp, lon, lat, location_error_m, is_deploy, deploy_time,
#   tag_pressure_hpa, max_altitude_m, temp_min_c, temp_max_c, tag_fell_off,
#   and, recomputed the same way for every source: lon_prev, lat_prev,
#   dt_prev (s), dist_prev (km), bearing, ground_speed (m/s), displacement
#   (km from the first point, the release site where known),
#   bearing_from_deploy, night.
#
# tag_pressure_hpa is what annotate_era5() uses to find the flight level:
#   2024 TinyFox      24-h minimum pressure (as in moth_move2.R)
#   2025 NanoFox      3-h minimum pressure
#   2026 30dayFSP     minimum of the message's five 36-min samples (3 h)
#   2026 10day        pressure at transmission
#   2026 CTT          none: CTT fixes get wind at every level but no matched
#                     flight level, wind support or at_best_wind
#
# Not carried over from moth_move2.R: VeDBA flight-bout segmentation and
# effort (2026 WildCloud VeDBA scaling vs the corrected Movebank values is
# unchecked) and the per-firmware sensor panels next to the candidate map.
# =============================================================================

# mclust first: Mclust() needs it attached, and attached after the tidyverse
# it would mask dplyr::count() and purrr::map()
library(mclust)
library(tidyverse)
library(sf)
library(move2)
library(geosphere)
library(rnaturalearth)
library(ggspatial)
library(patchwork)
library(cowplot)

source("../SigfoxTagPrep/R/annotate_era5.R")
source("../SigfoxTagPrep/R/calculate_wind_features.R")
source("../SigfoxTagPrep/R/pressure_to_altitude_m.R")
source("../SigfoxTagPrep/R/scan_night_wind_profile.R")
source("../SigfoxTagPrep/R/lagerveld_flight_profile.R")
source("../SigfoxTagPrep/R/extract_elevation_segments.R")
# min_displacement_km, SSW_MIN/MAX, vmp/vmr, safe_min/max, save_plot_retry
source("R/shared.R")

## ---- Config ------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
movebank_file <- file.path(dropbox_moths, "Data/movebank/moths24_25_move2_20260828.robj")
wc_file       <- file.path(dropbox_moths, "Data/rdata/wildcloud_2026.robj")
ctt_file      <- file.path(dropbox_moths, "Data/rdata/ctt_2026_move2.robj")
rdata_file    <- file.path(dropbox_moths, "Data/rdata/moth_all_tracks.robj")
map_dir       <- file.path(dropbox_moths, "Plots/AllTracks")
out_dir       <- file.path(dropbox_moths, "Plots/WindProfile_all/")
for (d in c(map_dir, out_dir)) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

# Prefer local ERA5 mirror (D:/ERA5_EnvData — much faster than reading GRIBs
# over SMB); fall back to the MPI network share if the local mirror is absent.
era5_local <- "D:/ERA5_EnvData"
era5_share <- "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
era5_dir   <- if (dir.exists(era5_local)) era5_local else era5_share
message("Using ERA5 directory: ", era5_dir)
p_levels    <- c(500, 600, 700, 800, 850, 900, 925, 950, 1000)
min_step_km <- 5  # minimum step length (km) to count as an in-flight segment on a migration night

# ERA5 annotation is cached per tag year, separately from moth_move2.R's
# caches (different columns). Delete a year's file to re-annotate it, e.g.
# after new 2026 exports:
#   file.remove(file.path(cache_dir, "all_era5_annotated_2026.rds"))
cache_dir <- "cache"
if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

year_hues <- c(`2024` = 220, `2025` = 30, `2026` = 140)   # blue / orange / green families

## ---- 0. Load the three sources -------------------------------------------
if (!file.exists(wc_file)) {
  message("Building ", basename(wc_file))
  source("R/wildcloud_2026.R", local = new.env())
}
if (!file.exists(ctt_file)) {
  message("Building ", basename(ctt_file))
  source("R/ctt_tracks.R", local = new.env())
}

# Separate environments: the upstream files reuse names like meta / tag_summary
mb_env  <- new.env(); load(movebank_file, envir = mb_env)
wc_env  <- new.env(); load(wc_file,       envir = wc_env)
ctt_env <- new.env(); load(ctt_file,      envir = ctt_env)

## ---- 1. Harmonise to one location table -------------------------------------
harmonised_cols <- c("individual_local_identifier", "tag_id", "tag_year", "source",
                     "tag_system", "timestamp", "lon", "lat", "location_error_m",
                     "is_deploy", "deploy_time", "tag_pressure_hpa", "max_altitude_m",
                     "temp_min_c", "temp_max_c", "tag_fell_off")

# 2024 / 2025 Movebank; release rows were added by mt_add_start (comments == "start")
mb_locs <- mt_as_event_attribute(mb_env$ml, "deploy_on_timestamp", .keep = TRUE) |>
  st_drop_geometry() |>
  as.data.frame() |>          # drop move2's `[` method before dplyr
  as_tibble() |>
  transmute(
    individual_local_identifier,
    tag_id           = tag_local_identifier,
    tag_year         = as.integer(year(deploy_on_timestamp)),
    source           = paste("Movebank", tag_type),
    tag_system       = "Sigfox",
    timestamp, lon, lat,
    location_error_m = sigfox_computed_location_radius,
    is_deploy        = comments %in% "start",
    deploy_time      = deploy_on_timestamp,
    tag_pressure_hpa = if_else(tag_type == "Tinyfox", tinyfox_pressure_min_last_24h,
                               coalesce(min_pressure, min_3h_pressure)),
    max_altitude_m   = as.numeric(max_altitude_m),
    temp_min_c       = coalesce(tinyfox_temperature_min_last_24h, avg_temp),
    temp_max_c       = coalesce(tinyfox_temperature_max_last_24h, avg_temp),
    tag_fell_off
  )

# 2026 WildCloud: per-message pressure / temperature ranges from the sub-samples
wc_msg_sensors <- wc_env$wc_sensors |>
  group_by(tag_id, timestamp = msg_time) |>
  summarise(
    p_min_3h  = safe_min(value[variable == "pressure_mbar"]),
    t_avg_min = safe_min(value[variable == "temp_avg_c"]),
    t_avg_max = safe_max(value[variable == "temp_avg_c"]),
    .groups = "drop"
  )

wc_locs <- wc_env$wc_locs |>
  select(-any_of(c("deploy_time", "firmware", "tag_label"))) |>
  left_join(select(wc_env$tag_info, tag_id, firmware, deploy_time), by = "tag_id") |>
  left_join(wc_msg_sensors, by = c("tag_id", "timestamp"))
# firmware-specific columns may be absent if only one firmware is exported
for (v in c("pressure_now_mbar", "temp_min_3h_c", "temp_max_3h_c"))
  if (!v %in% names(wc_locs)) wc_locs[[v]] <- NA_real_

wc_locs <- wc_locs |>
  transmute(
    individual_local_identifier = paste0("Ach_atr_2026_", tag_id),
    tag_id,
    tag_year         = 2026L,
    source           = paste("WildCloud", firmware),
    tag_system       = "Sigfox",
    timestamp, lon, lat,
    location_error_m = radius_m,
    is_deploy, deploy_time,
    tag_pressure_hpa = coalesce(p_min_3h, pressure_now_mbar),
    max_altitude_m   = pressure_to_altitude_m(coalesce(p_min_3h, pressure_now_mbar)),
    temp_min_c       = coalesce(temp_min_3h_c, t_avg_min),
    temp_max_c       = coalesce(temp_max_3h_c, t_avg_max),
    tag_fell_off     = NA
  )

# 2026 CTT: conf taken as the location error (see ctt_tracks.R)
ctt_locs <- ctt_env$fixes |>
  left_join(select(ctt_env$meta, tag_id, deploy_time), by = "tag_id") |>
  transmute(
    individual_local_identifier = paste0("Ach_atr_2026_", tag_id),
    tag_id,
    tag_year         = 2026L,
    source           = "CTT",
    tag_system       = "CTT (Bluetooth)",
    timestamp, lon, lat,
    location_error_m = conf,
    is_deploy, deploy_time,
    tag_pressure_hpa = NA_real_,
    max_altitude_m   = NA_real_,
    temp_min_c       = NA_real_,
    temp_max_c       = NA_real_,
    tag_fell_off     = NA
  )

stopifnot(identical(names(mb_locs), harmonised_cols),
          identical(names(wc_locs), harmonised_cols),
          identical(names(ctt_locs), harmonised_cols))

# Movement metrics recomputed identically for every source.
# Drop fixes flagged as tag_fell_off == TRUE so dropped/stationary tags do not
# contaminate active_days, nightly summaries, or weather analyses.
# Night N = local solar noon day N -> local solar noon day N+1, matching
# wildcloud_2026.R, ctt_tracks.R, and find_complete_nights().
locs_raw <- bind_rows(mb_locs, wc_locs, ctt_locs) |>
  filter(!is.na(lon), !is.na(lat), !is.na(timestamp))

n_fell_off <- sum(locs_raw$tag_fell_off %in% TRUE)
if (n_fell_off > 0)
  message("Dropping ", n_fell_off, " fix(es) flagged tag_fell_off == TRUE")

locs <- locs_raw |>
  filter(is.na(tag_fell_off) | !tag_fell_off) |>
  arrange(individual_local_identifier, timestamp, desc(is_deploy)) |>
  distinct(individual_local_identifier, timestamp, .keep_all = TRUE) |>
  group_by(individual_local_identifier) |>
  mutate(
    lon_prev            = lag(lon),
    lat_prev            = lag(lat),
    dt_prev             = as.numeric(difftime(timestamp, lag(timestamp), units = "secs")),
    dist_prev           = distHaversine(cbind(lon_prev, lat_prev), cbind(lon, lat)) / 1000,
    bearing             = geosphere::bearing(cbind(lon_prev, lat_prev), cbind(lon, lat)) %% 360,
    ground_speed        = dist_prev * 1000 / dt_prev,
    displacement        = distHaversine(cbind(first(lon), first(lat)), cbind(lon, lat)) / 1000,
    bearing_from_deploy = geosphere::bearing(cbind(first(lon), first(lat)), cbind(lon, lat)) %% 360,
    night               = as.Date(as.POSIXct(
      as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
      origin = "1970-01-01", tz = "UTC"
    ))
  ) |>
  ungroup()

message("Combined: ", nrow(locs), " fixes from ",
        n_distinct(locs$individual_local_identifier), " individuals")
print(locs |> distinct(individual_local_identifier, tag_year, source) |>
        dplyr::count(tag_year, source, name = "individuals"))

no_release <- locs |> group_by(individual_local_identifier) |>
  summarise(has_release = any(is_deploy)) |> filter(!has_release)
if (nrow(no_release))
  message("  No release point (displacement measured from first fix): ",
          paste(no_release$individual_local_identifier, collapse = ", "))

all_m2 <- locs |>
  st_as_sf(coords = c("lon", "lat"), crs = 4326, remove = FALSE) |>
  mt_as_move2(time_column = "timestamp", track_id_column = "individual_local_identifier")

## ---- 2. Full map of tracks ------------------------------------------------
# Hue = year, shade = individual (same scheme as moth_move2.R section 7)
indiv_years <- locs |>
  distinct(individual_local_identifier, tag_year) |>
  arrange(tag_year, individual_local_identifier) |>
  group_by(tag_year) |>
  mutate(colour = {
    n_i   <- n()
    l_seq <- if (n_i > 1) seq(30, 80, length.out = n_i) else 55
    grDevices::hcl(h = year_hues[as.character(tag_year[1])], c = 80, l = l_seq[row_number()])
  }) |>
  ungroup()
indiv_pal <- setNames(indiv_years$colour, indiv_years$individual_local_identifier)

year_legend <- indiv_years |>
  dplyr::count(tag_year, name = "n") |>
  mutate(label  = paste0(tag_year, " (n = ", n, ")"),
         colour = grDevices::hcl(h = year_hues[as.character(tag_year)], c = 80, l = 55))

world    <- ne_countries(scale = "medium", returnclass = "sf")
map_xlim <- range(locs$lon) + c(-1, 1)
map_ylim <- range(locs$lat) + c(-1, 1)
releases <- filter(locs, is_deploy)

p_all_map <- ggplot() +
  geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
  geom_path(data = locs, aes(lon, lat, group = individual_local_identifier,
                             colour = individual_local_identifier),
            linewidth = 0.45, alpha = 0.9) +
  geom_point(data = filter(locs, !is_deploy),
             aes(lon, lat, colour = individual_local_identifier), size = 0.5) +
  scale_colour_manual(values = indiv_pal, guide = "none") +
  # invisible layer on the fill scale that only drives the year legend
  geom_point(data = year_legend, aes(x = locs$lon[1], y = locs$lat[1], fill = label),
             shape = 22, alpha = 0, size = 0) +
  scale_fill_manual(name = "Tag year", values = setNames(year_legend$colour, year_legend$label)) +
  guides(fill = guide_legend(override.aes = list(alpha = 1, size = 5, colour = NA))) +
  geom_point(data = releases, aes(lon, lat), shape = 23, fill = "white", size = 2) +
  coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
  annotation_scale(location = "bl", width_hint = 0.2) +
  labs(x = NULL, y = NULL,
       title = "Death's-head hawkmoth tracks, 2024-2026",
       subtitle = "Movebank (TinyFox, NanoFox), WildCloud (Sigfox) and CTT (Bluetooth); diamonds = release sites") +
  theme_minimal(base_size = 12) +
  theme(panel.background = element_rect(fill = "#EAF2F8", colour = NA),
        panel.grid = element_line(colour = "grey92", linewidth = 0.2),
        plot.title = element_text(face = "bold"))

p_all_map
save_plot_retry(file.path(map_dir, "all_tracks_map.png"), p_all_map, width = 10, height = 11, dpi = 300)

p_year_map <- ggplot() +
  geom_sf(data = world, fill = "grey97", colour = "grey60", linewidth = 0.2) +
  geom_path(data = locs, aes(lon, lat, group = individual_local_identifier,
                             colour = individual_local_identifier), linewidth = 0.45) +
  geom_point(data = filter(locs, !is_deploy),
             aes(lon, lat, colour = individual_local_identifier, shape = tag_system), size = 0.8) +
  geom_point(data = releases, aes(lon, lat), shape = 23, fill = "white", size = 1.8) +
  scale_colour_manual(values = indiv_pal, guide = "none") +
  scale_shape_manual(values = c(Sigfox = 16, "CTT (Bluetooth)" = 17), name = NULL) +
  facet_wrap(~tag_year) +
  coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.background = element_rect(fill = "#EAF2F8", colour = NA),
        panel.grid = element_line(colour = "grey92", linewidth = 0.2),
        strip.text = element_text(face = "bold", size = 13),
        legend.position = "bottom")

p_year_map
save_plot_retry(file.path(map_dir, "all_tracks_by_year.png"), p_year_map, width = 15, height = 7, dpi = 300)

## ---- 3. Classify individuals via GMM on net displacement --------------------
indiv_summary <- locs |>
  group_by(individual_local_identifier, tag_year, source) |>
  summarise(
    max_net_disp_km = max(displacement, na.rm = TRUE),
    bearing_at_max  = bearing_from_deploy[which.max(displacement)],
    max_altitude_m  = safe_max(max_altitude_m),
    n_fixes         = sum(!is_deploy),
    active_days     = as.numeric(difftime(max(timestamp), first(deploy_time), units = "days")),
    .groups = "drop"
  )

# Same model as moth_move2.R: Mclust on max net displacement (km), BIC picks G
fit_gmm <- Mclust(data = indiv_summary$max_net_disp_km, G = 2:5, verbose = FALSE)
summary(fit_gmm)

non_mover_comp <- which.min(fit_gmm$parameters$mean)
mover_comps    <- setdiff(seq_len(fit_gmm$G), non_mover_comp)
mover_adj_comp <- mover_comps[which.min(fit_gmm$parameters$mean[mover_comps])]
disp_threshold_km <- mean(fit_gmm$parameters$mean[c(non_mover_comp, mover_adj_comp)])
message(sprintf("GMM displacement threshold: %.1f km  (%d components, model: %s)",
                disp_threshold_km, fit_gmm$G, fit_gmm$modelName))

indiv_summary <- indiv_summary |>
  mutate(
    gmm_component  = fit_gmm$classification,
    p_mover        = rowSums(fit_gmm$z[, mover_comps, drop = FALSE]),
    movement_class = case_when(
      p_mover <= 0.5                                         ~ "non-mover",
      bearing_at_max >= SSW_MIN & bearing_at_max <= SSW_MAX  ~ "migrant",
      TRUE                                                   ~ "partial-mover"
    )
  )
print(dplyr::count(indiv_summary, tag_year, movement_class) |>
        pivot_wider(names_from = movement_class, values_from = n, values_fill = 0))

# Diagnostic on the scale the model was fitted on (km)
gmm_x   <- seq(0, max(indiv_summary$max_net_disp_km), length.out = 512)
sigmasq <- rep_len(fit_gmm$parameters$variance$sigmasq, fit_gmm$G)
gmm_dens <- purrr::map(seq_len(fit_gmm$G), \(k) tibble(
  disp      = gmm_x,
  density   = fit_gmm$parameters$pro[k] *
    dnorm(gmm_x, fit_gmm$parameters$mean[k], sqrt(sigmasq[k])),
  component = if (k == non_mover_comp) "non-mover" else paste0("mover ", k)
)) |> list_rbind()

# counts scaled by total n x bin width, so the stacked year bars share the
# density scale of the fitted curves (per-group after_stat(density) would not)
gmm_bw <- 25
p_gmm <- ggplot() +
  geom_histogram(data = indiv_summary,
                 aes(max_net_disp_km, after_stat(count) / (nrow(indiv_summary) * gmm_bw),
                     fill = factor(tag_year)),
                 binwidth = gmm_bw, boundary = 0, colour = "white", position = "stack") +
  geom_line(data = gmm_dens, aes(disp, density, colour = component), linewidth = 1) +
  geom_vline(xintercept = disp_threshold_km, linetype = "dashed") +
  annotate("text", x = disp_threshold_km, y = Inf, vjust = 1.5, hjust = 0,
           label = sprintf("  %.0f km", disp_threshold_km)) +
  scale_fill_manual(values = setNames(year_legend$colour, year_legend$tag_year), name = "Tag year") +
  scale_colour_viridis_d(name = "GMM component", end = 0.85) +
  labs(x = "Max net displacement from release (km)", y = "Density",
       title = sprintf("GMM on net displacement: %d components (model %s)",
                       fit_gmm$G, fit_gmm$modelName)) +
  theme_bw()
p_gmm
save_plot_retry(file.path(map_dir, "gmm_displacement_all.png"), p_gmm, width = 9, height = 5, dpi = 300)

## ---- 4. Individual-night modelling unit -------------------------------------
# Nightly displacement = Haversine distance from the end of consecutive previous
# night (daytime roost before flight, or previous evening burst for 2024
# TinyFox) to the end of this night; falls back to start->end within the night
# on the first night or after a multi-day gap. This avoids underestimating
# flights perpendicular to the release vector and captures 1-fix / TinyFox nights.
individual_night <- locs |>
  arrange(individual_local_identifier, timestamp) |>
  group_by(individual_local_identifier, tag_year, source, night) |>
  summarise(
    n_fixes         = sum(!is_deploy),
    lon_start       = first(lon),
    lat_start       = first(lat),
    lon_end         = last(lon),
    lat_end         = last(lat),
    disp_start_km   = first(displacement),
    disp_end_km     = last(displacement),
    radial_disp_km  = disp_end_km - disp_start_km,
    bearing_deg     = bearing_from_deploy[which.max(displacement)],
    max_altitude_m  = safe_max(max_altitude_m),
    temp_min_c      = safe_min(temp_min_c),
    temp_max_c      = safe_max(temp_max_c),
    pressure_min    = safe_min(tag_pressure_hpa),
    .groups = "drop_last"
  ) |>
  arrange(night, .by_group = TRUE) |>
  mutate(
    is_consec       = !is.na(lag(night)) & as.integer(night - lag(night)) == 1L,
    ref_lon         = if_else(is_consec, lag(lon_end), lon_start),
    ref_lat         = if_else(is_consec, lag(lat_end), lat_start),
    nightly_disp_km = distHaversine(cbind(ref_lon, ref_lat), cbind(lon_end, lat_end)) / 1000
  ) |>
  ungroup() |>
  select(-is_consec, -ref_lon, -ref_lat) |>
  left_join(select(indiv_summary, individual_local_identifier, movement_class),
            by = "individual_local_identifier")

message("Candidate migration nights (>= ", min_displacement_km, " km): ",
        sum(individual_night$nightly_disp_km >= min_displacement_km, na.rm = TRUE))

save(locs, all_m2, indiv_summary, individual_night, fit_gmm, disp_threshold_km,
     file = rdata_file)
message("Saved combined tracks -> ", rdata_file)

## ---- 5. ERA5 weather annotation ---------------------------------------------
if (!dir.exists(era5_dir))
  stop("ERA5 directory not reachable: ", era5_dir,
       "\n  sections 0-4 are saved in ", rdata_file)

annotate_year <- function(yr) {
  message("\n── ", yr, " ──")
  mig_nights <- individual_night |>
    filter(tag_year == yr, !is.na(nightly_disp_km), nightly_disp_km >= min_displacement_km) |>
    select(individual_local_identifier, night)
  message("  ", nrow(mig_nights), " candidate night(s) across ",
          n_distinct(mig_nights$individual_local_identifier), " individual(s)")

  m_yr <- filter(all_m2, tag_year == yr)
  if (nrow(mig_nights) == 0) {
    warning("No migration nights for ", yr, ". Annotating full year.")
    m_mig <- m_yr
  } else {
    # Keep the preceding, departure, and arrival calendar days of each
    # candidate night so evening-only tags (2024 TinyFox) retain their
    # preceding departure fix before ERA5 annotation and find_complete_nights().
    keep_pairs <- mig_nights |>
      transmute(individual_local_identifier,
                prev_date = night - 1L, dep_date = night, arr_date = night + 1L) |>
      pivot_longer(c(prev_date, dep_date, arr_date), values_to = "keep_date")
    m_mig <- m_yr |>
      filter(paste(individual_local_identifier, as.Date(timestamp)) %in%
               paste(keep_pairs$individual_local_identifier, keep_pairs$keep_date))
    message("  Retained ", nrow(m_mig), " / ", nrow(m_yr), " rows for annotation")
  }

  cache_file <- file.path(cache_dir, paste0("all_era5_annotated_", yr, ".rds"))
  if (file.exists(cache_file)) {
    message("  Loading ERA5 annotation from cache [", basename(cache_file), "]")
    cached <- readRDS(cache_file)
    # new exports add candidate nights the cache doesn't have
    if (!setequal(paste(cached$individual_local_identifier, cached$timestamp),
                  paste(m_mig$individual_local_identifier, m_mig$timestamp)))
      warning("Cached ERA5 annotation for ", yr, " does not match the current ",
              "candidate-night fixes (", nrow(cached), " cached vs ", nrow(m_mig),
              "). Delete ", cache_file, " to re-annotate.")
    return(cached)
  }
  # heading comes from lon_prev / lat_prev, computed on the full track above
  annotated <- annotate_era5(
    data                 = m_mig,
    era5_dir             = era5_dir,
    pressure_levels      = p_levels,
    altitude_col         = "max_altitude_m",
    tag_pressure_col     = "tag_pressure_hpa",
    compute_wind_support = TRUE,
    verbose              = TRUE
  )
  saveRDS(annotated, cache_file)
  message("  Cached -> ", cache_file)
  annotated
}

tag_years <- sort(unique(locs$tag_year))
ann_list  <- setNames(purrr::map(tag_years, annotate_year), tag_years)
ml_annotated <- do.call(mt_stack, c(unname(ann_list), list(.track_combine = "check_unique")))
# Synoptic-pressure-corrected altitude (m asl) using ERA5 MSLP when available
if ("era5_msl" %in% names(ml_annotated)) {
  p0_hpa <- ifelse(is.finite(as.numeric(ml_annotated$era5_msl)) & as.numeric(ml_annotated$era5_msl) > 0,
                   as.numeric(ml_annotated$era5_msl) / 100, 1013.25)
  ml_annotated$altitude_asl_m <- pressure_to_altitude_m(ml_annotated$tag_pressure_hpa, p0_hpa = p0_hpa)
}
message("\nCombined annotated dataset: ", nrow(ml_annotated), " rows")

## ---- Candidate migration nights overview map --------------------------------
# Departure / arrival = the fix nearest local solar noon on the night's date and
# the next date (the roost before and after the flight), replacing the md table
# that only exists for Movebank data.
noon_fixes <- locs |>
  filter(!is_deploy) |>
  mutate(date     = as.Date(timestamp),
         noon_off = abs(hour(timestamp) + minute(timestamp) / 60 + lon / 15 - 12)) |>
  group_by(individual_local_identifier, date) |>
  slice_min(noon_off, n = 1, with_ties = FALSE) |>
  ungroup() |>
  select(individual_local_identifier, date, timestamp, lon, lat)

mig_nights_df <- individual_night |>
  filter(!is.na(nightly_disp_km), nightly_disp_km >= min_displacement_km) |>
  select(individual_local_identifier, tag_year, night)

mig_events <- mig_nights_df |>
  left_join(noon_fixes |> rename(dep_time = timestamp, dep_lon = lon, dep_lat = lat),
            by = c("individual_local_identifier", "night" = "date")) |>
  mutate(arr_date = night + 1L) |>
  left_join(noon_fixes |> rename(arr_time = timestamp, arr_lon = lon, arr_lat = lat),
            by = c("individual_local_identifier", "arr_date" = "date"))

all_stops <- bind_rows(
  mig_events |> select(individual_local_identifier, date = night,    time = dep_time, lon = dep_lon, lat = dep_lat),
  mig_events |> select(individual_local_identifier, date = arr_date, time = arr_time, lon = arr_lon, lat = arr_lat)
) |>
  filter(!is.na(lon), !is.na(lat)) |>
  distinct() |>
  arrange(individual_local_identifier, date) |>
  group_by(individual_local_identifier) |>
  mutate(stop_type = factor(
    case_when(row_number() == 1   ~ "First departure",
              row_number() == n() ~ "Final arrival",
              TRUE                ~ "Stopover"),
    levels = c("First departure", "Stopover", "Final arrival")
  )) |>
  ungroup()

mig_arrows <- filter(mig_events, !is.na(dep_lon), !is.na(arr_lon))
n_arrow_moths <- n_distinct(mig_arrows$individual_local_identifier)

p_cand_map <- ggplot() +
  geom_sf(data = world, fill = "grey96", colour = "grey65", linewidth = 0.25) +
  geom_path(data = locs, aes(lon, lat, group = individual_local_identifier),
            colour = "grey75", linewidth = 0.3, alpha = 0.7) +
  geom_segment(data = mig_arrows,
               aes(dep_lon, dep_lat, xend = arr_lon, yend = arr_lat,
                   colour = factor(tag_year)),
               linewidth = 0.85,
               arrow = arrow(length = unit(0.18, "cm"), type = "closed")) +
  geom_point(data = all_stops,
             aes(lon, lat, shape = stop_type, fill = stop_type, size = stop_type),
             colour = "grey15", stroke = 0.6) +
  scale_colour_manual(values = setNames(year_legend$colour, year_legend$tag_year),
                      name = "Year") +
  scale_shape_manual(values = c("First departure" = 21, "Stopover" = 21, "Final arrival" = 24),
                     name = "Roost") +
  scale_fill_manual(values = c("First departure" = "white", "Stopover" = "grey65", "Final arrival" = "grey15"),
                    name = "Roost") +
  scale_size_manual(values = c("First departure" = 2.8, "Stopover" = 1.8, "Final arrival" = 2.8),
                    name = "Roost") +
  coord_sf(xlim = map_xlim, ylim = map_ylim, expand = FALSE) +
  annotation_scale(location = "bl", width_hint = 0.2) +
  labs(title    = sprintf("Overnight migration flights (\u2265 %d km), 2024\u20132026", min_displacement_km),
       subtitle = sprintf("%d single-night flights across %d moths; arrows link departure to next-day arrival (grey = full tracks)",
                          nrow(mig_arrows), n_arrow_moths),
       x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(panel.background = element_rect(fill = "#EAF2F8", colour = NA),
        plot.background  = element_rect(fill = "white", colour = NA),
        panel.grid       = element_line(colour = "grey90", linewidth = 0.25),
        plot.title       = element_text(face = "bold", size = 14),
        plot.subtitle    = element_text(colour = "grey30", size = 10.5))
print(p_cand_map)
save_plot_retry(file.path(out_dir, "candidate_migration_nights_all.png"), p_cand_map,
                width = 10, height = 11, dpi = 300, bg = "white")

## ---- Qualifying migration nights ------------------------------------------
good_nights <- purrr::map(ann_list, \(a) find_complete_nights(
  data                = a,
  pressure_levels     = p_levels,
  min_displacement_km = min_displacement_km,
  min_coverage        = 0.25,
  pressure_col        = "tag_pressure_hpa",
  verbose             = TRUE
)) |>
  list_rbind() |>
  left_join(distinct(locs, individual_local_identifier, tag_year, source),
            by = "individual_local_identifier")
print(good_nights)
cat("\nQualifying nights by year and source:\n")
print(dplyr::count(good_nights, tag_year, source))

## ---- Join nightly wind support to individual-night modelling unit -----------
wind_night <- ml_annotated |>
  st_drop_geometry() |>
  as.data.frame() |>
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
    max_altitude_asl_m       = if ("altitude_asl_m" %in% names(pick(everything()))) safe_max(altitude_asl_m) else NA_real_,
    matched_pressure_mode    = {
      lv <- matched_pressure_level[!is.na(matched_pressure_level)]
      if (length(lv) > 0) as.numeric(names(sort(table(lv), decreasing = TRUE)[1])) else NA_real_
    },
    .groups = "drop"
  )

individual_night <- individual_night |>
  left_join(wind_night, by = c("individual_local_identifier", "night"))

saveRDS(individual_night, file.path(cache_dir, "individual_night_wind_all.rds"))
saveRDS(good_nights,      file.path(cache_dir, "good_nights_all.rds"))
save(locs, all_m2, indiv_summary, individual_night, fit_gmm, disp_threshold_km,
     ml_annotated, good_nights, file = rdata_file)
message("Saved individual_night + good_nights to cache/ and ", rdata_file)

## ---- Wind-profile plots for qualifying nights -------------------------------
pb_plots <- utils::txtProgressBar(min = 0, max = max(1, nrow(good_nights)), style = 3)
for (i in seq_len(nrow(good_nights))) {
  night_i <- good_nights[i, ]
  message("\n[", i, "/", nrow(good_nights), "] ", night_i$individual_local_identifier, "  ",
          night_i$night_date, "  (", night_i$displacement_km, " km, ",
          round(night_i$era5_coverage * 100), "% ERA5 coverage)")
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

## ---- Wind-selection summary per individual ----------------------------------
df_annotated <- as.data.frame(st_drop_geometry(ml_annotated))

df_annotated |>
  filter(!is.na(at_best_wind)) |>
  group_by(individual_local_identifier, tag_year, source) |>
  summarise(
    n_fixes          = n(),
    pct_at_best_wind = round(mean(at_best_wind,        na.rm = TRUE) * 100, 1),
    mean_ws_flight   = round(mean(wind_support_flight, na.rm = TRUE), 2),
    mean_cw_flight   = round(mean(crosswind_flight,    na.rm = TRUE), 2),
    mean_spd_flight  = round(mean(wind_speed_flight,   na.rm = TRUE), 2),
    mean_ws_best     = round(mean(best_wind_support,   na.rm = TRUE), 2),
    mean_airspeed    = round(mean(airspeed_flight,     na.rm = TRUE), 2),
    .groups = "drop"
  ) |>
  arrange(desc(pct_at_best_wind)) |>
  print(n = Inf)

## ---- Wind selectivity: multi-night summary ----------------------------------
# Compare wind support at (a) random level, (b) actual flight level, (c) best
# level. Null expectation = mean across all available pressure levels per fix.
# Pull flight segments directly from all solar migration nights (>= 50 km in
# individual_night) rather than find_complete_nights(), which only checks the
# single step straddling 00:00 UTC and drops pre-/post-midnight flights
# (including all 2026 WildCloud barometric nights). Filter to moving steps
# (dist_prev >= min_step_km) so stationary roost fixes don't dilute headings,
# speeds, or flight-level wind support.
ws_lvl_cols <- intersect(paste0("wind_support_", p_levels), names(df_annotated))

mig_fixes <- df_annotated |>
  mutate(night_date = as.Date(as.POSIXct(
    as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
    origin = "1970-01-01", tz = "UTC"
  ))) |>
  inner_join(mig_nights_df |> select(individual_local_identifier, night_date = night),
             by = c("individual_local_identifier", "night_date")) |>
  filter(!is_deploy, !is.na(dist_prev), dist_prev >= min_step_km)

n_mig_nights <- n_distinct(paste(mig_fixes$individual_local_identifier, mig_fixes$night_date))
message("mig_fixes flight segments (>= ", min_step_km, " km): ", nrow(mig_fixes),
        " across ", n_mig_nights, " migration nights (",
        n_distinct(mig_fixes$individual_local_identifier), " moths)")

if (nrow(mig_fixes) > 0) {
  year_pal <- setNames(year_legend$colour, year_legend$tag_year)

  ## Heading distribution during migration flights
  heading_df <- filter(mig_fixes, !is.na(bearing))
  pct_ssw <- mean(heading_df$bearing >= SSW_MIN & heading_df$bearing <= SSW_MAX) * 100
  # 16 compass sectors (22.5 deg wide) are far easier to read than 10 deg needles
  sector_breaks <- seq(0, 360, by = 22.5)
  max_sector_n  <- max(table(cut(heading_df$bearing, breaks = sector_breaks, include.lowest = TRUE)))

  p_heading_rose <- ggplot(heading_df, aes(bearing, fill = factor(tag_year))) +
    annotate("rect", xmin = SSW_MIN, xmax = SSW_MAX, ymin = 0, ymax = max_sector_n + 2,
             fill = "#FDE68A", alpha = 0.35) +
    geom_histogram(breaks = sector_breaks, colour = "white", linewidth = 0.35) +
    geom_vline(xintercept = c(SSW_MIN, SSW_MAX), linetype = "dashed",
               colour = "#92400E", linewidth = 0.6) +
    annotate("text", x = mean(c(SSW_MIN, SSW_MAX)), y = max_sector_n + 1.1,
             label = "Expected autumn\nheading (SSE-WSW)",
             colour = "#78350F", fontface = "bold", size = 3.2, lineheight = 0.95) +
    coord_polar(start = 0) +
    scale_x_continuous(limits = c(0, 360), breaks = seq(0, 315, by = 45),
                       labels = c("N", "NE", "E", "SE", "S", "SW", "W", "NW")) +
    scale_y_continuous(breaks = seq(0, max_sector_n + 2, by = max(1, ceiling(max_sector_n / 4)))) +
    scale_fill_manual(values = year_pal, name = "Year") +
    labs(title    = "Flight directions during migration nights",
         subtitle = sprintf("%d flight segments (>= %d km) across %d nights  |  %.0f%% within expected SSE-WSW autumn sector",
                            nrow(heading_df), min_step_km, n_mig_nights, pct_ssw),
         caption  = "Bar length = number of flight segments per 22.5° compass sector; shaded wedge = expected autumn direction (157.5°-247.5°)",
         x = NULL, y = "Number of flight segments") +
    theme_minimal(base_size = 12) +
    theme(plot.title       = element_text(face = "bold", size = 14),
          plot.subtitle    = element_text(colour = "grey30", size = 10.5),
          plot.caption     = element_text(colour = "grey45", size = 9, hjust = 0),
          axis.text.x      = element_text(face = "bold", size = 11, colour = "grey20"),
          panel.grid.major = element_line(colour = "grey85", linewidth = 0.35),
          panel.grid.minor = element_blank(),
          plot.background  = element_rect(fill = "white", colour = NA))
  print(p_heading_rose)
  save_plot_retry(file.path(out_dir, "migration_heading_rose.pdf"), p_heading_rose, width = 8, height = 7.5)

  ## Flight speed distribution during migration flights
  speed_df <- mig_fixes |>
    filter(!is.na(ground_speed), is.finite(ground_speed), ground_speed >= 0) |>
    mutate(source_label = case_when(
      source == "Movebank Tinyfox"        ~ "2024 — Sigfox (TinyFox)",
      source == "Movebank Nanofox"        ~ "2025 — Sigfox (NanoFox)",
      str_starts(source, "WildCloud")     ~ "2026 — Sigfox (WildCloud)",
      source == "CTT"                     ~ "2026 — Bluetooth (CTT)",
      TRUE                                ~ paste0(tag_year, " — ", source)
    ))
  if (nrow(speed_df) > 0) {
    med_speed    <- median(speed_df$ground_speed)
    # Clip view above 25 m/s (90 km/h) so extreme jump/release-time outliers
    # don't leave half the plot blank; report any clipped points explicitly.
    speed_cap    <- 25
    n_clipped    <- sum(speed_df$ground_speed > speed_cap)
    clipped_vals <- sort(round(speed_df$ground_speed[speed_df$ground_speed > speed_cap], 1))
    speed_pal    <- c(
      "2024 — Sigfox (TinyFox)"   = unname(year_pal["2024"]),
      "2025 — Sigfox (NanoFox)"   = unname(year_pal["2025"]),
      "2026 — Sigfox (WildCloud)" = "#6EE7B7",
      "2026 — Bluetooth (CTT)"    = unname(year_pal["2026"])
    )
    extra_src <- setdiff(unique(speed_df$source_label), names(speed_pal))
    if (length(extra_src)) speed_pal <- c(speed_pal, setNames(rep("grey50", length(extra_src)), extra_src))

    sub_txt <- sprintf("%d flight segments (>= %d km) across %d nights  |  median %.1f m/s (%.0f km/h)%s",
                       nrow(speed_df), min_step_km, n_mig_nights, med_speed, med_speed * 3.6,
                       if (n_clipped > 0) sprintf("  |  %d outlier%s > %.0f m/s (%s m/s) not shown",
                                                  n_clipped, if (n_clipped == 1) "" else "s",
                                                  speed_cap, paste(clipped_vals, collapse = ", ")) else "")
    p_speed_hist <- ggplot(filter(speed_df, ground_speed <= speed_cap),
                           aes(ground_speed, fill = source_label)) +
      geom_histogram(binwidth = 1, boundary = 0, colour = "white", linewidth = 0.35) +
      geom_vline(xintercept = med_speed, linetype = "dashed", colour = "grey15", linewidth = 0.7) +
      geom_vline(xintercept = vmp_use, linetype = "dotted", colour = "#1D4ED8", linewidth = 0.8) +
      annotate("label", x = med_speed - 0.3, y = Inf, vjust = 1.25, hjust = 1,
               label = sprintf("Median\n%.1f m/s\n(%.0f km/h)", med_speed, med_speed * 3.6),
               size = 3, fill = "white", alpha = 0.9, linewidth = 0.2, lineheight = 0.95) +
      annotate("label", x = vmp_use + 0.35, y = Inf, vjust = 1.25, hjust = 0,
               label = sprintf("Still-air flight speed (~%.1f m/s)\nFaster = tailwind assistance", vmp_use),
               size = 3, colour = "#1E3A8A", fill = "#EFF6FF", linewidth = 0.2, lineheight = 0.95) +
      scale_x_continuous(limits = c(0, speed_cap), breaks = seq(0, speed_cap, by = 5),
                         sec.axis = sec_axis(~ . * 3.6, name = "Average ground speed (km/h)",
                                             breaks = seq(0, speed_cap * 3.6, by = 15))) +
      scale_y_continuous(expand = expansion(mult = c(0, 0.28)),
                         breaks = scales::pretty_breaks(5)) +
      scale_fill_manual(values = speed_pal, name = "Tag type") +
      labs(title    = "Ground speed of flight segments on migration nights",
           subtitle = sub_txt,
           caption  = "Average straight-line speed across each moving segment (>= 5 km); low values (< 4 m/s) include resting time during multi-hour gaps.",
           x = "Average ground speed (m/s)", y = "Number of flight segments") +
      theme_minimal(base_size = 12) +
      theme(plot.title       = element_text(face = "bold", size = 14),
            plot.subtitle    = element_text(colour = "grey30", size = 9.8),
            plot.caption     = element_text(colour = "grey45", size = 9, hjust = 0),
            panel.grid.minor = element_blank(),
            legend.position  = "bottom",
            plot.background  = element_rect(fill = "white", colour = NA)) +
      guides(fill = guide_legend(nrow = 2))
    print(p_speed_hist)
    save_plot_retry(file.path(out_dir, "migration_speed_histogram.pdf"), p_speed_hist, width = 9.2, height = 5.8)
  }

  if (length(ws_lvl_cols) > 0) {
    # Terrain-aware null: mask below-ground pressure levels (level > p_floor)
    # using ERA5 surface pressure (era5_sp, Pa -> hPa), matching annotate_era5().
    ws_null_mat <- vapply(ws_lvl_cols, function(cn) as.numeric(mig_fixes[[cn]]),
                          numeric(nrow(mig_fixes)))
    ws_null_mat <- matrix(ws_null_mat, nrow = nrow(mig_fixes), ncol = length(ws_lvl_cols))
    ws_lvls_num <- as.numeric(sub("^wind_support_", "", ws_lvl_cols))
    if ("era5_sp" %in% names(mig_fixes)) {
      sp_hpa <- as.numeric(mig_fixes$era5_sp) / 100
      mlvl   <- if ("matched_pressure_level" %in% names(mig_fixes)) as.numeric(mig_fixes$matched_pressure_level) else rep(NA_real_, nrow(mig_fixes))
      p_floor <- ifelse(is.finite(sp_hpa) & is.finite(mlvl), pmax(sp_hpa, mlvl),
                        ifelse(is.finite(sp_hpa), sp_hpa, NA_real_))
      below_g <- outer(p_floor, ws_lvls_num, function(pf, lv) is.finite(pf) & lv > pf)
      ws_null_mat[below_g] <- NA_real_
    }
    mig_fixes$ws_null <- rowMeans(ws_null_mat, na.rm = TRUE)
    mig_fixes$n_lvls_ag <- rowSums(!is.na(ws_null_mat))

    ws_night <- mig_fixes |>
      filter(!is.na(wind_support_flight)) |>
      group_by(individual_local_identifier, tag_year, night_date) |>
      summarise(
        ws_flight   = mean(wind_support_flight, na.rm = TRUE),
        ws_best     = mean(best_wind_support,   na.rm = TRUE),
        ws_null     = mean(ws_null,             na.rm = TRUE),
        at_best_pct = mean(at_best_wind,        na.rm = TRUE) * 100,
        chance_pct  = mean(ifelse(n_lvls_ag > 0, 100 / n_lvls_ag, NA_real_), na.rm = TRUE),
        n_fixes     = n(),
        .groups     = "drop"
      )

    # Run paired Wilcoxon tests before plotting so p-values can be shown cleanly
    # n = complete pairs only: wilcox.test drops pairs with an NA
    n_night_pairs <- sum(complete.cases(ws_night$ws_flight, ws_night$ws_null))
    wt <- if (n_night_pairs >= 3) {
      wilcox.test(ws_night$ws_flight, ws_night$ws_null, paired = TRUE, alternative = "greater")
    } else NULL
    ws_indiv <- ws_night |>
      group_by(individual_local_identifier) |>
      summarise(ws_flight = mean(ws_flight, na.rm = TRUE),
                ws_null   = mean(ws_null,   na.rm = TRUE), .groups = "drop")
    n_indiv_pairs <- sum(complete.cases(ws_indiv$ws_flight, ws_indiv$ws_null))
    wt_ind <- if (n_indiv_pairs >= 3) {
      wilcox.test(ws_indiv$ws_flight, ws_indiv$ws_null, paired = TRUE, alternative = "greater")
    } else NULL

    lvl_labels <- c("Random altitude\n(above ground)",
                    "Moth's chosen\naltitude",
                    "Best tailwind\navailable aloft")
    # Deterministic per-night horizontal offset shared by lines AND points so
    # every paired line lands directly on its three dots.
    ws_night_idx <- ws_night |>
      arrange(tag_year, individual_local_identifier, night_date) |>
      mutate(night_id = paste(individual_local_identifier, night_date),
             x_off    = seq(-0.10, 0.10, length.out = n()))

    ws_long <- ws_night_idx |>
      select(night_id, individual_local_identifier, tag_year, night_date, x_off,
             !!lvl_labels[1] := ws_null,
             !!lvl_labels[2] := ws_flight,
             !!lvl_labels[3] := ws_best) |>
      pivot_longer(all_of(lvl_labels), names_to = "level", values_to = "ws_ms") |>
      mutate(level = factor(level, levels = lvl_labels),
             x_pos = as.numeric(level) + x_off)

    y_rng <- range(ws_long$ws_ms, na.rm = TRUE)
    p_ws_comp <- ggplot(ws_long, aes(x = as.numeric(level), y = ws_ms)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = Inf,
               fill = "#ECFDF5", alpha = 0.45) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = 0,
               fill = "#FEF2F2", alpha = 0.45) +
      geom_hline(yintercept = 0, linetype = "dashed", colour = "grey35", linewidth = 0.6) +
      geom_boxplot(aes(group = level, fill = level), alpha = 0.55, width = 0.42,
                   outlier.shape = NA, colour = "grey25") +
      geom_line(aes(x = x_pos, group = night_id), colour = "grey55", linewidth = 0.45, alpha = 0.75) +
      geom_point(aes(x = x_pos, colour = factor(tag_year)), size = 2.6, alpha = 0.9) +
      annotate("text", x = 0.52, y = max(y_rng[2] * 0.97, 2),
               label = "+ Tailwind (helps flight)", hjust = 0, vjust = 1,
               colour = "#065F46", fontface = "bold", size = 3.3) +
      annotate("text", x = 3.48, y = min(y_rng[1] * 0.97, -2),
               label = "- Headwind (opposes flight)", hjust = 1, vjust = 0,
               colour = "#991B1B", fontface = "bold", size = 3.3) +
      scale_x_continuous(breaks = 1:3, labels = lvl_labels, limits = c(0.45, 3.55)) +
      scale_fill_manual(values = c("grey78", "#F59E0B", "#10B981"), guide = "none") +
      scale_colour_manual(values = year_pal, name = "Year") +
      labs(title    = "Tailwind experienced vs. available aloft",
           subtitle = "Each grey line links one night across all three altitude scenarios",
           x = NULL, y = "Mean nightly wind support (m/s)") +
      theme_minimal(base_size = 12) +
      theme(plot.title         = element_text(face = "bold", size = 12.5),
            plot.subtitle      = element_text(colour = "grey35", size = 9.5),
            panel.grid.major.x = element_blank(),
            panel.grid.minor   = element_blank(),
            legend.position    = "bottom",
            plot.background    = element_rect(fill = "white", colour = NA))

    # % of fixes at the optimal pressure level vs terrain-aware chance
    # Aggregate per individual so multiple nights do not stack past 100%.
    at_best_indiv <- mig_fixes |>
      filter(!is.na(at_best_wind)) |>
      group_by(individual_local_identifier, tag_year) |>
      summarise(
        n_best      = sum(at_best_wind, na.rm = TRUE),
        n_fixes     = n(),
        n_nights    = n_distinct(night_date),
        at_best_pct = mean(at_best_wind, na.rm = TRUE) * 100,
        .groups     = "drop"
      ) |>
      mutate(
        short_id  = paste0(sub("^Ach_atr_\\d{4}_", "", individual_local_identifier),
                           " (", tag_year, ")"),
        bar_label = sprintf("%.0f%% (%d/%d fix%s)",
                            at_best_pct, n_best, n_fixes, if_else(n_fixes == 1, "", "es"))
      )

    if (nrow(at_best_indiv) > 0) {
      chance_pct <- mean(ws_night$chance_pct, na.rm = TRUE)
      if (!is.finite(chance_pct)) chance_pct <- 100 / length(p_levels)
      p_at_best <- ggplot(at_best_indiv,
                          aes(reorder(short_id, at_best_pct), at_best_pct,
                              fill = factor(tag_year))) +
        geom_vline(xintercept = 0, colour = "grey85") +
        geom_col(alpha = 0.85, width = 0.68) +
        geom_text(aes(label = bar_label), hjust = -0.08, size = 2.9, colour = "grey20") +
        geom_hline(yintercept = chance_pct, linetype = "dashed", colour = "grey35", linewidth = 0.6) +
        annotate("label", x = nrow(at_best_indiv) + 1.0, y = chance_pct,
                 label = sprintf("Random chance (%.0f%%)", chance_pct),
                 hjust = 0, vjust = 0.5, colour = "grey25", fill = "white",
                 linewidth = 0.2, size = 3.0) +
        scale_fill_manual(values = year_pal, guide = "none") +
        scale_x_discrete(expand = expansion(add = c(0.6, 1.6))) +
        scale_y_continuous(limits = c(0, 128), breaks = seq(0, 100, by = 25),
                           labels = \(x) paste0(x, "%"),
                           expand = expansion(mult = c(0, 0.02))) +
        coord_flip(clip = "off") +
        labs(title    = "Time spent at the single best wind altitude",
             subtitle = "Share of migration-night flight segments matching the best tailwind level",
             x = NULL, y = "% of flight segments at best altitude") +
        theme_minimal(base_size = 11.5) +
        theme(plot.title         = element_text(face = "bold", size = 12.5),
              plot.subtitle      = element_text(colour = "grey35", size = 9.5),
              axis.text.y        = element_text(size = 8.5),
              panel.grid.major.y = element_blank(),
              panel.grid.minor   = element_blank(),
              plot.margin        = margin(12, 16, 6, 6),
              plot.background    = element_rect(fill = "white", colour = NA))

      stat_txt <- if (!is.null(wt)) {
        sprintf("Paired Wilcoxon test (chosen > random): p = %.2f across %d nights (%d moths)",
                wt$p.value, n_night_pairs, n_distinct(ws_night$individual_local_identifier))
      } else {
        sprintf("%d nights across %d moths", nrow(ws_night), n_distinct(ws_night$individual_local_identifier))
      }
      p_selectivity <- (p_ws_comp | p_at_best) +
        plot_layout(widths = c(1.25, 1), guides = "collect") +
        plot_annotation(
          title      = "Do migrating Death's-head hawkmoths choose altitudes with better tailwinds?",
          subtitle   = paste0(stat_txt, "  |  2024-2026 barometric Sigfox tags (CTT lacks pressure)"),
          tag_levels = "A",
          theme = theme(plot.title      = element_text(face = "bold", size = 14.5),
                        plot.subtitle   = element_text(colour = "grey30", size = 10.2),
                        legend.position = "bottom",
                        plot.background = element_rect(fill = "white", colour = NA))
        )
    } else {
      message("at_best_wind all NA (no flight pressure recorded) — saving panel A only")
      p_selectivity <- p_ws_comp
    }
    print(p_selectivity)
    save_plot_retry(file.path(out_dir, "wind_selectivity_summary.pdf"), p_selectivity,
                    width = 14.5, height = 8.0)

    # Is observed wind support greater than random?
    # Report both night-level and individual-mean paired tests (avoids pseudoreplication).
    if (!is.null(wt)) {
      message(sprintf("Wilcoxon signed-rank (nights, observed > random): V = %.0f, p = %.4f, n = %d nights",
                      wt$statistic, wt$p.value, n_night_pairs))
    }
    if (!is.null(wt_ind)) {
      message(sprintf("Wilcoxon signed-rank (individuals, observed > random): V = %.0f, p = %.4f, n = %d individuals",
                      wt_ind$statistic, wt_ind$p.value, n_indiv_pairs))
    }
  }
}
