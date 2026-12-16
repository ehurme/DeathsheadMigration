# =============================================================================
# moth_ALAN_migration.R
#
# Extract the artificial-light-at-night (ALAN) exposure moths experience
# during their migration flights, by interpolating each migration-night
# track across the monthly VIIRS avg_rad geotiffs, and compare it against
# random-bearing "available" segments rotated around the same departure
# point (same start location + same step distances, random heading) to
# test whether moths select for/against lit areas during migration.
# =============================================================================

library(tidyverse)
library(move2)
library(sf)
library(terra)
library(tidyterra)
library(lubridate)
library(geosphere)
library(rnaturalearth)
library(amt)

set.seed(42)

# min_displacement_km, solar_night(), save_plot_retry()
source("R/shared.R")

## ---- Config ------------------------------------------------------------
# Relative to the repo root: run with the working directory there
dropbox_moths <- "../../../Dropbox/MPI/Moths"
alan_dir  <- file.path(dropbox_moths, "Data/ALAN")
out_dir   <- file.path(dropbox_moths, "Plots/ALAN/")
cache_dir <- "cache"
if (!dir.exists(out_dir))   dir.create(out_dir,   recursive = TRUE)
if (!dir.exists(cache_dir)) dir.create(cache_dir, recursive = TRUE)

step_m              <- 250  # interpolation spacing along track (~1 VIIRS pixel)
n_random             <- 25   # random-bearing replicate paths per migration night
dark_threshold       <- 0.5  # nW/cm2/sr "lit" cutoff (Falchi-style; adjust as needed)
map_n_random         <- 5    # random replicates/night kept for mapping (visual clutter control)
map_buffer_deg       <- 0.3  # bbox buffer around plotted paths

# iSSF (integrated step-selection function) simulation arm -----------------
n_control_issf <- 20         # available/control steps per used step (Fortin et al. 2005: ~10-20)
n_sim_issf     <- 25         # simulated replicate paths per night, per tentative-distribution variant
issf_crs       <- "EPSG:3035" # ETRS89-LAEA Europe: planar CRS for step lengths/turn angles/kernel sim

## ---- 0. Load movement data ----------------------------------------------
load(file.path(dropbox_moths, "Data/movebank/moths24_25_move2_20260710.robj"))
ml_df <- ml |> sf::st_drop_geometry() |> tibble::as_tibble() |>
  dplyr::filter(!is.na(lon), !is.na(lat)) |>
  mutate(night = solar_night(timestamp, lon))

## ---- 1. ALAN raster catalogue (monthly VIIRS composites) ----------------
alan_files <- list.files(alan_dir, pattern = "^VIIRS_avg_rad_Europe_.*\\.tif$",
                         full.names = TRUE)
alan_catalog <- tibble(
  file = alan_files,
  date = as.Date(str_extract(basename(alan_files), "\\d{4}-\\d{2}-\\d{2}"))
) |> arrange(date)

alan_rasters <- setNames(lapply(alan_catalog$file, terra::rast), alan_catalog$file)

message(nrow(alan_catalog), " ALAN geotiffs found: ",
        format(min(alan_catalog$date)), " to ", format(max(alan_catalog$date)))

nearest_alan_idx <- function(dates) {
  vapply(dates, function(d) which.min(abs(as.numeric(d - alan_catalog$date))),
        integer(1))
}

# Land mask: random rotations can swing a coastal path out to sea, where
# VIIRS reads ~0 and would count as "dark but available". Points off land are
# NA for real, random and simulated paths alike, so only land is compared.
land_vect <- terra::vect(ne_countries(scale = "medium", returnclass = "sf")["geometry"])

# Batched extraction: group points by nearest ALAN file, one terra::extract()
# call per file rather than per point.
extract_alan <- function(lon, lat, timestamp) {
  idx <- nearest_alan_idx(as.Date(timestamp))
  out <- rep(NA_real_, length(lon))
  pts_all <- terra::vect(data.frame(x = lon, y = lat), geom = c("x", "y"), crs = "EPSG:4326")
  on_land <- terra::is.related(pts_all, land_vect, "intersects")
  for (i in sort(unique(idx))) {
    sel <- which(idx == i)
    r   <- alan_rasters[[alan_catalog$file[i]]]
    out[sel] <- terra::extract(r, pts_all[sel], ID = FALSE)[[1]]
  }
  out[!on_land] <- NA_real_
  out
}

## ---- 2. Identify migration-night segments (same rule as moth_move2.R) ---
# Nightly distance = Haversine from the last fix of the previous night (when
# consecutive) to the last fix of this night, else first -> last fix of this
# night. The reference point (ref_*) starts the night's flight path below.
migration_nights <- ml_df |>
  arrange(individual_local_identifier, timestamp) |>
  group_by(individual_local_identifier, night) |>
  summarise(
    n_fixes   = n(),
    lon_start = first(lon), lat_start = first(lat), t_start = first(timestamp),
    lon_end   = last(lon),  lat_end   = last(lat),  t_end   = last(timestamp),
    .groups = "drop_last"
  ) |>
  arrange(night, .by_group = TRUE) |>
  mutate(
    is_consec       = !is.na(lag(night)) & as.integer(night - lag(night)) == 1L,
    ref_lon         = if_else(is_consec, lag(lon_end), lon_start),
    ref_lat         = if_else(is_consec, lag(lat_end), lat_start),
    ref_time        = if_else(is_consec, lag(t_end),   t_start),
    nightly_disp_km = distHaversine(cbind(ref_lon, ref_lat), cbind(lon_end, lat_end)) / 1000
  ) |>
  ungroup() |>
  # a path needs two points: the previous night's end counts as one
  dplyr::filter(nightly_disp_km >= min_displacement_km, is_consec | n_fixes >= 2) |>
  mutate(segment_id = row_number())

message(nrow(migration_nights), " migration-night segment(s) across ",
        length(unique(migration_nights$individual_local_identifier)), " individual(s)")

## ---- 3. Great-circle track interpolation --------------------------------
# Interpolates between consecutive fixes at ~step_m spacing; point
# timestamps are linearly interpolated (for raster-date matching only).
interpolate_path <- function(lon, lat, timestamp, step_m = 250) {
  o   <- order(timestamp)
  lon <- lon[o]; lat <- lat[o]; timestamp <- timestamp[o]
  n   <- length(lon)
  if (n < 2) return(NULL)

  segs <- lapply(seq_len(n - 1), function(i) {
    p1  <- c(lon[i],   lat[i])
    p2  <- c(lon[i+1], lat[i+1])
    d_m <- geosphere::distGeo(p1, p2)
    if (!is.finite(d_m) || d_m < 1) {
      return(tibble(lon = p1[1], lat = p1[2], timestamp = timestamp[i]))
    }
    n_int <- max(1, ceiling(d_m / step_m))
    pts   <- geosphere::gcIntermediate(p1, p2, n = n_int, addStartEnd = TRUE, sp = FALSE)
    frac  <- seq(0, 1, length.out = nrow(pts))
    tibble(
      lon       = pts[, 1],
      lat       = pts[, 2],
      timestamp = timestamp[i] +
        frac * as.numeric(difftime(timestamp[i + 1], timestamp[i], units = "secs"))
    ) |> slice(-n())   # drop last point; re-added as first point of next segment
  })

  bind_rows(segs, tibble(lon = lon[n], lat = lat[n], timestamp = timestamp[n]))
}

## ---- 4. Per-track ALAN summary helper -----------------------------------
summarise_alan <- function(vals, path_km) {
  tibble(
    n_points    = length(vals),
    n_valid     = sum(!is.na(vals)),
    mean_alan   = mean(vals, na.rm = TRUE),
    median_alan = median(vals, na.rm = TRUE),
    sd_alan     = sd(vals, na.rm = TRUE),
    max_alan    = suppressWarnings(max(vals, na.rm = TRUE)),
    pct_lit     = mean(vals >= dark_threshold, na.rm = TRUE) * 100,
    path_km     = path_km
  )
}

## ---- 5. Extract ALAN along real tracks + random-bearing replicates ------
# Random replicates rotate the whole fix sequence rigidly around the fixed
# departure point (same step distances from the start, random heading) —
# a "similar area" null model: same region, same flight effort, random
# direction — used to test ALAN selection/avoidance against real headings.
real_results   <- vector("list", nrow(migration_nights))
random_results <- vector("list", nrow(migration_nights) * n_random)
real_paths     <- vector("list", nrow(migration_nights))
random_paths   <- vector("list", nrow(migration_nights) * map_n_random)
# Raw per-point ALAN values (every interpolated point, every replicate) —
# kept un-averaged so the full observed vs. available distributions can be
# compared directly instead of collapsing each track/night to one number.
real_points_l   <- vector("list", nrow(migration_nights))
random_points_l <- vector("list", nrow(migration_nights) * n_random)
r_i   <- 1L
rp_i  <- 1L
rpt_i <- 1L

pb <- utils::txtProgressBar(min = 0, max = nrow(migration_nights), style = 3)
for (i in seq_len(nrow(migration_nights))) {
  seg <- migration_nights[i, ]
  fixes <- ml_df |>
    dplyr::filter(individual_local_identifier == seg$individual_local_identifier,
                  night == seg$night) |>
    select(lon, lat, timestamp) |>
    bind_rows(tibble(lon = seg$ref_lon, lat = seg$ref_lat, timestamp = seg$ref_time)) |>
    distinct(timestamp, .keep_all = TRUE) |>   # ref point is the first fix on non-consecutive nights
    arrange(timestamp)

  path_km_real <- sum(geosphere::distGeo(
    cbind(fixes$lon[-nrow(fixes)], fixes$lat[-nrow(fixes)]),
    cbind(fixes$lon[-1],           fixes$lat[-1])
  )) / 1000

  interp_real <- interpolate_path(fixes$lon, fixes$lat, fixes$timestamp, step_m)
  vals_real   <- extract_alan(interp_real$lon, interp_real$lat, interp_real$timestamp)

  real_results[[i]] <- bind_cols(
    seg |> dplyr::select(individual_local_identifier, night, segment_id, nightly_disp_km, n_fixes),
    summarise_alan(vals_real, path_km_real)
  )

  real_paths[[i]] <- interp_real |>
    mutate(individual_local_identifier = seg$individual_local_identifier,
          night = seg$night, segment_id = seg$segment_id)

  real_points_l[[i]] <- tibble(
    individual_local_identifier = seg$individual_local_identifier,
    night = seg$night, segment_id = seg$segment_id,
    used = 1L, replicate = NA_integer_, alan = vals_real
  )

  # ---- random-bearing rotated replicates ----
  start_lon <- fixes$lon[1]; start_lat <- fixes$lat[1]
  b0 <- geosphere::bearing(cbind(start_lon, start_lat), cbind(fixes$lon[-1], fixes$lat[-1]))
  d0 <- geosphere::distGeo(cbind(start_lon, start_lat), cbind(fixes$lon[-1], fixes$lat[-1]))

  for (r in seq_len(n_random)) {
    ang     <- stats::runif(1, 0, 360)
    rot_pts <- geosphere::destPoint(cbind(start_lon, start_lat), (b0 + ang) %% 360, d0)

    rand_lon <- c(start_lon, rot_pts[, 1])
    rand_lat <- c(start_lat, rot_pts[, 2])

    interp_rand <- interpolate_path(rand_lon, rand_lat, fixes$timestamp, step_m)
    vals_rand   <- extract_alan(interp_rand$lon, interp_rand$lat, interp_rand$timestamp)

    random_results[[r_i]] <- bind_cols(
      seg |> dplyr::select(individual_local_identifier, night, segment_id, nightly_disp_km, n_fixes),
      tibble(replicate = r),
      summarise_alan(vals_rand, path_km_real)
    )
    r_i <- r_i + 1L

    random_points_l[[rpt_i]] <- tibble(
      individual_local_identifier = seg$individual_local_identifier,
      night = seg$night, segment_id = seg$segment_id,
      used = 0L, replicate = r, alan = vals_rand
    )
    rpt_i <- rpt_i + 1L

    if (r <= map_n_random) {
      random_paths[[rp_i]] <- interp_rand |>
        mutate(individual_local_identifier = seg$individual_local_identifier,
              night = seg$night, segment_id = seg$segment_id, replicate = r)
      rp_i <- rp_i + 1L
    }
  }
  utils::setTxtProgressBar(pb, i)
}
close(pb)

real_summary   <- bind_rows(real_results)
random_summary <- bind_rows(random_results)
real_paths     <- bind_rows(real_paths)
random_paths   <- bind_rows(random_paths)
point_level    <- bind_rows(bind_rows(real_points_l), bind_rows(random_points_l)) |>
  dplyr::filter(!is.na(alan)) |>
  mutate(used_f = factor(used, levels = c(0, 1), labels = c("random", "observed")))

saveRDS(real_summary,   file.path(cache_dir, "alan_migration_real.rds"))
saveRDS(random_summary, file.path(cache_dir, "alan_migration_random.rds"))
saveRDS(real_paths,     file.path(cache_dir, "alan_migration_real_paths.rds"))
saveRDS(random_paths,   file.path(cache_dir, "alan_migration_random_paths.rds"))
saveRDS(point_level,    file.path(cache_dir, "alan_point_level.rds"))
write_csv(point_level,  file.path(cache_dir, "alan_point_level.csv"))

## ---- 6. Full-distribution comparison + model ------------------------------
# Per-night/per-replicate averaging (mean-of-25-random-means per night) washes
# out the patchy, zero-inflated, right-skewed shape of the light field before
# it's ever compared. Instead pool every interpolated point from every real
# track ("observed") and every random-bearing replicate ("random/available")
# and compare the FULL sets directly.
message("\nObserved points: ", sum(point_level$used == 1),
        "  |  Random/available points: ", sum(point_level$used == 0),
        "  (", n_random, " replicates x ", nrow(migration_nights), " nights)")

# Model-free checks on the pooled, un-averaged distributions
wt_full <- wilcox.test(alan ~ used, data = point_level)
ks_full <- ks.test(point_level$alan[point_level$used == 1],
                   point_level$alan[point_level$used == 0])
message(sprintf("Mann-Whitney U (pooled points, observed vs random): W = %.0f, p = %.4g",
               wt_full$statistic, wt_full$p.value))
message(sprintf("Kolmogorov-Smirnov (distribution shape, observed vs random): D = %.4f, p = %.4g",
               ks_full$statistic, ks_full$p.value))

# Lognormal LMM on log1p(ALAN): VIIRS avg_rad is non-negative and strongly
# right-skewed, but empirically has ~no exact zeros in this dataset (checked:
# zero fraction == 0), so a Tweedie's zero-mass handling buys nothing here
# while costing orders of magnitude more fit time. log1p linearises the skew;
# the random intercept per migration-night segment absorbs the
# pseudo-replication from points 250 m apart along the same track being far
# from independent draws (points nest within segment_id, not within-model
# assumed-independent rows).
library(lme4)
m_alan <- lmer(log1p(alan) ~ used_f + (1 | segment_id), data = point_level)
print(summary(m_alan))

fx <- fixef(m_alan)["used_fobserved"]
ci <- confint(m_alan, parm = "used_fobserved", method = "Wald")
z  <- summary(m_alan)$coefficients["used_fobserved", "t value"]
p  <- 2 * pnorm(abs(z), lower.tail = FALSE)
message(sprintf(
  "\nLMM: observed tracks carry %.1f%% %s ALAN than random-bearing available tracks (95%% CI %.1f%% to %.1f%%; z = %.2f, p = %.3g)",
  (exp(fx) - 1) * 100, if (fx >= 0) "more" else "less",
  (exp(ci[1]) - 1) * 100, (exp(ci[2]) - 1) * 100, z, p
))

saveRDS(m_alan, file.path(cache_dir, "alan_lmm_model.rds"))

## ---- 7. Plots --------------------------------------------------------------
# Full pooled distributions (every point, no averaging) — the primary
# observed-vs-random comparison plot.
p_alan_dist <- ggplot(point_level, aes(log1p(alan), fill = used_f)) +
  geom_density(alpha = 0.45, col = NA) +
  geom_vline(xintercept = log1p(dark_threshold), linetype = "dashed", col = "grey30") +
  scale_fill_manual(values = c(random = "grey60", observed = "#E69F00"),
                    name = NULL, labels = c(random = "Random (available)", observed = "Observed")) +
  labs(
    title    = expression(italic("Acherontia atropos") ~ "— ALAN encountered: observed vs. random"),
    subtitle = sprintf("%s pts observed, %s pts random (%d replicates x %d nights) | Mann-Whitney p = %.3g, KS p = %.3g",
                       format(sum(point_level$used == 1), big.mark = ","),
                       format(sum(point_level$used == 0), big.mark = ","),
                       n_random, nrow(migration_nights), wt_full$p.value, ks_full$p.value),
    x = "log1p(ALAN, nW/cm2/sr)", y = "Density"
  ) +
  theme_bw(base_size = 12)
print(p_alan_dist)
save_plot_retry(file.path(out_dir, "alan_distribution_full.pdf"), p_alan_dist, width = 8, height = 6)

p_alan_hist <- ggplot(real_summary, aes(mean_alan)) +
  geom_histogram(bins = 30, fill = "#4C72B0", col = "white", linewidth = 0.2) +
  geom_vline(xintercept = dark_threshold, linetype = "dashed", col = "grey30") +
  labs(
    title = "Distribution of mean ALAN experienced per migration night",
    x = "Mean ALAN (nW/cm2/sr)", y = "Migration-night segments"
  ) +
  theme_bw(base_size = 12)
print(p_alan_hist)
save_plot_retry(file.path(out_dir, "alan_night_histogram.pdf"), p_alan_hist, width = 7, height = 5)

message("\nSaved: ", file.path(out_dir, "alan_distribution_full.pdf"))
message("Saved: ", file.path(out_dir, "alan_night_histogram.pdf"))
message("Cached: ", file.path(cache_dir, "alan_migration_real.rds"),
        ", ", file.path(cache_dir, "alan_point_level.rds"))

## ---- 8. Map summary: used vs. random segments over ALAN ------------------
world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")

# One representative background raster — the ALAN file nearest the modal
# migration-night date (VIIRS composites move little month-to-month, so any
# closely-dated file is representative for an overview map).
bg_idx    <- nearest_alan_idx(as.Date(real_paths$timestamp))
bg_file   <- alan_catalog$file[as.integer(names(sort(table(bg_idx), decreasing = TRUE))[1])]
r_overview_full <- alan_rasters[[bg_file]]

all_map_pts <- bind_rows(real_paths |> dplyr::select(lon, lat),
                         random_paths |> dplyr::select(lon, lat))
xlim_map <- range(all_map_pts$lon, na.rm = TRUE) + c(-map_buffer_deg, map_buffer_deg)
ylim_map <- range(all_map_pts$lat, na.rm = TRUE) + c(-map_buffer_deg, map_buffer_deg)

r_overview <- terra::crop(r_overview_full,
                          terra::ext(xlim_map[1], xlim_map[2], ylim_map[1], ylim_map[2]))
r_overview_log <- terra::app(r_overview, function(x) log1p(x))
names(r_overview_log) <- "log_alan"

p_map_overview <- ggplot() +
  tidyterra::geom_spatraster(data = r_overview_log) +
  scale_fill_viridis_c(option = "inferno", name = "log1p(ALAN)\nnW/cm2/sr",
                       na.value = NA) +
  geom_sf(data = world, fill = NA, col = "grey60", linewidth = 0.3) +
  geom_path(data = random_paths,
           aes(lon, lat, group = paste(individual_local_identifier, night, replicate)),
           col = "white", alpha = 0.3, linewidth = 0.3) +
  geom_path(data = real_paths,
           aes(lon, lat, col = individual_local_identifier,
              group = paste(individual_local_identifier, night)),
           linewidth = 0.9) +
  geom_point(data = real_paths |> group_by(individual_local_identifier, night) |> slice(1),
            aes(lon, lat), col = "#4DAF4A", size = 1.8) +
  coord_sf(xlim = xlim_map, ylim = ylim_map, expand = FALSE) +
  scale_color_viridis_d(name = "Individual", option = "turbo") +
  labs(
    title    = expression(italic("Acherontia atropos") ~ "— migration segments over ALAN"),
    subtitle = sprintf("%d used (coloured) vs. %d random-bearing available segments (white, %d/night) | background: %s",
                       nrow(real_summary), nrow(random_paths |> distinct(individual_local_identifier, night, replicate)),
                       map_n_random, basename(bg_file)),
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background  = element_rect(fill = "grey5", color = "grey5"),
    panel.background = element_rect(fill = "grey5", color = NA),
    panel.grid       = element_line(colour = "grey20"),
    axis.text        = element_text(color = "grey70"),
    axis.title       = element_text(color = "grey70"),
    plot.title       = element_text(color = "white"),
    plot.subtitle    = element_text(color = "grey70", size = 8),
    legend.text      = element_text(color = "grey70"),
    legend.title     = element_text(color = "grey70")
  )
print(p_map_overview)
save_plot_retry(file.path(out_dir, "alan_map_overview.pdf"), p_map_overview, width = 10, height = 8)
message("Saved: ", file.path(out_dir, "alan_map_overview.pdf"))

## ---- 9. Per-night small multiples: used vs. random, tight crop -----------
night_keys <- real_paths |> distinct(individual_local_identifier, night, segment_id)

night_panels <- lapply(seq_len(nrow(night_keys)), function(i) {
  nk        <- night_keys[i, ]
  real_i    <- real_paths   |> semi_join(nk, by = c("individual_local_identifier", "night", "segment_id"))
  random_i  <- random_paths |> semi_join(nk, by = c("individual_local_identifier", "night", "segment_id"))
  pts_i     <- bind_rows(real_i |> dplyr::select(lon, lat), random_i |> dplyr::select(lon, lat))

  xlim_i <- range(pts_i$lon, na.rm = TRUE) + c(-map_buffer_deg, map_buffer_deg)
  ylim_i <- range(pts_i$lat, na.rm = TRUE) + c(-map_buffer_deg, map_buffer_deg)

  idx_i <- nearest_alan_idx(nk$night)
  r_i   <- terra::crop(alan_rasters[[alan_catalog$file[idx_i]]],
                       terra::ext(xlim_i[1], xlim_i[2], ylim_i[1], ylim_i[2]))
  r_i_log <- terra::app(r_i, function(x) log1p(x))
  names(r_i_log) <- "log_alan"

  ggplot() +
    tidyterra::geom_spatraster(data = r_i_log) +
    scale_fill_viridis_c(option = "inferno", guide = "none") +
    geom_path(data = random_i, aes(lon, lat, group = replicate),
             col = "white", alpha = 0.4, linewidth = 0.3) +
    geom_path(data = real_i, aes(lon, lat), col = "#00BFFF", linewidth = 0.9) +
    geom_point(data = real_i |> slice(1), aes(lon, lat), col = "#4DAF4A", size = 1.5) +
    coord_sf(xlim = xlim_i, ylim = ylim_i, expand = FALSE) +
    labs(title = sprintf("%s\n%s", nk$individual_local_identifier, format(nk$night)),
        x = NULL, y = NULL) +
    theme_minimal(base_size = 7) +
    theme(
      plot.background  = element_rect(fill = "grey5", color = "grey5"),
      panel.background = element_rect(fill = "grey5", color = NA),
      panel.grid       = element_blank(),
      axis.text        = element_text(color = "grey60", size = 5),
      plot.title       = element_text(color = "white", size = 7)
    )
})

library(cowplot)
p_map_grid <- cowplot::plot_grid(plotlist = night_panels, ncol = 4)
print(p_map_grid)
save_plot_retry(file.path(out_dir, "alan_map_per_night.pdf"), p_map_grid,
      width = 16, height = ceiling(length(night_panels) / 4) * 4, limitsize = FALSE)
message("Saved: ", file.path(out_dir, "alan_map_per_night.pdf"))

# =============================================================================
# iSSF simulation arm
#
# The random-bearing rotation above (section 5) is a whole-path "same effort,
# random direction" null model. It doesn't say how *strongly* moths select
# for/against lit areas, and its "alternative path" is a rigid copy of the
# real path shape, not built from real step-by-step movement capability.
#
# This adds a proper integrated step-selection function (iSSF): ALAN is
# fitted as a movement covariate in a conditional logistic regression of
# used vs. available steps (Fortin et al. 2005; Avgar, Potts, Lewis & Boyce
# 2016 MEE; Signer, Fieberg & Avgar 2019 amt, Ecology & Evolution; Fieberg
# et al. 2021 J Anim Ecol), then migration paths are simulated from the
# fitted, ALAN-aware redistribution kernel (Signer et al. 2024 MEE,
# "Simulating animal space use from fitted iSSF") departing from each real
# migration night's own departure point.
#
# Two tentative step-length/turn-angle distributions are fit and carried all
# the way through as parallel variants, to check whether the ALAN selection
# coefficient is sensitive to that choice (it shouldn't be much, per Avgar
# 2016's two-stage estimator logic):
#   - "fitted"    gamma step length + von Mises turn angle (amt/Avgar default)
#   - "empirical" bootstrap-resampled real step lengths/turn angles (no
#                 distributional assumption)
# Both are pooled across ALL individuals/nights (not per-individual) — most
# migration nights only have 5-20 fixes, too few to fit or resample from
# alone.
#
# amt's exact argument names have drifted across versions; this pipeline is
# grounded in the papers/vignettes above but hasn't been run against a local
# amt install (none available in this environment) — check `?amt::<fn>`
# against the installed version if something doesn't line up.
# =============================================================================

## ---- 10. Build steps table from real migration-night tracks (amt) --------
# amt needs planar (metre) coordinates for step lengths/turn angles/kernel
# simulation; EPSG:3035 (ETRS89-LAEA Europe) matches the VIIRS "Europe"
# study extent. Simulated-path coordinates are reprojected back to lon/lat
# before reusing the existing lon/lat extract_alan()/interpolate_path().
issf_fixes <- ml_df |>
  inner_join(migration_nights |> dplyr::select(individual_local_identifier, night, segment_id),
             by = c("individual_local_identifier", "night")) |>
  arrange(individual_local_identifier, night, timestamp) |>
  mutate(burst_ = paste(individual_local_identifier, night))

trk_wgs84 <- amt::make_track(issf_fixes, .x = lon, .y = lat, .t = timestamp,
                              id = individual_local_identifier, all_cols = TRUE, crs = 4326)
trk_issf  <- amt::transform_coords(trk_wgs84, crs_to = issf_crs)

# steps_by_burst() splits on the burst_ column so steps are never computed
# across a night boundary or a tracking gap; keep_cols = "start" carries
# segment_id/night through onto each step.
steps_real <- trk_issf |>
  amt::steps_by_burst(keep_cols = "start") |>
  dplyr::filter(!is.na(ta_), !is.na(sl_), sl_ > 0)

message("\niSSF: ", nrow(steps_real), " real steps across ",
        length(unique(steps_real$burst_)), " migration-night burst(s)")

## ---- 11. Pool steps; two tentative-distribution variants -----------------
pool_sl <- steps_real$sl_
pool_ta <- steps_real$ta_

sl_distr_fit <- amt::fit_distr(pool_sl, "gamma")
ta_distr_fit <- amt::fit_distr(pool_ta, "vonmises")

steps_avail_fit <- amt::random_steps(steps_real, n_control = n_control_issf,
                                      sl_distr = sl_distr_fit, ta_distr = ta_distr_fit)

# Empirical bootstrap: resample real (pooled) step lengths/turn angles with
# replacement and hand them to random_steps() directly via rand_sl/rand_ta,
# bypassing the fitted sl_distr_fit/ta_distr_fit above entirely.
n_draw      <- n_control_issf * nrow(steps_real)
rand_sl_emp <- sample(pool_sl, n_draw, replace = TRUE)
rand_ta_emp <- sample(pool_ta, n_draw, replace = TRUE)

steps_avail_emp <- amt::random_steps(steps_real, n_control = n_control_issf,
                                      rand_sl = rand_sl_emp, rand_ta = rand_ta_emp)

## ---- 12. ALAN covariate + fit both iSSF models ----------------------------
# Adds log1p ALAN at the step *end* point (the covariate the moth is
# "choosing" by taking that step) plus the movement covariates (sl_,
# log_sl_, cos_ta_) that let fit_issf()/redistribution_kernel() update the
# tentative step-length/turn-angle distribution into a selection-informed
# movement kernel (Avgar et al. 2016).
add_alan_covariate <- function(steps_tbl) {
  end_ll <- sf::st_as_sf(steps_tbl, coords = c("x2_", "y2_"), crs = issf_crs) |>
    sf::st_transform(4326) |>
    sf::st_coordinates()
  steps_tbl |>
    mutate(
      lon2_      = end_ll[, 1],
      lat2_      = end_ll[, 2],
      alan_end   = extract_alan(lon2_, lat2_, t2_),
      log1p_alan = log1p(alan_end),
      log_sl_    = log(sl_),
      cos_ta_    = cos(ta_)
    )
}

steps_avail_fit <- add_alan_covariate(steps_avail_fit)
steps_avail_emp <- add_alan_covariate(steps_avail_emp)

issf_formula <- case_ ~ log1p_alan + sl_ + log_sl_ + cos_ta_ + strata(step_id_)
m_issf_fit <- amt::fit_issf(steps_avail_fit, issf_formula, model = TRUE)
m_issf_emp <- amt::fit_issf(steps_avail_emp, issf_formula, model = TRUE)

# Robustness check the user asked for: the ALAN selection coefficient should
# be broadly consistent regardless of which tentative distribution generated
# the available steps. If it isn't, that choice is doing more work than it
# should and results should be reported cautiously.
issf_coef <- function(m, label) {
  s <- summary(m$model)$coefficients
  tibble(variant  = label,
         estimate = s["log1p_alan", "coef"],
         se       = s["log1p_alan", "se(coef)"],
         z        = s["log1p_alan", "z"],
         p        = s["log1p_alan", "Pr(>|z|)"])
}
issf_alan_coefs <- bind_rows(
  issf_coef(m_issf_fit, "fitted_gamma_vonmises"),
  issf_coef(m_issf_emp, "empirical_bootstrap")
)
message("\niSSF ALAN selection coefficient (log1p_alan), by tentative distribution:")
print(issf_alan_coefs)

saveRDS(m_issf_fit,      file.path(cache_dir, "issf_model_fitted.rds"))
saveRDS(m_issf_emp,      file.path(cache_dir, "issf_model_empirical.rds"))
saveRDS(issf_alan_coefs, file.path(cache_dir, "issf_alan_coefs.rds"))

## ---- 13. Redistribution kernels (per night, per variant) ------------------
# log1p ALAN raster per month, reprojected to the planar iSSF CRS; reuses
# the same monthly VIIRS catalogue/nearest-date matching as the rest of the
# script (alan_rasters/alan_catalog/nearest_alan_idx()).
alan_rasters_log_proj <- setNames(
  lapply(alan_catalog$file, function(f) {
    r <- terra::app(alan_rasters[[f]], function(x) log1p(x))
    names(r) <- "log1p_alan"
    terra::project(r, issf_crs)
  }),
  alan_catalog$file
)

burst_meta <- steps_real |>
  distinct(individual_local_identifier, burst_, segment_id) |>
  left_join(migration_nights |> dplyr::select(individual_local_identifier, segment_id, night, n_fixes),
            by = c("individual_local_identifier", "segment_id"))

build_kernel <- function(burst_id, model) {
  seg_steps <- steps_real |> dplyr::filter(burst_ == burst_id) |> arrange(t1_)
  meta      <- burst_meta |> dplyr::filter(burst_ == burst_id)
  map_file  <- alan_catalog$file[nearest_alan_idx(meta$night[1])]

  # Seed the simulation from the burst's own first real step, so it departs
  # from the real departure point with a real initial heading — the same
  # anchoring the random-bearing rotation model uses (section 5).
  start_pt <- amt::make_start(seg_steps[1, ], dt = seg_steps$dt_[1])
  amt::redistribution_kernel(model, start = start_pt, map = alan_rasters_log_proj[[map_file]],
                             fun = kernel_covariates)
}

# amt's default fun extracts where = "both" (log1p_alan_start/_end) and omits
# log_sl_/cos_ta_, so the issf_formula terms are missing; rebuild them here.
kernel_covariates <- function(xy, map) {
  amt::extract_covariates(xy, map, where = "end") |>
    mutate(log_sl_ = log(sl_), cos_ta_ = cos(ta_))
}

## ---- 14. Simulate paths + extract ALAN ------------------------------------
simulate_variant <- function(model, label) {
  message("\niSSF simulation (", label, "): ", nrow(burst_meta), " burst(s) x ",
          n_sim_issf, " replicate(s)")
  pb <- utils::txtProgressBar(min = 0, max = nrow(burst_meta), style = 3)
  out <- vector("list", nrow(burst_meta))

  for (i in seq_len(nrow(burst_meta))) {
    burst_id  <- burst_meta$burst_[i]
    n_steps_i <- burst_meta$n_fixes[i] - 1

    if (is.na(n_steps_i) || n_steps_i < 1) { utils::setTxtProgressBar(pb, i); next }

    krn <- build_kernel(burst_id, model)

    reps <- lapply(seq_len(n_sim_issf), function(rep_i) {
      sim <- tryCatch(amt::simulate_path(krn, n_steps = n_steps_i),
                       error = function(e) NULL)
      # amt pads the path with NA once it steps off the raster; keep the part inside.
      if (!is.null(sim)) sim <- sim[!is.na(sim$x_) & !is.na(sim$y_), ]
      if (is.null(sim) || nrow(sim) < 2) return(NULL)

      sim_ll <- sf::st_as_sf(sim, coords = c("x_", "y_"), crs = issf_crs) |>
        sf::st_transform(4326) |> sf::st_coordinates()

      interp <- interpolate_path(sim_ll[, 1], sim_ll[, 2], sim$t_, step_m)
      if (is.null(interp)) return(NULL)
      vals <- extract_alan(interp$lon, interp$lat, interp$timestamp)

      tibble(burst_ = burst_id, replicate = rep_i, variant = label,
             lon = interp$lon, lat = interp$lat, timestamp = interp$timestamp, alan = vals)
    })
    out[[i]] <- bind_rows(reps)
    utils::setTxtProgressBar(pb, i)
  }
  close(pb)
  bind_rows(out)
}

issf_sim_points <- bind_rows(
  simulate_variant(m_issf_fit, "simulated_issf_fitted"),
  simulate_variant(m_issf_emp, "simulated_issf_empirical")
) |>
  left_join(burst_meta |> dplyr::select(burst_, individual_local_identifier, night, segment_id),
            by = "burst_") |>
  dplyr::filter(!is.na(alan))

saveRDS(issf_sim_points, file.path(cache_dir, "issf_sim_points.rds"))
write_csv(issf_sim_points, file.path(cache_dir, "issf_sim_points.csv"))

## ---- 15. Extended comparison: observed vs. random-bearing vs. simulated iSSF
point_level_full <- bind_rows(
  point_level |> transmute(individual_local_identifier, night, segment_id,
                            category = as.character(used_f), alan),
  issf_sim_points |> transmute(individual_local_identifier, night, segment_id,
                                category = variant, alan)
) |>
  mutate(category = factor(category,
    levels = c("observed", "random", "simulated_issf_empirical", "simulated_issf_fitted")))
point_level_full$category <- relevel(point_level_full$category, ref = "observed")

message("\nPooled points by category:")
print(table(point_level_full$category))

pairwise_alan_tests <- function(df, ref = "observed") {
  alts <- setdiff(levels(df$category), ref)
  purrr::map_dfr(alts, function(alt) {
    sub <- df |> dplyr::filter(category %in% c(ref, alt)) |> mutate(category = droplevels(category))
    wt  <- wilcox.test(alan ~ category, data = sub)
    ks  <- ks.test(sub$alan[sub$category == ref], sub$alan[sub$category == alt])
    tibble(comparison = paste(ref, "vs", alt),
           wilcox_W = unname(wt$statistic), wilcox_p = wt$p.value,
           ks_D = unname(ks$statistic), ks_p = ks$p.value)
  })
}
issf_pairwise <- pairwise_alan_tests(point_level_full)
message("\nObserved vs. each alternative (pooled points):")
print(issf_pairwise)

# Random intercept per segment_id absorbs pseudo-replication the same way
# as the section-6 model; "observed" is the reference level so each
# category's coefficient reads directly as its contrast with real tracks.
m_alan_full <- lmer(log1p(alan) ~ category + (1 | segment_id), data = point_level_full)
print(summary(m_alan_full))
saveRDS(m_alan_full,  file.path(cache_dir, "alan_lmm_model_full.rds"))
saveRDS(issf_pairwise, file.path(cache_dir, "issf_pairwise_tests.rds"))

p_alan_dist_full <- ggplot(point_level_full, aes(log1p(alan), fill = category)) +
  geom_density(alpha = 0.4, col = NA) +
  geom_vline(xintercept = log1p(dark_threshold), linetype = "dashed", col = "grey30") +
  scale_fill_manual(
    values = c(observed = "#E69F00", random = "grey60",
               simulated_issf_empirical = "#56B4E9", simulated_issf_fitted = "#009E73"),
    name   = NULL,
    labels = c(observed = "Observed", random = "Random (rotated)",
               simulated_issf_empirical = "Simulated iSSF (empirical)",
               simulated_issf_fitted    = "Simulated iSSF (fitted)")
  ) +
  labs(
    title = expression(italic("Acherontia atropos") ~ "— ALAN: observed vs. random vs. simulated iSSF"),
    subtitle = sprintf("iSSF ALAN coef: fitted = %.3f (p = %.3g), empirical = %.3f (p = %.3g)",
                       issf_alan_coefs$estimate[issf_alan_coefs$variant == "fitted_gamma_vonmises"],
                       issf_alan_coefs$p[issf_alan_coefs$variant == "fitted_gamma_vonmises"],
                       issf_alan_coefs$estimate[issf_alan_coefs$variant == "empirical_bootstrap"],
                       issf_alan_coefs$p[issf_alan_coefs$variant == "empirical_bootstrap"]),
    x = "log1p(ALAN, nW/cm2/sr)", y = "Density"
  ) +
  theme_bw(base_size = 12)
print(p_alan_dist_full)
save_plot_retry(file.path(out_dir, "alan_distribution_full_issf.pdf"), p_alan_dist_full, width = 8, height = 6)
message("Saved: ", file.path(out_dir, "alan_distribution_full_issf.pdf"))

# Map overlay: observed tracks vs. a capped sample of both simulated iSSF
# variants (map_n_random per burst, same visual-clutter control as the
# random-bearing map in section 8), over the same representative ALAN
# raster/basemap already built there (r_overview_log, world, xlim_map/ylim_map).
issf_map_paths <- issf_sim_points |> dplyr::filter(replicate <= map_n_random)

p_map_issf <- ggplot() +
  tidyterra::geom_spatraster(data = r_overview_log) +
  scale_fill_viridis_c(option = "inferno", name = "log1p(ALAN)\nnW/cm2/sr", na.value = NA) +
  geom_sf(data = world, fill = NA, col = "grey60", linewidth = 0.3) +
  geom_path(
    data = issf_map_paths |> dplyr::filter(variant == "simulated_issf_empirical"),
    aes(lon, lat, group = paste(burst_, replicate)), col = "#56B4E9", alpha = 0.35, linewidth = 0.3
  ) +
  geom_path(
    data = issf_map_paths |> dplyr::filter(variant == "simulated_issf_fitted"),
    aes(lon, lat, group = paste(burst_, replicate)), col = "#009E73", alpha = 0.35, linewidth = 0.3
  ) +
  geom_path(
    data = real_paths,
    aes(lon, lat, group = paste(individual_local_identifier, night)), col = "#E69F00", linewidth = 0.9
  ) +
  coord_sf(xlim = xlim_map, ylim = ylim_map, expand = FALSE) +
  labs(
    title    = expression(italic("Acherontia atropos") ~ "— migration vs. simulated iSSF paths"),
    subtitle = sprintf("Observed (orange) vs. simulated iSSF: empirical-tentative (blue) / fitted-tentative (green), %d replicate(s)/night shown",
                       map_n_random),
    x = "Longitude", y = "Latitude"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.background  = element_rect(fill = "grey5", color = "grey5"),
    panel.background = element_rect(fill = "grey5", color = NA),
    panel.grid       = element_line(colour = "grey20"),
    axis.text        = element_text(color = "grey70"),
    axis.title       = element_text(color = "grey70"),
    plot.title       = element_text(color = "white"),
    plot.subtitle    = element_text(color = "grey70", size = 8)
  )
print(p_map_issf)
save_plot_retry(file.path(out_dir, "alan_map_issf_overview.pdf"), p_map_issf, width = 10, height = 8)
message("Saved: ", file.path(out_dir, "alan_map_issf_overview.pdf"))
