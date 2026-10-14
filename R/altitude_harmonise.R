# =============================================================================
# altitude_harmonise.R
#
# Shared functions for the hawkmoth altitude analysis (analysis/altitude/).
# Loads the cached Movebank import (Sigfox 2024 TinyFox + 2025 NanoFox) and the
# CTT detection data, and harmonises both into one tidy fix-level table:
#
#   individual, cohort, tag_type, timestamp, lon, lat, location_error,
#   pressure, altitude_raw, vedba, temperature (+ a few analysis-critical extras)
#
# Conventions reused from ../SigfoxTagPrep (see its README and
# import_nanofox_movebank.R):
#   - Deploy-on fixes are already prepended by the import (.add_start(),
#     comments == "start"); displacement is re-anchored to the release point.
#   - Nanofox VeDBA is auto-corrected on import to per-burst scale (÷18);
#     vedba_sum = rolling 3 h sum over 5 x 18 = 90 one-second bursts.
#   - Tinyfox cumulative VeDBA is differenced across messages by the import
#     (tinyfox_diff_vedba) and time-normalised (tinyfox_vedba_rate, per hour)
#     using the actual elapsed time between received messages (dt_prev).
#   - altitude_raw is the ISA conversion (1013.25 hPa reference) done at import;
#     weather-corrected conversion happens in step 02 using ERA5 surface pressure.
#
# ERA5 note: era5_dir used elsewhere is "//10.0.16.7/grpdechmann/Postdoc-EdwardHurme/EnvData"
# (not reachable from all machines; confirm before running step 02+).
# =============================================================================

# ---- Loaders ----------------------------------------------------------------

#' Load the cached Movebank import (m, ml, md, moths)
load_sigfox_cache <- function(path) {
  e <- new.env()
  load(path, envir = e)
  list(m = e$m, ml = e$ml, md = e$md, moths = e$moths)
}

#' Load the processed CTT detection data (fixes, tag_summary, nightly, meta)
load_ctt_cache <- function(path) {
  e <- new.env()
  load(path, envir = e)
  list(fixes = e$fixes, tag_summary = e$tag_summary,
       nightly = e$nightly, meta = e$meta)
}

# ---- Harmonisation ----------------------------------------------------------

#' Harmonise Sigfox location fixes (ml) + full sensor object (m) to the tidy schema.
#'
#' VedBA harmonisation (mean VeDBA per one-second accelerometer burst, m/s^2):
#'   2025 Nanofox : vedba_sum / 90          (5 windows x 18 bursts per message)
#'   2024 Tinyfox : tinyfox_vedba_rate / 60 (rate is per hour; 60 bursts per hour)
#' Temperature:
#'   2025 : mean external_temperature over the per-window min.temp sensor rows
#'          of each message (joined by individual + message timestamp)
#'   2024 : avg_temp (import-computed mean of min/max over last 24 h)
harmonise_sigfox <- function(ml, m) {
  suppressMessages({
    library(dplyr)
    library(sf)
    library(lubridate)
  })
  ml_df <- ml |>
    sf::st_drop_geometry() |>
    tibble::as_tibble()

  m_df <- m |>
    sf::st_drop_geometry() |>
    tibble::as_tibble()

  # Great-circle initial bearing (deg CW from N); same formula as moth_move2.R
  bearing_gc <- function(lon1, lat1, lon2, lat2) {
    r    <- pi / 180
    phi1 <- lat1 * r; phi2 <- lat2 * r; dl <- (lon2 - lon1) * r
    (atan2(sin(dl) * cos(phi2),
           cos(phi1) * sin(phi2) - sin(phi1) * cos(phi2) * cos(dl)) / r) %% 360
  }

  # ml does not carry bearing_from_deploy (moth_move2.R computes it post-load).
  # The deploy-on fix (comments == "start", inserted at deploy_on_location by
  # the import) is the per-individual anchor.
  deploy_coords <- ml_df |>
    dplyr::filter(!is.na(.data$comments), .data$comments == "start") |>
    dplyr::transmute(
      individual = .data$individual_local_identifier,
      deploy_lon = .data$lon,
      deploy_lat = .data$lat
    )

  # 2025 per-message temperature: mean over min.temp window rows
  temp_2025 <- m_df |>
    dplyr::filter(.data$sensor_type == "min.temp",
                  !is.na(.data$external_temperature)) |>
    dplyr::group_by(.data$individual_local_identifier, .data$timestamp) |>
    dplyr::summarise(temperature_msg = mean(.data$external_temperature),
                     .groups = "drop")

  out <- ml_df |>
    dplyr::left_join(temp_2025, by = c("individual_local_identifier", "timestamp")) |>
    dplyr::left_join(deploy_coords,
                     by = c("individual_local_identifier" = "individual")) |>
    dplyr::mutate(
      individual   = .data$individual_local_identifier,
      cohort       = dplyr::case_when(
        .data$tag_type == "Tinyfox" ~ "2024",
        .data$tag_type == "Nanofox" ~ "2025",
        TRUE ~ NA_character_),
      # computed from the original tag_type before it is lowercased below
      vedba        = dplyr::case_when(
        .data$tag_type == "Nanofox" ~ as.numeric(.data$vedba_sum) / 90,
        .data$tag_type == "Tinyfox" ~ as.numeric(.data$tinyfox_vedba_rate) / 60,
        TRUE ~ NA_real_),
      tag_type     = tolower(.data$tag_type),
      timestamp    = .data$timestamp,
      lon          = .data$lon,
      lat          = .data$lat,
      location_error = .data$sigfox_computed_location_radius,
      pressure     = dplyr::coalesce(.data$min_3h_pressure,
                                     .data$tinyfox_pressure_min_last_24h),
      altitude_raw = as.numeric(.data$altitude_m),
      temperature  = dplyr::coalesce(.data$avg_temp, .data$temperature_msg),
      is_deploy    = !is.na(.data$comments) & .data$comments == "start",
      displacement_km    = as.numeric(.data$displacement),
      bearing_from_deploy = bearing_gc(.data$deploy_lon, .data$deploy_lat,
                                       .data$lon, .data$lat),
      tag_fell_off = .data$tag_fell_off,
      n_base_stations = .data$n_base_stations
    ) |>
    dplyr::select(
      individual, cohort, tag_type, timestamp, lon, lat, location_error,
      pressure, altitude_raw, vedba, temperature,
      is_deploy, displacement_km, bearing_from_deploy, tag_fell_off,
      n_base_stations
    )

  out
}

#' Harmonise CTT fixes to the tidy schema.
#' CTT detections carry position + accuracy (conf) only: no pressure,
#' altitude, VeDBA, or temperature (verified against detection exports).
harmonise_ctt <- function(fixes) {
  suppressMessages(library(dplyr))

  fixes |>
    dplyr::filter(!.data$pre_deploy) |>          # release/test fixes set aside
    dplyr::mutate(
      individual   = .data$tag_id,
      cohort       = "2026",
      tag_type     = "ctt",
      location_error = .data$conf,               # assumed error radius, m
      pressure     = NA_real_,
      altitude_raw = NA_real_,
      vedba        = NA_real_,
      temperature  = NA_real_,
      displacement_km     = .data$disp_km,       # from release point
      bearing_from_deploy = .data$bearing_from_release,
      tag_fell_off = NA,
      n_base_stations = NA_integer_
    ) |>
    dplyr::select(
      individual, cohort, tag_type, timestamp, lon, lat, location_error,
      pressure, altitude_raw, vedba, temperature,
      is_deploy, displacement_km, bearing_from_deploy, tag_fell_off,
      n_base_stations
    )
}

# ---- Movement classification ------------------------------------------------

#' Classify individuals as non-mover / partial-mover / migrant.
#'
#' GMM (mclust, G = 2:5, BIC selection) on max net displacement per individual;
#' classification threshold = midpoint between the non-mover component mean and
#' the adjacent mover component mean. Movers with bearing-at-max-displacement
#' inside the SSW window [157.5, 247.5] are "migrant" (Menz et al. directional
#' convention used in moth_move2.R); other movers are "partial-mover".
#'
#' Fits on the individuals supplied (Sigfox only, by default); `extra` rows
#' (e.g. CTT) are classified with the same threshold + bearing window.
classify_movers <- function(indiv_summary, extra = NULL,
                            ssw_min = 157.5, ssw_max = 247.5) {
  suppressMessages(library(dplyr))

  fit <- mclust::Mclust(indiv_summary$max_net_disp_km, G = 2:5, verbose = FALSE)
  non_mover_comp <- which.min(fit$parameters$mean)
  mover_comps    <- setdiff(seq_len(fit$G), non_mover_comp)
  mover_adj_comp <- mover_comps[which.min(fit$parameters$mean[mover_comps])]
  disp_threshold_km <- mean(
    fit$parameters$mean[c(non_mover_comp, mover_adj_comp)]
  )

  classify <- function(max_disp, bearing, is_mover) {
    dplyr::case_when(
      !is_mover                          ~ "non-mover",
      bearing >= ssw_min & bearing <= ssw_max ~ "migrant",
      TRUE                               ~ "partial-mover"
    )
  }

  res <- indiv_summary |>
    dplyr::mutate(
      p_mover = rowSums(fit$z[, mover_comps, drop = FALSE]),
      movement_class = classify(
        .data$max_net_disp_km, .data$bearing_at_max,
        .data$p_mover > 0.5
      )
    )

  if (!is.null(extra)) {
    extra <- extra |>
      dplyr::mutate(
        p_mover = NA_real_,
        movement_class = classify(
          .data$max_net_disp_km, .data$bearing_at_max,
          .data$max_net_disp_km >= disp_threshold_km
        )
      )
    res <- dplyr::bind_rows(res, extra)
  }

  attr(res, "gmm") <- fit
  attr(res, "disp_threshold_km") <- disp_threshold_km
  res
}

# ---- Per-individual audit ---------------------------------------------------

#' Per-individual audit summary: fix counts, date span, net displacement,
#' variable coverage, and data-quality flags.
audit_individuals <- function(tracks) {
  suppressMessages(library(dplyr))
  library(lubridate)

  tracks |>
    dplyr::arrange(.data$individual, .data$timestamp) |>
    dplyr::group_by(.data$individual, .data$cohort, .data$tag_type) |>
    dplyr::summarise(
      n_fixes          = dplyr::n(),
      n_deploy_rows    = sum(.data$is_deploy, na.rm = TRUE),
      first_fix        = min(.data$timestamp),
      last_fix         = max(.data$timestamp),
      span_days        = round(as.numeric(difftime(max(.data$timestamp),
                                                   min(.data$timestamp),
                                                   units = "days")), 1),
      net_disp_km      = max(.data$displacement_km, na.rm = TRUE),
      bearing_at_max   = .data$bearing_from_deploy[
        which.max(.data$displacement_km)],
      n_pressure       = sum(!is.na(.data$pressure)),
      n_altitude       = sum(!is.na(.data$altitude_raw)),
      n_vedba          = sum(!is.na(.data$vedba)),
      n_temperature    = sum(!is.na(.data$temperature)),
      n_loc_error      = sum(!is.na(.data$location_error)),
      n_negative_alt   = sum(.data$altitude_raw < 0, na.rm = TRUE),
      n_large_error    = sum(.data$location_error > 15000, na.rm = TRUE),
      n_dup_ts         = sum(duplicated(.data$timestamp)),
      fell_off_share   = round(mean(.data$tag_fell_off %in% TRUE, na.rm = TRUE), 2),
      mean_gap_h       = round(mean(as.numeric(difftime(.data$timestamp,
                    dplyr::lag(.data$timestamp), units = "hours")), na.rm = TRUE), 1),
      max_gap_h        = round(max(as.numeric(difftime(.data$timestamp,
                    dplyr::lag(.data$timestamp), units = "hours")), na.rm = TRUE), 1),
      .groups = "drop"
    ) |>
    dplyr::rowwise() |>
    dplyr::mutate(
      flags = {
        f <- character(0)
        if (.data$n_deploy_rows == 0)                       f <- c(f, "no_deploy_fix")
        if (.data$n_pressure == 0)                          f <- c(f, "no_pressure")
        if (.data$n_vedba == 0)                             f <- c(f, "no_vedba")
        if (.data$n_loc_error == 0)                         f <- c(f, "no_loc_error")
        if (.data$n_dup_ts > 0)                             f <- c(f, "dup_timestamps")
        if (.data$n_large_error > .data$n_fixes * 0.25)     f <- c(f, "many_coarse_fixes")
        if (.data$fell_off_share > 0.5 & .data$span_days > 1)
                                                            f <- c(f, "mostly_fell_off")
        if (.data$n_fixes <= 2)                             f <- c(f, "very_sparse")
        paste(f, collapse = "; ")
      }) |>
    dplyr::ungroup()
}
