# =============================================================================
# 01_audit.R — Step 1: Data audit and harmonisation
#
# Loads Sigfox (2024 TinyFox + 2025 NanoFox, cached Movebank import) and CTT
# (2026 Bluetooth detections) into one tidy fix-level table, prepends/verifies
# deploy-on fixes, classifies individuals by net displacement (GMM), and writes
# a per-individual audit table with data-quality flags.
#
# Inputs : ../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260828.robj
#          ../../../Dropbox/MPI/Moths/Data/rdata/ctt_2026_move2.robj
# Outputs: results/altitude/tracks_harmonised.{rds,csv}
#          results/altitude/individual_audit.{rds,csv}
#
# Run from the repository root:  Rscript analysis/altitude/01_audit.R
# =============================================================================

suppressMessages({
  library(tidyverse)
  library(sf)
  library(move2)
  library(mclust)
})

source("R/altitude_harmonise.R")

# ---- Config -----------------------------------------------------------------
dropbox_moths <- "../../../Dropbox/MPI/Moths"
sigfox_robj <- file.path(dropbox_moths, "Data/movebank/moths24_25_move2_20260828.robj")
ctt_robj    <- file.path(dropbox_moths, "Data/rdata/ctt_2026_move2.robj")
out_dir     <- "results/altitude"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load + harmonise -------------------------------------------------------
sigfox <- load_sigfox_cache(sigfox_robj)
ctt    <- load_ctt_cache(ctt_robj)

tracks_sigfox <- harmonise_sigfox(sigfox$ml, sigfox$m)
tracks_ctt    <- harmonise_ctt(ctt$fixes)
tracks <- dplyr::bind_rows(tracks_sigfox, tracks_ctt) |>
  dplyr::arrange(individual, timestamp)

# Exclusion log: nothing is dropped silently.
# - CTT pre-release fixes were already set aside inside harmonise_ctt()
#   (n reported below from all_pts).
n_ctt_pre_release <- sum(ctt$fixes$pre_deploy, na.rm = TRUE)
message("CTT pre-release fixes set aside: ", n_ctt_pre_release)

# ---- Deploy-on check --------------------------------------------------------
deploy_check <- tracks |>
  group_by(individual) |>
  summarise(n_deploy = sum(is_deploy),
            deploy_ts = min(timestamp[is_deploy]) |> as.character(),
            .groups = "drop")
if (any(deploy_check$n_deploy == 0))
  warning("Individuals without a deploy-on fix: ",
          paste(deploy_check$individual[deploy_check$n_deploy == 0], collapse = ", "))

# ---- Individual summary + classification ------------------------------------
indiv_summary <- tracks |>
  filter(!is_deploy) |>
  group_by(individual, cohort, tag_type) |>
  summarise(
    max_net_disp_km = max(displacement_km, na.rm = TRUE),
    bearing_at_max  = bearing_from_deploy[which.max(displacement_km)],
    .groups = "drop"
  )

# GMM fit on the 36 Sigfox individuals; CTT classified with the same threshold
classified <- classify_movers(
  indiv_summary |> filter(tag_type != "ctt"),
  extra = indiv_summary |> filter(tag_type == "ctt")
)
disp_threshold_km <- attr(classified, "disp_threshold_km")
message(sprintf("GMM displacement threshold: %.1f km", disp_threshold_km))
message("Movement classes:\n", paste(capture.output(
  print(table(classified$movement_class, classified$tag_type))), collapse = "\n"))

# ---- Audit table ------------------------------------------------------------
audit <- audit_individuals(tracks) |>
  left_join(classified |> select(individual, movement_class, p_mover),
            by = "individual") |>
  select(individual, cohort, tag_type, movement_class, everything()) |>
  arrange(cohort, desc(net_disp_km))

# ---- Variable coverage + sanity summaries -----------------------------------
message("\n── Variable coverage (non-NA fixes) ──")
tracks |>
  group_by(cohort, tag_type) |>
  summarise(across(c(pressure, altitude_raw, vedba, temperature, location_error),
                   ~ sum(!is.na(.x)), .names = "n_{.col}"),
            n_fixes = n(), .groups = "drop") |>
  print()

message("── VeDBA per-burst (m/s^2) summary ──")
tracks |>
  group_by(cohort) |>
  summarise(n = sum(!is.na(vedba)),
            median = round(median(vedba, na.rm = TRUE), 2),
            p95 = round(quantile(vedba, 0.95, na.rm = TRUE), 1),
            .groups = "drop") |>
  print()

message("── Location error summary ──")
tracks |>
  group_by(cohort) |>
  summarise(n = sum(!is.na(location_error)),
            median_m = round(median(location_error, na.rm = TRUE)),
            max_m = round(max(location_error, na.rm = TRUE)),
            .groups = "drop") |>
  print()

message("── Altitude (raw, ISA) sanity ──")
tracks |>
  group_by(cohort) |>
  summarise(n = sum(!is.na(altitude_raw)),
            min = round(min(altitude_raw, na.rm = TRUE)),
            median = round(median(altitude_raw, na.rm = TRUE)),
            max = round(max(altitude_raw, na.rm = TRUE)),
            pct_negative = round(mean(altitude_raw < 0, na.rm = TRUE) * 100, 1),
            .groups = "drop") |>
  print()

# ---- Save -------------------------------------------------------------------
saveRDS(tracks, file.path(out_dir, "tracks_harmonised.rds"))
write_csv(tracks, file.path(out_dir, "tracks_harmonised.csv"))
saveRDS(audit, file.path(out_dir, "individual_audit.rds"))
write_csv(audit, file.path(out_dir, "individual_audit.csv"))
saveRDS(list(classified = classified,
             disp_threshold_km = disp_threshold_km,
             gmm = attr(classified, "gmm")),
        file.path(out_dir, "movement_classification.rds"))

# ---- Report -----------------------------------------------------------------
cat("\n================ PER-INDIVIDUAL AUDIT ================\n")
audit |>
  select(individual, cohort, tag_type, movement_class, n_fixes, span_days,
         net_disp_km, bearing_at_max, n_pressure, n_altitude, n_vedba,
         n_temperature, n_loc_error, n_negative_alt, fell_off_share,
         mean_gap_h, max_gap_h, flags) |>
  print(n = Inf, width = Inf)

cat("\nIndividuals with flags:\n")
audit |>
  filter(flags != "") |>
  select(individual, cohort, tag_type, flags) |>
  print(n = Inf, width = Inf)
cat("\nSaved -> ", out_dir, "\n", sep = "")
