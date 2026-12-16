# =============================================================================
# shared.R
#
# Settings and helpers used by several analysis scripts. Change them here
# only, so the scripts can't drift apart. Sourced by moth_move2.R,
# moth_all_tracks.R, moth_ALAN_migration.R, moth_tracks_satellite_map.R,
# wildcloud_2026.R and ctt_tracks.R.
# =============================================================================

# Candidate migration night: >= this many km between the end of the previous
# (consecutive) night and the end of this one; see solar_night()
min_displacement_km <- 50

# Broadly SSW heading window (SSE to WSW) used to call a mover a "migrant"
SSW_MIN <- 157.5
SSW_MAX <- 247.5

# Acherontia atropos: Vmp ~ 4.5 m/s (Dreyer et al. 2021), Vmr = Vmp x 3^(1/4)
vmp_use <- 4.5
vmr_use <- vmp_use * 3^(1/4)
vmp_sd  <- 1.0
vmr_sd  <- 1.1

# Night N = local solar noon on day N -> local solar noon on day N+1
solar_night <- function(timestamp, lon) {
  as.Date(as.POSIXct(as.numeric(timestamp) + lon / 15 * 3600 - 12 * 3600,
                     origin = "1970-01-01", tz = "UTC"))
}

safe_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

# Dropbox locks files briefly while syncing right after a write, so
# back-to-back ggsave() calls can hit "cannot open file". Retry through it.
save_plot_retry <- function(filename, plot, ..., max_tries = 6, wait_s = 3) {
  for (attempt in seq_len(max_tries)) {
    ok <- tryCatch({ ggplot2::ggsave(filename, plot, ...); TRUE },
                   error = function(e) {
                     if (attempt == max_tries) stop(e)
                     message("  ", basename(filename), " locked (attempt ", attempt,
                             "/", max_tries, "), retrying in ", wait_s, "s")
                     Sys.sleep(wait_s)
                     FALSE
                   })
    if (ok) break
  }
}
