# =====================================================================
# export_shape_moth_full.R
# Export `m` movement data for GeoLibre (https://geolibre.app) as:
#   (1) a POINT layer   — one point per fix (lon, lat, timestamp, altitude, radius, track_id)
#   (2) a LINESTRING layer — one track line per individual, ordered by time
#
# Each format written as shapefile (+ optional GeoPackage / GeoParquet).
# =====================================================================

library(sf)
library(move2)
library(dplyr)
# For GeoParquet output only (optional):
# install.packages("sfarrow")
# library(sfarrow)

load("../../../Dropbox/MPI/Moths/Data/movebank/moths24_25_move2_20260710.robj")

# ---------------------------------------------------------------------
# 1. CONFIG — map your column names here.
# ---------------------------------------------------------------------
col <- list(
  id        = NULL,       # individual/track id column. NULL -> use move2::mt_track_id()
  lon       = "lon",      # longitude (decimal degrees, WGS84)
  lat       = "lat",      # latitude  (decimal degrees, WGS84)
  timestamp = "timestamp",# POSIXct or parseable character
  altitude  = "altitude_m",
  radius    = "sigfox_computed_location_radius"
)

out_dir   <- "."
out_pts   <- "moth_full_points"   # point layer base filename
out_lines <- "moth_full_tracks"   # line  layer base filename

# ---------------------------------------------------------------------
# 2. Pull needed columns into a plain data.frame (incl. track id).
#    Handles m being a data.frame, tibble, sf, or move2 object.
# ---------------------------------------------------------------------
get_coords <- function(x) {
  if (inherits(x, "sf")) {
    xy <- sf::st_coordinates(x)
    data.frame(lon = xy[, 1], lat = xy[, 2])
  } else {
    data.frame(lon = x[[col$lon]], lat = x[[col$lat]])
  }
}

get_track_id <- function(x) {
  if (!is.null(col$id) && col$id %in% names(x)) return(as.character(x[[col$id]]))
  if (inherits(x, "move2")) return(as.character(move2::mt_track_id(x)))
  stop("No track id found: set col$id to the individual/track column name.")
}

xy <- get_coords(m)

df <- data.frame(
  track_id  = get_track_id(m),
  lon       = xy$lon,
  lat       = xy$lat,
  timestamp = if (inherits(m, "sf") && !is.null(attr(m, "time_column")))
                m[[attr(m, "time_column")]]
              else m[[col$timestamp]],
  altitude  = m[[col$altitude]],
  radius    = m[[col$radius]],
  stringsAsFactors = FALSE
)

# ---------------------------------------------------------------------
# 3. Clean up.
#    - drop rows with no coordinates
#    - keep a real POSIXct (`ts`) for line-building & good formats
#    - keep an ISO 8601 string for the shapefile DBF (no datetime type)
# ---------------------------------------------------------------------
df <- df[!is.na(df$lon) & !is.na(df$lat), ]

ts <- df$timestamp
if (!inherits(ts, "POSIXct")) ts <- as.POSIXct(ts, tz = "UTC")

df$altitude <- as.numeric(df$altitude)
df$radius   <- as.numeric(df$radius)

# ---------------------------------------------------------------------
# 4. POINT layer (WGS84 / EPSG:4326). remove = FALSE keeps lon/lat as
#    readable attributes, not just baked into the geometry.
#    pts     -> ISO-string timestamp (for shapefile)
#    pts_dt  -> POSIXct timestamp    (for gpkg/parquet + line-building)
# ---------------------------------------------------------------------
df_shp <- df
df_shp$timestamp <- format(ts, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

pts <- sf::st_as_sf(df_shp, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

pts_dt <- pts
pts_dt$timestamp <- ts   # true datetime

# DBF field names (<=10 chars): track_id(8) lon lat timestamp(9) altitude(8) radius(6) — all OK.

shp_pts <- file.path(out_dir, paste0(out_pts, ".shp"))
sf::st_write(pts, shp_pts, delete_dsn = TRUE, quiet = TRUE)
message("Wrote point shapefile: ", normalizePath(shp_pts))

# ---------------------------------------------------------------------
# 5. LINESTRING layer — one line per individual, ordered by time.
#    Built from pts_dt so timestamps sort correctly. Tracks with a single
#    fix can't form a line and are dropped (they remain in the point layer).
#
#    move2 alternative one-liner:  lines_dt <- move2::mt_track_lines(m)
# ---------------------------------------------------------------------
lines_dt <- pts_dt |>
  dplyr::arrange(track_id, timestamp) |>
  dplyr::group_by(track_id) |>
  dplyr::filter(dplyr::n() >= 2) |>
  dplyr::summarise(
    n_pts    = dplyr::n(),
    t_start  = min(timestamp),
    t_end    = max(timestamp),
    do_union = FALSE,          # keep vertex order -> valid path, not a hull
    .groups  = "drop"
  ) |>
  sf::st_cast("LINESTRING")

n_dropped <- dplyr::n_distinct(df$track_id) - nrow(lines_dt)
if (n_dropped > 0)
  message(n_dropped, " single-fix track(s) had too few points for a line (kept as points only).")

# Shapefile version: datetime -> ISO string. Fields: track_id, n_pts, t_start, t_end.
lines_shp <- lines_dt
lines_shp$t_start <- format(lines_shp$t_start, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
lines_shp$t_end   <- format(lines_shp$t_end,   "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")

shp_lines <- file.path(out_dir, paste0(out_lines, ".shp"))
sf::st_write(lines_shp, shp_lines, delete_dsn = TRUE, quiet = TRUE)
message("Wrote track shapefile: ", normalizePath(shp_lines))

# ---------------------------------------------------------------------
# 6. Better formats for GeoLibre (recommended — real datetime, single file,
#    long field names, DuckDB-friendly). Uncomment to use.
# ---------------------------------------------------------------------
# GeoPackage — both layers in ONE .gpkg file:
# gpkg <- file.path(out_dir, "moth_full.gpkg")
# sf::st_write(pts_dt,   gpkg, layer = "points", delete_dsn = TRUE, quiet = TRUE)
# sf::st_write(lines_dt, gpkg, layer = "tracks", append = TRUE,     quiet = TRUE)

# GeoParquet (pairs well with GeoLibre's DuckDB SQL panel):
# sfarrow::st_write_parquet(pts_dt,   file.path(out_dir, paste0(out_pts,   ".parquet")))
# sfarrow::st_write_parquet(lines_dt, file.path(out_dir, paste0(out_lines, ".parquet")))

# ---------------------------------------------------------------------
# 7. Sanity check
# ---------------------------------------------------------------------
message(nrow(pts), " points across ", dplyr::n_distinct(df$track_id),
        " individuals | ", nrow(lines_dt), " track lines")
message("time span: ", min(ts, na.rm = TRUE), " -> ", max(ts, na.rm = TRUE))
print(lines_dt[1:min(5, nrow(lines_dt)), ])