# Explore VR flight-choice trials
#
# Reads one VR log (one row per frame), summarises displacement and flight
# per trial, then places a single trial on the real terrain around the VR
# origin and extracts elevation, slope and aspect under the moth's path.
#
# Assumptions about the VR log (check against the Unity scene):
#   - GameObjectPosX / GameObjectPosZ are metres east / north of the origin,
#     GameObjectPosY is altitude (m).
#   - GameObjectRotY is heading in degrees, clockwise from north (+Z), which
#     is the same convention as terra's aspect.

library(tidyverse)
library(elevatr)
library(sf)
library(terra)
library(tidyterra)

# ── Config ────────────────────────────────────────────────────────────────────
vr_file <- file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData/20261203_184052/20261203_184052_Choice_Jaman_VR1_.csv")
# vr_file <- file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData/20261202_173444/20261202_173444_Choice_VR1_.csv")
config <- file.path(Sys.getenv("USERPROFILE"), "Nextcloud/DeathsHeadHawkMoth/2026Season/Jaman/Selwyn RunData/20261202_173444/AnimalMetadata.json")
# vr_file <- file.path(Sys.getenv("USERPROFILE"), "Downloads/20261130_175814_Choice_Jaman_VR1_.csv")
# other session: file.path(Sys.getenv("USERPROFILE"), "Downloads/20261130_175814_Choice_Jaman_VR2_.csv")

# Trial to look at in detail. Long flights noted so far:
#   VR1: step 1, trial 15 (13 km displacement)
#   VR2: step 1, trial 4 (9 km), step 1, trial 7 (11 km)
focal_step  <- 1
focal_trial <- 9

# Real-world location of the VR origin (Jaman) and DEM settings
origin_lat  <- 46.450106
origin_lon  <- 6.9756
utm_crs     <- "EPSG:32632"  # UTM 32N, metres (EPSG:2056 Swiss LV95 also works)
buffer_m    <- 18000         # radius of terrain to download around the origin
dem_zoom    <- 9             # elevatr zoom level (~150-200 m cells at this latitude)

# Below this slope the ground is treated as flat (e.g. Lake Geneva) and its
# aspect is set to NA, because aspect on flat ground is meaningless.
flat_slope_deg <- 1

# ── Helpers ───────────────────────────────────────────────────────────────────

# Heading is circular, so use a cyclic colour scale (0 and 360 get the same colour)
scale_colour_heading <- function(name = "Heading") {
  scale_colour_gradientn(
    colours = hcl.colors(9, "Dark 3")[c(1:8, 1)],
    limits  = c(0, 360),
    breaks  = c(0, 90, 180, 270, 360),
    labels  = c("N", "E", "S", "W", "N"),
    name    = name
  )
}

# ── 1. Load VR data ───────────────────────────────────────────────────────────

# data.table::fread without library(data.table), which would mask dplyr::first/last
df <- data.table::fread(vr_file) |>
  as_tibble() |>
  mutate(heading = GameObjectRotY %% 360)  # wrap to 0-360
df$GameObjectRotY |> summary()
message("Loaded ", nrow(df), " frames, ",
        n_distinct(df$CurrentStep, df$CurrentTrial), " step x trial combinations")

table(df$flightDetected)

# All trajectories in VR space
ggplot(df, aes(GameObjectPosX, GameObjectPosZ, col = CurrentTrial)) +
  geom_point(size = 0.1) +
  coord_equal() +
  labs(x = "East (m)", y = "North (m)") +
  scale_color_viridis_c(option = "H")+
  theme_light()+
  facet_wrap(~CurrentStep)

# ── 2. Trial summaries ────────────────────────────────────────────────────────

# Heading at the start of each trial (should be spread if starts are randomised)
starting_headings <- df |>
  group_by(CurrentStep, CurrentTrial, ConfigFile) |>
  summarise(heading = first(heading), .groups = "drop")

hist(starting_headings$heading, breaks = seq(0, 360, 30),
     main = "Starting heading", xlab = "Heading (deg)")

# Net displacement from the origin at the end of the trial, trial length in
# frames, and fraction of frames with flight detected
sum_trials <- df |>
  group_by(CurrentStep, CurrentTrial, ConfigFile) |>
  summarise(
    displacement = sqrt(last(GameObjectPosX)^2 + last(GameObjectPosZ)^2),
    duration     = n(),
    flight       = length(which(flightDetected == TRUE))/n(),
    .groups      = "drop"
  )

sum_trials |> arrange(desc(displacement))

ggplot(sum_trials, aes(CurrentTrial, displacement)) +
  geom_path() +
  geom_point(aes(size = flight, col = flight)) +
  facet_wrap(~ConfigFile) +
  scale_color_viridis_c(option = "rocket") +
  labs(y = "Displacement (m)") +
  theme_light()

ggplot(sum_trials, aes(flight, displacement)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~CurrentStep) +
  labs(x = "Fraction of frames in flight", y = "Displacement (m)") +
  theme_light()

# ── 3. Focal trial ────────────────────────────────────────────────────────────

m <- df |> filter(CurrentStep == focal_step, CurrentTrial == focal_trial)
message("Focal trial: ", nrow(m), " frames, ",
        round(100 * length(which(m$flightDetected == TRUE))/nrow(m)), "% in flight")

ggplot(m, aes(GameObjectPosX, GameObjectPosZ, col = monotonicTime)) +
  geom_point(size = 0.1) +
  coord_equal() +
  scale_color_viridis_c(name = "Time")+
  labs(x = "East (m)", y = "North (m)") +
  theme_light()

# ── 4. Terrain around the VR origin ───────────────────────────────────────────

# Origin point and a circular buffer, built in UTM so the radius is in metres
pt     <- st_sfc(st_point(c(origin_lon, origin_lat)), crs = 4326)  # sf wants lon, lat
pt_utm <- st_transform(pt, utm_crs)
buf_utm <- st_buffer(pt_utm, dist = buffer_m)
buf    <- st_sf(geometry = st_transform(buf_utm, 4326))

# Download the DEM. Older elevatr versions return a raster::RasterLayer, which
# terra functions reject, so always convert to a SpatRaster.
e <- get_elev_raster(locations = buf, z = dem_zoom, clip = "locations")
e <- terra::rast(e)

# Project to UTM, then compute slope and aspect in degrees. Do this before
# masking to the buffer so the edge cells still have neighbours.
e_utm  <- terra::project(e, utm_crs, method = "bilinear")
slope  <- terra::terrain(e_utm, "slope",  unit = "degrees")
aspect <- terra::terrain(e_utm, "aspect", unit = "degrees")  # clockwise from north
aspect[slope < flat_slope_deg] <- NA

# Hillshade (shade() needs radians)
hill <- terra::shade(slope * pi / 180, aspect * pi / 180, angle = 40, direction = 270)

terra::plot(hill, col = gray.colors(100, 0, 1), legend = FALSE,
            main = "Elevation over hillshade")
terra::plot(e_utm, col = terrain.colors(50, alpha = 0.4), add = TRUE)
plot(st_geometry(buf_utm), add = TRUE, border = "red")
plot(st_geometry(pt_utm), add = TRUE, pch = 19)

# Stack the layers, clip to the buffer, and shift so the origin is (0, 0).
# The rasters are then in the same local metre coordinates as the VR positions.
ctr <- st_coordinates(pt_utm)
terrain_loc <- c(e_utm, slope, aspect) |>
  terra::crop(vect(buf_utm), mask = TRUE) |>
  terra::shift(dx = -ctr[1, "X"], dy = -ctr[1, "Y"])
names(terrain_loc) <- c("elev", "slope", "aspect")

# ── 5. Extract terrain under the focal trial ──────────────────────────────────

# Frames beyond buffer_m from the origin get NA
m_terrain <- terra::extract(terrain_loc, as.matrix(m[, c("GameObjectPosX", "GameObjectPosZ")]))
m <- bind_cols(m, m_terrain)

message("Terrain extracted: ", sum(is.na(m$elev)), " frames outside the DEM, ",
        sum(is.na(m$aspect)), " with no aspect (outside DEM or flat)")

# Track over the terrain, coloured by time
ggplot() +
  geom_spatraster(data = terrain_loc, aes(fill = elev)) +
  scale_fill_gradientn(colours = gray.colors(10), na.value = "transparent",
                       name = "Elevation (m)") +
  geom_point(data = m, aes(GameObjectPosX, GameObjectPosZ, col = monotonicTime),
             size = 0.1) +
  scale_color_viridis_c(option = "turbo", name = "Time") +
  labs(x = "East (m)", y = "North (m)") +
  theme_light()

# ── 6. Terrain and flight over time, coloured by heading ──────────────────────

# Slope and aspect under the moth over time. Aspect and heading share a
# compass convention, so heading == aspect means flying downslope.
m |>
  select(monotonicTime, heading, slope, aspect) |>
  pivot_longer(c(slope, aspect), names_to = "variable", values_to = "value") |>
  mutate(variable = recode(variable,
                           slope  = "Slope (deg)",
                           aspect = "Aspect (deg from N)")) |>
  ggplot(aes(monotonicTime, value, col = heading)) +
  geom_point(size = 0.2, na.rm = TRUE) +
  facet_wrap(~variable, ncol = 1, scales = "free_y") +
  scale_colour_heading() +
  labs(x = "Time", y = NULL) +
  theme_light()

# Elevation over time, coloured by heading
ggplot(m, aes(monotonicTime, GameObjectPosY, col = heading)) +
  geom_point(size = 0.2) +
  scale_colour_heading() +
  labs(x = "Time", y = "Elevation (m)") +
  theme_light()

# Elevation over time, coloured by heading
ggplot(m, aes(monotonicTime, slope, col = heading)) +
  geom_point(size = 0.2) +
  geom_path()+
  scale_colour_heading() +
  labs(x = "Time", y = "Slope") +
  theme_light()

# Heading over time, coloured by altitude
ggplot(m, aes(monotonicTime, heading, col = GameObjectPosY)) +
  geom_point(size = 0.2) +
  scale_color_viridis_c(name = "Altitude (m)") +
  scale_y_continuous(breaks = c(0, 90, 180, 270, 360)) +
  labs(x = "Time", y = "Heading (deg)") +
  theme_light()

# Heading over time, coloured by slope
ggplot(m, aes(monotonicTime, heading, col = slope)) +
  geom_point(size = 0.2) +
  scale_color_viridis_c(name = "Slope", option = "turbo") +
  scale_y_continuous(breaks = c(0, 90, 180, 270, 360)) +
  labs(x = "Time", y = "Heading (deg)") +
  theme_light()

# Heading over time, coloured by aspect
# aspect is the direction the terrain faces
ggplot(m, aes(monotonicTime, heading, col = aspect)) +
  geom_point(size = 0.2) +
  scale_color_viridis_c(name = "Aspect") +
  scale_y_continuous(breaks = c(0, 90, 180, 270, 360)) +
  labs(x = "Time", y = "Heading (deg)") +
  theme_light()

# ── 7. Sensor diagnostics (focal trial) ───────────────────────────────────────

summary(m)

# Flight detection vs. variance of the sensor signal
ggplot(m, aes(monotonicTime, flightVarianceRadiansSquared, col = flightDetected)) +
  geom_point(size = 0.2) +
  theme_light()

ggplot(m, aes(flightDetected, log(flightVarianceRadiansSquared))) +
  geom_violin() +
  theme_light()

# Yaw output vs. raw wire yaw
plot(m$yawOutputDegPerSecond, m$wireYaw,
     xlab = "Yaw output (deg/s)", ylab = "Wire yaw", pch = ".")

# Sensor rotation in radians vs. degrees (should be a straight line)
plot(m$SensRotYRad, m$SensRotY, xlab = "SensRotYRad", ylab = "SensRotY", pch = ".")

# Sensor position
plot(m$SensPosX, m$SensPosY, xlab = "SensPosX", ylab = "SensPosY", pch = ".")
