# Load required libraries
library(terra)
library(dplyr)
library(sf)

# Load or create raster (alps) and points (moths[[1]])
# alps <- get_elev_raster(moths[[1]], z = 10, expand = 1) # Elevation raster
# a <- terra::rast(alps) # Convert to 'terra' raster object

# Filter for specific tag_id and extract points
tag <- moths[[1]] %>% dplyr::filter(tag_id == tags[5])

# Create a line geometry connecting the points
line <- terra::vect(cbind(tag$longitude, tag$latitude), type = "lines", crs = crs(a))



extract_elevation_segments(raster = a, coords = st_coordinates(tag), crs = crs(a))

# Extract raster values along the line
along <- terra::extractAlong(a, line)

# Add index to match points and extracted elevations
along$index <- seq_len(nrow(along))

# Merge the extracted values with the original points
elevation_data <- cbind(tag, along)

library(ggplot2)

# Plot elevation profile
ggplot(elevation_data, aes(x = along$distance, y = along$elevation)) +
  geom_line() +
  geom_point() +
  labs(x = "Distance Along Line (m)", y = "Elevation (m)", title = "Elevation Profile") +
  theme_minimal()
