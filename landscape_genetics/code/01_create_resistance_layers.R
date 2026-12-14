
### ================================================================
# Creation of environmental and hydrological resistance layers
# for Dendropsophus parviceps landscape genetics analyses.
#
# Resistance surfaces:
#   1. BIO18: precipitation of the warmest quarter
#   2. BIO15: precipitation seasonality
#   3. ENM: present-day habitat suitability
#   4. TRI: terrain ruggedness index
#   5. Rivers: river networks as potential barriers
#   6. Basins: watershed boundaries as potential barriers
#
# Continuous environmental and topographic variables are rescaled
# to a resistance range of 1-100 using min-max normalization.
#
# For hydrological layers, background cells receive resistance = 1
# and river or watershed-boundary cells receive resistance = 100.
### ================================================================

library(sf)
library(terra)

### ================================================================
### 1. SET INPUTS
### ================================================================

# Set this to the root directory of the repository on your computer.

project_dir <- getwd()

landscape_dir <- file.path(project_dir, "landscape_genetics")
data_dir <- file.path(landscape_dir, "data")

### ------------------------------------------------
### 1.1 OCCURRENCE DATA AND STUDY-AREA EXTENT
### ------------------------------------------------

# Thinned occurrence/locality file used to define the study-area extent.
# Required CSV columns: long, lat.

occ_file <- file.path(data_dir, "occurrences", "per_thin_thin5.csv")

occ <- read.csv(occ_file, stringsAsFactors = FALSE)

# Define the study-area extent using a 3-degree buffer
# around the minimum and maximum occurrence coordinates.
#
# Occurrence coordinates are assumed to be longitude and latitude
# in decimal degrees (WGS84).

model.par <- terra::ext(
  min(occ$long) - 3,
  max(occ$long) + 3,
  min(occ$lat) - 3,
  max(occ$lat) + 3
)

### ------------------------------------------------
### 1.2 ANALYSIS GRID AND TEMPLATE
### ------------------------------------------------

# Source raster defining the 30-arc-second analysis grid,
# template to use in rivers and basins

template_source_file <- file.path(
  data_dir, "environmental", "bio_1.tif"
)

# Crop the source raster to the study-area extent.
b1 <- terra::crop(
  terra::rast(template_source_file),
  model.par
)

# Define the analysis template.
tpl <- b1

### ------------------------------------------------
### 1.3 ENVIRONMENTAL RASTERS
### ------------------------------------------------

srtm <- file.path(
  data_dir, "environmental", "elev_ec.tiff"
)

bio18 <- file.path(
  data_dir, "environmental", "bio_18.tif"
)

bio15 <- file.path(
  data_dir, "environmental", "bio_15.tif"
)

enm <- file.path(
  data_dir, "environmental", "present_day_30s_chelsa.tiff"
)

# Load environmental rasters.
bio18 <- terra::rast(bio18)
b18 <- terra::crop(bio18, model.par)

bio15 <- terra::rast(bio15)
b15 <- terra::crop(bio15, model.par)

enm <- terra::rast(enm)

srtm <- terra::rast(srtm)

### ------------------------------------------------
### 1.4 HYDROLOGICAL VECTOR LAYERS
### ------------------------------------------------

rivers_shp <- file.path(
  data_dir, "hydrology", "HydroRIVERS_v10_sa.shp"
)

basins_shp <- file.path(
  data_dir, "hydrology", "hybas_sa_lev06_v1c.shp"
)

### ------------------------------------------------
### 1.5 OUTPUT DIRECTORY
### ------------------------------------------------

out_dir <- file.path(
  landscape_dir, "results", "resistance_layers"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

### ================================================================
### 2. HELPER FUNCTIONS
### ================================================================

# Convert original raster values to a resistance scale ranging
# from 1 to 100.
#
# inverse = FALSE:
# Higher original values correspond to higher resistance.
#
# inverse = TRUE:
# Lower original values correspond to higher resistance.

scale_1_100 <- function(x, inverse = FALSE) {
  
  lim <- terra::global(
    x,
    c("min", "max"),
    na.rm = TRUE
  )
  
  mn <- lim[1, "min"]
  mx <- lim[1, "max"]
  
  if (!is.finite(mn) || !is.finite(mx) || mx <= mn) {
    stop("Cannot scale raster: invalid or constant range.")
  }
  
  # Normalize original values to a 0–1 range.
  z <- (x - mn) / (mx - mn)
  
  # Reverse the relationship when lower values should
  # correspond to higher resistance.
  if (inverse) {
    z <- 1 - z
  }
  
  # Convert normalized values to a 1–100 resistance scale.
  z <- 1 + (z * 99)
  
  terra::clamp(
    z,
    lower = 1,
    upper = 100,
    values = TRUE
  )
}

### ================================================================
### 3. CLIMATE AND ENM RESISTANCE
### ================================================================


### ------------------------------------------------
### 3.1 BIO18: PRECIPITATION OF WARMEST QUARTER
### ------------------------------------------------

# BIO18 is cropped to the study-area extent.
# Lower precipitation is interpreted as higher resistance.

bio18_res <- scale_1_100(
  b18,
  inverse = TRUE
)

writeRaster(bio18_res, filename = file.path(out_dir, "res_bio18_1_100.tif"),
            overwrite = TRUE)

### ------------------------------------------------
### 3.2 BIO15: PRECIPITATION SEASONALITY
### ------------------------------------------------

# BIO15 is cropped to the study-area extent.
# Greater precipitation seasonality is interpreted as
# higher resistance.

bio15_res <- scale_1_100(
  b15,
  inverse = FALSE
)

writeRaster(bio15_res, filename = file.path(out_dir, "res_bio15_1_100.tif"),
            overwrite = TRUE)

### ------------------------------------------------
### 3.3 ENM: ENVIRONMENTAL SUITABILITY
### ------------------------------------------------

# The ENM was generated within the study-area extent.
# Therefore, it is not cropped or resampled here.
#
# Inverse suitability:
# Lower suitability is interpreted as higher resistance.

enm_res <- scale_1_100(
  enm,
  inverse = TRUE
)

writeRaster(enm_res, filename = file.path(out_dir, "res_enm_1_100.tif"),
            overwrite = TRUE)

### ================================================================
### 4. TOPOGRAPHIC RESISTANCE: TRI
### ================================================================

# Resample SRTM elevation to the 30-arc-second analysis grid.
# Bilinear interpolation is used for continuous elevation data.

elevation <- resample(srtm,  b1, method = "bilinear")

# Calculate Terrain Ruggedness Index (TRI) using
# an 8-neighbourhood.
#
tri <- terra::terrain(
  elevation,
  v = "TRI",
  neighbors = 8
)

# Direct relationship:
# Greater terrain ruggedness = higher resistance.

tri_res <- scale_1_100(
  tri,
  inverse = FALSE
)

writeRaster(tri_res, filename = file.path(out_dir, "res_tri_1_100.tif"),
            overwrite = TRUE)

### ================================================================
### 5. RIVER RESISTANCE
### ================================================================

# Resistance assignments:
# River cells = 100
# Background cells = 1

background_resistance <- 1
feature_resistance <- 100

# Read HydroRIVERS vector data.

rivers <- sf::st_read(
  rivers_shp,
  quiet = TRUE
)

# Transform rivers to the template CRS.

template_crs <- sf::st_crs(
  terra::crs(tpl)
)

rivers <- sf::st_transform(
  rivers,
  template_crs
)

# Crop river network to the analysis extent.

rivers <- sf::st_crop(
  rivers,
  model.par
)

# Initialize resistance raster with background resistance.

river_rast <- tpl

terra::values(river_rast) <- background_resistance

# Rasterize river network.
#
# All raster cells touched by river geometries are assigned
# resistance = 100.

river_rast <- terra::rasterize(
  terra::vect(rivers),
  river_rast,
  field = feature_resistance,
  background = background_resistance,
  touches = TRUE
)

# Save river resistance surface.

writeRaster(river_rast, filename = file.path(out_dir, "rivers_resistance.tif"),
            overwrite = TRUE)

### ================================================================
### 6. BASINS AS RESISTANCE
### ================================================================

# Basin boundaries are interpreted as potential barriers.
#
# The raster background receives resistance = 1.
# Basin boundary cells receive resistance = 100.
#
# This approach rasterizes boundaries only, not entire
# watershed polygons.

basins <- sf::st_read(
  basins_shp,
  quiet = TRUE
)

# Repair invalid geometries before spatial operations.

basins <- sf::st_make_valid(basins)

# Crop basin polygons to the study-area extent.

basins_crop <- sf::st_crop(
  basins,
  model.par
)

# Transform basin polygons to the template CRS.

basins <- sf::st_transform(
  basins_crop,
  sf::st_crs(terra::crs(tpl))
)

# Extract polygon boundaries.
basin_lines <- sf::st_boundary(
  basins
)

# Combine boundary geometries into a unified geometry.
basin_lines <- sf::st_union(
  basin_lines
)

# Repair geometries if necessary.
basin_lines <- sf::st_make_valid(
  basin_lines
)

# Convert sf geometry to terra vector.
basin_lines_v <- terra::vect(
  basin_lines
)

# Initialize raster using the analysis template.
# Background resistance = 1.

basins_rast <- terra::rast(tpl)
terra::values(basins_rast) <- 1


# Assign high resistance to basin boundary cells.
#
# touches = TRUE ensures that cells touched by the
# boundary lines are included in the rasterization.

basin_resistance_value <- 100

basins_lines_rast <- terra::rasterize(
  basin_lines_v,
  basins_rast,
  field = basin_resistance_value,
  background = 1,
  touches = TRUE
)

writeRaster(basins_lines_rast, filename = file.path(out_dir, "basins_resistance100.tif"),
            overwrite = TRUE)

### ================================================================
### 7. REPORT OUTPUT FILES
### ================================================================

cat("\n============================================\n")
cat("RESISTANCE LAYERS SUCCESSFULLY CREATED\n")
cat("============================================\n")

cat("\nOutput directory:\n")
cat(out_dir, "\n")

cat("\nGenerated files:\n")

print(
  list.files(
    out_dir,
    full.names = FALSE
  )
)

cat("\n============================================\n")
cat("SCRIPT COMPLETED\n")
cat("============================================\n")
