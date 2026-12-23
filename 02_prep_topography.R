### Prepare Topographic Features 

# the original metrics were calculate by Ferster et al. 2014. Using ArcGIS Tool box 
# the pythin code to replicate these calculations are found here: 
# https://github.com/jeffreyevans/GradientMetrics/tree/master

# TODO: The neighbourhood window is not specified in niotes or Ferster 2014 so using a best guess?

# aspect 
# Pct Slope
# Deg slope
# SCOS 
# SSIN
# CTI 
# Curv
# slope position 
# Surf Relief ratio
# Surf Aspect rasterizeGeom
# TRASP

library(bcmaps)
library(dplyr)
library(fs)
library(bcdata)
library(terra)
library(sf)
library(purrr)

basedir <- path("01_base_data")
out_dir   <- path(basedir, "terrain")
dir_create(out_dir)

##################################################################################
# read in DEM 

# mrdem <- rast("/vsicurl/https://canelevation-dem.s3.ca-central-1.amazonaws.com/mrdem-30/mrdem-30-dtm.tif")
# aoi_v <- project(vect(aoi), crs(mrdem))
# dem <- crop(mrdem, aoi_v) |>
#   project("EPSG:3005", res = 25) |>
#   mask(vect(aoi))
# 
# names(dem) <- "elevation"
# writeRaster(dem, path(basedir, "dem_mrdem_25m_aoi.tif"), overwrite = TRUE)

# 1) NRCan MRDEM (30 m, covers all of Canada) - replaces former Canadian Digital Elevation Model (CDEM), 
#  Digital Surface Model and a Digital Terrain Model at 30 metres resolution, 
# referenced to the Canadian Geodetic Vertical Datum 2013 (CGVD2013).

# using the 25m template as the base
btrast <- rast(path(basedir, "template_BuMo_25m.tif"))[["pixid_25"]] 
src    <- rast("/vsicurl/https://canelevation-dem.s3.ca-central-1.amazonaws.com/mrdem-30/mrdem-30-dtm.tif")

buf_cells <- 80    # 80 x 25 m = 2 km margin (was 20 cells at 100 m)
win       <- 37    # 37 x 25 m = about 900 m neighbourhood (was 9 cells at 100 m); keep it odd

grid <- extend(btrast, buf_cells)
L    <- res(grid)[1]  

# ---- Elevation ---- expanded raster size 
grid_poly <- project(as.polygons(ext(grid), crs = crs(grid)), crs(src))
elev <- crop(src, buffer(grid_poly, 1000), snap = "out") |>
  project(grid, method = "bilinear")

# ---- Slope and aspect ----
slope_rad  <- terrain(elev, "slope",  unit = "radians")
aspect_deg <- terrain(elev, "aspect", unit = "degrees")
flat       <- slope_rad == 0
aspect_deg <- ifel(flat, NA, aspect_deg)            # aspect is undefined on flat cells
aspect_rad <- aspect_deg * pi / 180

slope_deg <- slope_rad * 180 / pi
slope_pct <- tan(slope_rad) * 100

# ---- SCOS / SSIN (Stage 1976): slope x cos/sin of aspect ----
scos <- ifel(flat, 0, tan(slope_rad) * cos(aspect_rad))   # + north-facing, - south-facing
ssin <- ifel(flat, 0, tan(slope_rad) * sin(aspect_rad))   # + east-facing,  - west-facing

# ---- Surface area ratio (Berry 2002): 3D surface area / flat cell area ----
sar <- 1 / cos(slope_rad)

# # ---- TRASP (Roberts & Cooper 1989): 0 = cool NNE (30 deg), 1 = warm SSW (210 deg) ----
# topographic radiation Aspect index
trasp <- (1 - cos((aspect_deg - 30) * pi / 180)) / 2

# # ---- Curvature (Zevenbergen & Thorne): + convex (ridges), - concave (hollows) ----
# positive is convex, ridges, zero = flat , negative = values 
lap  <- matrix(c(0, 1, 0,
                 1, -4, 1,
                 0, 1, 0), nrow = 3)
curv <- -100 * focal(elev, w = lap, fun = "sum") / L^2











# ---- Stack, trim to template, mask, save ----
terr <- c(elev, aspect_deg, slope_pct,slope_deg, scos, ssin, sar, curv, trasp)

names(terr) <- c("elevation", "aspect", "PctSlope", "DegSlope", "SCOS", "SSIN", "STI",
                 "Curv", "slopePosition", "SurfReliefRatio", "SurfAspectRatio", "TRASP")

terr <- crop(terr, btrast) |> mask(btrast)
compareGeom(terr, btrast)   # TRUE = lines up with the template

for (n in names(terr)) {
  writeRaster(terr[[n]], path(out_dir, paste0(n, ".tif")), overwrite = TRUE)
}

# # ---- Slope position (TPI) and surface relief ratio ----
w         <- matrix(1, win, win)
elev_mean <- focal(elev, w, fun = "mean", na.rm = TRUE)
elev_min  <- focal(elev, w, fun = "min",  na.rm = TRUE)
elev_max  <- focal(elev, w, fun = "max",  na.rm = TRUE)

slope_pos <- elev - elev_mean                                 # + upper slopes/ridges, - valleys
srr       <- (elev_mean - elev_min) / (elev_max - elev_min)   # Pike & Wilson 1971; NA in perfectly flat windows

# # ---- CTI (compound topographic / wetness index): ln(catchment area / tan slope) ----
# fdir <- terrain(elev, "flowdir")
# facc <- flowAccumulation(fdir)
# sca  <- ifel(facc < 1, 1, facc) * L                   # specific catchment area (m2 per m of contour)
# tanb <- ifel(tan(slope_rad) < 0.001, 0.001, tan(slope_rad))
# cti  <- log(sca / tanb)


#-------------------------------------------------------------------------------
# Name:      cti.R
# Purpose:   Compound Topographic Index: CTI = ln(As / tan(slope))
#
# R/terra adaptation of cti.py (and getZFactor from geomorph_routines_module.py)
#   by Jeff Evans and Jim Oakleaf, 2014
#   https://github.com/jeffreyevans/GradientMetrics
# Licence:   Attribution-ShareAlike 4.0 International (CC BY-SA 4.0)
#-------------------------------------------------------------------------------
# https://github.com/jeffreyevans/GradientMetrics/blob/master/scripts/cti.py


# Multiplier that puts elevation in the same units as the horizontal coordinates
get_z_factor <- function(dem, z_units = c("Meter", "Feet")) {
  z_units <- match.arg(z_units)
  
  # if (is.lonlat(dem)) {
  #   # Length of one degree of longitude at the raster's middle latitude
  #   mid_lat <- abs((ymin(dem) + ymax(dem)) / 2) * pi / 180
  #   units_per_degree <- 111412.84 * cos(mid_lat) - 93.5 * cos(3 * mid_lat)
  #   if (z_units == "Feet") units_per_degree <- units_per_degree * 3.28084
  #   return(1 / units_per_degree)
  # }
  
  xy_in_m <- linearUnits(dem)              # metres per horizontal map unit
  if (is.na(xy_in_m) || xy_in_m <= 0) stop("Cannot read the DEM's linear units.")
  z_in_m <- if (z_units == "Feet") 0.3048 else 1
  z_in_m / xy_in_m
}

# dem       SpatRaster or file path (fill depressions first)
# flow_dir  optional D8 flow direction (ESRI codes 1, 2, 4, ... 128),
#           SpatRaster or file path; calculated from the DEM if NULL
# z_units   elevation units: "Meter" or "Feet"
# filename  optional output path, e.g. "cti.tif"
cti <- function(dem, flow_dir = NULL, z_units = c("Meter", "Feet"),
                filename = "", overwrite = TRUE) {
  z_units <- match.arg(z_units)
  
  if (is.character(dem)) dem <- rast(dem)
  if (nlyr(dem) != 1) stop("The DEM must have a single layer.")
  dem_crs <- crs(dem)
  if (dem_crs == "") stop("The DEM has no coordinate system.")
  
  z_factor  <- get_z_factor(dem, z_units)
  cell_size <- yres(dem)
  if (is.lonlat(dem)) cell_size <- cell_size / z_factor
  
  message("Running CTI ......")
  
  # Elevation in horizontal units. The placeholder projected CRS makes terra use
  # planar distances, as the ArcGIS script does, even for a lon/lat DEM.
  planar <- dem * z_factor
  crs(planar) <- "EPSG:3857"
  
  # Flow direction
  if (is.null(flow_dir)) {
    fd <- terrain(planar, v = "flowdir")
    crs(fd) <- dem_crs
  } else {
    fd <- if (is.character(flow_dir)) rast(flow_dir) else flow_dir
    if (!same.crs(dem, fd)) {
      stop("Both DEM and Flow Direction datasets must use the same coordinate system.")
    }
    compareGeom(dem, fd, crs = FALSE)      # same extent and resolution
  }
  
  # Upslope cells, including the cell itself (ArcGIS: FlowAccumulation + 1).
  # Headwater cells are always the minimum, so rescaling them to 1 is correct
  # whether or not flowAccumulation() counts the cell itself.
  acc <- flowAccumulation(fd)
  acc <- acc - global(acc, "min", na.rm = TRUE)[1, 1] + 1
  
  # Slope in radians (Horn's 8-neighbour method, as in ArcGIS)
  slope <- terrain(planar, v = "slope", neighbors = 8, unit = "radians")
  crs(slope) <- dem_crs
  
  tan_slope <- ifel(slope > 0, tan(slope), 0.001)
  out <- log(acc * cell_size / tan_slope)
  out <- mask(out, dem)
  names(out) <- "cti"
  
  if (filename != "") {
    out <- writeRaster(out, filename, overwrite = overwrite, datatype = "FLT4S")
  }
  
  message("CTI Complete")
  out
}

# Example ----------------------------------------------------------------------
# cti_r <- cti("dem_filled.tif", z_units = "Meter", filename = "cti.tif")
# plot(cti_r)
#
# With an existing flow direction raster:
# cti_r <- cti("dem_filled.tif", flow_dir = "flowdir.tif", filename = "cti.tif")






# ---- Stack, trim to template, mask, save ----
terr <- c(elev, aspect_deg, slope_pct, slope_deg, scos, ssin, cti,
          curv, slope_pos, srr, sar, trasp)
names(terr) <- c("elevation", "aspect", "slope_pct", "slope_deg", "scos", "ssin", "cti",
                 "curvature", "slope_position", "srr", "sar", "trasp")

terr <- crop(terr, btrast) |> mask(btrast)
compareGeom(terr, btrast)   # TRUE = lines up with the template

for (n in names(terr)) {
  writeRaster(terr[[n]], path(out_dir, paste0(n, ".tif")), overwrite = TRUE)
}

# 
# install.packages("whitebox")

library(whitebox)
f_dem <- path(out_dir, "elev_buf.tif"); writeRaster(elev, f_dem, overwrite = TRUE)
f_br  <- path(out_dir, "elev_breached.tif")
f_sca <- path(out_dir, "sca.tif")
f_slp <- path(out_dir, "slope_wbt.tif")
f_cti <- path(out_dir, "cti_wbt.tif")

wbt_breach_depressions_least_cost(f_dem, f_br, dist = 10)
wbt_d_inf_flow_accumulation(f_br, f_sca, out_type = "Specific Contributing Area")
wbt_slope(f_br, f_slp, units = "degrees")
wbt_wetness_index(f_sca, f_slp, f_cti)

cti <- rast(f_cti)   # put this in the stack in place of the terra version



