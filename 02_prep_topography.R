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


# # ---- Slope position (TPI) and surface relief ratio ----
w         <- matrix(1, win, win)
elev_mean <- focal(elev, w, fun = "mean", na.rm = TRUE)
elev_min  <- focal(elev, w, fun = "min",  na.rm = TRUE)
elev_max  <- focal(elev, w, fun = "max",  na.rm = TRUE)

slope_pos <- elev - elev_mean                                 # + upper slopes/ridges, - valleys
srr       <- (elev_mean - elev_min) / (elev_max - elev_min)   # Pike & Wilson 1971; NA in perfectly flat windows





# ---- Stack, trim to template, mask, save ----
terr <- c(elev, aspect_deg, slope_pct,slope_deg, scos, ssin, sar, curv, trasp,slope_pos,srr) 

names(terr) <- c("elevation", "aspect", "PctSlope", "DegSlope", "SCOS", "SSIN", "SurfAspectRatio","Curv", "TRASP","slopePosition","SurfReliefRatio")
terr <- crop(terr, btrast) |> mask(btrast)            
compareGeom(terr, btrast)   # TRUE = lines up with the template

for (n in names(terr)) {
  writeRaster(terr[[n]], path(out_dir, paste0(n, ".tif")), overwrite = TRUE)
}

# # run a single 
# tif <- slope_pos
# names(tif) <- "slopePosition"
# tif <- crop(tif, btrast) |> mask(btrast)    
# compareGeom(tif, btrast) 
# writeRaster(tif, path(out_dir, "slopePosition.tif"), overwrite = TRUE)

# remove written out files
# rm(elev_min)
# rm(elev_max)
# rm(elev_mean)
# rm(srr)
# rm(src)
# rm(grid)
# rm(grid_poly)


#-------------------------------------------------------------------------------
# Compound Topographic Index: CTI = ln(As / tan(slope))
#
# R/terra adaptation of cti.py (and getZFactor from geomorph_routines_module.py)
#   by Jeff Evans and Jim Oakleaf, 2014
#   https://github.com/jeffreyevans/GradientMetrics
# Licence:   Attribution-ShareAlike 4.0 International (CC BY-SA 4.0)
#-------------------------------------------------------------------------------
# https://github.com/jeffreyevans/GradientMetrics/blob/master/scripts/cti.py

  elev
  z_units = "Meter"
  filename = "cti.tif"
  flow_dir = NULL
  z_factor  <- 1
  cell_size <- yres(elev)

  # Elevation in horizontal units. The placeholder projected CRS makes terra use
  # planar distances, as the ArcGIS script does, even for a lon/lat DEM.
  planar <- elev * z_factor
  crs(planar) <- "EPSG:3005"
  
  # Flow direction
  if (is.null(flow_dir)) {
    fd <- terrain(planar, v = "flowdir")
    crs(fd) <- crs(elev)
  } else {
    fd <- if (is.character(flow_dir)) rast(flow_dir) else flow_dir
    if (!same.crs(elev, fd)) {
      stop("Both DEM and Flow Direction datasets must use the same coordinate system.")
    }
    compareGeom(elev, fd, crs = FALSE)      # same extent and resolution
  }
  
  # Upslope cells, including the cell itself (ArcGIS: FlowAccumulation + 1).
  # Headwater cells are always the minimum, so rescaling them to 1 is correct
  # whether or not flowAccumulation() counts the cell itself.
  acc <- flowAccumulation(fd)
  acc <- acc - global(acc, "min", na.rm = TRUE)[1, 1] + 1
  
  # Slope in radians (Horn's 8-neighbour method, as in ArcGIS)
  slope <- terrain(planar, v = "slope", neighbors = 8, unit = "radians")
  crs(slope) <- crs(elev)
  
  tan_slope <- ifel(slope > 0, tan(slope), 0.001)
  out <- log(acc * cell_size / tan_slope)
  out <- mask(out, elev)
  names(out) <- "cti"
  writeRaster(out, path(out_dir, "CTI.tif"), overwrite = FALSE, datatype = "FLT4S")

