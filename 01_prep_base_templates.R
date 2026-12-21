# 01_ generate_base_data and fire data perimeters
################################################################################
# 1) Generate a base template at 100m and 25m with provincial alignment to entire BC
# Inputs: AOI (with buffer) and AOI (without) as spatial files (.gpkg)
# outputs: tif (100m res template) at bounding box and at AOI extent


###############################################################################3
# 2) Extract fire perimeters, using NBAC as default and BC historic? for prior to 1972 fires?
# 



library(dplyr)
library(fs)
library(bcdata)
library(terra)
library(sf)
library(purrr)

basedir <- path("01_base_data")

# generate folder if not already exisits. 
if(!dir.exists(basedir)){dir.create(basedir)}

##################################################################################
## 1) Generate base templates 
# Manual process: save 2 x aois in this folder 1) AOI_50k Bounday, 2)  AOI internal 

# read in the 50k aoi buffer 
aoi <- st_read(path(basedir, "Bumo_aoi_50k.gpkg"))
aoibbox <- st_bbox(aoi) # bounding box
aoiv <- vect(aoi)

# generate a standardized BC raster 
prov.rast <- rast(
  xmin = 159587.5, xmax = 1881187.5,
  ymin = 173787.5, ymax = 1748187.5,
  resolution = 100, crs = "EPSG:3005"
)

# 1) create a pix id with every cell (BBOX extent)
bbtrast <- crop(prov.rast, ext(aoibbox[c("xmin", "xmax", "ymin", "ymax")]))
bbtrast <- init(bbtrast, "cell")
names(bbtrast) <- "pixid"
writeRaster(bbtrast, path(basedir, "template_bboxBuMo.tif"),  datatype = "INT4S", overwrite = TRUE)

# 2) create a pix id with only AOI cells (AOI extent)
btrast <- crop(prov.rast, aoiv)
inside <- rasterize(aoiv, btrast)
v <- values(inside, mat = FALSE)
v[!is.na(v)] <- seq_len(sum(!is.na(v)))
values(btrast) <- v
names(btrast) <- "pixid"
#print(btrast); plot(aoiv); plot(btrast)
writeRaster(btrast, path(basedir, "template_BuMo.tif"),  datatype = "INT4S", overwrite = TRUE)

# check the matching res and 
#a <- c(bbtrast, btrast)

# 3) create a subset raster of 25m template nested in the 100 m template # this has two raster id vals 
# one based on original 
btrast25 <- disagg(btrast, fact = 4)   # each 25 m cell keeps the pixid of its 100 m cell
names(btrast25) <- "pixid"

# Give every 25 m cell its own ID as well
pixid_25 <- init(btrast25, "cell")
names(pixid_25) <- "pixid_25"
btrast25 <- c(pixid_25, btrast25) 
writeRaster(btrast25, path(basedir, "template_BuMo_25m.tif"),
            datatype = "INT4S", overwrite = TRUE)


#btrast25 <- rast(path(basedir, "template_BuMo_25m.tif"))


#################################################################################

# 2) Download fire perimeters - NBAC
#https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/
#https://cwfis.cfs.nrcan.gc.ca/en/catalogue/results/537a1fd0-698e-4a7b-85a1-e02581ae78b2

# note it looks like the location of the download changed in Dec 2026 to shift .shp to 
# archive folder? Seems like a mistake and the link below should be verified to check to 
# correct location

years    <- 2014:2024
nbac_url_all <- "https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/archive/NBAC_1972to2025_20260513_shp.zip"
dl_dir   <- path(basedir, "nbac")
dir_create(dl_dir)
# where it is saved to
zip_path <- path(dl_dir, "NBAC_1972to2025_20260513_shp.zip")

if (!file_exists(zip_path)) {
  download.file(nbac_url_all, zip_path, mode = "wb")
}

# Note: if this has time out issues may need to download manually
unzip(zip_path, exdir = path_ext_remove(zip_path))
src <- dir_ls(path_ext_remove(zip_path), regexp = "\\.(shp|gpkg)$", recurse = TRUE)[1]

layer_crs <- st_layers(src)$crs[[1]]
#aoi_wkt   <- sf::st_as_text(st_transform(aoi, layer_crs))
aoi_wkt <- aoi |>
  st_transform(layer_crs) |>
  st_geometry() |>
  st_union() |>
  st_as_text()

nbac <- st_read(src, wkt_filter = aoi_wkt, quiet = TRUE) |> 
    st_transform(3005) |> 
    filter(YEAR %in% years)

# # 3. Clip to the AOI and calculate areas
nbac_aoi <- nbac |>
   st_make_valid() |>
   st_intersection(aoi) |>
   st_collection_extract("POLYGON") |>
   mutate(area_ha = as.numeric(st_area(geometry)) / 10000)

st_write(nbac_aoi, path(basedir, "nbac_raw_perims_2014_2024_aoi.gpkg"),  delete_dsn = TRUE)


###############################################################################
# modify the perimeter to remove holes and buffer (Andison 2012 methods)
nbac_aoi

# Fill all holes: keep only the outer ring of each polygon
remove_holes <- function(x) {
  g <- lapply(st_geometry(x), function(geom) {
    if (inherits(geom, "POLYGON")) st_polygon(geom[1])
    else st_multipolygon(lapply(geom, function(p) p[1]))
  })
  st_geometry(x) <- st_sfc(g, crs = st_crs(x))
  x
}

buffer_m <- 200   # parts closer than 2 x buffer_m (100 m) are joined

fires_clean <- nbac_aoi |> 
  st_make_valid() |>
  group_by(NFIREID) |>         
  st_buffer(buffer_m) |>                         # grow: closes gaps between parts
  remove_holes() |>                              # fill unburned islands
  st_buffer(-buffer_m) |>                        # shrink back to the original edge
  st_make_valid()

st_write(fires_clean, path(basedir, "nbac_filled_perims_2014_2024_aoi.gpkg"),  delete_dsn = TRUE)



# 2) Download fire perimeters version 2- Provincial 
bc_perims <- bcdc_query_geodata("WHSE_LAND_AND_NATURAL_RESOURCE.PROT_HISTORICAL_FIRE_POLYS_SP") |> 
  filter(INTERSECTS(aoi), FIRE_YEAR >= 2014, FIRE_YEAR <= 2024) |> 
  collect()

st_write(bc_perims, path(basedir, "bcfireperims_2014_2024_aoi.gpkg"),  delete_dsn = TRUE)

