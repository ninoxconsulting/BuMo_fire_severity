# 01_ generate_base_data and fire data perimeters
################################################################################
# 1) Generate a base template at 100m and 25m with provincial alignment to entire BC
# Inputs: AOI (with buffer) and AOI (without) as spatial files (.gpkg)
# outputs: tif (100m res template) at bounding box and at AOI extent

###############################################################################3
# 2) Extract fire perimeters, using NBAC as default and BC historic? for prior to 1972 fires?
# fill the holes and then output 

# 2a) Run fire event coding (from Ceres repo to check outputs)

####################################################################################
# 3) Generate a base raster with only the fire pixals within the selected. 



# set up session 

library(dplyr)
library(fs)
library(bcdata)
library(terra)
library(sf)
library(purrr)
library(lubridate)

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

writeRaster(btrast25, path(basedir, "template_BuMo_25m.tif"),datatype = "INT4S", overwrite = TRUE)

# # >>> CHECK 
# temp   <- rast(path(basedir, "template_BuMo.tif"))
# temp25 <- rast(path(basedir, "template_BuMo_25m.tif"))
# 
# i <- unique(round(c(seq(1, ncell(temp25), length.out = 100000), ncell(temp25) - 0:1000)))
# id25      <- temp25[["pixid_25"]][i][, 1]
# id100     <- temp25[["pixid"]][i][, 1]
# id100_ref <- extract(temp[["pixid"]], xyFromCell(temp25, i))[, 1]
# 
# stopifnot(
#   "IDs are not saved as INT4S"                       = all(c(datatype(temp), datatype(temp25)) == "INT4S"),
#   "pixid_25 is not exact"                            = all(id25 == i),
#   "pixid in the 25 m file does not match the 100 m"  = identical(is.na(id100), is.na(id100_ref)) &&
#     all(id100 == id100_ref, na.rm = TRUE),
#   "25 m cells are not nested 4 x 4 in the 100 m"     = all(dim(temp25)[1:2] == 4 * dim(temp)[1:2])
# )
# message("Templates OK: pixid 1 to ", format(minmax(temp)[2, 1], big.mark = ","),
#         ", pixid_25 1 to ", format(ncell(temp25), big.mark = ","))
# # <<< END CHECK



#################################################################################

# 2) Download fire perimeters - NBAC
#https://cwfis.cfs.nrcan.gc.ca/downloads/nbac/
#https://cwfis.cfs.nrcan.gc.ca/en/catalogue/results/537a1fd0-698e-4a7b-85a1-e02581ae78b2

# note it looks like the location of the download changed in Dec 2026 to shift .shp to 
# archive folder? Seems like a mistake and the link below should be verified to check to 
# correct location

# TODO: potentially define fire events see: https://github.com/CeresBarros/LIM_FireSevModels/blob/main/R/R_tools/Useful_functions.R#L7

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

clean_date <- function(x) {
  x <- as.Date(x)
  dplyr::if_else(x < as.Date("1900-01-01"), as.Date(NA), x)
}

nbac_aoi <- nbac_aoi |> 
  mutate(start_date = dplyr::coalesce(clean_date(HS_SDATE), clean_date(AG_SDATE)),
         end_date = dplyr::coalesce(clean_date(HS_EDATE), clean_date(AG_EDATE)),
         duration_days = as.numeric(end_date-start_date),
         FIRE_YEAR = YEAR, 
         FIRE_ID = GID, 
         startJulDay = yday(start_date))
      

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




# # 2) Download fire perimeters version 2- Provincial 
# bc_perims <- bcdc_query_geodata("WHSE_LAND_AND_NATURAL_RESOURCE.PROT_HISTORICAL_FIRE_POLYS_SP") |> 
#   filter(INTERSECTS(aoi), FIRE_YEAR >= 2014, FIRE_YEAR <= 2024) |> 
#   collect()
# 
# st_write(bc_perims, path(basedir, "bcfireperims_2014_2024_aoi.gpkg"),  delete_dsn = TRUE)
# 


#' ###################################################################################
#' # Additional checks using Ceres original coding for fire events etc. 
#' # note a visual check of these shows some divergence from estimates above 
#' 
#' # notes form Ceres coding: 
#' #https://github.com/CeresBarros/LIM_FireSevModels/blob/main/R/R_tools/Useful_functions.R#L7
#' 
#' ## ------------------------------------------------------
#' ## USEFUL FUNCTIONS
#' ##
#' ## Ceres: March 2020
#' ## ------------------------------------------------------
#' 
#' ## DEFINE FIRE EVENTS -----------------------
#' 
#' #' Define fire events from severity polygons
#' #'
#' #' Wrapper around [.calculateFireEvents()] that builds fire events for every
#' #' fire in `sfObj`. Following Andison (2012), a fire event is composed of
#' #' disturbed patches (severity/mortality >= 95%), island remnants
#' #' (severity < 95%, surrounded by disturbed patches) and matrix remnants
#' #' (undisturbed, partially surrounded by disturbed patches).
#' #'
#' #' @param sfObj a Simple Features (`sf`) object of severity polygons.
#' #' @param fireNAMES character. Name of the column/attribute holding fire IDs/names.
#' #' @param fireVARS `NULL`, or a vector of variable names/indices to retain.
#' #' @param crsProj projection string to use. If `NULL` (default) the projection
#' #'   of `sfObj` is used; otherwise `sfObj` is reprojected.
#' #' @param buff.dist numeric. Buffer distance used to define fire events.
#' #' @param PLOT logical. Whether to plot the resulting fire events.
#' #' @param SAVE logical. Whether to save the fire events as a shapefile.
#' #' @param outputDIR directory to save into (created if non-existent). Required when `SAVE = TRUE`.
#' #' @param fileNAME output file name prefix (".shp" is appended). Required when `SAVE = TRUE`.
#' #' @param overwrite logical. Passed to `sf::st_write(delete_layer = )`.
#' #'
#' #' @return an `sf` object binding the fire events for all fires.
#' #' @author Ceres Barros
#' #' @seealso [.calculateFireEvents()]
#' defineFireEvents <- function(sfObj, fireNAMES = NULL, fireVARS = NULL, crsProj = NULL, buff.dist = NULL, PLOT = TRUE, SAVE = TRUE,
#'                              outputDIR = NULL, fileNAME = NULL, overwrite = TRUE) {
#' 
#'   ## testing start  
#'   # sfObj = nbac_aoi
#'   # fireNAMES = "GID"
#'   # fireVARS = NULL
#'   # crsProj = crs(nbac_aoi)
#'   # buff.dist = 200
#'   # PLOT = TRUE
#'   # SAVE = TRUE
#'   # outputDIR = NULL
#'   # fileNAME = NULL
#'   # overwrite = TRUE
#'   ## testing end  
#'   
#'   ## checks
#'   if(any(class(sfObj) != c("sf", "data.frame"))) stop ("sfObj must be an sf object")
#'   if(is.null(buff.dist)) stop("Define a buffer distance")
#'   if(is.null(fireNAMES)) stop("Provide the name of the fire ID variable")
#'   if(SAVE & is.null(outputDIR)) stop("SAVE is TRUE, but output folder is not defined")
#'   if(SAVE & is.null(fileNAME)) stop("SAVE is TRUE, but file name prefix is not defined")
#' 
#'   ## DEFINE PROJECTION AND RE-PROJECT IF NEED BE
#'   crsProj <- if (is.null(crsProj)) crs(sfObj) else crs(crsProj)
#' 
#'   if (!same.crs(crsProj, crs(sfObj))) {
#'     warning("Reprojecting sfObj to selected projection")
#'     sfObj <- st_transform(sfObj, crs = st_crs(crsProj))
#'   }
#' 
#'   ## Get vector of fire names
#'   fire.ls <- unique(eval(parse(text = paste0("sfObj$", fireNAMES))))
#' 
#'   ## CHECK FIRE VARIABLES
#'   if(is.numeric(fireVARS)) fireVARS <- names(sfObj)[fireVARS]
#' 
#'   if(!is.null(fireVARS)) cat(paste0("Using the following fire variables: ", paste0(fireVARS, collapse =", ")), "\n")
#' 
#'   ## CALCULATE FIRE EVENTS
#'   fireEvent.ls <- lapply(fire.ls, FUN = .calculateFireEvents,
#'                          sfObj = sfObj, fireNAMES = fireNAMES, fireVARS = fireVARS,
#'                          crsProj = crsProj, buff.dist = buff.dist)
#' 
#'   # Stopping here 
#'   fireEvent.all <- do.call(rbind, fireEvent.ls)
#' 
#'   if(PLOT) plot(fireEvent.all, key.pos = 1)
#' 
#'   ## SAVE AS SHAPEFILE
#'   if(SAVE) {
#'     ## clean ws before saving
#'     rm(fireEvent.ls, sfObj); gc(reset = TRUE)
#' 
#'     if(!dir.exists(outputDIR)) dir.create(outputDIR, recursive = TRUE)
#'     st_write(fireEvent.all, path(basedir, "nbac_fire_event_perims.gpkg"), delete_layer = overwrite)
#'   }
#' 
#'   return(fireEvent.all)
#' }
#' 
#' 
#' ## CALCULATE FIRE EVENTS -----------------------
#' 
#' #' Build a fire event for a single fire
#' #'
#' #' Internal worker for [defineFireEvents()]. For one fire, buffers the fire
#' #' perimeter out then in to derive the event perimeter, and classifies the
#' #' resulting geometry into disturbed patches, island remnants and matrix
#' #' remnants following Andison (2012).
#' #'
#' #' @param fire the fire ID/name to process (an element of `sfObj[[fireNAMES]]`).
#' #' @param sfObj a Simple Features (`sf`) object of severity polygons.
#' #' @param fireNAMES character. Name of the column/attribute holding fire IDs/names.
#' #' @param fireVARS `NULL`, or a vector of variable names/indices to retain.
#' #' @param crsProj projection to use for the constructed geometries.
#' #' @param buff.dist numeric. Buffer distance used to define the fire event.
#' #'
#' #' @return an `sf` object for the single fire, with a `PatchType` column.
#' #' @author Ceres Barros
#' #' @keywords internal
#' .calculateFireEvents <- function(fire, sfObj, fireNAMES, fireVARS,
#'                                  crsProj, buff.dist) {
#'   
#'   # # testing 
#'   #fire = "2017_3097"
#'   #fire = fire.ls[1]
#'   #   sfObj = sfObj
#'   #   fireNAMES = fireNAMES
#'   #   fireVARS = fireVARS
#'   #   crsProj = crsProj
#'   #   buff.dist = buff.dist
#'   # # end testing 
#'   
#'   print(as.character(fire))
#' 
#'   firePolys <- eval(parse(text = paste0("sfObj$", fireNAMES))) == fire
#' 
#'   if (is.null(fireVARS)) {
#'     sf.fire <- sfObj[firePolys, c(fireNAMES)]
#'   } else sf.fire <- sfObj[firePolys, c(fireNAMES, fireVARS)]
#' 
#'   ## CALCULATE FIRE AND EVENT PERIMETERS - buffer out and then in.
#'   firePerim <- st_union(sf.fire$geometry)
#'   outerBuff <- st_buffer(firePerim, dist = buff.dist)
#'   eventPerim <- st_buffer(outerBuff, dist = -buff.dist)
#' 
#'   ## REMOVE INNER MATRIX HOLES FROM EVENT AND ORIGINAL FIRE PERIMETER
#'   ## (i.e. unburnt patches surrounded by fire)
#'   if(class(eventPerim)[1] == "sfc_MULTIPOLYGON") {
#'     noHolesEventPerim <- st_sfc(st_multipolygon(lapply(eventPerim[[1]], function(x) x[1])), crs = st_crs(crsProj))
#'     noHolesEventPerim <- st_union(noHolesEventPerim)  ## union to account for disturbed patches inside inner matrix, nested within larger disturbed patches
#'   } else {
#'     noHolesEventPerim <- st_sfc(st_multipolygon(lapply(eventPerim[1], function(x) x[1])), crs = st_crs(crsProj))
#'     noHolesEventPerim <- st_union(noHolesEventPerim) ## union to account for disturbed patches inside inner matrix, nested within larger disturbed patches
#'   }
#' 
#'   if(class(firePerim)[1] == "sfc_MULTIPOLYGON") {
#'     noHolesFirePerim <- st_sfc(st_multipolygon(lapply(firePerim[[1]], function(x) x[1])), crs = st_crs(crsProj))
#'     noHolesFirePerim <- st_union(noHolesFirePerim)
#'   } else {
#'     noHolesFirePerim <- st_sfc(st_multipolygon(lapply(firePerim[1], function(x) x[1])), crs = st_crs(crsProj))
#'     noHolesFirePerim <- st_union(noHolesFirePerim)
#'   }
#' 
#'   ## EXTRACT INNER MATRIX HOLES PRODUCED BY BUFFERING - these will determine what the inner matrix remnants are
#'   bufferedHoles <- st_difference(noHolesEventPerim, eventPerim)
#' 
#'   ## EXTRACT ALL REMNANTS PRODUCED BY BUFFERING (except holes)
#'   allResiduals <- st_difference(eventPerim, firePerim)
#' 
#'   ## CALCULATE INTERSECTIONS (TOUCH) BETWEEN HOLES AND RESIDUALS
#'   if(length(bufferedHoles) > 0) {
#'     if(class(allResiduals)[1] == "sfc_MULTIPOLYGON") {
#'       remnHoleInters  <- sapply(allResiduals[[1]], FUN = function(sfgpoly) {
#'         sfcpoly <- st_sfc(list = st_polygon(sfgpoly[1]), crs = st_crs(crsProj))
#'         st_intersects(sfcpoly, bufferedHoles, sparse = FALSE)
#'       })
#'     } else {
#'       remnHoleInters  <- sapply(allResiduals[1], FUN = function(sfgpoly) {
#'         sfcpoly <- st_sfc(list = st_polygon(sfgpoly[1]), crs = st_crs(crsProj))
#'         st_intersects(sfcpoly, bufferedHoles, sparse = FALSE)
#'       })
#'     }
#'   } else {
#'     remnHoleInters <- if(class(allResiduals)[1] == "sfc_MULTIPOLYGON") {
#'       rep(FALSE, length(allResiduals[[1]]))
#'     } else {
#'       rep(FALSE, length(allResiduals[1]))
#'     }
#'   }
#' 
#'   ## DEFINE INTERIOR RESIDUALS
#'   if(class(allResiduals)[1] == "sfc_MULTIPOLYGON") {
#'     inResids <- lapply(allResiduals[[1]][remnHoleInters], st_polygon) %>% st_sfc(., crs = st_crs(crsProj))
#'     inResids <- st_union(inResids)
#'   } else {
#'     inResids <- lapply(allResiduals[1][remnHoleInters], st_polygon) %>% st_sfc(., crs = st_crs(crsProj))
#'     inResids <- st_union(inResids)
#'   }
#' 
#'   ## DEFINE OUTER MATRIX REMNANTS
#'   outResids <- st_difference(allResiduals, inResids)
#' 
#'   ## MERGE HOLES AND INNER MATRIX
#'   inResids2 <- c(bufferedHoles, inResids)
#' 
#'   ## CONVERT TO MULTIPOLYGONS AND SIMPLE FEATURE COLLECTION, ADDING FIRE NAME
#'   firePerim <- st_sfc(firePerim)
#'   firePerim <- st_sf(geometry = firePerim)   ## first "combine" list of polygons into a multipolygon, which is then converted to a Simple Features object
#'   firePerim$PatchType <- "disturbedPatch"
#' 
#'   eventPerim <- st_sfc(eventPerim, check_ring_dir = TRUE)
#'   eventPerim <- st_sf(geometry = eventPerim)
#'   eventPerim$PatchType <- "eventPerim"
#' 
#'   if(length(outResids)>0){
#'   outResids <- st_sfc(outResids)
#'   outResids <- st_sf(geometry = outResids)
#'   outResids$PatchType <- "outResids"
#'   } 
#' 
#'   if(length(inResids2)>0){
#'   inResids2 <- st_sfc(inResids2)
#'   inResids2 <- st_sf(geometry = inResids2)
#'   if (length(inResids2$geometry))
#'     inResids2$PatchType <- "inResids"
#'   }
#'   
#'   ## add fire details
#'   if(!is.null(fireVARS)) { 
#'     firePerim  <- st_join(firePerim, sf.fire, left = FALSE)    ## intersection because firePerim is entirely within sf.fire
#'     eventPerim <- st_join(eventPerim, sf.fire, left = FALSE)   ## using inner join (see ?inner_join)
#'     
#'     ## ADD FIRE ATTRIBUTES TO RESIDUALS; RETURNS NULL IF THERE ARE NONE
#'     addFireAttrs <- function(resids) {
#'       if (NROW(resids) == 0) return(NULL)
#'       
#'       temp.df <- st_drop_geometry(firePerim)
#'       temp.df <- temp.df[, !names(temp.df) %in% names(resids), drop = FALSE]
#'       
#'       if ("SEV_CLASS" %in% names(temp.df)) temp.df$SEV_CLASS <- NA
#'       
#'       merge(resids, unique(temp.df))
#'     }
#'     
#'     ## GET RESIDUALS, NULL IF THEY DON'T EXIST
#'     resids <- mget(c("outResids", "inResids2"),
#'                    envir = environment(), ifnotfound = list(NULL))
#'     resids <- lapply(unname(resids), addFireAttrs)
#'     
#'     ## COMBINE INTO ONE OBJECT
#'     objs <- c(list(firePerim, eventPerim), resids)
#'     objs <- Filter(function(x) NROW(x) > 0, objs)
#' 
#'     fireEvent <- do.call(rbind, objs)
#'     
#'   } else {
#'     
#'     ## check there is more than 0 rows and the merge
#'     types <- mget(c("firePerim", "eventPerim", "outResids", "inResids2"),
#'                  envir = environment(), ifnotfound = list(NULL))
#'     types <- Filter(function(x) NROW(x) > 0, types)
#'     fireEvent <- do.call(rbind, unname(types))
#'     #fireEvent <- rbind(firePerim, eventPerim, outResids, inResids2)
#' 
#'     ## ADD FIRE NAME
#'     eval(parse(text = paste0("fireEvent$", fireNAMES, "<- fire")))
#'   }
#' 
#'   return(fireEvent)
#' }


####################################################################################3
# 3) generate a raster with only the fire pixals selected 
#read in study area template 
temp <- rast(path(basedir, "template_BuMo.tif"))
temp25 <- rast(path(basedir, "template_BuMo_25m.tif"))
   
#read in fire perimeters  
fp <- st_read(path(basedir, "nbac_filled_perims_2014_2024_aoi.gpkg")) |> 
  select(FIRE_ID, FIRE_YEAR, startJulDay,  start_date, end_date, duration_days, area_ha,
         BASRC, FIREMAPS, FIREMAPM, FIRECAUS )


make_fire_cells <- function(temp25, fp) {
  stopifnot(inherits(fp$start_date, "Date"), !anyDuplicated(fp$FIRE_ID))
  
  i <- ncell(temp25) - 0:99
  if (!all(temp25[["pixid_25"]][i][, 1] == i)) {
    stop("pixid_25 is not exact: re-run make_templates.R and read template_BuMo_25m.tif again")
  }
  
  # Rasters hold numbers only, so each fire gets a number. Oldest first (no date = lowest),
  # so where fires overlap the highest number is the most recent fire.
  fp <- st_transform(fp, st_crs(crs(temp25)))
  fp <- fp[order(fp$start_date, na.last = FALSE), ]
  fp$fire_num <- seq_len(nrow(fp))
  v <- vect(fp)
  
  # Raster of fire numbers: NA = no fire. One fire per cell, the most recent.
  fire_rast <- rasterize(v, rast(temp25, nlyrs = 1), field = "fire_num", fun = "max")
  # keep only cells inside the AOI. The 25 m template covers the whole rectangle, and cells outside the AOI have no pixid (NA)
  fire_rast <- mask(fire_rast, temp25[["pixid"]])
  names(fire_rast) <- "fire_num"
  
  # Table with one row per cell AND fire, so cells that burned twice keep both fires.
  # `cell` is the cell number in temp25; pixid_25 and pixid come from the template.
  cells <- extract(temp25, v, cells = TRUE, xy = TRUE)
  names(cells)[1] <- "fire_num"
  cells <- cells[!is.na(cells$cell), ]
  # terra adds a cell for fires too small to cover a cell centre; keep only cells in the mask
  cells <- cells[!is.na(fire_rast[cells$cell][, 1]), ]
  cells$FIRE_ID    <- fp$FIRE_ID[cells$fire_num]
  cells$start_date <- fp$start_date[cells$fire_num]
  cells$end_date   <- fp$end_date[cells$fire_num]
  cells$reburn     <- cells$cell %in% cells$cell[duplicated(cells$cell)]
  
  lost <- setdiff(fp$FIRE_ID, cells$FIRE_ID)
  if (length(lost)) warning(length(lost), " fires are outside the AOI or cover no cell centre, so are not in the table: ",
                            paste(head(lost, 10), collapse = ", "), call. = FALSE)
  
  list(fire_rast = fire_rast, cells = cells,
       lookup = st_drop_geometry(fp)[c("fire_num", "FIRE_ID", "start_date", "end_date")])
}


fire <- make_fire_cells(temp25, fp)

writeRaster(fire$fire_rast, path(basedir, "fire_mask_25m.tif"), datatype = "INT4S", overwrite = TRUE)
saveRDS(fire$cells,  path(basedir, "fire_cells_25m.rds"))
saveRDS(fire$lookup, path(basedir, "fire_lookup.rds"))


