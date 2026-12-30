#01_prep_pre_fire_vegetation

# extract the pre vegetation dataset per year and pull all data from within the study area by year 
# VRI data dictionry : "https://www2.gov.bc.ca/assets/gov/farming-natural-resources-and-industry/forestry/stewardship/forest-analysis-inventory/data-management/standards/vegcomp_poly_rank1_data_dictionaryv5_2019.pdf
# build the CAFI standard dictionary using a combination of the Cosco, 2011 report table and review script from Repo

#https://github.com/CASFRI/CASFRI/tree/master/translation/tables

library(dplyr)
library(fs)
library(bcdata)
library(terra)
library(sf)
library(purrr)
library(stringr)
library(tibble)


basedir <- path("01_base_data")

firePerim <- st_read(path(basedir, "nbac_filled_perims_2014_2024_aoi.gpkg"))
# 100 m buffer for vegetation analysis based on ferster

# get list of VRI downloads 
vri_dir <- "../../../00_data/base_vector/bc/VRI"   # folder of unzipped .gdb, with the year in each name
#list.files(vri_dir)

# VRI output directory 
vri_outdir <- path(basedir, "vegetation")

if (!dir_exists(vri_outdir)) {
  dir_create(vri_outdir)
}


getVRI <- function(firePerim, fireYear, vri_dir) {
  
  #firePerim
  fireYear = 2022
  
  vriYear <- fireYear - 1
  
  gdb <- list.files(vri_dir, pattern = paste0(vriYear, ".*\\.gdb$"),
                    full.names = TRUE, ignore.case = TRUE)
  gdb <- path(gdb, basename(gdb))
  if (length(gdb) != 1) stop("Expected 1 gdb for ", vriYear, ", found ", length(gdb))
  
  ## FIND THE RANK 1 LAYER (names vary by year)
  lyrs <- st_layers(gdb)
  i <- grep("R1_POLY", lyrs$name, ignore.case = TRUE)
  if (length(i) != 1) stop("Check layer names: ", paste(lyrs$name, collapse = ", "))
  
  ## READ ONLY POLYGONS WITHIN THE FIRE'S BOUNDING BOX
  perim_yr <- firePerim |> 
    filter(YEAR == fireYear)
  
  perim <- st_union(st_make_valid(st_transform(perim_yr, lyrs$crs[[i]])))
  
  vri <- st_read(gdb, layer = lyrs$name[i], quiet = TRUE,
                 wkt_filter = st_as_text(st_as_sfc(st_bbox(perim))))
  
  if (nrow(vri) == 0) return(NULL)
  
  vri <- st_make_valid(st_cast(vri, "MULTIPOLYGON"))
  st_agr(vri) <- "constant"
  
  # filter the cols of interest 
  vri_sub <- vri |> 
    dplyr::select(c(
        # ID and polygon
        "FEATURE_ID", "MAP_ID", "FEATURE_AREA_SQM", "INVENTORY_STANDARD_CD", "PROJECTED_DATE",
        # Trees
        "SPECIES_CD_1", "SPECIES_CD_2", "SPECIES_CD_3",
        "SPECIES_CD_4", "SPECIES_CD_5", "SPECIES_CD_6",
        "SPECIES_PCT_1", "SPECIES_PCT_2", "SPECIES_PCT_3",
        "SPECIES_PCT_4", "SPECIES_PCT_5", "SPECIES_PCT_6",
        "PROJ_HEIGHT_1", "PROJ_HEIGHT_2", "PROJ_AGE_1",
        "CROWN_CLOSURE", "VERTICAL_COMPLEXITY",
        "SITE_INDEX", "EST_SITE_INDEX", "FOR_COVER_RANK_CD",
        # Land cover and productivity
        "BCLCS_LEVEL_4", "LAND_COVER_CLASS_CD_1", "NON_VEG_COVER_TYPE_1",
        "NON_PRODUCTIVE_DESCRIPTOR_CD", "NON_FOREST_DESCRIPTOR", "FOR_MGMT_LAND_BASE_IND",
        # Site and BEC
        "SOIL_MOISTURE_REGIME_1", "SITE_POSITION_MESO",
        "BEC_ZONE_CODE", "BEC_SUBZONE", "BEC_VARIANT", "BEC_PHASE",
        # Disturbance
        "LINE_7B_DISTURBANCE_HISTORY", "EARLIEST_NONLOGGING_DIST_TYPE","EARLIEST_NONLOGGING_DIST_DATE",
        "HARVEST_DATE",
      
      # extra cols
      "BCLCS_LEVEL_1" , "BCLCS_LEVEL_2",  "BCLCS_LEVEL_3","BCLCS_LEVEL_4",  "BCLCS_LEVEL_5",
      "CFS_ECOZONE",
      "SHRUB_HEIGHT", "SHRUB_CROWN_CLOSURE" ,"SHRUB_COVER_PATTERN" ,
      "HERB_COVER_TYPE", "HERB_COVER_PATTERN", "HERB_COVER_PCT" , 
      "TREE_COVER_PATTERN", "VERTICAL_COMPLEXITY" , "CROWN_CLOSURE", 
      "NON_VEG_COVER_PATTERN_1","NON_VEG_COVER_PCT_1" , 
      "EST_COVERAGE_PCT_1"))
  

  
 # vri <- st_intersection(vri, perim)
  vri_sub <- st_filter(vri_sub, perim)
  
  if (nrow(vri_sub) == 0) return(NULL)
  vri_sub$VRI_YEAR <- vriYear
  
  st_write(vri_sub, path(vri_outdir, paste0 ("vri_", fireYear, ".gpkg")), append = FALSE)
  
}

#vri <- getVRI(firePerim, fireYear = 2021, vri_dir)
vri <- getVRI(firePerim, fireYear = 2022, vri_dir)
vri <- getVRI(firePerim, fireYear = 2023, vri_dir)


#TODO: Run through all years and output 

# TODO: 
# potential need to buffer the vegetation by X amount? 
# intersect the polygons with boundary (currently on the filter to overlapped polygons)





#################################################################################

firePerim <- st_read(path(basedir, "nbac_filled_perims_2014_2024_aoi.gpkg"))
# 100 m buffer for vegetation analysis based on ferster

# get all fire years 
fire_yr <- unique(firePerim$YEAR)

list.files(vri_outdir)

vri_sub <- st_read(path("01_base_data/vegetation", "vri_2022.gpkg"))
          
# convert the vri data to the casfri version and add additional covariates.          
vricasfri <- BCToCASFRI(vri_sub, vri_sub$VRI_YEAR)


###############################################################################
