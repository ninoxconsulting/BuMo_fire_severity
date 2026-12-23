#01_prep_pre_fire_vegetation

# extract the pre vegetation dataset per year and pull all data from within the study area by year 
# VRI data dictionry : "https://www2.gov.bc.ca/assets/gov/farming-natural-resources-and-industry/forestry/stewardship/forest-analysis-inventory/data-management/standards/vegcomp_poly_rank1_data_dictionaryv5_2019.pdf
# build the CAFI standard dictionary using a combination of the Cosco, 2011 report table and review script from Repo






library(dplyr)
library(fs)
library(bcdata)
library(terra)
library(sf)
library(purrr)
library(stringr); library(tibble)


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
  #fireYear = 2022
  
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
    select(c( 
      # identification cols 
      "BCLCS_LEVEL_1" , "BCLCS_LEVEL_2",  "BCLCS_LEVEL_3","BCLCS_LEVEL_4",  "BCLCS_LEVEL_5",
      "BEC_ZONE_CODE", "BEC_SUBZONE", "BEC_VARIANT", "BEC_PHASE", "CFS_ECOZONE",
      
      # species identifiaction 
      "SPECIES_CD_1", "SPECIES_PCT_1", "SPECIES_CD_2", "SPECIES_PCT_2",
      "SPECIES_CD_3", "SPECIES_PCT_3", "SPECIES_CD_4", "SPECIES_PCT_4",
      
      "LIVE_VOL_PER_HA_SPP1_125", "LIVE_VOL_PER_HA_SPP1_175", "LIVE_VOL_PER_HA_SPP1_225" ,    
      "LIVE_VOL_PER_HA_SPP2_125", "LIVE_VOL_PER_HA_SPP2_175", "LIVE_VOL_PER_HA_SPP2_225",      
      "LIVE_VOL_PER_HA_SPP3_125", "LIVE_VOL_PER_HA_SPP3_175", "LIVE_VOL_PER_HA_SPP3_225",  
      "LIVE_VOL_PER_HA_SPP4_125","LIVE_VOL_PER_HA_SPP4_175", "LIVE_VOL_PER_HA_SPP4_225", 
      "LIVE_VOL_PER_HA_SPP5_125", "LIVE_VOL_PER_HA_SPP5_175", "LIVE_VOL_PER_HA_SPP5_225", 
      "LIVE_VOL_PER_HA_SPP6_125", "LIVE_VOL_PER_HA_SPP6_175", "LIVE_VOL_PER_HA_SPP6_225", 
      
      "DEAD_VOL_PER_HA_SPP1_125", "DEAD_VOL_PER_HA_SPP1_175", "DEAD_VOL_PER_HA_SPP1_225",   
      "DEAD_VOL_PER_HA_SPP2_125", "DEAD_VOL_PER_HA_SPP2_175", "DEAD_VOL_PER_HA_SPP2_225", 
      "DEAD_VOL_PER_HA_SPP3_125", "DEAD_VOL_PER_HA_SPP3_175", "DEAD_VOL_PER_HA_SPP3_225",     
      "DEAD_VOL_PER_HA_SPP4_125", "DEAD_VOL_PER_HA_SPP4_175", "DEAD_VOL_PER_HA_SPP4_225", 
      "DEAD_VOL_PER_HA_SPP5_125", "DEAD_VOL_PER_HA_SPP5_175", "DEAD_VOL_PER_HA_SPP5_225",  
      "DEAD_VOL_PER_HA_SPP6_125", "DEAD_VOL_PER_HA_SPP6_175", "DEAD_VOL_PER_HA_SPP6_225", 
      
      "LIVE_STAND_VOLUME_125", "LIVE_STAND_VOLUME_175", "LIVE_STAND_VOLUME_225",        
      "DEAD_STAND_VOLUME_125",  "DEAD_STAND_VOLUME_175", "DEAD_STAND_VOLUME_225", 
 
      "SHRUB_HEIGHT", "SHRUB_CROWN_CLOSURE" ,"SHRUB_COVER_PATTERN" ,
      "HERB_COVER_TYPE", "HERB_COVER_PATTERN", "HERB_COVER_PCT" , 
      "TREE_COVER_PATTERN", "VERTICAL_COMPLEXITY" , "CROWN_CLOSURE", 
  
      "NON_VEG_COVER_PATTERN_1","NON_VEG_COVER_PCT_1" , "NON_VEG_COVER_TYPE_1", 
      "LAND_COVER_CLASS_CD_1", "EST_COVERAGE_PCT_1",
      "SOIL_MOISTURE_REGIME_1"))
  
 # vri <- st_intersection(vri, perim)
  vri_sub <- st_filter(vri_sub, perim)
  
  if (nrow(vri_sub) == 0) return(NULL)
  vri_sub$VRI_YEAR <- vriYear
  
  st_write(vri_sub, path(vri_outdir, paste0 ("vri_", fireYear, ".gpkg")), delete_layer = overwrite)
  
}

#vri <- getVRI(firePerim, fireYear = 2021, vri_dir)
vri <- getVRI(firePerim, fireYear = 2022, vri_dir)
vri <- getVRI(firePerim, fireYear = 2023, vri_dir)


#TODO: Run through all years and output 





#################################################################################

firePerim <- st_read(path(basedir, "nbac_filled_perims_2014_2024_aoi.gpkg"))
# 100 m buffer for vegetation analysis based on ferster

# get all fire years 
fire_yr <- unique(firePerim$YEAR)

inv <- vri_sub 
# read in vri 

## 1) soil moisture regime
#sort(unique(vri$SOIL_MOISTURE_REGIME_1))
smr_lookup <- tibble(
  SOIL_MOISTURE_REGIME_1 = c(as.character(0:8),NA),
  SMR_DESC = c("very xeric", "xeric", "subxeric", "submesic", "mesic",
               "subhygric", "hygric", "subhydric", "hydric", NA),
  CASFRI_moisture_regime = c("D", "D", "D", "F", "F", "M", "M", "W", "W", NA)
)


# 2) Crown closure 
CROWN_CLOSURE_UPPER = inv$CROWN_CLOSURE
CROWN_CLOSURE_LOWER = inv$CROWN_CLOSURE

# 3) VERTICAL_COMPLEXITY
vc_lookup <- tibble(
  VERTICAL_COMPLEXITY = as.character(1:5),
  VC_DESC = c("very uniform", "uniform", "moderately uniform",
              "non-uniform", "very non-uniform"),
  VC_HEIGHT_DIFF = c("<11%", "11-20%", "21-30%", "31-40%", ">40%")
)


#4) SPECIES TYPES 

library(dplyr); library(stringr); library(tibble)

genus_lookup <- tribble(
  ~GENUS_CD, ~GENUS_DESC,        ~TREE_TYPE,
  # from your list
  "F",       "Douglas-fir",      "conifer",
  "B",       "balsam fir",       "conifer",
  "H",       "hemlock",          "conifer",
  "L",       "larch",            "conifer",
  "S",       "spruce",           "conifer",
  "E",       "birch",            "hardwood",
  "Xc",      "unknown conifer",  "conifer",
  "Xh",      "unknown hardwood", "hardwood",
  "Zc",      "other conifer",    "conifer",
  "Zh",      "other hardwood",   "hardwood"#,
  # 
  # "P",       "pine",             "conifer",
  # "C",       "western redcedar", "conifer",
  # "Y",       "yellow-cedar",     "conifer",
  # "A",       "aspen/poplar",     "hardwood",
  # "D",       "alder",            "hardwood",
  # "M",       "maple",            "hardwood",
  # "W",       "willow",           "hardwood"
)

## FDI -> F, SX -> S, but keep XC, XH, ZC, ZH whole

get_genus <- function(cd) {
  cd <- str_to_upper(str_trim(cd))
  if_else(str_detect(cd, "^[XZ][CH]"), str_sub(cd, 1, 2), str_sub(cd, 1, 1))
}

inv<- inv |>
  mutate(GENUS_CD = get_genus(SPECIES_CD_1)) |>
  left_join(genus_lookup, by = "GENUS_CD")

# intersect with the actual fire 


# add the GID 



# add the area values 



# HEADER_TABLE 





HEIGHT_UPPER 




## species groups 
# FlamConif  - % coniferour
# Abies  - Firs %
# Decid - Broadleafs % 
# Lari - Tamarack %
# FlamConif + Abie + Lari + Decid = 100 on forested pixels and 0 elsewhere 

SPECIES_CD_1, SPECIES_PCT_1, 
SPECIES_CD_2, SPECIES_PCT_2 ,
SPECIES_CD_3, SPECIES_PCT_3 ,
SPECIES_CD_4, SPECIES_PCT_4,
"PROJ_AGE_1", "PROJ_AGE_CLASS_CD_1" ,"PROJ_AGE_2"  ,                 
"PROJ_AGE_CLASS_CD_2" , "DATA_SOURCE_AGE_CD" ,          
"PROJ_HEIGHT_1","PROJ_HEIGHT_CLASS_CD_1" ,      
"PROJ_HEIGHT_2","PROJ_HEIGHT_CLASS_CD_2",       
"DATA_SOURCE_HEIGHT_CD" ,"Shape_Area")

## stand attributes 
# HEIGHT_UPPER 
# HEIGHT_LOWER 

shape_area

NON_VEG


# CROWN_CLOSURE_UPPER
# CROWN_CLOSURE_LOWER


# STAND_AGE 

#STAND_STRUCTURE

#SITE_CLASS

# LAYER, LAYER_RANK

