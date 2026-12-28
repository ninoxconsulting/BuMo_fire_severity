

## CONVERT VEGETATION INVENTORIES FUNCTIONS ----

#' Convert BC inventory data to the CASFRI standard
#'
#' Translates an BC VRI vegetation inventory into CASFRI variables,
#' applying the atomic recoders (`soilMoistureRegime`, `spLatinName`, `spPercent`,
#' `spPercentAdjust`, `originUpper`/`originLower`, `wetlandCodesAB`, the AB
#' adjusters, and `invent2CASFRI` table joins) following `AB_conversion31.pm`.
#'
#' @param inv an `sf` object of inventory polygons.
#' @param tablesDir path to the `.xlsx` file holding the conversion tables (one sheet per table).
#' @param folder directory where converted shapefiles are saved.
#' @param dim used only to speed up caching (so `inv` itself can be omitted from the digest).
#'
#' @return an `sf` object of the inventory with CASFRI-standard attributes.
#' @author Ceres Barros
#' @seealso [SKToCASFRI()], [invent2CASFRI()]
## Alberta

library(data.table)

BCToCASFRI <- function(inv, tablesDir, folder, dim) {
  
  vri <- vri_sub 
  vri_year <-  vri$VRI_YEAR
  
  
  # BC VRI -> CASFRI attributes, one row per VRI row (single tree layer).
  # Simplified from CASFRI's bc_vri01_*.csv tables. Missing or invalid values become NA.
  #
  #   vri <- dplyr::select(vri_raw, dplyr::all_of(VRI_COLUMNS))
  #   out <- vri_to_casfri(vri, vri_year = 2024)   # vri_year = year of the VRI release
  #
  # If vri is an sf object, the result keeps its geometry and area_calc_ha is filled.
  
  
  # ---- Lookups ----------------------------------------------------------------
  #BC_Species codes: 
  url <- paste0("https://raw.githubusercontent.com/CASFRI/CASFRI/",
                "9ec162b09bfc1f0019685a6e1a3a0d5699537f30/",
                "translation/tables/species_code_mapping.csv")
  sp  <- read.csv(url, fileEncoding = "UTF-8-BOM", na.strings = "")
  sp  <- sp[!is.na(sp$bc_species_codes),
            c("bc_species_codes", "casfri_species_codes_OLD", "casfri_species_codes", "scientific_name")]
  
  # Lookups by BC code. Codes with no old code in the file (e.g. SX) are NA.
  BC_SPECIES     <- setNames(sp$casfri_species_codes,     toupper(sp$bc_species_codes))
  BC_SPECIES_OLD <- setNames(sp$casfri_species_codes_OLD, toupper(sp$bc_species_codes))
  
  # Soil moisture codes are stored as text in the VRI
  SOIL <- c("0" = "DRY", "1" = "DRY", "2" = "DRY", "3" = "MESIC", "4" = "MESIC",
            "5" = "MOIST", "6" = "MOIST", "7" = "WET", "8" = "WET")
  
  DISTURBANCE <- c(
    B = "BURN", L = "CUT", I = "INSECT", M = "INSECT", D = "DISEASE", P = "DISEASE",
    W = "WINDFALL", S = "SLIDE", F = "FLOOD", G = "WEATHER", Y = "WEATHER",
    R = "SILVICULTURE_TREATMENT", K = "OTHER", A = "OTHER", C = "OTHER",
    T = "OTHER", U = "OTHER", V = "OTHER", N = "OTHER"
  )
  
  # Non-forest cover. *_COVER is for VRI polygons (inventory standard V or I),
  # *_FIP is for older forest cover polygons (inventory standard F).
  VEG_COVER <- c(BL = "BRYOID", BM = "BRYOID", BY = "BRYOID", HE = "HERBS",
                 HF = "FORBS", HG = "GRAMINOIDS", SL = "LOW_SHRUB", ST = "TALL_SHRUB")
  VEG_FIP   <- c(AF = "ALPINE_FOREST", M = "GRAMINOIDS", NPBR = "LOW_SHRUB",
                 OR = "GRAMINOIDS", S = "OPEN_MUSKEG")
  
  NAT_COVER <- c(
    BE = "BEACH", BI = "ROCK_RUBBLE", BR = "ROCK_RUBBLE", BU = "EXPOSED_LAND",
    CB = "EXPOSED_LAND", DW = "EXPOSED_LAND", EL = "EXPOSED_LAND", ES = "EXPOSED_LAND",
    GL = "SNOW_ICE", LA = "LAKE", LB = "ROCK_RUBBLE", LL = "EXPOSED_LAND",
    LS = "WATER_SEDIMENT", MN = "EXPOSED_LAND", MO = "EXPOSED_LAND",
    MU = "WATER_SEDIMENT", OC = "OCEAN", PN = "SNOW_ICE", RE = "LAKE", RI = "RIVER",
    RM = "EXPOSED_LAND", RO = "ROCK_RUBBLE", RS = "WATER_SEDIMENT",
    RT = "ROCK_RUBBLE", SC = "SNOW_ICE", SI = "SNOW_ICE", SW = "OCEAN",
    TA = "ROCK_RUBBLE"
  )
  NAT_FIP   <- c(A = "ALPINE", CL = "EXPOSED_LAND", G = "WATER_SEDIMENT",
                 ICE = "SNOW_ICE", L = "LAKE", LAKE = "LAKE", MUD = "EXPOSED_LAND",
                 R = "ROCK_RUBBLE", RIV = "RIVER", SAND = "SAND", TIDE = "TIDAL_FLATS")
  
  ANTH_COVER <- c(
    AP = "FACILITY_INFRASTRUCTURE", GP = "INDUSTRIAL", MI = "INDUSTRIAL",
    MS = "INDUSTRIAL", MZ = "INDUSTRIAL", OT = "OTHER",
    RN = "FACILITY_INFRASTRUCTURE", RP = "FACILITY_INFRASTRUCTURE",
    RR = "FACILITY_INFRASTRUCTURE", RZ = "FACILITY_INFRASTRUCTURE",
    TS = "INDUSTRIAL", TZ = "INDUSTRIAL", UR = "FACILITY_INFRASTRUCTURE"
  )
  ANTH_FIP  <- c(C = "CULTIVATED", GR = "INDUSTRIAL", P = "CULTIVATED",
                 U = "FACILITY_INFRASTRUCTURE")
  
  # Wetland codes used below: type, vegetation, local modifier
  WETLAND <- rbind(
    STNN = c("SWAMP",       "WOODED",                    "NO_LAWN"),
    SONS = c("SWAMP",       "OPEN_NON_TREED_FRESHWATER", "SHRUB_COVER"),
    BTNN = c("BOG",         "WOODED",                    "NO_LAWN"),
    BONN = c("BOG",         "OPEN_NON_TREED_FRESHWATER", "NO_LAWN"),
    FTNN = c("FEN",         "WOODED",                    "NO_LAWN"),
    FONN = c("FEN",         "OPEN_NON_TREED_FRESHWATER", "NO_LAWN"),
    MONG = c("MARSH",       "OPEN_NON_TREED_FRESHWATER", "GRAMINOIDS"),
    TMNN = c("TIDAL_FLATS", "MUD",                       "NO_LAWN"),
    W    = c("WETLAND",     NA,                          NA)
  )
  
  # VRI columns the script needs. Use this list to subset the raw VRI:
  #   vri <- dplyr::select(vri_raw, dplyr::all_of(VRI_COLUMNS))
  VRI_COLUMNS <- c(
    # ID and polygon
    "FEATURE_ID", "MAP_ID", "FEATURE_AREA_SQM", "INVENTORY_STANDARD_CD", "PROJECTED_DATE",
    # Trees
    paste0("SPECIES_CD_", 1:6), paste0("SPECIES_PCT_", 1:6),
    "PROJ_HEIGHT_1", "PROJ_HEIGHT_2", "PROJ_AGE_1", "CROWN_CLOSURE", "VERTICAL_COMPLEXITY",
    "SITE_INDEX", "EST_SITE_INDEX", "FOR_COVER_RANK_CD",
    # Land cover and productivity
    "BCLCS_LEVEL_4", "LAND_COVER_CLASS_CD_1", "NON_VEG_COVER_TYPE_1",
    "NON_PRODUCTIVE_DESCRIPTOR_CD", "NON_FOREST_DESCRIPTOR", "FOR_MGMT_LAND_BASE_IND",
    # Site and BEC
    "SOIL_MOISTURE_REGIME_1", "SITE_POSITION_MESO",
    "BEC_ZONE_CODE", "BEC_SUBZONE", "BEC_VARIANT", "BEC_PHASE",
    # Disturbance
    "LINE_7B_DISTURBANCE_HISTORY"
  )
  
  
  # ---- Helpers ----------------------------------------------------------------
  
  # Convert to number; anything outside lo-hi becomes NA
  num <- function(x, lo = -Inf, hi = Inf) {
    x <- suppressWarnings(as.numeric(as.character(x)))
    ifelse(x >= lo & x <= hi, x, NA)
  }
  
  # Use b where a is missing
  fill <- function(a, b) ifelse(is.na(a), b, a)
  
  # Look up codes in a named vector
  look <- function(x, map) unname(map[toupper(trimws(x))])
  
  
  # ---- Translation ------------------------------------------------------------
  
  vri_to_casfri <- function(vri, vri_year) {
    geometry  <- NULL
    area_calc <- rep(NA_real_, nrow(vri))
    if (inherits(vri, "sf")) {
      geometry  <- sf::st_make_valid(sf::st_geometry(vri))
      area_calc <- as.numeric(sf::st_area(geometry)) / 10000   # m2 to hectares
      vri <- sf::st_drop_geometry(vri)
    }
    v <- as.data.frame(vri)
    names(v) <- tolower(names(v))
    missing <- setdiff(tolower(VRI_COLUMNS), names(v))
    if (length(missing)) {
      warning("Columns not found, treated as NA: ", paste(toupper(missing), collapse = ", "))
      v[missing] <- NA
    }
    
    # Polygon
    area <- num(v$feature_area_sqm) / 10000
    out <- data.frame(
      feature_id       = v$feature_id,
      map_id           = v$map_id,
      area_ha          = round(ifelse(area > 0, area, NA),1),   # as recorded in the VRI
      area_calc_ha     = round(area_calc,1),                    # measured from the geometry
      soil_moist_reg   = look(v$soil_moisture_regime_1, SOIL),
      soil_moist_reg_vri  = v$soil_moisture_regime_1,
      eco_site         = paste(fill(v$bec_zone_code, ""), fill(v$bec_subzone, ""),
                               fill(v$bec_variant, ""), fill(v$bec_phase, ""),
                               fill(v$site_position_meso, ""), sep = ".")
    )
    out$eco_site[out$eco_site == "...."] <- NA
    
    # Trees: height is the mean of species 1 and 2, weighted by their percent
    # TODO: Check this is correct how to summarise NA values. 
    # see helper function for height 
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/helperfunctions/helperFunctionsCASFRI.sql#L5752-L5791
    # Trees: height is the mean of species 1 and 2, weighted by their percent
    # If one height is NA, the other is used on its own
    # Source: TT_bc_height() in CASFRI helperfunctions/helperFunctionsCASFRI.sql,
    # called by HEIGHT_UPPER / HEIGHT_LOWER in translation/tables/bc_vri01_lyr.csv
    
    # If one height is NA, the other is used on its own
    h1 <- num(v$proj_height_1)
    h2 <- num(v$proj_height_2)
    p1 <- fill(num(v$species_pct_1), 0)
    p2 <- fill(num(v$species_pct_2), 0)
    height <- round(ifelse(is.na(h1), h2,                             # only species 2 has a height
                     ifelse(is.na(h2), h1,                      # only species 1 has a height
                            ifelse(p1 + p2 == 0, (h1 + h2) / 2,        # both, but no percents
                                   (h1 * p1 + h2 * p2) / (p1 + p2)))),1)  # both: weighted mean

    out$height        <- ifelse(height > 0, floor(signif(height * 10, 15) + 0.5) / 10, NA)
    out$crown_closure <- num(v$crown_closure, 0, 100)
    out$vertical_complexity <- num(v$vertical_complexity, 1, 5)   # VRI only: 1 = even canopy, 5 = very uneven
    # I dotn think this one is needed
    #out$origin        <- num(substr(v$projected_date, 1, 4)) - num(v$proj_age_1, 1, 999)
    out$site_index    <- num(fill(num(v$site_index), num(v$est_site_index)), 0, 99)
    # Source: LAYER_RANK in bc_vri01_lyr.csv; column match in metadata/layer_metadata.csv
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/metadata/layer_metadata.csv#L92
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/translation/tables/bc_vri01_lyr.csv#L8
    out$layer_rank    <- num(v$for_cover_rank_cd)
    out$productivity  <- look(v$for_mgmt_land_base_ind,
                              c(N = "NON_PRODUCTIVE_FOREST", Y = "PRODUCTIVE_FOREST"))
    out$productivity_type <- ifelse(v$non_productive_descriptor_cd %in% "AF", "ALPINE_FOREST",
                                    ifelse(v$for_mgmt_land_base_ind %in% "Y", "HARVESTABLE", NA))
    for (i in 1:6) {
      out[[paste0("species_", i)]]     <- look(v[[paste0("species_cd_", i)]], BC_SPECIES)
      out[[paste0("species_", i, "_old")]] <- look(v[[paste0("species_cd_", i)]], BC_SPECIES_OLD)
      out[[paste0("species_per_", i)]] <- num(v[[paste0("species_pct_", i)]], 1, 100)
    }
    
    # Tree attributes apply only where a species is recorded
    codes    <- as.matrix(v[paste0("species_cd_", 1:6)])
    no_trees <- rowSums(!is.na(codes) & trimws(codes) != "") == 0
    out[no_trees, which(names(out) == "height"):ncol(out)] <- NA
    
    # Non-forest cover: the first column with a matching code wins
    # https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/helperfunctions/helperFunctionsCASFRI.sql#L6300-L6344
    # https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/helperfunctions/helperFunctionsCASFRI.sql#L6351-L6404
    # https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/helperfunctions/helperFunctionsCASFRI.sql#L6411-L6449
    
    is_vri <- v$inventory_standard_cd %in% c("V", "I")
    is_fip <- v$inventory_standard_cd %in% "F"
    cover  <- v$land_cover_class_cd_1
    level4 <- v$bclcs_level_4
    nonveg <- v$non_veg_cover_type_1
    nonprd <- v$non_productive_descriptor_cd
    by_standard <- function(if_vri, if_fip) ifelse(is_vri, if_vri, ifelse(is_fip, if_fip, NA))
    
    out$non_for_veg  <- by_standard(
      fill(look(cover, VEG_COVER), look(level4, VEG_COVER)),
      fill(look(nonprd, VEG_FIP), look(level4, VEG_COVER)))
    out$nat_non_veg  <- by_standard(
      fill(fill(look(nonveg, NAT_COVER), look(cover, NAT_COVER)), look(level4, NAT_COVER)),
      fill(look(nonprd, NAT_FIP), look(level4, NAT_COVER)))
    out$non_for_anth <- by_standard(
      fill(look(nonveg, ANTH_COVER), look(cover, ANTH_COVER)),
      look(nonprd, ANTH_FIP))
    
    # Disturbance: a letter and a two-digit year, e.g. B14 is a 2014 burn
    code <- gsub(" ", "", v$line_7b_disturbance_history)
    code[!grepl("^.[0-9]{2}$", code)] <- NA
    yy   <- num(substr(code, 2, 3))
    out$dist_type <- unname(DISTURBANCE[substr(code, 1, 1)])
    out$dist_year <- ifelse(yy <= vri_year %% 100, 2000, 1900) + yy
    out$dist_vri_code <- code # keep original code to check 
    
    
    # Wetland: rules run from lowest to highest priority, so later ones overwrite
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/helperfunctions/helperFunctionsCASFRI.sql#L2938-L2977
    sp1     <- v$species_cd_1
    wet     <- is_vri & out$soil_moist_reg %in% "WET"
    pure    <- num(v$species_pct_1) %in% 100
    sb_lt   <- sp1 %in% c("SB", "LT")
    mixed   <- sb_lt & v$species_cd_2 %in% c("SB", "LT")
    closure <- out$crown_closure
    tall    <- h1 >= 12
    wetland <- rep(NA_character_, nrow(v))
    
    wetland[wet & cover %in% "MU"]                                  <- "TMNN"
    wetland[wet & cover %in% "BL"]                                  <- "BONN"
    wetland[wet & cover %in% c("BY", "BM")]                         <- "FONN"
    wetland[wet & cover %in% c("HE", "HF", "HG")]                   <- "MONG"
    wetland[wet & cover %in% c("ST", "SL")]                         <- "SONS"
    wetland[which(wet & sp1 %in% "LT" & pure & !tall)]              <- "FTNN"
    wetland[which(wet & mixed & closure < 50)]                      <- "FTNN"
    wetland[wet & sp1 %in% c("EP", "EA", "CW", "YR", "PI")]         <- "STNN"
    wetland[which(wet & (sb_lt & pure | mixed) & closure >= 50 & tall)] <- "STNN"
    wetland[which(wet & sp1 %in% "SB" & pure & closure == 50 & h1 == 12)] <- "BTNN"
    wetland[is_vri & cover %in% "W"]                                <- "W"
    wetland[is_fip & v$non_forest_descriptor %in% "S"]              <- "SONS"
    wetland[is_fip & v$non_forest_descriptor %in% c("NPBR", "MUSKEG")] <- "STNN"
    wetland[is_fip & sp1 %in% c("SF", "CW", "YC") & nonprd %in% c("S", "NP")] <- "STNN"
    
    row <- match(wetland, rownames(WETLAND))
    out$wetland_type  <- WETLAND[row, 1]
    out$wet_veg_cover <- WETLAND[row, 2]
    out$wet_local_mod <- WETLAND[row, 3]
    
    if (!is.null(geometry)) out <- sf::st_sf(out, geometry = geometry)
    out
  }
  