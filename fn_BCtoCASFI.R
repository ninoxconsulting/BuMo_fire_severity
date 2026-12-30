# CONVERT VEGETATION INVENTORIES FUNCTIONS ----

#' Convert BC inventory data to the CASFRI standard
#'
#' Translates a BC VRI vegetation inventory (single tree layer, e.g. the rank 1
#' product) into CASFRI variables, following the CASFRI v5 translation tables
#' for BC (`bc_vri01_cas`, `_lyr`, `_nfl`, `_dst`, `_eco` and `_geo.csv`). Also
#' adds the covariates used in LIM_FireSevModels: species groups (`FlamConif`,
#' `Abie`, `Decid`, `Lari`), `DIST1`-`DIST3`, `LandCover`, `isForest` and the
#' `WETLAND_*` codes. Where BC needed a different rule, this is noted in the code.
#'
#' Missing or invalid values are returned as `NA`, not as CASFRI error codes.
#' Species codes are read from the CASFRI GitHub repository, so an internet
#' connection is needed.
#'
#' @param vri an `sf` object (or data frame) of VRI polygons, one row per polygon,
#'   with the columns listed in `VRI_COLUMNS` and a `VRI_YEAR` column. Missing
#'   `VRI_COLUMNS` give a warning and are treated as `NA`.
#' @param vri_year not used at present: the year is taken from `vri$VRI_YEAR`.
#'
#' @return an `sf` object (or data frame, if `vri` has no geometry) with one row
#'   per input polygon, in the same order, with CASFRI-standard attributes.
#' @author Genevieve Perkins, Ceres Barros
#' @references CASFRI: <https://github.com/CASFRI/CASFRI>;
#'   LIM_FireSevModels: <https://github.com/CeresBarros/LIM_FireSevModels>


BCToCASFRI <- function(vri, vri_year) {
  
  # # testing
  # vri <- vri_sub  
  # vri_year <- unique(vri$VRI_YEAR)
  # # end testing 
  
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
  
  
  # Species groups for the percent columns. FlamConif, Abie, Decid and Lari follow
  # https://github.com/CeresBarros/LIM_FireSevModels (analyses/R_tools/DAfires_dataPrep.R).
  # TODO: check these with Ceres
  FLAMCONIF <- c("SW", "SB", "SE", "PL", "PLI", "PLC", "PJ",  # white, black, Engelmann spruce; lodgepole, jack pine
                 "SX", "SXW", "SXB", "PXJ", "S", "P")         # BC additions: their hybrids, and spruce/pine not identified
  genus <- substr(BC_SPECIES, 1, 4)
  SPECIES_GROUP <- ifelse(names(BC_SPECIES) %in% FLAMCONIF, "FlamConif",
                          ifelse(genus == "ABIE", "Abie",                   # true firs
                                 ifelse(genus == "LARI", "Lari",
                                        ifelse(genus == "UNKN", NA,
                                               ifelse(genus %in% c("PICE", "PINU", "PSEU", "TSUG", "THUJ", "CHAM", "CALO",
                                                                   "JUNI", "TAXU", "SEQU", "GENC"),
                                                      "OtherConif",                              # e.g. Douglas-fir, hemlock, cedar, western larch
                                                      "Decid")))))                               # broadleaf
  names(SPECIES_GROUP) <- names(BC_SPECIES)
  
  # Soil moisture codes are stored as text in the VRI
  SOIL <- c("0" = "DRY", "1" = "DRY", "2" = "DRY", "3" = "MESIC", "4" = "MESIC",
            "5" = "MOIST", "6" = "MOIST", "7" = "WET", "8" = "WET")
  
  DISTURBANCE <- c(
    B = "BURN", L = "CUT", I = "INSECT", M = "INSECT", D = "DISEASE", P = "DISEASE",
    W = "WINDFALL", S = "SLIDE", F = "FLOOD", G = "WEATHER", Y = "WEATHER",
    R = "SILVICULTURE_TREATMENT", K = "OTHER", A = "OTHER", C = "OTHER",
    T = "OTHER", U = "OTHER", V = "OTHER", N = "OTHER"
  )
  
  # VRI codes starting with N are read by two letters: NB is a wildfire, not "other"
  DISTURBANCE_N <- c(NB = "BURN", NW = "WINDFALL", NF = "FLOOD", NS = "SLIDE",
                     NG = "WEATHER", NH = "WEATHER", NR = "WEATHER", NY = "WEATHER")
  dist_group <- function(code) unname(fill(DISTURBANCE_N[substr(code, 1, 2)],
                                           DISTURBANCE[substr(code, 1, 1)]))
  
  # Older two-letter CASFRI codes, as used for DIST1-DIST3 in LIM_FireSevModels.
  # BU, CO, DI and OT are in that repo's data dictionary; its full code table is not
  # public, so check IK, WF, SL, FL, WE and SI against the CASFRI manual.
  DIST_CODE <- c(BURN = "BU", CUT = "CO", DISEASE = "DI", OTHER = "OT", INSECT = "IK",
                 WINDFALL = "WF", SLIDE = "SL", FLOOD = "FL", WEATHER = "WE",
                 SILVICULTURE_TREATMENT = "SI")
  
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
  
  
  # CASFRI v5 names -> two-letter codes used for LandCover in LIM_FireSevModels.
  # LA, RI, BR, HG, SL, ST, FA and IN are in that repo's data dictionary. The rest are types
  # not in its AB/SK data, coded by us: check them against the CASFRI manual.
  LANDCOVER_CODE <- c(
    LAKE = "LA", RIVER = "RI", BRYOID = "BR", GRAMINOIDS = "HG", LOW_SHRUB = "SL",
    TALL_SHRUB = "ST", FACILITY_INFRASTRUCTURE = "FA", INDUSTRIAL = "IN",
    # TODO: below these need to be checked. not many likely to occur within BuMo 
    HERBS = "HE", FORBS = "HF", OPEN_MUSKEG = "OM", ALPINE_FOREST = "AF", ALPINE = "AP",
    OCEAN = "OC", ROCK_RUBBLE = "RK", SNOW_ICE = "SI", EXPOSED_LAND = "EX", SAND = "SA",
    BEACH = "BE", WATER_SEDIMENT = "WS", TIDAL_FLATS = "TF", CULTIVATED = "CL", OTHER = "OT"
  )
  
  # VRI columns the script needs. Use this list to subset the raw VRI:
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
    "LINE_7B_DISTURBANCE_HISTORY",
    "EARLIEST_NONLOGGING_DIST_TYPE", "EARLIEST_NONLOGGING_DIST_DATE", "HARVEST_DATE"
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
  
  # First four-digit year in a date, whatever the date format
  get_year <- function(x) {
    # BUGFIX 2026-12-30 (7): VRI date-times are midnight UTC. Read in BC time, 1992-01-01 shows as
    # 1991-12-31, which gave the year before for origin, harvest_year and nonlog_dist_year
    if (inherits(x, "POSIXt")) x <- format(x, tz = "UTC")
    x <- as.character(x)
    hit <- regexpr("(18|19|20)[0-9]{2}", x)
    num(ifelse(is.na(hit) | hit < 0, NA, substr(x, hit, hit + 3)))
  }
  
  # Read one full line 7b history: codes, each followed by its years, e.g. "L75 B14".
  # Two-letter codes use their first letter (BE, escaped burn = BURN). Four digits together
  # are one year if they start with 19 or 20, otherwise two years (L7588 = 1975 and 1988).
  # L% entries keep the type but not the year, since their digits may be a percentage.
  
  read_line_7b <- function(x, vri_year) {
    entries <- regmatches(x, gregexpr("[A-Z]+[^A-Z]*", x))[[1]]
    events <- do.call(rbind, lapply(entries, function(e) {
      digits <- regmatches(e, gregexpr("[0-9]+", e))[[1]]
      years <- unlist(lapply(digits, function(d) {
        # BUGFIX 2026-12-30 (1): a year after the VRI release is not a real year (L2095 = 1920 and 1995)
        if (grepl("^(19|20)[0-9]{2}$", d) && !isTRUE(as.numeric(d) > vri_year)) return(as.numeric(d))
        if (nchar(d) %% 2 == 1) return(NA)
        yy <- as.numeric(substring(d, seq(1, nchar(d), 2), seq(2, nchar(d), 2)))
        ifelse(yy <= vri_year %% 100, 2000, 1900) + yy
      }))
      if (length(years) == 0 || grepl("%", e)) years <- NA
      data.frame(type = dist_group(e), year = years)   # N codes
    }))
    if (is.null(events)) events <- data.frame(type = NA, year = NA)[0, ]
    events <- events[order(events$year, na.last = FALSE), ]   # oldest first, unknown years before those
    n      <- nrow(events)
    if (n == 0) events[1, ] <- NA
    data.frame(type = events$type[max(n, 1)], year = events$year[max(n, 1)],
               count = ifelse(n == 0, NA, n),
               history = ifelse(n == 0, NA, paste(fill(events$type, "UNKNOWN"),
                                                  fill(events$year, "????"), collapse = "; ")),
               # the three oldest events, oldest first; a type we cannot read is OT
               DIST1 = if (n >= 1) fill(unname(DIST_CODE[events$type[1]]), "OT") else NA,
               DIST2 = if (n >= 2) fill(unname(DIST_CODE[events$type[2]]), "OT") else NA,
               DIST3 = if (n >= 3) fill(unname(DIST_CODE[events$type[3]]), "OT") else NA,
               DIST1_YEAR = events$year[1], DIST2_YEAR = events$year[2], DIST3_YEAR = events$year[3])
  }
  
  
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
    # BUGFIX 2026-12-30 (2): stop clearly if there are no polygons
    if (nrow(v) == 0) stop("vri has no rows")
    # BUGFIX 2026-12-30 (3): factor columns to text, otherwise eco_site shows factor numbers
    v[] <- lapply(v, function(x) if (is.factor(x)) as.character(x) else x)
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
      soil_moist_regime_wet = ifelse(v$soil_moisture_regime_1 %in% c(7,8),TRUE, NA),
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
    height <- ifelse(is.na(h1), h2,                             # only species 2 has a height
                     ifelse(is.na(h2), h1,                      # only species 1 has a height
                            ifelse(p1 + p2 == 0, (h1 + h2) / 2,        # both, but no percents
                                   (h1 * p1 + h2 * p2) / (p1 + p2))))  # both: weighted mean
    
    out$height        <- ifelse(height > 0, floor(signif(height * 10, 15) + 0.5) / 10, NA)
    out$crown_closure <- num(v$crown_closure, 0, 100)
    out$vertical_complexity <- num(v$vertical_complexity, 1, 5)   # VRI only: 1 = even canopy, 5 = very uneven
    
    # keeping origin although not sure it is accurate
    # BUGFIX 2026-12-30 (4): get_year() reads any date format; substr() gave NA for 01/31/2016
    out$origin        <- get_year(v$projected_date) - num(v$proj_age_1, 1, 999)
    out$site_index    <- num(fill(num(v$site_index), num(v$est_site_index)), 0, 99)
    
    # Source: LAYER_RANK in bc_vri01_lyr.csv; column match in metadata/layer_metadata.csv
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/metadata/layer_metadata.csv#L92
    #https://github.com/CASFRI/CASFRI/blob/9ec162b09bfc1f0019685a6e1a3a0d5699537f30/translation/tables/bc_vri01_lyr.csv#L8
    out$layer_rank    <- num(v$for_cover_rank_cd)
    
    out$productivity  <- look(v$for_mgmt_land_base_ind,
                              c(N = "NON_PRODUCTIVE_FOREST", Y = "PRODUCTIVE_FOREST"))
    out$productivity_type <- ifelse(v$non_productive_descriptor_cd %in% "AF", "ALPINE_FOREST",
                                    ifelse(v$for_mgmt_land_base_ind %in% "Y", "HARVESTABLE", NA))
    
    # species covariates
    for (i in 1:6) {
      out[[paste0("species_", i)]]     <- look(v[[paste0("species_cd_", i)]], BC_SPECIES)
      out[[paste0("species_", i, "_old")]] <- look(v[[paste0("species_cd_", i)]], BC_SPECIES_OLD)
      out[[paste0("species_per_", i)]] <- num(v[[paste0("species_pct_", i)]], 1, 100)
    }
    
    # Percent of the stand in each species group: 0 if absent, NA if no percents recorded
    # calculate the flamable component etc
    
    percent <- as.matrix(out[paste0("species_per_", 1:6)])
    group   <- sapply(1:6, function(i) look(v[[paste0("species_cd_", i)]], SPECIES_GROUP))
    group   <- matrix(group, ncol = 6)
    for (g in c("FlamConif", "Abie", "Decid", "Lari", "OtherConif")) {
      out[[g]] <- rowSums(percent * (group %in% g), na.rm = TRUE)
      out[[g]][rowSums(!is.na(percent)) == 0] <- NA
    }
    
    # Check: list VRI species codes that have no old CASFRI code, with their counts
    used      <- toupper(trimws(unlist(v[paste0("species_cd_", 1:6)])))
    used      <- used[!is.na(used) & used != ""]
    unmatched <- sort(table(used[is.na(BC_SPECIES_OLD[used])]), decreasing = TRUE)
    if (length(unmatched)) {
      warning("No old species code for: ",
              paste0(names(unmatched), " (", unmatched, ")", collapse = ", "), call. = FALSE)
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
    
    # stand age 
    out$stand_age = vri_year - out$origin 
    
    
    #TODO 
    
    # 1) understory?
    # 2) site class (unproducitve catergoies do not exist in this dataset)
    
    # Disturbance from line 7b: the full history is read, not just single entries.
    # Source: column and letter codes from CASFRI (bc_vri01_dst.csv, layer_metadata.csv).
    # CASFRI reads only a single entry such as B14; reading the full list is our addition.
    #   dist_type, dist_year = most recent event    dist_count = number of events
    #   dist_history         = all events, oldest first, e.g. "CUT 1975; BURN 2014"
    line_7b <- toupper(trimws(v$line_7b_disturbance_history))
    line_7b[line_7b %in% ""] <- NA
    # vri_year can differ by polygon, so each code is read once per VRI year
    years   <- rep_len(num(vri_year), nrow(v))
    key     <- paste(line_7b, years)
    values  <- which(!duplicated(key) & !is.na(line_7b))
    history <- do.call(rbind, unname(Map(read_line_7b, line_7b[values], years[values])))
    row     <- match(key, key[values])
    out$dist_type    <- if (length(values)) history$type[row]    else NA_character_
    out$dist_year    <- if (length(values)) history$year[row]    else NA_real_
    out$dist_count   <- if (length(values)) history$count[row]   else NA_real_
    out$dist_history <- if (length(values)) history$history[row] else NA_character_
    
    out$dist_vri_code <- v$line_7b_disturbance_history   # original code as recorded, to check
    
    # Earliest non-logging disturbance and last harvest. Not used by CASFRI; from the VRI directly.
    #   nonlog_dist_code  = VRI code as recorded, e.g. IBM (mountain pine beetle)
    #   nonlog_dist_type  = its general type, e.g. INSECT
    #   nonlog_dist_year  = year of the EARLIEST event only, so later events are missed
    #   harvest_year      = year the polygon was LAST harvested
    code <- toupper(trimws(v$earliest_nonlogging_dist_type))
    out$nonlog_dist_code <- ifelse(code %in% "", NA, code)
    out$nonlog_dist_type <- dist_group(code)   # NB = BURN, NW = WINDFALL
    out$nonlog_dist_year <- get_year(v$earliest_nonlogging_dist_date)
    out$harvest_year     <- get_year(v$harvest_date)
    
    # A. CASFRI v5 outputs for BC, exactly as in bc_vri01_dst.csv. Only a single
    # three-character entry (B14) is read; CASFRI leaves the other ten columns empty for BC.
    code <- gsub(" ", "", v$line_7b_disturbance_history)
    code[!grepl("^.[0-9]{2}$", code)] <- NA
    yy   <- num(substr(code, 2, 3))
    out$DIST_TYPE_1 <- unname(DISTURBANCE[substr(code, 1, 1)])
    out$DIST_YEAR_1 <- ifelse(yy <= years %% 100, 2000, 1900) + yy
    out[c("DIST_TYPE_2", "DIST_TYPE_3")] <- NA_character_
    out[c("DIST_YEAR_2", "DIST_YEAR_3", paste0("DIST_EXT_UPPER_", 1:3),
          paste0("DIST_EXT_LOWER_", 1:3))] <- NA_real_
    
    # B. The 12 disturbance fields in LIM_FireSevModels (casfriVars in ABToCASFRI(),
    # R/R_tools/CASFRIrelated_functions.R), filled from the full line 7b history.
    # Up to three events, oldest first. The VRI has no extents, so those stay NA.
    for (i in 1:3) {
      d <- paste0("DIST", i)
      out[[d]]                          <- if (length(values)) history[[d]][row] else NA_character_
      out[[paste0(d, "_EXTENT_LOWER")]] <- NA_real_
      out[[paste0(d, "_EXTENT_UPPER")]] <- NA_real_
      out[[paste0(d, "_YEAR")]]         <- if (length(values)) history[[paste0(d, "_YEAR")]][row] else NA_real_
    }
    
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
    
    # landcover types
    # Named and coded as in LIM_FireSevModels (analyses/R_tools/DAfires_dataPrep.R, "Aggregating
    # non-forested classes"), built from CASFRI's BC rules (bc_vri01_eco.csv, bc_vri01_nfl.csv).
    
    # Wetland codes: the four letters of CASFRI's BC wetland code, e.g. STNN. These hold the same
    # information as wetland_type, wet_veg_cover and wet_local_mod above.
    #   WETLAND_CLASS      B bog, F fen, S swamp, M marsh, T tidal flats, W wetland (type unknown)
    #   WETLAND_VEG_MOD    T treed, O open (not treed), M mud
    #   WETLAND_LAND_MOD   N no permafrost or patterning
    #   WETLAND_LOCAL_MOD  N no lawns, S shrub cover, G graminoids        ("-" = not recorded)
    # "notWetland" = no rule matched; NA = inventory standard is not V, I or F, so not assessed
    wet_code <- ifelse(wetland %in% "W", "W---", wetland)
    wet_cols <- c("WETLAND_CLASS", "WETLAND_VEG_MOD", "WETLAND_LAND_MOD", "WETLAND_LOCAL_MOD")
    for (i in 1:4) {
      out[[wet_cols[i]]] <- ifelse(!is.na(wet_code), substr(wet_code, i, i),
                                   ifelse(is_vri | is_fip, "notWetland", NA))
    }
    
    # TODO: check with Ceres about how to treat these. 
    # Same as WETLAND_CLASS, but open pure black spruce on wet soil is "B" (bog). NOT a CASFRI
    # rule: CASFRI's BC rules leave these stands unclassified. Based on Alberta's pure black
    # spruce rule in LIM_FireSevModels (wetlandCodesAB: 100% SB, low crown density = bog).
    #   wet soil = moisture 7 or 8; pure = SB at 100%; open = crown closure under 50%
    # Only fills gaps: a class already given by CASFRI is never changed.
    open_sb <- wet & sp1 %in% "SB" & pure & closure < 50 & is.na(wet_code)
    out$WETLAND_CLASS_SB <- ifelse(open_sb %in% TRUE, "B", out$WETLAND_CLASS)
    
    # Land cover: first non-forest type found, in the study's order (natural, vegetated, human-made)
    nonforest   <- cbind(out$nat_non_veg, out$non_for_veg, out$non_for_anth)
    land_cover  <- unname(LANDCOVER_CODE[as.character(fill(fill(nonforest[, 1], nonforest[, 2]), nonforest[, 3]))])
    open_wet    <- !is.na(wet_code) & !out$WETLAND_VEG_MOD %in% c("F", "T")
    
    # The study's exact rule: forest = no non-forest type, and not an open wetland
    out$isForest_LIM <- is.na(land_cover) & !open_wet
    
    # check vegetation first where the VRI classes the polygon as vegetated
    # Stops a patch of bare ground or a river hiding the main shrub, herb or bryoid cover
    veg_first <- (level4 %in% names(VEG_COVER) | open_wet) & !is.na(out$non_for_veg)
    land_cover[veg_first] <- unname(LANDCOVER_CODE[out$non_for_veg[veg_first]])
    
    # BC version. In BC a treed polygon can also list a road, lake or rock patch, which the exact
    # rule would call non-forest. Polygons the VRI classes as treed (BCLCS level 4 TB, TC or TM,
    # at least 10% tree cover) stay forest. With no trees and no cover type, the result is NA.
    treed      <- level4 %in% c("TB", "TC", "TM")
    # "& !open_wet" added, so open wetlands keep their cover (SL_wet_S, not wet_S)
    land_cover[treed & !open_wet] <- NA
    out$isForest <- is.na(land_cover) & !open_wet
    out$isForest[out$isForest & !treed & no_trees] <- NA
    # without inventory standard V, I or F no non-forest type can be read, so
    # the result is NA (it was TRUE). Polygons the VRI classes as treed are still forest.
    not_assessed <- !(is_vri | is_fip)
    out$isForest_LIM[not_assessed] <- NA
    out$isForest[not_assessed & !treed] <- NA
    
    # LandCover: PF = forest ("productive forest" in the study); wetlands get a _wet_<class> suffix
    land_cover[out$isForest %in% TRUE] <- "PF"
    out$LandCover <- ifelse(is.na(wet_code), land_cover,
                            ifelse(is.na(land_cover), paste0("wet_", out$WETLAND_CLASS),
                                   paste0(land_cover, "_wet_", out$WETLAND_CLASS)))
    
    several <- sum(rowSums(!is.na(nonforest)) > 1 & !treed & !veg_first)
  
    if (several) warning(several, " untreed polygons have more than one non-forest type; ",
                         "LandCover uses the first (natural, vegetated, human-made)", call. = FALSE)
    
    table(out$LandCover, out$isForest, useNA = "ifany")
    table(out$nat_non_veg, level4, useNA = "ifany")
    
    if (!is.null(geometry)) out <- sf::st_sf(out, geometry = geometry)
    out
  }
  
  # Uses each polygon's own VRI_YEAR. tablesDir, folder and dim are not used yet.
  if (!"VRI_YEAR" %in% names(vri)) stop("vri needs a VRI_YEAR column")
  vri_to_casfri(vri, vri_year = as.numeric(as.character(vri$VRI_YEAR)))
}
