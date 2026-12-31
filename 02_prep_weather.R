# prep weather covariates 

# 17 weather_wrf_prep.r - see BuMo drive 
# WRF data prepared by Kiri Daust (BC government) Jan 2026
# using dates from 2014 - 2024 inclusive 
# April - Oct 

# note this script reads in wrf data and converts it from .nc files to usable grids. 
# 1) read in prepared files (.nc) 
# 2) format and downsample? STILL TO DO 
# 3) generate FWI metrics etc using the "cffdrs/cffdrs_r" functions - TEMPLATE FILTER AS OF AUGST 26

#WRF details 
#https://www2.mmm.ucar.edu/wrf/users/wrf_users_guide/build/html/output_variables.html

## requires: 
# - .nc files for WRF data 
# csffdr_utils.R to run 
# Weather for the first 20 days of each fire, from the BuMo WRF .nc files.
# Each fire uses its own start date (day 1). Run after fire_mask.R.
# Weather for the first 20 days of each fire, from the BuMo WRF .nc files.
# Each fire uses its own start date (day 1). Run after fire_mask.R.
#
# Input variables (WRF name and units)
#   AccumPrecip_BuMo.nc   HPRECIPNC  precipitation (mm). Daily or running total: NOT CONFIRMED
#   BuMo_ppt.nc                      skipped, the dates of its layers are not known
#   BuMo_tmax.nc, _tmin   T2         daily max and min temperature at 2 m (K)
#   BuMo_ws*.nc           ws         daily max, mean, min and SD of wind speed (m/s, to confirm)
#   ws_1300_BuMo.nc       ws         wind speed at 1 pm (m/s, to confirm)
#   wdir_1300_BuMo.nc     wdir       wind direction at 1 pm (degrees). Do not average directly
#   TQP_1300_BuMo.nc      T2         temperature at 2 m (K)
#                         Q2         "QV at 2 M", water vapour mixing ratio (kg/kg)
#                         PSFC       surface pressure (Pa)
#   The 1300 layers are named .875 = 21:00 UTC = 1 pm PST (2 pm PDT in the fire season).
#
# Output columns: tmax, tmin and temp_1300 in C, rh_1300 in %. All others keep the input units.
#
# Differences from the older script that made daily rasters (_acpr, _ws, _wd, _temp, _rh .tif)
#   - Values are the original WRF cell values, not projected to the raster template.
#   - Values are decimals. The old wind speed and temperature rasters are integers x 10.
#   - Any month is used, not only April to October.
#   - Precipitation and wind have no downscaling correction (same as before).
#   - Temperature and RH have no elevation correction (the old ones do, see section 4).

library(dplyr)
library(fs)
library(terra)
library(sf)
library(purrr)
library(stringr)

# Prints OK or CHECK for each test. Nothing stops, and all results are listed again at the end
checks <- character()
check  <- function(ok, text) {
  line   <- paste0(if (isTRUE(ok)) "OK     " else "CHECK  ", text)
  checks <<- c(checks, line)
  cat(line, "\n")
}

# One row per 100 m pixel and fire. pct_burned = share of its sixteen 25 m cells in the fire
make_px100 <- function(cells) {
  cells |>
    group_by(pixid, FIRE_ID, start_date, end_date) |>
    summarise(n_cells = n(), x = mean(x), y = mean(y), .groups = "drop") |>
    mutate(pct_burned = 100 * n_cells / 16) |>
    as.data.frame()
}

basedir     <- path("01_base_data")
weather_dir <- path("../../2024_bumo_fire/BuMo_data_prep/data/spatial/weather_wrf")
weather_dir_out <- path("01_base_data/weather")

# Make the output folder if it does not exist yet
if (!dir.exists(weather_dir_out)) dir.create(weather_dir_out)

cells  <- readRDS(path(basedir, "fire_cells_25m.rds"))
lookup <- readRDS(path(basedir, "fire_lookup.rds"))

# Only fires that have cells in the study area
lookup <- lookup |> filter(FIRE_ID %in% cells$FIRE_ID)

yrs    <- as.character(2014:2024)
in_yrs <- substr(lookup$FIRE_ID, 1, 5) %in% paste0(yrs, "_")
if (any(!in_yrs)) warning(sum(!in_yrs), " fires are not in yrs and are left out, such as ",
                          paste(head(lookup$FIRE_ID[!in_yrs], 3), collapse = ", "))
lookup <- lookup[in_yrs, ]
n_days <- 20                      # day 1 = start date

# For files with numbered layers (HPRECIPNC_214): layer 1 = 1989-09-01, 12814 = 2024-09-30
# Must stay as dates, not text, so do not run format() on it
wrf_days <- seq(as.Date("1989-09-01"), as.Date("2024-09-30"), by = "day")

files <- c("AccumPrecip_BuMo.nc", "BuMo_ppt.nc", "BuMo_tmax.nc", "BuMo_tmin.nc",
           "BuMo_wsmax.nc", "BuMo_wsmean.nc", "BuMo_wsmin.nc", "BuMo_wssd.nc",
           "TQP_1300_BuMo.nc", "wdir_1300_BuMo.nc", "ws_1300_BuMo.nc")

################################################################################
# 1) List of dates for each fire
################################################################################
stopifnot("no fires with a start date" = any(!is.na(lookup$start_date)))
fire_dates <- lookup |>
  filter(!is.na(start_date)) |>
  reframe(date = start_date + 0:(n_days - 1), fire_day = 1:n_days,
          .by = c(FIRE_ID, start_date, end_date)) |>
  mutate(burning = date <= end_date)            # FALSE = after the fire ended, NA = no end date

# --- Checks 1: fires and dates
cat("\nFires per year:\n"); print(table(substr(lookup$FIRE_ID, 1, 4)))
check(!anyDuplicated(lookup$FIRE_ID), "each fire is in the lookup table once")
check(!anyNA(lookup$start_date), paste(sum(is.na(lookup$start_date)), "fires have no start date (expect 0)"))
check(all(count(fire_dates, FIRE_ID)$n == n_days), paste("every fire has", n_days, "dates"))
check(all(format(fire_dates$start_date, "%Y") == substr(fire_dates$FIRE_ID, 1, 4)),
      "start year is the same as the year in FIRE_ID")
check(all(fire_dates$end_date >= fire_dates$start_date, na.rm = TRUE), "no fire ends before it starts")
print(as.data.frame(head(fire_dates, 3)))

################################################################################
# 2) Link each burned 100 m pixel to its weather cell
################################################################################
# Weather cells are much larger than 100 m, so values are kept once per weather cell.
grid  <- rast(path(weather_dir, files[1]))[[1]]
stopifnot("the weather file has no coordinate system" = crs(grid) != "")

px100 <- make_px100(cells)
pts   <- project(vect(as.matrix(px100[c("x", "y")]), crs = "EPSG:3005"), crs(grid))
px100$wcell <- cellFromXY(grid, crds(pts))
if (anyNA(px100$wcell)) warning(sum(is.na(px100$wcell)), " pixels are outside the weather grid")

px_link    <- px100 |> filter(!is.na(wcell)) |> select(pixid, FIRE_ID, wcell, n_cells, pct_burned)
fire_wcell <- px_link |> distinct(FIRE_ID, wcell)
no_cell    <- setdiff(lookup$FIRE_ID, fire_wcell$FIRE_ID)
if (length(no_cell)) warning(length(no_cell), " fires are outside the weather grid and get no weather: ",
                             paste(head(no_cell, 10), collapse = ", "))

# --- Checks 2: pixels and weather cells
check(!anyNA(px100$wcell), paste(sum(is.na(px100$wcell)), "pixels are outside the weather grid (expect 0)"))
check(all(px100$n_cells <= 16), "no 100 m pixel has more than sixteen 25 m cells")
off <- abs(crds(pts) - xyFromCell(grid, px100$wcell))
check(all(off[, 1] <= xres(grid) * 0.501 & off[, 2] <= yres(grid) * 0.501, na.rm = TRUE),
      "every pixel is inside its weather cell")
cat("Weather cells per fire:\n"); print(summary(count(fire_wcell, FIRE_ID)$n))
# Fires (red) should sit on the weather grid, in the right part of BC
if (interactive()) { plot(grid, main = "First weather layer and burned pixels"); points(pts, col = "red", cex = 0.3) }

################################################################################
# 3) Extract the 20 days for every fire, by file and year
################################################################################

# Variable and date of every layer. The files use two kinds of layer name:
#   ws_Times=20230929.875   the date is in the name (first 8 digits)
#   HPRECIPNC_214           a day number, matched to a list of dates with the same length:
#                           AccumPrecip = wrf_days (from 1989-09-01), ppt = the days in BuMo_tmax.nc
#                           (skipped if the number of layers matches neither: dates are never guessed)
layer_names  <- map(set_names(files), function(f) names(rast(path(weather_dir, f))))
name_to_date <- function(x) as.Date(str_extract(x, "(?<=Times=)[0-9]{8}"), "%Y%m%d")

layer_dates <- function(file) {
  layer <- layer_names[[file]]
  if (any(str_detect(layer, "Times="))) {
    var  <- str_remove(layer, "_?Times=.*$")
    date <- name_to_date(layer)
  } else {
    var  <- str_remove(layer, "_[0-9]+$")
    num  <- as.integer(str_extract(layer, "(?<=_)[0-9]+$"))
    n    <- length(layer) / n_distinct(var)
    tmax_dates <- name_to_date(layer_names[["BuMo_tmax.nc"]])
    from_1999  <- seq(as.Date("1999-10-01"), as.Date("2024-09-30"), by = "day")
    use <- if (n == length(wrf_days)) wrf_days else
      if (n == length(tmax_dates)) tmax_dates else
        if (n == length(from_1999)) from_1999 else NULL
    if (is.null(use) || anyNA(num) || max(num) > n) {
      warning(file, " SKIPPED: ", n, " numbered layers, which matches no known list of dates (",
              length(wrf_days), ", ", length(tmax_dates), " or ", length(from_1999), " days)", call. = FALSE)
      return(NULL)
    }
    date <- use[num]
    message(file, ": numbered layers dated ", min(date, na.rm = TRUE), " to ", max(date, na.rm = TRUE))
  }
  info <- tibble::tibble(layer, var, date, index = seq_along(layer))
  
  # Column name: the variable for TQP (T2, Q2, PSFC), otherwise from the file name
  label <- str_remove_all(path_ext_remove(file), "_?BuMo_?")
  info$column <- if (n_distinct(var[!is.na(date)]) > 1) var else label
  
  no_date <- is.na(info$date)
  if (any(no_date)) warning(file, ": ", sum(no_date), " layers without a date are ignored, such as ",
                            paste(head(info$layer[no_date], 3), collapse = ", "), call. = FALSE)
  info <- info[!no_date, ]
  
  # Where monthly files were joined, each ends with a sliver of the 1st of the next month.
  # The time of day in the name shows which layers are full days: .47916667 is the middle of
  # a full day, a sliver has none. Full = within about an hour of the file's usual time.
  tod       <- coalesce(suppressWarnings(as.numeric(
    str_extract(info$layer, "(?<=Times=[0-9]{8})\\.[0-9]+"))), 0)
  info$full <- abs(tod - median(tod)) < 0.05
  
  # Repeated days: keep the full one. If both are full, keep the later layer.
  copies <- info |> filter(n() > 1, .by = c(var, date))
  if (nrow(copies)) {
    unclear <- copies |> summarise(k = sum(full), .by = c(var, date)) |> filter(k != 1)
    message(file, ": ", n_distinct(copies$date), " repeated days, full day kept (e.g. ",
            paste(head(copies$layer, 2), collapse = " and "), ")")
    if (nrow(unclear)) warning(file, ": for ", nrow(unclear), " repeated days the names do not show which ",
                               "is the full day; the later layer is used", call. = FALSE)
  }
  info <- info |>
    arrange(full, index) |>
    slice_tail(n = 1, by = c(var, date)) |>
    arrange(index)
  
  # A sliver with no full copy (the next month is missing) is not a day of weather: drop it
  if (any(!info$full)) message(file, ": ", n_distinct(info$date[!info$full]),
                               " days have only part of a day and are treated as missing (e.g. ",
                               info$layer[!info$full][1], ")")
  info |> filter(full) |> select(-full)
}

# Read the layer names of every file first, so problems show before the long step
layer_info <- map(set_names(files), layer_dates)
files <- files[!map_lgl(layer_info, is.null)]

# missing_fire_days = days needed for at least one fire that the file does not have
needed     <- unique(fire_dates$date)
file_check <- map(files, function(f) {
  layer_info[[f]] |>
    summarise(file = f, days = n(), first = min(date), last = max(date),
              missing_days = as.integer(max(date) - min(date)) + 1L - n(),
              missing_fire_days = sum(!needed %in% date), .by = column)
}) |> list_rbind()
print(as.data.frame(file_check))

# --- Checks 3a: files and dates, before the long step
cat("\nUnits written in each file:\n")
for (f in files) cat(" ", f, ":", paste(unique(units(rast(path(weather_dir, f)))), collapse = ", "), "\n")
skipped <- setdiff(names(layer_names), files)
check(all(skipped == "BuMo_ppt.nc"), paste("only BuMo_ppt.nc is skipped. Skipped:", paste(skipped, collapse = ", ")))
check(all(file_check$missing_fire_days == 0), paste("days needed by a fire but missing, worst file:",
                                                    max(file_check$missing_fire_days)))

extract_file <- function(file) {
  message(file)
  weather <- rast(path(weather_dir, file))
  info    <- layer_info[[file]]
  if (crs(weather) == "") crs(weather) <- crs(grid)
  # If a file is on another grid, take the value at the centre of each weather cell
  same_grid <- compareGeom(weather, grid, crs = FALSE, stopOnError = FALSE, messages = FALSE)
  if (!same_grid) message("  different grid from ", files[1], ": using the value at each cell centre")
  own_cell <- function(wc) {
    if (same_grid) return(wc)
    cellFromXY(weather, crds(project(vect(xyFromCell(grid, wc), crs = crs(grid)), crs(weather))))
  }
  
  map(yrs, function(y) {
    fire_yr <- lookup |> filter(startsWith(FIRE_ID, paste0(y, "_")), !is.na(start_date))
    
    map(fire_yr$FIRE_ID, function(id) {
      wc   <- fire_wcell$wcell[fire_wcell$FIRE_ID == id]
      days <- fire_dates$date[fire_dates$FIRE_ID == id]
      lyr  <- info |> filter(date %in% days)
      if (length(wc) == 0 || nrow(lyr) == 0) return(NULL)
      
      # Cells outside this file's grid stay NA
      own <- own_cell(wc)
      val <- matrix(NA_real_, length(wc), nrow(lyr))
      if (any(!is.na(own))) val[!is.na(own), ] <- as.matrix(weather[[lyr$index]][own[!is.na(own)]])
      tibble::tibble(FIRE_ID = id,
                     wcell   = rep(wc, times = nrow(lyr)),
                     date    = rep(lyr$date, each = length(wc)),
                     var     = rep(lyr$column, each = length(wc)),
                     value   = as.vector(val))
    }) |> list_rbind()
  }) |> list_rbind()
}

weather_long <- map(files, extract_file) |> list_rbind()

# --- Checks 3b: read one random value per variable again, straight from the file by location
# Compare date with the date in the layer name (numbered layers have no date in the name)
spot <- weather_long |> filter(!is.na(value)) |> slice_sample(n = 1, by = var)
spot$file  <- file_check$file[match(spot$var, file_check$column)]
spot$layer <- NA_character_
spot$again <- NA_real_
for (i in seq_len(nrow(spot))) {
  w  <- rast(path(weather_dir, spot$file[i]))
  if (crs(w) == "") crs(w) <- crs(grid)
  li <- layer_info[[spot$file[i]]] |> filter(column == spot$var[i], date == spot$date[i])
  pt <- project(vect(xyFromCell(grid, spot$wcell[i]), crs = crs(grid)), crs(w))
  spot$layer[i] <- li$layer
  spot$again[i] <- extract(w[[li$index]], pt, ID = FALSE)[1, 1]
}
print(as.data.frame(select(spot, var, FIRE_ID, date, layer, value, again)))
check(isTRUE(all.equal(spot$value, spot$again)), "random values match the files")

# One row per fire, weather cell and day; one column per variable. Days with no weather are NA.
fire_weather <- fire_wcell |>
  inner_join(fire_dates, by = "FIRE_ID", relationship = "many-to-many") |>
  left_join(tidyr::pivot_wider(weather_long, names_from = var, values_from = value),
            by = c("FIRE_ID", "wcell", "date")) |>
  arrange(FIRE_ID, wcell, date)

################################################################################
# 4) Temperature in Celsius and relative humidity at 1 pm, from TQP
################################################################################
# RH = vapour pressure / saturation vapour pressure (Bolton constants, as used with WRF).
# Q2 is a mixing ratio, not specific humidity, so e = P * q / (0.622 + q).
#
# No elevation correction: T2 and PSFC are already at the height of the WRF ground surface.
# The older script lowered them by the full DEM height (6.5 C per 1000 m from sea level).
# To downscale to the DEM, use only the height difference, DEM minus WRF terrain height (HGT):
#   T = T2 - 0.0065 * dz    and    P = PSFC * exp(-9.80665 * dz / (287.05 * T2))
# keeping Q2 the same (the Canadian FWI method assumes it is constant with elevation).
if (all(c("T2", "Q2", "PSFC") %in% names(fire_weather))) {
  fire_weather <- fire_weather |>
    mutate(temp_1300 = T2 - 273.15,
           e  = PSFC * Q2 / (0.622 + Q2),                              # vapour pressure (Pa)
           es = 611.2 * exp(17.67 * (T2 - 273.15) / (T2 - 29.65)),     # saturation (Bolton)
           rh_1300 = pmin(pmax(100 * e / es, 0), 100)) |>
    select(-e, -es)
}

# Daily tmax and tmin: Kelvin to Celsius (left alone if already in Celsius)
for (v in intersect(c("tmax", "tmin"), names(fire_weather))) {
  if (isTRUE(median(fire_weather[[v]], na.rm = TRUE) > 150)) {
    fire_weather[[v]] <- fire_weather[[v]] - 273.15
    message(v, " converted from Kelvin to Celsius")
  }
}

################################################################################
# 5) Check and save
################################################################################
late <- unique(fire_dates$FIRE_ID[fire_dates$date > max(wrf_days)])
if (length(late)) warning(length(late), " fires run past ", max(wrf_days), ", the end of the weather data: ",
                          paste(head(late, 10), collapse = ", "))
no_date <- lookup$FIRE_ID[is.na(lookup$start_date)]
if (length(no_date)) warning(length(no_date), " fires have no start date and are skipped")
absent <- setdiff(file_check$column, names(fire_weather))
if (length(absent)) warning("No values at all for: ", paste(absent, collapse = ", "))
gaps <- colSums(is.na(fire_weather[intersect(names(fire_weather), file_check$column)]))
if (any(gaps > 0)) warning("Missing values (days not in the file, or no data): ",
                           paste0(names(gaps)[gaps > 0], " ", gaps[gaps > 0], collapse = ", "))
stopifnot(all(count(fire_weather, FIRE_ID, wcell)$n == n_days))

# --- Checks 4: are the values sensible?
# Widest values expected in BC. Outside these, look at the units first
limits <- tibble::tribble(~var,          ~low,  ~high,
                          "AccumPrecip",    0,    200,
                          "tmax",         -45,     50,
                          "tmin",         -55,     35,
                          "temp_1300",    -50,     50,
                          "rh_1300",        1,    100,
                          "wsmax",          0,     50,
                          "wsmean",         0,     40,
                          "wsmin",          0,     40,
                          "wssd",           0,     20,
                          "ws_1300",        0,     50,
                          "wdir_1300",      0,    360,
                          "Q2",             0,   0.03,
                          "PSFC",       60000, 105000) |>
  filter(var %in% names(fire_weather))
value_check <- map(limits$var, function(v) {
  x <- fire_weather[[v]]
  if (all(is.na(x))) return(tibble::tibble(var = v, min = NA_real_, mean = NA_real_, max = NA_real_, pct_NA = 100))
  tibble::tibble(var = v, min = min(x, na.rm = TRUE), mean = mean(x, na.rm = TRUE),
                 max = max(x, na.rm = TRUE), pct_NA = 100 * mean(is.na(x)))
}) |> list_rbind() |> left_join(limits, by = "var") |> mutate(ok = min >= low & max <= high)
cat("\nValues (low and high = expected limits):\n"); print(as.data.frame(value_check), digits = 4)
for (i in seq_len(nrow(value_check))) with(value_check[i, ],
                                           check(ok, paste0(var, " from ", signif(min, 4), " to ", signif(max, 4), " (expect ", low, " to ", high, ")")))
check(all(value_check$pct_NA < 5), paste0("missing values, worst variable: ", round(max(value_check$pct_NA), 1), "% (expect under 5)"))

# Share of rows where a <= b. The 1 pm value should be between the daily min and max: if it
# often is not, the dates of the two files do not line up
in_order <- function(a, b, tol = 0.5) {
  if (!all(c(a, b) %in% names(fire_weather))) return(invisible())
  pct <- 100 * mean(fire_weather[[a]] <= fire_weather[[b]] + tol, na.rm = TRUE)
  check(pct >= 99, paste0(a, " <= ", b, " in ", round(pct, 1), "% of rows (expect about 100)"))
}
in_order("tmin", "tmax");      in_order("tmin", "temp_1300");  in_order("temp_1300", "tmax")
in_order("wsmin", "wsmean");   in_order("wsmean", "wsmax")
in_order("wsmin", "ws_1300");  in_order("ws_1300", "wsmax")

# Daily rain goes up and down. A running total almost never falls from one day to the next
if ("AccumPrecip" %in% names(fire_weather)) {
  change <- fire_weather |> mutate(d = AccumPrecip - lag(AccumPrecip), .by = c(FIRE_ID, wcell)) |> pull(d)
  fell   <- 100 * mean(change < 0, na.rm = TRUE)
  check(fell > 5, paste0("AccumPrecip falls on ", round(fell, 1), "% of days (above 5 = daily amounts. ",
                         "Near 0 = running total, or no rain at all: do not sum it until you know)"))
}

# One fire: weather by day. Change show_fire to look at others
show_fire <- fire_weather$FIRE_ID[1]
one <- fire_weather |> filter(FIRE_ID == show_fire) |> filter(wcell == first(wcell))
print(as.data.frame(one))
if (interactive()) {
  old_par <- par(mfrow = c(2, 2))
  for (v in intersect(c("temp_1300", "rh_1300", "ws_1300", "AccumPrecip"), names(one)))
    if (any(!is.na(one[[v]]))) plot(one$date, one[[v]], type = "b", xlab = "", ylab = v, main = show_fire)
  par(old_par)
}

cat("\n==== All checks:", sum(startsWith(checks, "CHECK")), "to look at ====\n")
cat(checks, sep = "\n")

saveRDS(fire_weather, path(weather_dir_out, "fire_weather_20days.rds"))
saveRDS(px_link,      path(weather_dir_out, "fire_weather_px_link.rds"))
