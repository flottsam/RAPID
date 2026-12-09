# ========================================================================================
# operational sport-lis relative soil moisture acquisition (0-10 cm)
# ========================================================================================

# set project working directory ------------------------------------------------
setwd("D:/Projects/RAPID")

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf)

options(timeout = 300)

terraOptions(memfrac = 0.5, progress = 1)

# define sport-lis data source -------------------------------------------------
sport_url <- "https://nssrgeo.ndc.nasa.gov/SPoRT/modeling/lis/conus3km/geotiff/rsm_0-10cm/"

sport_pattern <- "\\d{8}_0000_sport_lis_rsm0-10cm_conus3km_float_wgs84\\.tif"

# create output directories ----------------------------------------------------
dir.create(here("data/sport_lis/raw"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("data/sport_lis/study_area"), recursive = TRUE, showWarnings = FALSE)

# read study area boundary and reference grid ----------------------------------
study_area <- st_read(here("data/sport_lis/boundaries/study_area.gpkg"), quiet = TRUE)
rsm_template <- rast(here("data/noah/study_area/rsm_ref_noah_3km.tif"))


# ========================================================================================
# retrieve and download operational sport-lis data
# ========================================================================================

# retrieve available sport-lis files -------------------------------------------
sport_files <- readLines(sport_url, warn = FALSE) %>%
  str_extract_all(sport_pattern) %>%
  unlist() %>% unique() %>% sort()

stopifnot(length(sport_files) > 0)

# create inventory of available files
sport_available <- tibble(file = sport_files) %>%
  mutate(date = as.Date(str_sub(file, 1, 8), format = "%Y%m%d"),
         url = paste0(sport_url, file)) %>%
  arrange(date)

sport_available


# identify previously downloaded files ----------------------------------------
sport_local <- list.files(here("data/sport_lis/raw"),
                          pattern = paste0("^", sport_pattern, "$"))

# identify new files
sport_new <- sport_available %>%
  filter(!file %in% sport_local)

sport_new


# download and validate sport-lis geotiffs -------------------------------------
download_sport <- function(file, url) {
  dest <- here("data/sport_lis/raw", file)
  temp <- paste0(dest, ".part")
  
  tryCatch({
    status <- download.file(url, temp, mode = "wb", quiet = TRUE)
    stopifnot(status == 0, file.size(temp) > 0)
    
    # validate raster readability
    r <- rast(temp)
    stopifnot(nlyr(r) == 1, ncell(r) > 0)
    stats <- global(r, c("min", "max"), na.rm = TRUE)
    stopifnot(all(is.finite(as.matrix(stats))))
    rm(r)
    
    stopifnot(file.rename(temp, dest))
    message("downloaded: ", file)
    TRUE
  }, error = function(e) {
    unlink(temp)
    message("failed: ", file, " - ", conditionMessage(e))
    FALSE
  })
}

# download new files
sport_new <- sport_available %>%
  filter(!file %in% sport_local) %>%
  mutate(downloaded = map2_lgl(file, url, download_sport))

sport_new


# ========================================================================================
# process operational sport-lis data
# ========================================================================================

# inventory downloaded conus rasters ------------------------------------------
sport_raw <- tibble(
  path = list.files(here("data/sport_lis/raw"),
                    pattern = paste0("^", sport_pattern, "$"), full.names = TRUE)
) %>%
  mutate(file = basename(path),
         date = as.Date(str_sub(file, 1, 8), format = "%Y%m%d"),
         output = here("data/sport_lis/study_area",
                       paste0(format(date, "%Y%m%d"), "_rsm_0-10cm_study_area.tif"))) %>%
  arrange(date)

stopifnot(nrow(sport_raw) > 0, !anyDuplicated(sport_raw$date))

# identify unprocessed rasters
sport_process <- sport_raw %>%
  filter(!file.exists(output))

sport_process


# crop, mask, and standardize sport-lis rsm -------------------------------------
process_sport <- function(path, output) {
  r <- rast(path)
  boundary <- vect(st_transform(study_area, crs(r)))
  
  # crop, mask, and convert rsm to fractional scale
  r_study <- r %>% crop(boundary) %>% mask(boundary)
  r_study <- ifel(r_study == 9999, NA, r_study) / 100
  
  # validate rsm values and constrain minor numerical deviations
  stats <- global(r_study, c("min", "max"), na.rm = TRUE)
  stopifnot(is.finite(stats$min), is.finite(stats$max),
            stats$min >= -1e-4, stats$max <= 1 + 1e-4)
  r_study <- clamp(r_study, 0, 1)
  
  # verify alignment with noah reference grid
  stopifnot(compareGeom(r_study, rsm_template, stopOnError = FALSE))
  names(r_study) <- "rsm_0_10"
  
  # export processed raster
  writeRaster(r_study, output, overwrite = TRUE,
              datatype = "FLT4S", gdal = "COMPRESS=LZW")
  
  message("processed: ", basename(output))
}

# process new rasters
walk2(sport_process$path, sport_process$output, process_sport)


# ========================================================================================
# operational archive inventory
# ========================================================================================

# inventory processed operational rsm rasters ---------------------------------
sport_study <- sport_raw %>%
  filter(file.exists(output)) %>%
  transmute(date, path = output) %>%
  arrange(date)

stopifnot(nrow(sport_study) > 0)

# read latest operational rsm
rsm_latest <- rast(tail(sport_study$path, 1))

# inspect raster properties and values
rsm_latest
global(rsm_latest, c("min", "mean", "max"), na.rm = TRUE)

# verify alignment with noah reference grid
stopifnot(compareGeom(rsm_latest, rsm_template, stopOnError = FALSE))


# identify missing dates in operational archive --------------------------------
sport_inventory <- tibble(
  date = seq(min(c(sport_raw$date, sport_available$date)),
             max(c(sport_raw$date, sport_available$date)), by = "day")
) %>%
  left_join(sport_study, by = "date") %>%
  mutate(available = !is.na(path))

# save operational archive inventory
write_csv(sport_inventory, here("data/sport_lis/inventory_study_area.csv"))

# inspect missing dates
sport_inventory %>% filter(!available)

# summarize operational archive
sport_inventory %>%
  summarise(start_date = min(date),
            end_date = max(date),
            n_days = n(),
            n_available = sum(available),
            n_missing = sum(!available))


# summarize acquisition and processing -----------------------------------------
tibble(
  n_available = nrow(sport_available),
  n_new = nrow(sport_new),
  n_downloaded = sum(sport_new$downloaded),
  n_raw = nrow(sport_raw),
  n_process = nrow(sport_process),
  n_processed = nrow(sport_study)
)

# identify unsuccessful downloads
sport_new %>% filter(!downloaded)

# identify unprocessed operational rasters
sport_raw %>% filter(!file.exists(output))


