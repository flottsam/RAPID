# ========================================================================================
# study area daily plant-available water localization (0-10 cm)
# ========================================================================================

# set project working directory ------------------------------------------------
setwd("D:/Projects/RAPID")

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra)

terraOptions(memfrac = 0.5, progress = 1)

# create output directory
dir.create(here("data/paw/study_area"), recursive = TRUE, showWarnings = FALSE)


# read static hydraulic properties --------------------------------------------
awc_rosetta <- rast(here("data/rosetta/study_area/awc_rosetta_0_10.tif"))
rsm_ref_noah_3km <- rast(here("data/noah/study_area/rsm_ref_noah_3km.tif"))
rsm_ref_noah_hist_3km <- rast(here("data/noah/study_area/rsm_ref_noah_hist_3km.tif"))

# verify matching noah raster geometry
stopifnot(compareGeom(rsm_ref_noah_3km, rsm_ref_noah_hist_3km,
                      stopOnError = FALSE))


# inventory available sport-lis observations -----------------------------------
sport_study <- tibble(
  path = list.files(here("data/sport_lis/study_area"),
                    pattern = "^\\d{8}_rsm_0-10cm_study_area\\.tif$", full.names = TRUE)
) %>%
  mutate(date = as.Date(str_sub(basename(path), 1, 8), format = "%Y%m%d"),
         output_fraction = here("data/paw/study_area", paste0(format(date, "%Y%m%d"),
                                                              "_paw_fraction_noah_0_10.tif")),
         output_paw = here("data/paw/study_area", paste0(format(date, "%Y%m%d"),
                                                         "_paw_local_0_10.tif"))) %>%
  arrange(date)

# verify observation inventory
stopifnot(nrow(sport_study) > 0, !anyDuplicated(sport_study$date))

# identify unprocessed observations
paw_new <- sport_study %>%
  filter(!file.exists(output_fraction) | !file.exists(output_paw))

paw_new
nrow(paw_new)


# calculate and export localized plant-available water -------------------------
process_paw <- function(path, date, output_fraction, output_paw) {
  
  # read daily relative soil moisture
  rsm <- rast(path)
  
  # select historical or operational noah reference rsm
  rsm_ref <- if (date <= as.Date("2025-12-31")) {
    rsm_ref_noah_hist_3km
  } else {
    rsm_ref_noah_3km
  }
  
  stopifnot(compareGeom(rsm, rsm_ref, stopOnError = FALSE))
  
  # calculate noah-derived paw fraction
  paw_fraction_noah <- clamp(rsm / rsm_ref, 0, 1)
  names(paw_fraction_noah) <- "paw_fraction_noah"
  
  # transfer paw fraction to solus grid
  paw_fraction_local <- project(paw_fraction_noah, awc_rosetta, method = "near")
  
  # calculate localized plant-available water
  paw_local <- paw_fraction_local * awc_rosetta
  names(paw_local) <- "paw_local"
  
  # export daily noah paw fraction
  writeRaster(paw_fraction_noah, output_fraction, overwrite = TRUE,
              datatype = "FLT4S", gdal = "COMPRESS=LZW")
  
  # export daily localized paw
  writeRaster(paw_local, output_paw, overwrite = TRUE,
              datatype = "FLT4S", gdal = "COMPRESS=LZW")
  
  message("processed: ", basename(path))
}

# process new observations
pwalk(paw_new %>% select(path, date, output_fraction, output_paw), process_paw)


# inventory processed paw observations ----------------------------------------
paw_inventory <- sport_study %>%
  mutate(available = file.exists(output_fraction) & file.exists(output_paw)) %>%
  select(date, output_fraction, output_paw, available)

# export paw inventory
write_csv(paw_inventory, here("data/paw/inventory_study_area.csv"))

# summarize processing status
paw_inventory %>%
  summarise(start_date = min(date),
            end_date = max(date),
            n_days = n(),
            n_processed = sum(available),
            n_unprocessed = sum(!available))

# inspect unprocessed observations
paw_inventory %>% filter(!available)