# ========================================================================================
# historical sport-lis relative soil moisture (0-10 cm)
# ========================================================================================

# set project working directory ------------------------------------------------
setwd("D:/Projects/RAPID")

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf)

terraOptions(memfrac = 0.5, progress = 1)

# define historical period -----------------------------------------------------
start_date <- as.Date("2025-05-01")
end_date <- as.Date("2025-12-31")

# create output directory
dir.create(here("data/sport_lis/study_area"), recursive = TRUE, showWarnings = FALSE)


# inventory historical grib files ----------------------------------------------
sport_hist <- tibble(
  path = list.files(here("data/sport_lis/historical"), recursive = TRUE,
                    pattern = "^sportlis_HIST_\\d{8}0000_d01\\.grb$", full.names = TRUE)
) %>%
  mutate(file = basename(path),
         date = as.Date(str_extract(file, "\\d{8}"), format = "%Y%m%d"),
         output = here("data/sport_lis/study_area",
                       paste0(format(date, "%Y%m%d"), "_rsm_0-10cm_study_area.tif"))) %>%
  filter(between(date, start_date, end_date)) %>%
  arrange(date)

# verify historical file inventory
stopifnot(nrow(sport_hist) > 0, !anyDuplicated(sport_hist$date))

# inspect downloaded files
sport_hist


# check historical archive completeness ----------------------------------------
sport_hist_inventory <- tibble(date = seq(start_date, end_date, by = "day")) %>%
  left_join(sport_hist, by = "date") %>%
  mutate(available = !is.na(path))

# summarize historical archive
sport_hist_inventory %>%
  summarise(start_date = min(date),
            end_date = max(date),
            n_days = n(),
            n_available = sum(available),
            n_missing = sum(!available))

# identify missing dates
sport_hist_inventory %>% filter(!available)


# read study area boundary and reference grid ----------------------------------
study_area <- st_read(here("data/sport_lis/boundaries/study_area.gpkg"), quiet = TRUE)
rsm_template <- rast(here("data/noah/study_area/rsm_ref_noah_hist_3km.tif"))

# identify unprocessed historical observations
sport_hist_new <- sport_hist %>%
  filter(!file.exists(output))

nrow(sport_hist_new)


# extract and standardize historical rsm ---------------------------------------
process_sport_hist <- function(path, output) {
  
  # read historical grib
  r <- rast(path)
  
  # identify 0-10 cm relative soil moisture band
  rsm_band <- which(str_detect(names(r), "^0-10\\[cm\\].*Moisture availability"))
  stopifnot(length(rsm_band) == 1)
  
  # crop and mask historical rsm
  boundary <- vect(st_transform(study_area, crs(r)))
  r_study <- r[[rsm_band]] %>% crop(boundary) %>% mask(boundary)
  
  # convert percentage to fractional scale
  r_study <- ifel(r_study == 9999, NA, r_study) / 100
  
  # validate rsm values and constrain minor numerical deviations
  stats <- global(r_study, c("min", "max"), na.rm = TRUE)
  stopifnot(is.finite(stats$min), is.finite(stats$max),
            stats$min >= -1e-4, stats$max <= 1 + 1e-4)
  r_study <- clamp(r_study, 0, 1)
  
  # align with operational sport-lis grid
  r_study <- project(r_study, rsm_template, method = "near")
  names(r_study) <- "rsm_0_10"
  
  # export historical rsm
  writeRaster(r_study, output, overwrite = TRUE,
              datatype = "FLT4S", gdal = "COMPRESS=LZW")
  
  message("processed: ", basename(output))
}


# ========================================================================================
# test historical rsm processing
# ========================================================================================

# process single historical observation ----------------------------------------
sport_hist_new %>%
  filter(date == as.Date("2025-12-13")) %>%
  select(path, output) %>%
  pwalk(process_sport_hist)

# inspect processed historical rsm
rsm_hist <- rast(here("data/sport_lis/study_area/20251213_rsm_0-10cm_study_area.tif"))

rsm_hist
global(rsm_hist, c("min", "mean", "max"), na.rm = TRUE)
plot(rsm_hist, range = c(0, 1))

# verify alignment with noah reference grid
stopifnot(compareGeom(rsm_hist, rsm_template, stopOnError = FALSE))


# compare expanded rsm with original florida raster ----------------------------
rsm_fl <- rast(here("data/sport_lis/fl/20251213_rsm_0-10cm_fl.tif"))
rsm_study_fl <- crop(rsm_hist, rsm_fl)

stopifnot(compareGeom(rsm_fl, rsm_study_fl, stopOnError = FALSE))

rsm_diff <- rsm_study_fl - rsm_fl

# summarize differences within original florida coverage
tibble(
  bias = global(rsm_diff, "mean", na.rm = TRUE)[1, 1],
  mae = global(abs(rsm_diff), "mean", na.rm = TRUE)[1, 1],
  max_abs_diff = global(abs(rsm_diff), "max", na.rm = TRUE)[1, 1],
  n_missing = global(!is.na(rsm_fl) & is.na(rsm_study_fl), "sum")[1, 1]
)


# ========================================================================================
# process historical archive
# ========================================================================================

# identify remaining unprocessed observations ----------------------------------
sport_hist_new <- sport_hist %>%
  filter(!file.exists(output))

# process historical observations
walk2(sport_hist_new$path, sport_hist_new$output, process_sport_hist)


# verify historical processing completeness ------------------------------------
sport_hist_inventory <- sport_hist_inventory %>%
  mutate(processed = available & file.exists(output))

# export historical inventory
write_csv(sport_hist_inventory,
          here("data/sport_lis/inventory_historical_study_area.csv"))

# summarize historical processing
sport_hist_inventory %>%
  summarise(start_date = min(date),
            end_date = max(date),
            n_days = n(),
            n_available = sum(available),
            n_processed = sum(processed),
            n_unprocessed = sum(!processed))

# inspect unprocessed dates
sport_hist_inventory %>% filter(!processed)






