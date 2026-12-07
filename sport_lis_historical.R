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

# inventory historical grib files ----------------------------------------------
sport_hist <- tibble(
  path = list.files(here("data/sport_lis/historical"), recursive = TRUE,
                    pattern = "^sportlis_HIST_\\d{8}0000_d01\\.grb$", full.names = TRUE)
) %>%
  mutate(file = basename(path),
         date = as.Date(str_extract(file, "\\d{8}"), format = "%Y%m%d"),
         output = here("data/sport_lis/fl", paste0(format(date, "%Y%m%d"), "_rsm_0-10cm_fl.tif"))) %>%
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



# read florida boundary and reference grid -------------------------------------
fl <- st_read(here("data/sport_lis/boundaries/fl.gpkg"), quiet = TRUE)
rsm_template <- rast(here("data/noah/fl/rsm_ref_noah_hist_3km.tif"))

# identify unprocessed historical observations ----------------------------------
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
  boundary <- vect(st_transform(fl, crs(r)))
  r_fl <- r[[rsm_band]] %>% crop(boundary) %>% mask(boundary)
  
  # convert percentage to fractional scale
  r_fl <- ifel(r_fl == 9999, NA, r_fl) / 100
  
  # validate rsm values and constrain minor numerical deviations
  stats <- global(r_fl, c("min", "max"), na.rm = TRUE)
  stopifnot(is.finite(stats$min), is.finite(stats$max),
            stats$min >= -1e-4, stats$max <= 1 + 1e-4)
  r_fl <- clamp(r_fl, 0, 1)
  
  # align with operational sport-lis grid
  r_fl <- project(r_fl, rsm_template, method = "near")
  names(r_fl) <- "rsm_0_10"
  
  # export historical rsm
  writeRaster(r_fl, output, overwrite = TRUE,
              datatype = "FLT4S", gdal = "COMPRESS=LZW")
  
  message("processed: ", basename(output))
}




# test historical rsm processing -----------------------------------------------
# sport_hist %>%
#   filter(date == as.Date("2025-12-13")) %>%
#   select(path, output) %>%
#   pwalk(process_sport_hist)
# 
# # inspect processed historical rsm
# rsm_hist <- rast(here("data/sport_lis/fl/20251213_rsm_0-10cm_fl.tif"))
# 
# rsm_hist
# global(rsm_hist, c("min", "mean", "max"), na.rm = TRUE)
# plot(rsm_hist, range = c(0, 1))




# identify remaining unprocessed observations ----------------------------------
sport_hist_new <- sport_hist %>%
  filter(!file.exists(output))

# process historical observations
walk2(sport_hist_new$path, sport_hist_new$output, process_sport_hist)


# verify historical processing completeness ------------------------------------
sport_hist_inventory <- sport_hist_inventory %>%
  mutate(processed = available & file.exists(output))

# export historical inventory
write_csv(sport_hist_inventory, here("data/sport_lis/inventory_historical_fl.csv"))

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























