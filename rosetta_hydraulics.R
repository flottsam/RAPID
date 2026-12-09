

# ========================================================================================
# study area soil hydraulic properties - solus and rosetta (0-10 cm)
# ========================================================================================

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf, tigris, rosettaPTF)

terraOptions(memfrac = 0.5, progress = 1)

# settings ---------------------------------------------------------------------
study_states <- c("FL", "GA", "AL")
batch_size <- 10000L

# create output directories
dir.create(here("data/solus/study_area"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("data/rosetta/study_area"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("data/sport_lis/boundaries"), recursive = TRUE, showWarnings = FALSE)


# ========================================================================================
# study area boundary
# ========================================================================================

# generate study area boundary -------------------------------------------------
study_area <- states(cb = TRUE, resolution = "20m", year = 2025) %>%
  filter(STUSPS %in% study_states) %>%
  st_transform(4326) %>%
  summarise(geometry = st_union(geometry))

# export study area boundary
st_write(study_area, here("data/sport_lis/boundaries/study_area.gpkg"),
         delete_layer = TRUE, quiet = TRUE)

plot(st_geometry(study_area))


# ========================================================================================
# solus soil properties
# ========================================================================================

# read solus layers ------------------------------------------------------------
l <- list.files("D:/Projects/fbrc/data/solus", full.names = TRUE, pattern = "\\.tif$")
solus_files <- l[str_detect(basename(l), "^(sandtotal|claytotal|dbovendry)_(0|5|15)_cm_p\\.tif$")]
solus <- rast(solus_files)

# transform study area boundary to solus crs
study_area <- st_transform(study_area, crs(solus))

# crop and mask solus to study area
solus_study <- solus %>% crop(vect(study_area)) %>% mask(vect(study_area))


# calculate depth-weighted soil properties (0-10 cm) ---------------------------
# weights: 0 cm = 0.25, 5 cm = 0.625, 15 cm = 0.125
depth_weight <- function(x, v) {
  0.25 * x[[paste0(v, "_0_cm_p")]] +
    0.625 * x[[paste0(v, "_5_cm_p")]] +
    0.125 * x[[paste0(v, "_15_cm_p")]]
}

# calculate weighted sand, clay, and bulk density
solus_0_10 <- c(
  depth_weight(solus_study, "sandtotal"),
  depth_weight(solus_study, "claytotal"),
  depth_weight(solus_study, "dbovendry")
)
names(solus_0_10) <- c("sandtotal", "claytotal", "dbovendry")

# prepare rosetta inputs
solus_study_0_10 <- c(
  solus_0_10[["sandtotal"]],
  100 - solus_0_10[["sandtotal"]] - solus_0_10[["claytotal"]],
  solus_0_10[["claytotal"]],
  solus_0_10[["dbovendry"]] / 100
)
names(solus_study_0_10) <- c("sandtotal", "silttotal", "claytotal", "dbovendry")

# export individual depth-weighted solus layers
walk(names(solus_study_0_10), \(v) {
  writeRaster(solus_study_0_10[[v]], here("data/solus/study_area", paste0(v, "_0_10.tif")),
              overwrite = TRUE, datatype = "FLT8S", gdal = "COMPRESS=LZW")
})

# inspect depth-weighted soil properties
global(solus_study_0_10, c("min", "mean", "max"), na.rm = TRUE)
plot(solus_study_0_10)

# remove intermediate rasters
rm(solus_study, solus_0_10)
gc()


# ========================================================================================
# rosetta hydraulic parameters
# ========================================================================================

# retain unique soil combinations ----------------------------------------------
solus_study_0_10_unique <- as.data.frame(solus_study_0_10, na.rm = TRUE) %>%
  distinct() %>%
  mutate(soil_id = row_number())

# define rosetta batches
n_batches <- ceiling(nrow(solus_study_0_10_unique) / batch_size)

# summarize rosetta processing requirements
tibble(
  n_soils = nrow(solus_study_0_10_unique),
  batch_size = batch_size,
  n_batches = n_batches
)

# create directory for rosetta batch results -----------------------------------
dir.create(here("data/rosetta/study_area/batches"),
           recursive = TRUE, showWarnings = FALSE)

# run rosetta in batches -------------------------------------------------------
walk(seq_len(n_batches), \(i) {
  
  batch_file <- here("data/rosetta/study_area/batches", sprintf("batch_%04d.rds", i))
  
  # skip completed batches
  if (file.exists(batch_file)) return(invisible(NULL))
  
  message("rosetta batch ", i, " of ", n_batches)
  
  # subset unique soil combinations
  batch <- solus_study_0_10_unique %>%
    slice(((i - 1L) * batch_size + 1L):min(i * batch_size, n()))
  
  # estimate hydraulic parameters
  result <- run_rosetta(
    batch %>% select(-soil_id),
    vars = c("sandtotal", "silttotal", "claytotal", "dbovendry")
  )
  
  stopifnot(nrow(result) == nrow(batch))
  
  # save batch results
  saveRDS(bind_cols(batch, result), batch_file)
})

# combine completed rosetta batches --------------------------------------------
rosetta_study_0_10 <- list.files(here("data/rosetta/study_area/batches"),
                                 pattern = "^batch_\\d+\\.rds$", full.names = TRUE) %>%
  sort() %>%
  map_dfr(readRDS)

# verify completeness and soil-id order
stopifnot(nrow(rosetta_study_0_10) == nrow(solus_study_0_10_unique),
          identical(rosetta_study_0_10$soil_id, seq_len(nrow(rosetta_study_0_10))))


# transform hydraulic parameters and calculate permanent wilting point
rosetta_study_0_10 <- rosetta_study_0_10 %>%
  mutate(alpha = 10^log10_alpha_mean,
         npar = 10^log10_npar_mean,
         m = 1 - 1 / npar,
         ksat = 10^log10_Ksat_mean * 10,
         theta_1500 = theta_r_mean + (theta_s_mean - theta_r_mean) /
           (1 + (alpha * (1500 * 10.197))^npar)^m)

# remove intermediate lookup table
rm(solus_study_0_10_unique)
gc()

# save hydraulic parameters before field capacity calculations
saveRDS(rosetta_study_0_10, here("data/rosetta/study_area/rosetta_parameters_0_10.rds"))


# ========================================================================================
# field capacity and available water capacity
# ========================================================================================

# calculate unsaturated hydraulic conductivity --------------------------------
k_vgm <- function(h, alpha, n, m, ksat) {
  se <- (1 + (alpha * abs(h))^n)^(-m)
  ksat * sqrt(se) * (1 - (1 - se^(1 / m))^m)^2
}

# find pressure head where conductivity reaches 1 mm/day
find_h_fc <- function(alpha, n, m, ksat, target = 1) {
  if (any(!is.finite(c(alpha, n, m, ksat)))) return(NA_real_)
  if (ksat <= target) return(0)
  uniroot(\(h) k_vgm(h, alpha, n, m, ksat) - target, c(-1e6, 0))$root
}

# calculate field capacity and available water capacity
rosetta_study_0_10 <- rosetta_study_0_10 %>%
  mutate(h_fc = pmap_dbl(list(alpha, npar, m, ksat), find_h_fc),
         theta_fc = theta_r_mean + (theta_s_mean - theta_r_mean) /
           (1 + (alpha * abs(h_fc))^npar)^m,
         awc = theta_fc - theta_1500)

# save final rosetta lookup table
saveRDS(rosetta_study_0_10, here("data/rosetta/study_area/rosetta_study_0_10.rds"))

# inspect hydraulic properties
rosetta_study_0_10 %>%
  summarise(across(c(theta_1500, theta_fc, theta_s_mean, awc),
                   list(min = \(x) min(x, na.rm = TRUE),
                        mean = \(x) mean(x, na.rm = TRUE),
                        max = \(x) max(x, na.rm = TRUE)))) %>%
  as_tibble() %>%
  print(width = Inf)


# ========================================================================================
# map rosetta properties to solus grid
# ========================================================================================

# match each solus cell to its rosetta prediction ------------------------------
cells <- as.data.frame(solus_study_0_10, cells = TRUE, na.rm = TRUE) %>%
  left_join(rosetta_study_0_10 %>%
              select(sandtotal, silttotal, claytotal, dbovendry, soil_id),
            by = c("sandtotal", "silttotal", "claytotal", "dbovendry"))

# verify soil-id matching
stopifnot(!anyNA(cells$soil_id))

# create soil-id raster
soil_id <- solus_study_0_10[[1]]
values(soil_id) <- NA
soil_id[cells$cell] <- cells$soil_id

# remove intermediate cell table
rm(cells)
gc()

# map hydraulic properties using direct soil-id indexing
stopifnot(identical(rosetta_study_0_10$soil_id, seq_len(nrow(rosetta_study_0_10))))

rosetta_study_rast <- app(soil_id, \(x) {
  cbind(
    rosetta_study_0_10$theta_1500[x],
    rosetta_study_0_10$theta_fc[x],
    rosetta_study_0_10$theta_s_mean[x],
    rosetta_study_0_10$awc[x]
  )
})
names(rosetta_study_rast) <- c("pwp_rosetta", "fc_rosetta", "sat_rosetta", "awc_rosetta")

# export individual hydraulic property rasters
walk(names(rosetta_study_rast), \(v) {
  writeRaster(rosetta_study_rast[[v]], here("data/rosetta/study_area", paste0(v, "_0_10.tif")),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
})

# inspect hydraulic properties
round(global(rosetta_study_rast, c("min", "mean", "max"), na.rm = TRUE), 3)
plot(rosetta_study_rast)


# ========================================================================================
# validate hydraulic properties
# ========================================================================================

# check permanent wilting point exceeds field capacity
global(rosetta_study_rast[["pwp_rosetta"]] > rosetta_study_rast[["fc_rosetta"]],
       "sum", na.rm = TRUE)

# check field capacity exceeds saturation
global(rosetta_study_rast[["fc_rosetta"]] > rosetta_study_rast[["sat_rosetta"]],
       "sum", na.rm = TRUE)

# check negative available water capacity
global(rosetta_study_rast[["awc_rosetta"]] < 0,
       "sum", na.rm = TRUE)

# check missing hydraulic predictions
global(is.na(rosetta_study_rast[["awc_rosetta"]]) & !is.na(soil_id),
       "sum", na.rm = TRUE)





# # ========================================================================================
# # florida soil hydraulic properties - solus and rosetta (0-10 cm)
# # ========================================================================================
# 
# # load packages ----------------------------------------------------------------
# if (!require("pacman")) install.packages("pacman"); library(pacman)
# pacman::p_load(here, tidyverse, terra, sf, rosettaPTF)
# 
# terraOptions(memfrac = 0.5, progress = 1)
# 
# # settings ---------------------------------------------------------------------
# batch_size <- 10000L
# 
# # create output directories
# dir.create(here("data/solus/fl"), recursive = TRUE, showWarnings = FALSE)
# dir.create(here("data/rosetta/fl"), recursive = TRUE, showWarnings = FALSE)
# 
# 
# # read solus layers ------------------------------------------------------------
# l <- list.files("D:/Projects/fbrc/data/solus", full.names = TRUE, pattern = "\\.tif$")
# solus_files <- l[str_detect(basename(l), "^(sandtotal|claytotal|dbovendry)_(0|5|15)_cm_p\\.tif$")]
# solus <- rast(solus_files)
# 
# # read florida boundary
# fl <- st_read(here("data/sport_lis/boundaries/fl.gpkg"), quiet = TRUE) %>%
#   st_transform(crs(solus))
# 
# # crop and mask solus to florida
# solus_fl <- solus %>% crop(vect(fl)) %>% mask(vect(fl))
# 
# 
# # calculate depth-weighted soil properties (0-10 cm) ---------------------------
# # weights: 0 cm = 0.25, 5 cm = 0.625, 15 cm = 0.125
# depth_weight <- function(x, v) {
#   0.25 * x[[paste0(v, "_0_cm_p")]] +
#     0.625 * x[[paste0(v, "_5_cm_p")]] +
#     0.125 * x[[paste0(v, "_15_cm_p")]]
# }
# 
# # calculate weighted sand, clay, and bulk density
# solus_0_10 <- c(
#   depth_weight(solus_fl, "sandtotal"),
#   depth_weight(solus_fl, "claytotal"),
#   depth_weight(solus_fl, "dbovendry")
# )
# names(solus_0_10) <- c("sandtotal", "claytotal", "dbovendry")
# 
# # prepare rosetta inputs
# solus_fl_0_10 <- c(
#   solus_0_10[["sandtotal"]],
#   100 - solus_0_10[["sandtotal"]] - solus_0_10[["claytotal"]],
#   solus_0_10[["claytotal"]],
#   solus_0_10[["dbovendry"]] / 100
# )
# names(solus_fl_0_10) <- c("sandtotal", "silttotal", "claytotal", "dbovendry")
# 
# # export individual depth-weighted solus layers
# walk(names(solus_fl_0_10), \(v) {
#   writeRaster(solus_fl_0_10[[v]], here("data/solus/fl", paste0(v, "_0_10.tif")),
#               overwrite = TRUE, datatype = "FLT8S", gdal = "COMPRESS=LZW")
# })
# 
# # inspect depth-weighted soil properties
# global(solus_fl_0_10, c("min", "mean", "max"), na.rm = TRUE)
# plot(solus_fl_0_10)
# 
# # remove intermediate rasters
# rm(solus_fl, solus_0_10)
# gc()
# 
# 
# # run rosetta ------------------------------------------------------------------
# # retain unique soil combinations
# solus_fl_0_10_unique <- as.data.frame(solus_fl_0_10, na.rm = TRUE) %>%
#   distinct() %>%
#   mutate(soil_id = row_number())
# 
# # define rosetta batches
# n_batches <- ceiling(nrow(solus_fl_0_10_unique) / batch_size)
# n_batches
# 
# # run rosetta in batches
# rosetta_fl_0_10 <- map_dfr(seq_len(n_batches), \(i) {
#   
#   message("rosetta batch ", i, " of ", n_batches)
#   
#   # subset unique soil combinations
#   batch <- solus_fl_0_10_unique %>%
#     slice(((i - 1L) * batch_size + 1L):min(i * batch_size, n()))
#   
#   # estimate hydraulic parameters
#   result <- run_rosetta(
#     batch %>% select(-soil_id),
#     vars = c("sandtotal", "silttotal", "claytotal", "dbovendry")
#   )
#   
#   stopifnot(nrow(result) == nrow(batch))
#   
#   bind_cols(batch, result)
# })
# 
# # transform hydraulic parameters and calculate permanent wilting point
# rosetta_fl_0_10 <- rosetta_fl_0_10 %>%
#   mutate(alpha = 10^log10_alpha_mean,
#          npar = 10^log10_npar_mean,
#          m = 1 - 1 / npar,
#          ksat = 10^log10_Ksat_mean * 10,
#          theta_1500 = theta_r_mean + (theta_s_mean - theta_r_mean) /
#            (1 + (alpha * (1500 * 10.197))^npar)^m)
# 
# # remove intermediate lookup table
# rm(solus_fl_0_10_unique)
# gc()
# 
# # save hydraulic parameters before field capacity calculations
# saveRDS(rosetta_fl_0_10, here("data/rosetta/fl/rosetta_parameters_0_10.rds"))
# 
# 
# # calculate field capacity and available water capacity -----------------------
# # calculate unsaturated hydraulic conductivity
# k_vgm <- function(h, alpha, n, m, ksat) {
#   se <- (1 + (alpha * abs(h))^n)^(-m)
#   ksat * sqrt(se) * (1 - (1 - se^(1 / m))^m)^2
# }
# 
# # find pressure head where conductivity reaches 1 mm/day
# find_h_fc <- function(alpha, n, m, ksat, target = 1) {
#   if (any(!is.finite(c(alpha, n, m, ksat)))) return(NA_real_)
#   if (ksat <= target) return(0)
#   uniroot(\(h) k_vgm(h, alpha, n, m, ksat) - target, c(-1e6, 0))$root
# }
# 
# # calculate field capacity and available water capacity
# rosetta_fl_0_10 <- rosetta_fl_0_10 %>%
#   mutate(h_fc = pmap_dbl(list(alpha, npar, m, ksat), find_h_fc),
#          theta_fc = theta_r_mean + (theta_s_mean - theta_r_mean) /
#            (1 + (alpha * abs(h_fc))^npar)^m,
#          awc = theta_fc - theta_1500)
# 
# # save final rosetta lookup table
# saveRDS(rosetta_fl_0_10, here("data/rosetta/fl/rosetta_fl_0_10.rds"))
# 
# # inspect hydraulic properties
# rosetta_fl_0_10 %>%
#   summarise(across(c(theta_1500, theta_fc, theta_s_mean, awc),
#                    list(min = \(x) min(x, na.rm = TRUE),
#                         mean = \(x) mean(x, na.rm = TRUE),
#                         max = \(x) max(x, na.rm = TRUE)))) %>%
#   as_tibble() %>%
#   print(width = Inf)
# 
# 
# # map rosetta properties to solus grid ----------------------------------------
# # match each solus cell to its rosetta prediction
# cells <- as.data.frame(solus_fl_0_10, cells = TRUE, na.rm = TRUE) %>%
#   left_join(rosetta_fl_0_10 %>%
#               select(sandtotal, silttotal, claytotal, dbovendry, soil_id),
#             by = c("sandtotal", "silttotal", "claytotal", "dbovendry"))
# 
# # verify soil-id matching
# stopifnot(!anyNA(cells$soil_id))
# 
# # create soil-id raster
# soil_id <- solus_fl_0_10[[1]]
# values(soil_id) <- NA
# soil_id[cells$cell] <- cells$soil_id
# 
# # remove intermediate cell table
# rm(cells)
# gc()
# 
# # map hydraulic properties using direct soil-id indexing
# stopifnot(identical(rosetta_fl_0_10$soil_id, seq_len(nrow(rosetta_fl_0_10))))
# 
# rosetta_fl_rast <- app(soil_id, \(x) {
#   cbind(
#     rosetta_fl_0_10$theta_1500[x],
#     rosetta_fl_0_10$theta_fc[x],
#     rosetta_fl_0_10$theta_s_mean[x],
#     rosetta_fl_0_10$awc[x]
#   )
# })
# names(rosetta_fl_rast) <- c("pwp_rosetta", "fc_rosetta", "sat_rosetta", "awc_rosetta")
# 
# # export individual hydraulic property rasters
# walk(names(rosetta_fl_rast), \(v) {
#   writeRaster(rosetta_fl_rast[[v]], here("data/rosetta/fl", paste0(v, "_0_10.tif")),
#               overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
# })
# 
# # inspect hydraulic properties
# round(global(rosetta_fl_rast, c("min", "mean", "max"), na.rm = TRUE), 3)
# plot(rosetta_fl_rast)
# 
# 
# # validate hydraulic properties -----------------------------------------------
# global(rosetta_fl_rast[["pwp_rosetta"]] > rosetta_fl_rast[["fc_rosetta"]],
#        "sum", na.rm = TRUE)
# 
# global(rosetta_fl_rast[["fc_rosetta"]] > rosetta_fl_rast[["sat_rosetta"]],
#        "sum", na.rm = TRUE)
# 
# global(rosetta_fl_rast[["awc_rosetta"]] < 0,
#        "sum", na.rm = TRUE)
# 
# global(is.na(rosetta_fl_rast[["awc_rosetta"]]) & !is.na(soil_id),
#        "sum", na.rm = TRUE)
