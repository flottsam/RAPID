# ========================================================================================
# study area noah soil hydraulic properties (0-10 cm)
# ========================================================================================

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf)

terraOptions(memfrac = 0.5, progress = 1)

# create output directory
dir.create(here("data/noah/study_area"), recursive = TRUE, showWarnings = FALSE)


# ========================================================================================
# noah soil classification and hydraulic parameters
# ========================================================================================

# read noah soil classification -----------------------------------------------
soil_top <- rast(here("data/statsgo/STATSGO/topsoil30snew/topsoil30snew"))

# read study area boundary
study_area <- st_read(here("data/sport_lis/boundaries/study_area.gpkg"), quiet = TRUE)

# crop and mask noah soil classification
boundary <- vect(st_transform(study_area, crs(soil_top)))
noah_class <- soil_top %>% crop(boundary) %>% mask(boundary)

# remove missing and water classes
noah_class <- ifel(noah_class %in% c(0, 14), NA, noah_class)
names(noah_class) <- "noah_class"

# inspect soil classes
freq(noah_class)
plot(noah_class)


# define noah hydraulic parameters --------------------------------------------
# statsgo soil texture classes and associated noah hydraulic parameters
noah_soil <- tibble(
  class = 1:19,
  texture = c("Sand", "Loamy sand", "Sandy loam", "Silt loam", "Silt",
              "Loam", "Sandy clay loam", "Silty clay loam", "Clay loam",
              "Sandy clay", "Silty clay", "Clay", "Organic material",
              "Water", "Bedrock", "Other land-ice", "Playa", "Lava", "White sand"),
  wltsmc = c(.010, .028, .047, .084, .084, .066, .067, .120, .103, .100,
             .126, .138, .066, 0, .006, .028, .030, .006, .010),
  refsmc = c(.236, .383, .383, .360, .383, .329, .314, .387, .382, .338,
             .404, .412, .329, 0, .170, .283, .454, .170, .236),
  maxsmc = c(.339, .421, .434, .476, .476, .439, .404, .464, .465, .406,
             .468, .468, .439, 1, .200, .421, .468, .200, .339)
)

# calculate noah available water capacity and reference rsm
noah_soil <- noah_soil %>%
  mutate(awc = refsmc - wltsmc,
         rsm_ref = (refsmc - wltsmc) / (maxsmc - wltsmc))

# inspect hydraulic parameter table
print(noah_soil, n = Inf)

# export hydraulic parameter table
write_csv(noah_soil, here("data/noah/study_area/noah_soil_parameters.csv"))


# map noah hydraulic properties -----------------------------------------------
noah_study_rast <- c(
  subst(noah_class, noah_soil$class, noah_soil$wltsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$refsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$maxsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$awc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$rsm_ref, others = NA)
)
names(noah_study_rast) <- c("wltsmc_noah", "refsmc_noah", "maxsmc_noah",
                            "awc_noah", "rsm_ref_noah")

# inspect hydraulic properties
round(global(noah_study_rast, c("min", "mean", "max"), na.rm = TRUE), 3)
plot(noah_study_rast)


# export individual rasters ----------------------------------------------------
writeRaster(noah_class, here("data/noah/study_area/noah_class.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

walk(names(noah_study_rast), \(v) {
  writeRaster(noah_study_rast[[v]], here("data/noah/study_area", paste0(v, "_0_10.tif")),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
})


# summarize hydraulic properties by soil class ---------------------------------
noah_by_class <- freq(noah_class) %>%
  as_tibble() %>%
  select(class = value, n = count) %>%
  left_join(noah_soil, by = "class") %>%
  mutate(pct = 100 * n / sum(n)) %>%
  select(class, texture, n, pct, wltsmc, refsmc, maxsmc, awc, rsm_ref) %>%
  arrange(desc(n))

print(noah_by_class, n = Inf, width = Inf)


# validate hydraulic properties ------------------------------------------------
global(noah_study_rast[["wltsmc_noah"]] > noah_study_rast[["refsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_study_rast[["refsmc_noah"]] > noah_study_rast[["maxsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_study_rast[["awc_noah"]] <= 0,
       "sum", na.rm = TRUE)

global(noah_study_rast[["rsm_ref_noah"]] <= 0 |
         noah_study_rast[["rsm_ref_noah"]] > 1,
       "sum", na.rm = TRUE)

global(is.na(noah_study_rast[["rsm_ref_noah"]]) & !is.na(noah_class),
       "sum", na.rm = TRUE)


# ========================================================================================
# reconstructed operational sport-lis model-grid hydraulic properties
# ========================================================================================

# identify raw operational sport-lis reference raster ---------------------------
sport_raw <- list.files(here("data/sport_lis/raw"), full.names = TRUE,
                        pattern = "^\\d{8}_0000_sport_lis_rsm0-10cm_conus3km_float_wgs84\\.tif$")

stopifnot(length(sport_raw) > 0)

# establish study area sport-lis reference grid
rsm_template <- rast(sport_raw[1])
boundary <- vect(st_transform(study_area, crs(rsm_template)))
rsm_template <- crop(rsm_template, boundary)

# inspect reference grid
rsm_template

# assign dominant noah soil class to sport-lis grid
noah_class_3km <- project(noah_class, rsm_template, method = "mode")
names(noah_class_3km) <- "noah_class"

# assign reference rsm to sport-lis grid
rsm_ref_noah_3km <- subst(noah_class_3km, noah_soil$class,
                          noah_soil$rsm_ref, others = NA)
names(rsm_ref_noah_3km) <- "rsm_ref_noah"

# export aligned static noah rasters
writeRaster(noah_class_3km, here("data/noah/study_area/noah_class_3km.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

writeRaster(rsm_ref_noah_3km, here("data/noah/study_area/rsm_ref_noah_3km.tif"),
            overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

# inspect aligned reference rsm
global(rsm_ref_noah_3km, c("min", "mean", "max"), na.rm = TRUE)
plot(rsm_ref_noah_3km)


# ========================================================================================
# actual historical sport-lis model-grid hydraulic properties
# ========================================================================================

# read historical sport-lis grib file -------------------------------------------
hist_file <- list.files(here("data/sport_lis/historical"), recursive = TRUE,
                        pattern = "^sportlis_HIST_202512130000_d01\\.grb$",
                        full.names = TRUE)

stopifnot(length(hist_file) == 1)

r <- rast(hist_file)

# transform study area boundary to historical grid
boundary <- vect(st_transform(study_area, crs(r)))

# extract actual sport-lis soil classification
noah_class_hist <- r[[29]] %>% crop(boundary) %>% mask(boundary)

# remove missing and water classes
noah_class_hist <- ifel(noah_class_hist %in% c(0, 14), NA, noah_class_hist)

# align with operational sport-lis grid
noah_class_hist <- project(noah_class_hist, rsm_template, method = "near")
names(noah_class_hist) <- "noah_class"

# inspect actual soil classification
freq(noah_class_hist)
plot(noah_class_hist)


# map actual noah hydraulic properties -----------------------------------------
noah_hist_rast <- c(
  subst(noah_class_hist, noah_soil$class, noah_soil$wltsmc, others = NA),
  subst(noah_class_hist, noah_soil$class, noah_soil$refsmc, others = NA),
  subst(noah_class_hist, noah_soil$class, noah_soil$maxsmc, others = NA),
  subst(noah_class_hist, noah_soil$class, noah_soil$awc, others = NA),
  subst(noah_class_hist, noah_soil$class, noah_soil$rsm_ref, others = NA)
)
names(noah_hist_rast) <- c("wltsmc_noah", "refsmc_noah", "maxsmc_noah",
                           "awc_noah", "rsm_ref_noah")

# inspect hydraulic properties
round(global(noah_hist_rast, c("min", "mean", "max"), na.rm = TRUE), 3)
plot(noah_hist_rast)


# export actual sport-lis soil classification -----------------------------------
writeRaster(noah_class_hist, here("data/noah/study_area/noah_class_hist_3km.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

# export individual hydraulic properties
walk(names(noah_hist_rast), \(v) {
  writeRaster(noah_hist_rast[[v]], here("data/noah/study_area", paste0(v, "_hist_3km.tif")),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
})


# validate historical hydraulic properties --------------------------------------
global(noah_hist_rast[["wltsmc_noah"]] > noah_hist_rast[["refsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_hist_rast[["refsmc_noah"]] > noah_hist_rast[["maxsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_hist_rast[["awc_noah"]] <= 0,
       "sum", na.rm = TRUE)

global(noah_hist_rast[["rsm_ref_noah"]] <= 0 |
         noah_hist_rast[["rsm_ref_noah"]] > 1,
       "sum", na.rm = TRUE)

global(is.na(noah_hist_rast[["rsm_ref_noah"]]) & !is.na(noah_class_hist),
       "sum", na.rm = TRUE)


# ========================================================================================
# compare reconstructed and actual noah model-grid properties
# ========================================================================================

# verify matching raster geometry ----------------------------------------------
stopifnot(compareGeom(noah_class_3km, noah_class_hist, stopOnError = FALSE))

# calculate soil classification agreement
noah_class_comparison <- as.data.frame(c(noah_class_3km, noah_class_hist),
                                       na.rm = TRUE)
names(noah_class_comparison) <- c("reconstructed", "actual")

noah_class_comparison %>%
  summarise(n = n(),
            n_agreement = sum(reconstructed == actual),
            pct_agreement = 100 * mean(reconstructed == actual))


# compare reconstructed and actual model-grid reference rsm ---------------------
rsm_ref_noah_hist_3km <- noah_hist_rast[["rsm_ref_noah"]]

# summarize reference rsm differences
global(rsm_ref_noah_hist_3km - rsm_ref_noah_3km,
       c("min", "mean", "max"), na.rm = TRUE)

# map differences
plot(rsm_ref_noah_hist_3km - rsm_ref_noah_3km,
     main = "Actual - reconstructed Noah reference RSM")


# ========================================================================================
# validate historical rsm reconstruction across expanded study area
# ========================================================================================

# identify historical soil moisture bands ---------------------------------------
rsm_band <- which(str_detect(names(r), "^0-10\\[cm\\].*Moisture availability"))
stopifnot(length(rsm_band) == 1)

# extract historical rsm and volumetric soil moisture
rsm_hist <- r[[rsm_band]] %>% crop(boundary) %>% mask(boundary) / 100
vsm_hist <- r[[10]] %>% crop(boundary) %>% mask(boundary)

# align with operational sport-lis grid
rsm_hist <- project(rsm_hist, rsm_template, method = "near")
vsm_hist <- project(vsm_hist, rsm_template, method = "near")

names(rsm_hist) <- "rsm_hist"
names(vsm_hist) <- "vsm_hist"

# reconstruct rsm using historical noah hydraulic parameters
rsm_est <- clamp((vsm_hist - noah_hist_rast[["wltsmc_noah"]]) /
                   (noah_hist_rast[["maxsmc_noah"]] -
                      noah_hist_rast[["wltsmc_noah"]]), 0, 1)
names(rsm_est) <- "rsm_est"

# evaluate reconstructed rsm
as.data.frame(c(rsm_hist, rsm_est), na.rm = TRUE) %>%
  summarise(n = n(),
            bias = mean(rsm_est - rsm_hist),
            mae = mean(abs(rsm_est - rsm_hist)),
            rmse = sqrt(mean((rsm_est - rsm_hist)^2)),
            r = cor(rsm_hist, rsm_est),
            r2 = r^2)

