# ========================================================================================
# florida noah soil hydraulic properties (0-10 cm)
# ========================================================================================

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf)

terraOptions(memfrac = 0.5, progress = 1)

# create output directory
dir.create(here("data/noah/fl"), recursive = TRUE, showWarnings = FALSE)


# read noah soil classification ----------------------------------------------
soil_top <- rast(here("data/statsgo/STATSGO/topsoil30snew/topsoil30snew"))

# read florida boundary
fl <- st_read(here("data/sport_lis/boundaries/fl.gpkg"), quiet = TRUE) %>%
  st_transform(crs(soil_top))

# crop and mask noah soil classification
noah_class <- soil_top %>% crop(vect(fl)) %>% mask(vect(fl))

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
write_csv(noah_soil, here("data/noah/fl/noah_soil_parameters.csv"))


# map noah hydraulic properties -----------------------------------------------
noah_fl_rast <- c(
  subst(noah_class, noah_soil$class, noah_soil$wltsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$refsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$maxsmc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$awc, others = NA),
  subst(noah_class, noah_soil$class, noah_soil$rsm_ref, others = NA)
)
names(noah_fl_rast) <- c("wltsmc_noah", "refsmc_noah", "maxsmc_noah",
                         "awc_noah", "rsm_ref_noah")

# inspect hydraulic properties
round(global(noah_fl_rast, c("min", "mean", "max"), na.rm = TRUE), 3)
plot(noah_fl_rast)


# export individual rasters ----------------------------------------------------
writeRaster(noah_class, here("data/noah/fl/noah_class.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

walk(names(noah_fl_rast), \(v) {
  writeRaster(noah_fl_rast[[v]], here("data/noah/fl", paste0(v, "_0_10.tif")),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
})


# summarize hydraulic properties by soil class --------------------------------
noah_by_class <- freq(noah_class) %>%
  as_tibble() %>%
  select(class = value, n = count) %>%
  left_join(noah_soil, by = "class") %>%
  mutate(pct = 100 * n / sum(n)) %>%
  select(class, texture, n, pct, wltsmc, refsmc, maxsmc, awc, rsm_ref) %>%
  arrange(desc(n))

print(noah_by_class, n = Inf, width = Inf)


# validate hydraulic properties -----------------------------------------------
# identify physically inconsistent hydraulic estimates
global(noah_fl_rast[["wltsmc_noah"]] > noah_fl_rast[["refsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_fl_rast[["refsmc_noah"]] > noah_fl_rast[["maxsmc_noah"]],
       "sum", na.rm = TRUE)

global(noah_fl_rast[["awc_noah"]] <= 0,
       "sum", na.rm = TRUE)

global(noah_fl_rast[["rsm_ref_noah"]] <= 0 |
         noah_fl_rast[["rsm_ref_noah"]] > 1,
       "sum", na.rm = TRUE)

global(is.na(noah_fl_rast[["rsm_ref_noah"]]) & !is.na(noah_class),
       "sum", na.rm = TRUE)



# align noah soil properties with sport-lis grid --------------------------------
# read sport-lis reference grid
rsm_template <- rast(list.files(here("data/sport_lis/fl"),
                                pattern = "\\.tif$", full.names = TRUE)[1])

# assign dominant noah soil class to sport-lis grid
noah_class_3km <- project(noah_class, rsm_template, method = "mode")

# assign reference rsm to sport-lis grid
rsm_ref_noah_3km <- subst(noah_class_3km, noah_soil$class,
                          noah_soil$rsm_ref, others = NA)
names(rsm_ref_noah_3km) <- "rsm_ref_noah"

# export aligned static noah rasters
writeRaster(noah_class_3km, here("data/noah/fl/noah_class_3km.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

writeRaster(rsm_ref_noah_3km, here("data/noah/fl/rsm_ref_noah_3km.tif"),
            overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

# inspect aligned reference rsm
global(rsm_ref_noah_3km, c("min", "mean", "max"), na.rm = TRUE)
plot(rsm_ref_noah_3km)


# ========================================================================================
# actual sport-lis model-grid hydraulic properties
# ========================================================================================

# read historical sport-lis grib file -------------------------------------------
r <- rast(here("data/sport_lis/test/sportlis_HIST_202512130000_d01.grb"))

# read florida boundary
fl <- st_read(here("data/sport_lis/boundaries/fl.gpkg"), quiet = TRUE) %>%
  st_transform(crs(r))

# read noah hydraulic parameter table
noah_soil <- read_csv(here("data/noah/fl/noah_soil_parameters.csv"),
                      show_col_types = FALSE)

# extract actual sport-lis soil classification ---------------------------------
noah_class_hist <- r[[29]] %>% crop(vect(fl)) %>% mask(vect(fl))

# align with operational sport-lis grid
rsm_template <- rast(list.files(here("data/sport_lis/fl"),
                                pattern = "\\.tif$", full.names = TRUE)[1])

noah_class_hist <- project(noah_class_hist, rsm_template, method = "near")
names(noah_class_hist) <- "noah_class"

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

# export actual sport-lis soil classification ----------------------------------
writeRaster(noah_class_hist, here("data/noah/fl/noah_class_hist_3km.tif"),
            overwrite = TRUE, datatype = "INT1U", gdal = "COMPRESS=LZW")

# export individual hydraulic properties
walk(names(noah_hist_rast), \(v) {
  writeRaster(noah_hist_rast[[v]], here("data/noah/fl", paste0(v, "_hist_3km.tif")),
              overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
})



# compare reconstructed and actual model-grid reference rsm --------------------
rsm_ref_noah_3km <- rast(here("data/noah/fl/rsm_ref_noah_3km.tif"))
rsm_ref_noah_hist_3km <- noah_hist_rast[["rsm_ref_noah"]]

# summarize differences
global(rsm_ref_noah_hist_3km - rsm_ref_noah_3km,
       c("min", "mean", "max"), na.rm = TRUE)

# map differences
plot(rsm_ref_noah_hist_3km - rsm_ref_noah_3km,
     main = "Actual - reconstructed Noah reference RSM")
