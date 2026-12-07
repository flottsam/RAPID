# ========================================================================================
# evaluate temporal dynamics of localized plant-available water
# ========================================================================================

# load packages ----------------------------------------------------------------
if (!require("pacman")) install.packages("pacman"); library(pacman)
pacman::p_load(here, tidyverse, terra, sf, tigris, patchwork)

terraOptions(memfrac = 0.5, progress = 1)


# read static available water capacity -----------------------------------------
awc_rosetta <- rast(here("data/rosetta/fl/awc_rosetta_0_10.tif"))

# inventory localized paw rasters and identify continuous observation periods
paw_fl <- tibble(
  path = list.files(here("data/paw/fl"),
                    pattern = "^\\d{8}_paw_local_0_10\\.tif$", full.names = TRUE)
) %>%
  mutate(date = as.Date(str_sub(basename(path), 1, 8), format = "%Y%m%d")) %>%
  arrange(date) %>%
  mutate(period = cumsum(coalesce(as.numeric(date - lag(date)) > 1, TRUE)))

# summarize continuous observation periods
paw_fl %>%
  group_by(period) %>%
  summarise(start_date = min(date), end_date = max(date),
            n_days = n(), .groups = "drop")

# create daily paw time series
paw_fl_rast <- rast(paw_fl$path)
time(paw_fl_rast) <- paw_fl$date
names(paw_fl_rast) <- paste0("paw_", format(paw_fl$date, "%Y%m%d"))


# ========================================================================================
# county-level paw dynamics
# ========================================================================================

# subset plant-available water to levy county ----------------------------------
levy <- counties(state = "FL", cb = TRUE, resolution = "20m", year = 2025) %>%
  filter(NAME == "Levy") %>%
  st_transform(crs(awc_rosetta))

# crop and mask daily paw and static awc
paw_levy <- paw_fl_rast %>% crop(vect(levy)) %>% mask(vect(levy))
awc_levy <- awc_rosetta %>% crop(vect(levy)) %>% mask(vect(levy))

# calculate daily paw storage and deficit in mm
paw_levy_mm <- paw_levy * 100
paw_deficit_levy_mm <- (awc_levy - paw_levy) * 100


# summarize daily plant-available water ----------------------------------------
paw_levy_daily <- global(paw_levy_mm, \(x) c(
  mean = mean(x, na.rm = TRUE), median = median(x, na.rm = TRUE),
  p05 = quantile(x, 0.05, na.rm = TRUE, names = FALSE),
  p95 = quantile(x, 0.95, na.rm = TRUE, names = FALSE))) %>%
  as_tibble() %>%
  mutate(date = time(paw_levy), .before = 1) %>%
  left_join(paw_fl %>% select(date, period), by = "date")

# summarize daily plant-available water deficit
paw_deficit_levy_daily <- global(paw_deficit_levy_mm, \(x) c(
  mean = mean(x, na.rm = TRUE), median = median(x, na.rm = TRUE),
  p05 = quantile(x, 0.05, na.rm = TRUE, names = FALSE),
  p95 = quantile(x, 0.95, na.rm = TRUE, names = FALSE))) %>%
  as_tibble() %>%
  mutate(date = time(paw_levy), .before = 1) %>%
  left_join(paw_fl %>% select(date, period), by = "date")


# plot daily localized paw -----------------------------------------------------
p1 <- ggplot(paw_levy_daily, aes(date, group = period)) +
  geom_ribbon(aes(ymin = p05, ymax = p95), alpha = 0.15) +
  geom_line(aes(y = mean, linetype = "Mean")) +
  geom_line(aes(y = median, linetype = "Median")) +
  scale_linetype_manual(NULL, values = c("Mean" = "solid", "Median" = "dashed")) +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "PAW (mm)", title = "Levy County: plant-available water") +
  theme_bw()

# plot daily localized paw deficit
p2 <- ggplot(paw_deficit_levy_daily, aes(date, group = period)) +
  geom_ribbon(aes(ymin = p05, ymax = p95), alpha = 0.15) +
  geom_line(aes(y = mean, linetype = "Mean")) +
  geom_line(aes(y = median, linetype = "Median")) +
  scale_linetype_manual(NULL, values = c("Mean" = "solid", "Median" = "dashed")) +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "PAW deficit (mm)", title = "Levy County: plant-available water deficit") +
  theme_bw()

(p1 / p2) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank())


# plot historical paw and deficit only -----------------------------------------
(p1 %+% filter(paw_levy_daily, date < as.Date("2026-01-01"))) /
  (p2 %+% filter(paw_deficit_levy_daily, date < as.Date("2026-01-01"))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank())


# map monthly snapshots of plant-available water -------------------------------
map_dates <- paw_fl %>%
  mutate(month = format(date, "%Y-%m")) %>%
  group_by(month) %>%
  slice_min(date, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  pull(date)

plot(paw_levy_mm[[which(time(paw_levy_mm) %in% map_dates)]],
     nr = ceiling(length(map_dates) / 4), nc = 4,
     range = c(0, 100 * global(awc_levy, "max", na.rm = TRUE)[1, 1]),
     main = format(map_dates, "%Y-%m-%d"), maxnl = length(map_dates))


# ========================================================================================
# soil-specific paw dynamics
# ========================================================================================

# inventory daily noah paw fraction --------------------------------------------
paw_fraction_fl <- tibble(
  path = list.files(here("data/paw/fl"),
                    pattern = "^\\d{8}_paw_fraction_noah_0_10\\.tif$", full.names = TRUE)
) %>%
  mutate(date = as.Date(str_sub(basename(path), 1, 8), format = "%Y%m%d")) %>%
  arrange(date)

# create noah paw fraction time series
paw_fraction_rast <- rast(paw_fraction_fl$path)
time(paw_fraction_rast) <- paw_fraction_fl$date

# verify matching observation dates
stopifnot(identical(paw_fl$date, paw_fraction_fl$date))


# identify sport-lis cells with complete temporal coverage ---------------------
sport_cells <- init(paw_fraction_rast[[1]], "cell")
sport_cells <- mask(sport_cells,
                    ifel(sum(is.na(paw_fraction_rast)) == 0, 1, NA))

# transfer sport-lis cell ids to solus grid
sport_cells_levy <- project(sport_cells, awc_levy, method = "near")
names(sport_cells_levy) <- "sport_cell"


# summarize local awc variability within each sport-lis cell --------------------
awc_by_cell <- as.data.frame(c(sport_cells_levy, awc_levy),
                             cells = TRUE, na.rm = TRUE) %>%
  group_by(sport_cell) %>%
  summarise(n = n(),
            awc_p10 = quantile(awc_rosetta, 0.10),
            awc_p50 = median(awc_rosetta),
            awc_p90 = quantile(awc_rosetta, 0.90),
            awc_range = awc_p90 - awc_p10, .groups = "drop") %>%
  filter(n >= 500) %>%
  arrange(desc(awc_range))

# inspect distribution of solus cell counts
summary(awc_by_cell$n)
nrow(awc_by_cell)

# inspect sport-lis cells with greatest awc variability
print(head(awc_by_cell, 10), width = Inf)

# select sport-lis cell with greatest interpercentile awc range
selected_cell <- awc_by_cell %>% slice_max(awc_range, n = 1, with_ties = FALSE)
selected_cell


# identify solus cells within selected sport-lis cell ---------------------------
soil_locations <- as.data.frame(c(sport_cells_levy, awc_levy),
                                cells = TRUE, xy = TRUE, na.rm = TRUE) %>%
  filter(sport_cell == selected_cell$sport_cell)

# select locations nearest awc percentiles
soil_selected <- tibble(
  soil = c("Low AWC", "Moderate AWC", "High AWC"),
  awc_target = c(selected_cell$awc_p10, selected_cell$awc_p50, selected_cell$awc_p90)
) %>%
  mutate(idx = map_int(awc_target, \(x) which.min(abs(soil_locations$awc_rosetta - x))),
         x = soil_locations$x[idx], y = soil_locations$y[idx],
         awc = soil_locations$awc_rosetta[idx],
         awc_mm = awc * 100) %>%
  select(soil, x, y, awc, awc_mm) %>%
  mutate(soil = factor(soil, levels = c("Low AWC", "Moderate AWC", "High AWC")))

# inspect selected soil conditions
soil_selected


# map selected soil locations --------------------------------------------------
plot(awc_levy * 100, main = "Available water capacity (mm)")

# highlight selected sport-lis cell
plot(ifel(sport_cells_levy == selected_cell$sport_cell, 1, NA),
     col = adjustcolor("red", alpha.f = 0.25), legend = FALSE, add = TRUE)

points(soil_selected$x, soil_selected$y, pch = 21, bg = "red", cex = 1.5)


# extract daily localized paw --------------------------------------------------
soil_points <- vect(soil_selected, geom = c("x", "y"), crs = crs(awc_levy))

paw_soil_daily <- terra::extract(paw_levy, soil_points) %>%
  as_tibble() %>%
  mutate(soil = soil_selected$soil[ID], awc_mm = soil_selected$awc_mm[ID]) %>%
  pivot_longer(cols = starts_with("paw_"), names_to = "date", values_to = "paw") %>%
  mutate(date = as.Date(str_remove(date, "^paw_"), format = "%Y%m%d"),
         paw_mm = paw * 100,
         deficit_mm = awc_mm - paw_mm,
         paw_fraction = paw_mm / awc_mm) %>%
  select(date, soil, awc_mm, paw_fraction, paw_mm, deficit_mm) %>%
  left_join(paw_fl %>% select(date, period), by = "date")

# inspect missing observations at selected locations
paw_soil_daily %>% filter(is.na(paw_mm))

# inspect daily soil-specific paw
print(paw_soil_daily, n = 20)


# define soil condition colors -------------------------------------------------
soil_colors <- c("Low AWC" = "#D95F02", "Moderate AWC" = "#7570B3",
                 "High AWC" = "#1B9E77")

# plot shared fraction of plant-available water remaining
p3 <- paw_soil_daily %>%
  filter(soil == "Low AWC") %>%
  ggplot(aes(date, paw_fraction, group = period)) +
  geom_line() +
  scale_y_continuous(limits = c(0, 1)) +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "PAW fraction", title = "Shared Noah-derived PAW fraction") +
  theme_bw()

# plot localized plant-available water
p4 <- ggplot(paw_soil_daily, aes(date, paw_mm, color = soil,
                                 group = interaction(soil, period))) +
  geom_line() +
  scale_color_manual(NULL, values = soil_colors) +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "PAW (mm)", title = "Localized plant-available water") +
  theme_bw()

# plot localized plant-available water deficit
p5 <- ggplot(paw_soil_daily, aes(date, deficit_mm, color = soil,
                                 group = interaction(soil, period))) +
  geom_line() +
  scale_color_manual(NULL, values = soil_colors) +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "PAW deficit (mm)", title = "Localized plant-available water deficit") +
  theme_bw()

(p3 / p4 / p5) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank())


# plot historical soil-specific paw only ---------------------------------------
(p3 %+% filter(paw_soil_daily, soil == "Low AWC", date < as.Date("2026-01-01"))) /
  (p4 %+% filter(paw_soil_daily, date < as.Date("2026-01-01"))) /
  (p5 %+% filter(paw_soil_daily, date < as.Date("2026-01-01"))) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank())


# ========================================================================================
# spatial coverage of localized paw
# ========================================================================================

# quantify daily paw spatial coverage ------------------------------------------
paw_coverage_daily <- global(!is.na(paw_levy), "sum") %>%
  as_tibble() %>%
  rename(n_paw = sum) %>%
  mutate(date = time(paw_levy),
         n_awc = global(!is.na(awc_levy), "sum")[1, 1],
         pct_coverage = 100 * n_paw / n_awc) %>%
  left_join(paw_fl %>% select(date, period), by = "date")

# summarize spatial coverage by observation period
paw_coverage_daily %>%
  group_by(period) %>%
  summarise(min_coverage = min(pct_coverage),
            mean_coverage = mean(pct_coverage),
            max_coverage = max(pct_coverage), .groups = "drop")

# plot daily spatial coverage
ggplot(paw_coverage_daily, aes(date, pct_coverage, group = period)) +
  geom_line() +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  labs(x = NULL, y = "Spatial coverage (%)", title = "Levy County: PAW spatial coverage") +
  theme_bw() +
  theme(strip.background = element_blank(), strip.text = element_blank())


# ========================================================================================
# spatial extent of plant-available water depletion
# ========================================================================================

# calculate daily fraction of plant-available water remaining ------------------
paw_fraction_levy <- paw_levy / awc_levy

# summarize daily paw depletion across levy county
paw_depletion_daily <- global(paw_fraction_levy, \(x) c(
  pct_below_25 = 100 * mean(x < 0.25, na.rm = TRUE),
  pct_below_50 = 100 * mean(x < 0.50, na.rm = TRUE),
  pct_below_75 = 100 * mean(x < 0.75, na.rm = TRUE))) %>%
  as_tibble() %>%
  mutate(date = time(paw_levy), .before = 1) %>%
  left_join(paw_fl %>% select(date, period), by = "date")

# prepare daily paw depletion for plotting
paw_depletion_plot <- paw_depletion_daily %>%
  pivot_longer(starts_with("pct_below"), names_to = "threshold", values_to = "pct") %>%
  mutate(threshold = recode(threshold,
                            pct_below_25 = "<25% PAW remaining",
                            pct_below_50 = "<50% PAW remaining",
                            pct_below_75 = "<75% PAW remaining"))

# plot daily spatial extent of paw depletion -----------------------------------
p6 <- ggplot(paw_depletion_plot,
             aes(date, pct, color = threshold, group = interaction(threshold, period))) +
  geom_line() +
  facet_wrap(~period, scales = "free_x", nrow = 1) +
  scale_color_manual(NULL, values = c("<25% PAW remaining" = "#D73027",
                                      "<50% PAW remaining" = "#FC8D59",
                                      "<75% PAW remaining" = "#4575B4")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = NULL, y = "Valid soil cells (%)",
       title = "Levy County: spatial extent of PAW depletion") +
  theme_bw() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_blank())

p6

# plot historical paw depletion only
p6 %+% filter(paw_depletion_plot, date < as.Date("2026-01-01"))