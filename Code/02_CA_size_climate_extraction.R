# Bee body size change in California, 1900-2024
# Climate extraction and predictor scaling
# Dec 2026



#### Setup ####

library(tidyverse)
library(sf)
library(terra)
library(zoo)

df <- read.csv("grid_filtered_CA_size_data_binned.csv")
best_grid <- st_read("best_grid_150km_may2026.gpkg")

#### Raster files ####

ppt_files <- list.files("PRISM_ppt", pattern = ".*ppt.*\\.bil$", recursive = TRUE, full.names = TRUE)
tmean_files <- list.files("PRISM_tmean", pattern = "\\.bil$", recursive = TRUE, full.names = TRUE)
hyde_cropland_files <- list.files("HYDE_cropland_data", pattern = "cropland\\d{4}AD\\.asc$", recursive = TRUE, full.names = TRUE)
hisdac_files <- list.files("HISDAC_urbanization_data", pattern = "\\.tif$", full.names = TRUE)

length(ppt_files); length(tmean_files); length(hyde_cropland_files); length(hisdac_files)

#### Specimen-level precipitation and temperature ####

# precipitation: annual sum of the 12 monthly rasters for each specimen's development year
df$ppt_annual <- NA_real_
for (yr in unique(df$developmentYear[!is.na(df$developmentYear)])) {
  rows <- which(df$developmentYear == yr)
  yr_files <- ppt_files[grepl(paste0(yr, "\\d{2}"), ppt_files)]
  if (length(yr_files) > 0) {
    r_stack <- rast(yr_files)
    pts <- vect(df[rows, ], geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")
    pts <- project(pts, crs(r_stack))
    vals <- extract(r_stack, pts)
    df$ppt_annual[rows] <- rowSums(vals[, -1, drop = FALSE], na.rm = TRUE)
  }
}

# temperature: annual mean of the 12 monthly rasters for each specimen's development year
df$tmean_annual <- NA_real_
for (yr in unique(df$developmentYear[!is.na(df$developmentYear)])) {
  rows <- which(df$developmentYear == yr)
  yr_files <- tmean_files[grepl(paste0(yr, "[0-1][0-9]_bil\\.bil$"), tmean_files)]
  if (length(yr_files) > 0) {
    r_stack <- rast(yr_files)
    pts <- vect(df[rows, ], geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")
    pts <- project(pts, crs(r_stack))
    vals <- extract(r_stack, pts)
    df$tmean_annual[rows] <- rowMeans(vals[, -1, drop = FALSE], na.rm = TRUE)
  }
}

summary(df$ppt_annual)
summary(df$tmean_annual)

#### Scale predictors ####

df$log_ppt                <- log(df$ppt_annual + 1)
df$log_itd                <- log(df$median_itd)
df$developmentYear_scaled <- as.numeric(scale(df$developmentYear))
df$tmean_scaled           <- as.numeric(scale(df$tmean_annual))
df$log_ppt_scaled         <- as.numeric(scale(df$log_ppt))
df$urban_scaled           <- as.numeric(scale(df$urban_fraction))
df$cropland_scaled        <- as.numeric(scale(df$cropland_fraction))

#### Grid-cell records, 1900-2024 ####

analysis_grid_ids <- unique(df$grid_id)

# precipitation and temperature (PRISM)
grid_prism <- project(vect(best_grid), crs(rast(ppt_files[1])))
grid_prism <- grid_prism[grid_prism$grid_id %in% analysis_grid_ids, ]

grid_climate_ppt <- tibble()
grid_climate_tmean <- tibble()
for (yr in 1900:2024) {
  yr_ppt_files <- ppt_files[grepl(paste0(yr, "\\d{2}"), ppt_files)]
  if (length(yr_ppt_files) > 0) {
    r_sum <- app(rast(yr_ppt_files), fun = sum)
    cell_vals <- extract(r_sum, grid_prism, fun = mean, na.rm = TRUE, ID = FALSE)
    grid_climate_ppt <- bind_rows(grid_climate_ppt, tibble(grid_id = grid_prism$grid_id, year = yr, ppt_annual = cell_vals[[1]]))
  }
  yr_tmean_files <- tmean_files[grepl(paste0(yr, "[0-1][0-9]_bil\\.bil$"), tmean_files)]
  if (length(yr_tmean_files) > 0) {
    r_mean <- app(rast(yr_tmean_files), fun = mean)
    cell_vals <- extract(r_mean, grid_prism, fun = mean, na.rm = TRUE, ID = FALSE)
    grid_climate_tmean <- bind_rows(grid_climate_tmean, tibble(grid_id = grid_prism$grid_id, year = yr, tmean_annual = cell_vals[[1]]))
  }
}

# cropland (HYDE)
grid_hyde <- project(vect(best_grid), crs(rast(hyde_cropland_files[1])))
grid_hyde <- grid_hyde[grid_hyde$grid_id %in% analysis_grid_ids, ]

grid_climate_cropland <- tibble()
for (f in hyde_cropland_files) {
  yr <- as.integer(str_extract(basename(f), "\\d{4}"))
  cell_vals <- extract(rast(f), grid_hyde, fun = mean, na.rm = TRUE, ID = FALSE)
  grid_climate_cropland <- bind_rows(grid_climate_cropland, tibble(grid_id = grid_hyde$grid_id, year = yr, cropland = cell_vals[[1]]))
}

# urbanisation (HISDAC, 5-year intervals; interpolated to annual values)
grid_hisdac <- project(vect(best_grid), crs(rast(hisdac_files[1])))
grid_hisdac <- grid_hisdac[grid_hisdac$grid_id %in% analysis_grid_ids, ]

grid_climate_urban <- tibble()
for (f in hisdac_files) {
  yr <- as.integer(str_extract(basename(f), "^\\d{4}"))
  cell_vals <- extract(rast(f), grid_hisdac, fun = mean, na.rm = TRUE, ID = FALSE)
  grid_climate_urban <- bind_rows(grid_climate_urban, tibble(grid_id = grid_hisdac$grid_id, year = yr, urban_bupr = cell_vals[[1]]))
}
grid_climate_urban <- grid_climate_urban %>%
  group_by(grid_id) %>%
  complete(year = 1900:2024) %>%
  arrange(grid_id, year) %>%
  mutate(urban_bupr = na.approx(urban_bupr, x = year, na.rm = FALSE)) %>%
  fill(urban_bupr, .direction = "downup") %>%
  ungroup()

#### Within-cell standardisation ####

# long-term mean of each variable in each grid cell
ppt_baseline <- grid_climate_ppt %>% group_by(grid_id) %>% summarise(ppt_clim_mean = mean(log(ppt_annual + 1), na.rm = TRUE))
tmean_baseline <- grid_climate_tmean %>% group_by(grid_id) %>% summarise(tmean_clim_mean = mean(tmean_annual, na.rm = TRUE))
cropland_baseline <- grid_climate_cropland %>% group_by(grid_id) %>% summarise(cropland_clim_mean = mean(cropland, na.rm = TRUE))
urban_baseline <- grid_climate_urban %>% group_by(grid_id) %>% summarise(urban_clim_mean = mean(urban_bupr, na.rm = TRUE))

df <- df %>%
  left_join(ppt_baseline, by = "grid_id") %>%
  left_join(tmean_baseline, by = "grid_id") %>%
  left_join(cropland_baseline, by = "grid_id") %>%
  left_join(urban_baseline, by = "grid_id")

# each specimen's deviation from its cell's long-term mean, then scaled to unit variance
df$tmean_within    <- df$tmean_annual - df$tmean_clim_mean
df$ppt_within      <- df$log_ppt - df$ppt_clim_mean
df$cropland_within <- df$cropland_fraction - df$cropland_clim_mean
df$urban_within    <- df$urban_fraction - df$urban_clim_mean

df$tmean_within_scaled    <- as.numeric(scale(df$tmean_within))
df$ppt_within_scaled      <- as.numeric(scale(df$ppt_within))
df$cropland_within_scaled <- as.numeric(scale(df$cropland_within))
df$urban_within_scaled    <- as.numeric(scale(df$urban_within))

#### Save ####

write.csv(df, "grid_filtered_CA_size_data.csv", row.names = FALSE)
write.csv(grid_climate_ppt, "grid_precip_full_record.csv", row.names = FALSE)
write.csv(grid_climate_tmean, "grid_tmean_full_record.csv", row.names = FALSE)
write.csv(grid_climate_cropland, "grid_cropland_full_record.csv", row.names = FALSE)
write.csv(grid_climate_urban, "grid_urban_full_record.csv", row.names = FALSE)
