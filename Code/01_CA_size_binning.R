# Bee body size change in California, 1900-2024
# Spatiotemporal binning (after Guralnick et al. 2020)
#
# Assigns specimens to 150 x 150 km grid cells. Keeps only cells with minimum 10 specimens per genus and 3 decades represented.
#
# Output: best_grid_150km_may2026.gpkg (grid cells); grid_filtered_CA_size_data_binned.csv (filtered specimens, input to 02_CA_size_climate_extraction.R)

#### Setup ####

library(tidyverse)
library(sf)

df <- read.csv("before_filtering_CA_size_data.csv")

# convert to sf
sf_df <- df %>%
  filter(!is.na(decimalLongitude) & !is.na(decimalLatitude)) %>%
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) %>%
  st_transform(3310)

sf_df$decade <- floor(sf_df$developmentYear / 10) * 10

nrow(sf_df) # specimens with coordinates
nrow(df) - nrow(sf_df) # specimens dropped (missing coordinates)

#### Parameters ####

cellsize <- 150000 # 150 km in metres
n_iter <- 10000  
min_specimens <- 10
min_decades <- 3
bbox <- st_bbox(sf_df)

#### Find the grid offset that retains the most specimens ####

best_count <- -Inf
best_grid  <- NULL

set.seed(42)

for (i in 1:n_iter) {

  # random grid offset
  dx <- runif(1, 0, cellsize)
  dy <- runif(1, 0, cellsize)
  offset <- c(bbox["xmin"] + dx, bbox["ymin"] + dy)
  g <- st_make_grid(sf_df, cellsize = cellsize, square = TRUE, offset = offset)
  grid_sf <- st_sf(grid_id = seq_along(g), geometry = g)

  # assign specimens to cells
  joined <- st_join(sf_df, grid_sf, join = st_within, left = FALSE)

  # genus x cell combinations that meet the coverage criteria
  genus_cell_valid <- joined %>%
    st_drop_geometry() %>%
    group_by(grid_id, genus) %>%
    summarise(total = n(), n_decades = n_distinct(decade), .groups = "drop") %>%
    filter(total >= min_specimens & n_decades >= min_decades)

  n_retained <- joined %>%
    st_drop_geometry() %>%
    semi_join(genus_cell_valid, by = c("grid_id", "genus")) %>%
    nrow()

  if (n_retained > best_count) {
    best_count <- n_retained
    best_grid  <- grid_sf
  }
}

best_count   # specimens retained by the best grid

#### Apply the filter to the best grid ####

joined_best <- st_join(sf_df, best_grid, join = st_within, left = FALSE)

genus_cell_valid_final <- joined_best %>%
  st_drop_geometry() %>%
  group_by(grid_id, genus) %>%
  summarise(total = n(), n_decades = n_distinct(decade), .groups = "drop") %>%
  filter(total >= min_specimens & n_decades >= min_decades)
print(genus_cell_valid_final, n = Inf)

df_grid_filtered <- joined_best %>% semi_join(genus_cell_valid_final, by = c("grid_id", "genus"))

nrow(df_grid_filtered)                   # specimens retained
n_distinct(df_grid_filtered$grid_id)     # grid cells
nrow(sf_df) - nrow(df_grid_filtered)     # specimens excluded

#### Save ####

st_write(best_grid, "best_grid_150km_may2026.gpkg", delete_layer = TRUE)

# back to decimal degrees, drop geometry
df_grid_filtered_wgs84 <- st_transform(df_grid_filtered, 4326)
df_grid_filtered_wgs84$decimalLongitude <- st_coordinates(df_grid_filtered_wgs84)[, 1]
df_grid_filtered_wgs84$decimalLatitude  <- st_coordinates(df_grid_filtered_wgs84)[, 2]
df_final <- st_drop_geometry(df_grid_filtered_wgs84)

write.csv(df_final, "grid_filtered_CA_size_data_binned.csv", row.names = FALSE)
