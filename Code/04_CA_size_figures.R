# Bee body size change in California, 1900-2024
# Figures script
# December 2026
#
# Requires data and objects from 03_CA_size_analysis.R
# Environmental maps (Fig. 4b) need the PRISM, HYDE and HISDAC rasters

#### Setup ####

library(tidyverse)
library(mgcv)
library(emmeans)
library(sf)
library(terra)
library(tigris)
library(rnaturalearth)
library(patchwork)
library(ggridges)

#### Colours ####

genus_colours <- c("Andrena" = "#E76F51", "Anthophora" = "#F28E2B", "Bombus" = "#90BE6D",
                   "Hesperapis" = "#FCCA46", "Lasioglossum" = "#335F70", "Osmia" = "#995D81", "Xylocopa" = "#2A9D8F")
sex_colours <- c("female" = "#E76F51", "male" = "#335F70")
sex_labels  <- c("female" = "Female", "male" = "Male")
sig_colours <- c("TRUE" = "#2A9D8F", "FALSE" = "grey60")




#### Map layers ####

california <- states(cb = TRUE, resolution = "500k") %>% filter(NAME == "California")
western_states <- states(cb = TRUE, resolution = "500k") %>% filter(NAME %in% c("Oregon", "Nevada", "Arizona", "Idaho", "Utah"))
mexico <- ne_countries(country = "mexico", returnclass = "sf", scale = "medium")

best_grid  <- st_read("best_grid_150km_may2026.gpkg")
final_grid <- best_grid %>% filter(grid_id %in% levels(df$grid_id)) %>% st_transform(4326)

map_background <- list(geom_sf(data = mexico, fill = "grey88", colour = "grey60", linewidth = 0.3),
                       geom_sf(data = western_states, fill = "grey88", colour = "grey60", linewidth = 0.3))
ca_coords <- coord_sf(xlim = c(-125.5, -113), ylim = c(31.5, 42.5), expand = FALSE, clip = "on")
map_theme <- theme_void(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 9, hjust = 0.5), legend.position = "right",
        legend.key.width = unit(0.3, "cm"), legend.title = element_text(size = 8), legend.text = element_text(size = 7),
        panel.background = element_rect(fill = "#d6eaf8", colour = NA),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.4),
        plot.background = element_rect(fill = "white", colour = NA))



#### Figure 1: Sampling distribution ####

set.seed(42)
df_map <- df %>% filter(!is.na(decimalLatitude), !is.na(decimalLongitude))
df_map$lat_jitter <- jitter(df_map$decimalLatitude, amount = 0.05)
df_map$lon_jitter <- jitter(df_map$decimalLongitude, amount = 0.05)

# a: specimens coloured by genus
fig1a <- ggplot() +
  map_background +
  geom_sf(data = california, fill = "white", colour = "grey40", linewidth = 0.4) +
  geom_point(data = df_map, aes(x = lon_jitter, y = lat_jitter, colour = genus), size = 0.6, alpha = 0.4) +
  scale_colour_manual(values = genus_colours, name = "Genus") +
  ca_coords +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_void(base_size = 12) +
  theme(panel.background = element_rect(fill = "#d6eaf8", colour = NA), legend.position = "right",
        legend.title = element_text(face = "bold", size = 11), legend.text = element_text(face = "italic", size = 10),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))
fig1a

# b: sampling through time by genus and sex
genus_order <- c("Xylocopa", "Anthophora", "Bombus", "Osmia", "Andrena", "Lasioglossum", "Hesperapis")
df_ridges <- df %>% mutate(genus = factor(genus, levels = rev(genus_order)))

fig1b <- ggplot(df_ridges, aes(x = developmentYear, y = genus, fill = genus, alpha = sex)) +
  geom_density_ridges(scale = 1.7, colour = "white", linewidth = 0.3, bandwidth = 5, position = "identity") +
  scale_fill_manual(values = genus_colours, guide = "none") +
  scale_alpha_manual(values = c("female" = 0.7, "male" = 0.4), labels = sex_labels, name = "Sex") +
  scale_x_continuous(breaks = seq(1900, 2020, by = 40)) +
  scale_y_discrete(position = "right") +
  labs(x = "Development year", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic", size = 11), legend.position = "right",
        axis.text.x = element_text(angle = 40, hjust = 1), plot.background = element_rect(fill = "white", colour = NA))
fig1b




#### Figure 2: Body size over time (six genera) ####

year_start <- min(df$developmentYear)
year_end   <- max(df$developmentYear)

# a: predicted % change relative to the first year, by sex
sex_curves <- sex_trend %>%
  select(sex, trend = developmentYear_scaled.trend, SE) %>%
  crossing(years = seq(year_start, year_end, length.out = 100)) %>%
  mutate(slope_per_year = trend / year_sd,
         se_per_year = SE / year_sd,
         fit_pct   = (exp(slope_per_year * (years - year_start)) - 1) * 100,
         lower_pct = (exp((slope_per_year - 1.96 * se_per_year) * (years - year_start)) - 1) * 100,
         upper_pct = (exp((slope_per_year + 1.96 * se_per_year) * (years - year_start)) - 1) * 100)

fig2a <- ggplot(sex_curves, aes(x = years, y = fit_pct, colour = sex, fill = sex)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_ribbon(aes(ymin = lower_pct, ymax = upper_pct), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_colour_manual(values = sex_colours, labels = sex_labels, name = "Sex") +
  scale_fill_manual(values = sex_colours, labels = sex_labels, name = "Sex") +
  scale_x_continuous(breaks = seq(1900, 2025, by = 25)) +
  labs(x = "Development year", y = "Predicted % change in\nbody size relative to 1900") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right", plot.background = element_rect(fill = "white", colour = NA))
fig2a

# b: relative body size (residual log ITD after genus-specific dimorphism) through time
df_main$resid_itd_gs <- residuals(lm(log_itd ~ genus * sex, data = df_main))

fig2b <- ggplot(df_main, aes(x = developmentYear, y = resid_itd_gs, colour = sex, fill = sex)) +
  geom_point(size = 0.8, alpha = 0.3, position = position_jitter(width = 0.3, height = 0)) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.7, alpha = 0.2) +
  scale_colour_manual(values = sex_colours, labels = sex_labels, name = "Sex") +
  scale_fill_manual(values = sex_colours, labels = sex_labels, name = "Sex") +
  scale_x_continuous(breaks = seq(1900, 2025, by = 25)) +
  coord_cartesian(ylim = c(-0.75, 0.75)) +
  labs(x = "Development year", y = "Relative body size\n(residual log ITD)") +
  theme_classic(base_size = 12) +
  theme(legend.position = "right", plot.background = element_rect(fill = "white", colour = NA))
fig2b

# c: sexual size dimorphism
fig2c <- ggplot(df_main, aes(x = sex, y = median_itd, fill = sex, colour = sex)) +
  geom_violin(alpha = 0.8, trim = FALSE) +
  scale_fill_manual(values = sex_colours, labels = sex_labels, guide = "none") +
  scale_colour_manual(values = sex_colours, labels = sex_labels, guide = "none") +
  scale_x_discrete(labels = sex_labels) +
  labs(x = NULL, y = "Body size (ITD, cm)") +
  theme_classic(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA))
fig2c





#### Figure 3: Local climate and the temporal decline in male body size ####

mech_labels <- c(ppt_within_scaled = "Annual Precipitation", tmean_within_scaled = "Mean Annual Temperature",
                 cropland_within_scaled = "Agricultural Intensity", urban_within_scaled = "Urbanisation Intensity")
short_labels <- c(ppt_within_scaled = "Annual precip.", tmean_within_scaled = "Mean temp.",
                  cropland_within_scaled = "Ag. intensity", urban_within_scaled = "Urbanisation")
local_sd_seq <- seq(-1, 1, length.out = 21)

# a: male trend (% per decade) across local conditions, -1 SD to +1 SD from the grid-cell mean
curve_ppt <- as.data.frame(summary(emtrends(m_mech_m, ~ sex | ppt_within_scaled, var = "developmentYear_scaled",
                                            at = list(ppt_within_scaled = local_sd_seq)), infer = TRUE)) %>%
  rename(x = ppt_within_scaled) %>% mutate(predictor = "ppt_within_scaled")
curve_temp <- as.data.frame(summary(emtrends(m_mech_m, ~ sex | tmean_within_scaled, var = "developmentYear_scaled",
                                             at = list(tmean_within_scaled = local_sd_seq)), infer = TRUE)) %>%
  rename(x = tmean_within_scaled) %>% mutate(predictor = "tmean_within_scaled")
curve_crop <- as.data.frame(summary(emtrends(m_mech_m, ~ sex | cropland_within_scaled, var = "developmentYear_scaled",
                                             at = list(cropland_within_scaled = local_sd_seq)), infer = TRUE)) %>%
  rename(x = cropland_within_scaled) %>% mutate(predictor = "cropland_within_scaled")
curve_urban <- as.data.frame(summary(emtrends(m_mech_m, ~ sex | urban_within_scaled, var = "developmentYear_scaled",
                                              at = list(urban_within_scaled = local_sd_seq)), infer = TRUE)) %>%
  rename(x = urban_within_scaled) %>% mutate(predictor = "urban_within_scaled")

male_curves <- bind_rows(curve_ppt, curve_temp, curve_crop, curve_urban) %>%
  filter(sex == "male") %>%
  mutate(slope = (exp(developmentYear_scaled.trend / year_sd * 10) - 1) * 100,
         lower = (exp(lower.CL / year_sd * 10) - 1) * 100,
         upper = (exp(upper.CL / year_sd * 10) - 1) * 100) %>%
  left_join(mech_male_coef %>% select(predictor, p_interaction = p.value), by = "predictor") %>%
  mutate(sig = p_interaction < 0.05,
         panel = factor(mech_labels[predictor], levels = mech_labels))

fig3a <- ggplot(male_curves, aes(x = x, y = slope)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lower, ymax = upper, fill = sig), alpha = 0.2) +
  geom_line(aes(colour = sig), linewidth = 1) +
  facet_wrap(~ panel, ncol = 1) +
  scale_colour_manual(values = sig_colours, guide = "none") +
  scale_fill_manual(values = sig_colours, guide = "none") +
  scale_x_continuous(breaks = c(-1, 0, 1), labels = c("Low\n(-1 SD)", "Mean", "High\n(+1 SD)")) +
  labs(x = "Environmental condition\n(dev. from grid cell mean)", y = "Predicted % change in male body size per decade") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 10),
        plot.background = element_rect(fill = "white", colour = NA))
fig3a

# b: male year x environment coefficients with 95% CI
forest_df <- mech_male_coef %>%
  mutate(predictor = factor(short_labels[predictor], levels = short_labels),
         sig = p.value < 0.05)

fig3b <- ggplot(forest_df, aes(x = predictor, y = estimate, colour = sig)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.4) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high), width = 0.15, linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_colour_manual(values = sig_colours, guide = "none") +
  labs(x = NULL, y = "Year x environment\ninteraction estimate") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1), plot.background = element_rect(fill = "white", colour = NA))
fig3b

# c: local conditions experienced by specimens through time
local_env_df <- bind_rows(
  df_main %>% transmute(variable = "Annual Precipitation",    year = developmentYear, value = ppt_within),
  df_main %>% transmute(variable = "Mean Annual Temperature", year = developmentYear, value = tmean_within),
  df_main %>% transmute(variable = "Agricultural Intensity",  year = developmentYear, value = cropland_within),
  df_main %>% transmute(variable = "Urbanisation Intensity",  year = developmentYear, value = urban_within)) %>%
  filter(!is.na(value))

local_sig <- local_trends %>%
  mutate(variable = dplyr::recode(variable, ppt_within = "Annual Precipitation", tmean_within = "Mean Annual Temperature",
                                  cropland_within = "Agricultural Intensity", urban_within = "Urbanisation Intensity"),
         sig = p.value < 0.05) %>%
  select(variable, sig)

local_env_df <- local_env_df %>%
  left_join(local_sig, by = "variable") %>%
  mutate(variable = factor(variable, levels = mech_labels))

fig3c <- ggplot(local_env_df, aes(x = year, y = value)) +
  geom_point(size = 0.6, alpha = 0.2, colour = "grey50") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.4) +
  geom_smooth(aes(colour = sig, fill = sig), method = "lm", linewidth = 1, alpha = 0.4) +
  facet_wrap(~ variable, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = sig_colours, guide = "none") +
  scale_fill_manual(values = sig_colours, guide = "none") +
  scale_x_continuous(breaks = seq(1900, 2025, by = 25)) +
  labs(x = "Year", y = "Env. condition (mm, °C, cropland/km², BUPR)") +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank(), strip.text = element_blank(),   # titles come from the left column
        axis.text.x = element_text(angle = 45, hjust = 1), plot.background = element_rect(fill = "white", colour = NA))
fig3c

# d: precipitation trend in each grid cell, 1900-2024
grid_trends_sf <- best_grid %>%
  filter(grid_id %in% grid_trends$grid_id) %>%
  left_join(grid_trends, by = "grid_id")
california_aligned <- st_transform(california, st_crs(grid_trends_sf))
grid_trends_clipped <- st_intersection(grid_trends_sf, california_aligned)

specimen_points <- df_main %>%
  filter(!is.na(decimalLatitude), !is.na(decimalLongitude)) %>%
  st_as_sf(coords = c("decimalLongitude", "decimalLatitude"), crs = 4326) %>%
  st_transform(st_crs(grid_trends_clipped))

fig3d <- ggplot() +
  map_background +
  geom_sf(data = california, fill = "white", colour = NA) +
  geom_sf(data = grid_trends_clipped, aes(fill = slope), colour = "grey40", linewidth = 0.3, alpha = 0.75) +
  geom_sf(data = specimen_points, size = 0.8, alpha = 0.2, colour = "grey10") +
  geom_sf(data = california, fill = NA, colour = "grey15", linewidth = 0.5) +
  scale_fill_gradient2(low = "#E76F51", mid = "#FCCA46", high = "#2A9D8F", midpoint = 0,
                       name = "Local precipitation\ntrend (mm/year)") +
  ca_coords +
  theme_void(base_size = 12) +
  theme(legend.position = "right", panel.background = element_rect(fill = "#d6eaf8", colour = NA),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))
fig3d







#### Figure 4: Sex-specific size responses to climate across space ####

# a: % change in body size per SD of each predictor, by sex
fig4a_df <- sex_effects %>%
  mutate(predictor = factor(predictor, levels = c("Urbanisation", "Cropland", "Precipitation", "Temperature")))

fig4a <- ggplot(fig4a_df, aes(x = percent_per_sd, y = predictor, colour = sex)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower_percent, xmax = upper_percent), height = 0.2, linewidth = 0.8,
                 position = position_dodge(width = 0.5)) +
  geom_point(size = 3, position = position_dodge(width = 0.5)) +
  scale_colour_manual(values = sex_colours, labels = sex_labels, name = "Sex") +
  labs(x = "% change in body size\nper SD of predictor", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "right", plot.background = element_rect(fill = "white", colour = NA))
fig4a

# b: recent environmental conditions across California (needs the raster folders in the working directory)
ppt_files    <- list.files("PRISM_ppt", pattern = ".*ppt.*\\.bil$", recursive = TRUE, full.names = TRUE)
tmean_files  <- list.files("PRISM_tmean", pattern = "\\.bil$", recursive = TRUE, full.names = TRUE)
hyde_files   <- list.files("HYDE_cropland_data", pattern = "cropland\\d{4}AD\\.asc$", recursive = TRUE, full.names = TRUE)
hisdac_files <- list.files("HISDAC_urbanization_data", pattern = "\\.tif$", full.names = TRUE)

california_vect <- vect(california)

# precipitation, 2024 (annual sum, log scale)
r_ppt <- rast(ppt_files[grepl("2024", ppt_files)])
r_ppt <- app(r_ppt, fun = sum)
ca_ppt <- project(california_vect, crs(r_ppt))
ppt_df <- r_ppt %>% crop(ca_ppt) %>% mask(ca_ppt) %>% project("EPSG:4326") %>%
  as.data.frame(xy = TRUE) %>% rename(value = 3) %>% filter(!is.na(value)) %>%
  mutate(value = log(value + 1))

# temperature, 2024 (annual mean)
r_tmean <- rast(tmean_files[grepl("2024", tmean_files)])
r_tmean <- app(r_tmean, fun = mean)
ca_tmean <- project(california_vect, crs(r_tmean))
tmean_df <- r_tmean %>% crop(ca_tmean) %>% mask(ca_tmean) %>% project("EPSG:4326") %>%
  as.data.frame(xy = TRUE) %>% rename(value = 3) %>% filter(!is.na(value))

# cropland, 2023
r_crop <- rast(hyde_files[grepl("2023", hyde_files)])
ca_crop <- project(california_vect, crs(r_crop))
crop_df <- r_crop %>% crop(ca_crop) %>% mask(ca_crop) %>% project("EPSG:4326") %>%
  as.data.frame(xy = TRUE) %>% rename(value = 3) %>% filter(!is.na(value))

# urbanisation, 2020 (log scale)
r_urban <- rast(hisdac_files[grepl("2020", hisdac_files)])
ca_urban <- project(california_vect, crs(r_urban))
urban_df <- r_urban %>% crop(ca_urban) %>% mask(ca_urban) %>% project("EPSG:4326") %>%
  as.data.frame(xy = TRUE) %>% rename(value = 3) %>% filter(!is.na(value)) %>%
  mutate(value = log1p(value))

map_ppt <- ggplot() +
  map_background +
  geom_raster(data = ppt_df, aes(x = x, y = y, fill = value), alpha = 0.85) +
  geom_sf(data = california, fill = NA, colour = "grey30", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#F5EFE6", "#FCCA46", "#2A9D8F"), name = "Precip.\n(log mm)") +
  ca_coords + ggtitle("Precipitation (2024)") + map_theme

map_temp <- ggplot() +
  map_background +
  geom_raster(data = tmean_df, aes(x = x, y = y, fill = value), alpha = 0.85) +
  geom_sf(data = california, fill = NA, colour = "grey30", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#2A9D8F", "#FCCA46", "#DD4D40"), name = "Temp.\n(°C)") +
  ca_coords + ggtitle("Temperature (2024)") + map_theme

map_crop <- ggplot() +
  map_background +
  geom_raster(data = crop_df, aes(x = x, y = y, fill = value), alpha = 0.85) +
  geom_sf(data = california, fill = NA, colour = "grey30", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#F5EFE6", "#FCCA46", "#DD4D40"), name = "Cropland\n(km²)") +
  ca_coords + ggtitle("Agricultural intensity (2023)") + map_theme

map_urban <- ggplot() +
  map_background +
  geom_raster(data = urban_df, aes(x = x, y = y, fill = value), alpha = 0.85) +
  geom_sf(data = california, fill = NA, colour = "grey30", linewidth = 0.4) +
  scale_fill_gradientn(colours = c("#F5EFE6", "#FCCA46", "#DD4D40"), name = "Urban.\n(log BUPR)") +
  ca_coords + ggtitle("Urbanisation intensity (2020)") + map_theme

fig4b <- (map_ppt | map_temp) / (map_crop | map_urban)
fig4b





#### Supplementary figures ####

# specimens and the 150 km grid cells used in the analysis
ggplot() +
  map_background +
  geom_sf(data = california, fill = "white", colour = "grey40", linewidth = 0.4) +
  geom_sf(data = final_grid, fill = NA, colour = "grey30", linewidth = 0.4, linetype = "dashed") +
  geom_point(data = df_map, aes(x = lon_jitter, y = lat_jitter, colour = genus), size = 0.6, alpha = 0.4) +
  scale_colour_manual(values = genus_colours, name = "Genus") +
  ca_coords +
  guides(colour = guide_legend(override.aes = list(size = 3, alpha = 1))) +
  theme_void(base_size = 12) +
  theme(panel.background = element_rect(fill = "#d6eaf8", colour = NA), legend.position = "right",
        legend.title = element_text(face = "bold", size = 11), legend.text = element_text(face = "italic", size = 10),
        panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5),
        plot.background = element_rect(fill = "white", colour = NA))

# specimens by genus, sex and period
counts_plot_df <- counts_by_period %>%
  mutate(genus = factor(genus, levels = rev(sort(levels(df$genus)))),
         sex = factor(sex, levels = c("female", "male"), labels = c("Female", "Male")),
         label_col = ifelse(n > 300, "white", "grey15"))

ggplot(counts_plot_df, aes(x = period, y = genus, fill = n)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = n, colour = label_col), size = 3.6) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#F5EFE6", high = "#335F70", trans = "log1p", breaks = c(0, 10, 100, 1000), name = "Specimens") +
  facet_wrap(~ sex) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic", size = 11), axis.text.x = element_text(angle = 40, hjust = 1),
        strip.text = element_text(face = "bold", size = 12), panel.grid = element_blank(),
        plot.background = element_rect(fill = "white", colour = NA))

# sexual size dimorphism by genus
ssd_plot_df <- ssd_genus_df %>% mutate(genus = fct_reorder(genus, ssd_percent))

ggplot(ssd_plot_df, aes(x = ssd_percent, y = genus)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  geom_errorbarh(aes(xmin = ssd_lower, xmax = ssd_upper), height = 0.2, linewidth = 0.8, colour = sex_colours[["male"]]) +
  geom_point(size = 3, colour = sex_colours[["male"]]) +
  labs(x = "Male size relative to females (% ITD)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.text.y = element_text(face = "italic", size = 11), plot.background = element_rect(fill = "white", colour = NA))

# Bombus: female ITD distributions with the two fitted size classes and size through time 
size_class_colours <- c("worker-sized" = "#7a8fa6", "queen-sized" = "#c2571a")
bimodal_species <- caste_summary$species[caste_summary$bimodal]
bin_width <- 0.02

caste_curves <- caste_summary %>%
  filter(bimodal) %>%
  crossing(x = seq(0.25, 0.9, length.out = 200)) %>%
  mutate(`worker-sized` = n * bin_width * small_w * dnorm(x, small_mean, small_sd),
         `queen-sized`  = n * bin_width * large_w * dnorm(x, large_mean, large_sd)) %>%
  pivot_longer(c(`worker-sized`, `queen-sized`), names_to = "size_class", values_to = "count") %>%
  rename(scientificName = species)

bombus_females <- df_bombus %>% filter(sex == "female", scientificName %in% bimodal_species)

caste_hist <- ggplot(bombus_females, aes(x = median_itd)) +
  geom_histogram(binwidth = bin_width, fill = "grey85", colour = "white") +
  geom_line(data = caste_curves, aes(x = x, y = count, colour = size_class), linewidth = 1) +
  facet_wrap(~ scientificName, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = size_class_colours, name = NULL) +
  labs(x = "ITD (cm)", y = "Females") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "italic"),
        plot.background = element_rect(fill = "white", colour = NA))

caste_time <- ggplot(bombus_females, aes(x = developmentYear, y = median_itd, colour = size_class)) +
  geom_point(size = 1, alpha = 0.7) +
  facet_wrap(~ scientificName, nrow = 1) +
  scale_colour_manual(values = size_class_colours, name = NULL) +
  labs(x = "Development year", y = "ITD (cm)") +
  theme_classic(base_size = 12) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "italic"),
        plot.background = element_rect(fill = "white", colour = NA))

caste_hist / caste_time
