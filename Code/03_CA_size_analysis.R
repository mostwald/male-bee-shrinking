# Bee body size change in California, 1900-2024
# Analysis script
# December 2026

#### Setup ####

library(tidyverse)
library(mgcv)
library(emmeans)

#### Load data ####

df <- read.csv("grid_filtered_CA_size_data.csv")
grid_climate_ppt <- read.csv("grid_precip_full_record.csv")

df$sex            <- factor(df$sex, levels = c("female", "male"))
df$genus          <- as.factor(df$genus)
df$grid_id        <- as.factor(df$grid_id)
df$scientificName <- as.factor(df$scientificName)

# numeric sex indicator, used for the random slope of sex within genus
df$male <- as.numeric(df$sex == "male")

nrow(df)   # 6547

# Development year check: collection year - 1 for Andrena, Anthophora, Hesperapis, Osmia and Xylocopa;
# collection year for Bombus and Lasioglossum
df %>% mutate(lag = year - developmentYear) %>% dplyr::count(genus, lag)

#### Scaling parameters ####

# used to convert slopes on scaled development year back to % change over the study period or per decade
year_sd <- sd(df$developmentYear)
year_span <- max(df$developmentYear) - min(df$developmentYear)

#### Sampling composition ####

df$period <- cut(df$developmentYear, breaks = c(1899, 1940, 1970, 2000, 2025), labels = c("1900-40", "1941-70", "1971-2000", "2001-24"))

counts_by_period <- df %>% dplyr::count(genus, sex, period, .drop = FALSE)
print(counts_by_period)

#### Split datasets by provisioning biology ####

df_main   <- df %>% filter(genus != "Bombus") %>% droplevels() # main analysis, six genera
df_bombus <- df %>% filter(genus == "Bombus") %>% droplevels() # analysed separately

#### Model structure: random effects selection ####

m_re0 <- bam(log_itd ~ genus + sex + developmentYear_scaled,
             data = df_main, method = "fREML") # fixed effects only
m_re1 <- bam(log_itd ~ genus + sex + developmentYear_scaled +
               s(scientificName, bs = "re"),
             data = df_main, method = "fREML") # species
m_re2 <- bam(log_itd ~ genus + sex + developmentYear_scaled +
               s(scientificName, bs = "re") + s(grid_id, bs = "re"),
             data = df_main, method = "fREML")  # grid cell
m_re3 <- bam(log_itd ~ genus + sex + developmentYear_scaled +
               s(scientificName, bs = "re") + s(grid_id, bs = "re") + s(genus, male, bs = "re"),
             data = df_main, method = "fREML")  # genus-specific sexual size dimorphism
m_re4 <- bam(log_itd ~ genus + sex + developmentYear_scaled +
               s(scientificName, bs = "re") + s(grid_id, bs = "re") + s(genus, male, bs = "re") +
               s(scientificName, developmentYear_scaled, bs = "re"),
             data = df_main, method = "fREML") # species-specific trends
AIC(m_re0, m_re1, m_re2, m_re3, m_re4)   # m_re4 has lowest AIC

# random slope for development year within grid cells
m_re5 <- bam(log_itd ~ genus + sex + developmentYear_scaled +
               s(scientificName, bs = "re") + s(grid_id, bs = "re") + s(genus, male, bs = "re") +
               s(scientificName, developmentYear_scaled, bs = "re") + s(grid_id, developmentYear_scaled, bs = "re"),
             data = df_main, method = "fREML")
AIC(m_re4, m_re5)   # not retained

#### Question 1: Has body size changed over time, and does this differ between sexes? ####

# overall trend, sexes pooled
summary(m_re4) # chosen base model above
em_overall <- emtrends(m_re4, ~ 1, var = "developmentYear_scaled")
overall_trend <- as.data.frame(summary(em_overall, infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)

# temporal model with sex x development year
m_sex <- bam(log_itd ~ genus + sex + developmentYear_scaled + sex:developmentYear_scaled +
               s(genus, male, bs = "re") + s(scientificName, bs = "re") + s(scientificName, developmentYear_scaled, bs = "re") +
               s(grid_id, bs = "re"),
             data = df_main, method = "fREML")
AIC(m_re4, m_sex)
summary(m_sex)
summary(m_sex)$r.sq
anova(m_sex)

# trends for each sex
em_sex <- emtrends(m_sex, ~ sex, var = "developmentYear_scaled")
sex_trend <- as.data.frame(summary(em_sex, infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)

# average size difference between m and f across genera
(exp(coef(m_sex)["sexmale"]) - 1) * 100

# sensitivity check: species as a fixed effect
m_sex_spfixed <- bam(log_itd ~ scientificName + sex + developmentYear_scaled + sex:developmentYear_scaled +
                       s(genus, male, bs = "re") + s(grid_id, bs = "re"),
                     data = df_main, method = "fREML")
anova(m_sex_spfixed)

#### Do temporal trends differ among genera? ####

#common trend shared by all genera
m_genus_common <- bam(log_itd ~ genus + sex + developmentYear_scaled + sex:developmentYear_scaled +
                        s(genus, male, bs = "re") + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
                      data = df_main, method = "fREML")
#genus-specific trends (genus x year)
m_genus <- bam(log_itd ~ genus + sex + genus:developmentYear_scaled + sex:developmentYear_scaled +
                 s(genus, male, bs = "re") + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
               data = df_main, method = "fREML")
AIC(m_genus_common, m_genus)

em_genus <- emtrends(m_genus, ~ genus, var = "developmentYear_scaled")
test(pairs(em_genus), joint = TRUE)   # joint test: do the genus trends differ?

genus_trend <- as.data.frame(summary(em_genus, infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)

#### Leave-one-out analysis for genera (Supplement) ####

loo_main <- tibble()
for (g in levels(df_main$genus)) {
  df_loo <- df_main %>% filter(genus != g) %>% droplevels()
  m_loo <- update(m_sex, data = df_loo)
  em_loo <- as.data.frame(summary(emtrends(m_loo, ~ sex, var = "developmentYear_scaled"), infer = TRUE))
  em_loo$dropped <- g
  em_loo$sex_x_year_P <- anova(m_loo)$pTerms.table["sex:developmentYear_scaled", "p-value"]
  loo_main <- bind_rows(loo_main, em_loo)
}
loo_main <- loo_main %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)
print(loo_main)

write.csv(loo_main, "leave_one_genus_out.csv", row.names = FALSE)

#### Question 2: Do local climate and land use shape temporal trends? ####

# environment x year (no sex interaction)
m_mech_pooled <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
                       developmentYear_scaled * ppt_within_scaled +
                       developmentYear_scaled * tmean_within_scaled +
                       developmentYear_scaled * cropland_within_scaled +
                       developmentYear_scaled * urban_within_scaled +
                       s(scientificName, bs = "re") + s(grid_id, bs = "re"),
                     data = df_main, method = "fREML")

#set male as reference sex
df_main_maleref <- df_main %>% mutate(sex = relevel(sex, ref = "male"))

# environment x year x sex
m_mech_m <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
                  sex * developmentYear_scaled * ppt_within_scaled +
                  sex * developmentYear_scaled * tmean_within_scaled +
                  sex * developmentYear_scaled * cropland_within_scaled +
                  sex * developmentYear_scaled * urban_within_scaled +
                  s(scientificName, bs = "re") + s(grid_id, bs = "re"),
                data = df_main_maleref, method = "fREML")
AIC(m_mech_pooled, m_mech_m)
anova(m_mech_m)   # year x environment terms = male effects; three-way terms = male-female differences

# VIF check
check_vif <- function(target_col, mat) {
  other_cols <- setdiff(colnames(mat), target_col)
  r_squared <- summary(lm(mat[, target_col] ~ mat[, other_cols]))$r.squared
  1 / (1 - r_squared)
}
mech_vif_terms <- c("developmentYear_scaled:ppt_within_scaled", "developmentYear_scaled:tmean_within_scaled",
                    "developmentYear_scaled:cropland_within_scaled", "developmentYear_scaled:urban_within_scaled")
sapply(mech_vif_terms, check_vif, mat = model.matrix(m_mech_pooled))

# male year x environment coefficients (Fig. 3b)
mech_male_coef <- as.data.frame(summary(m_mech_m)$p.table[mech_vif_terms, ]) %>%
  rownames_to_column("term") %>%
  rename(estimate = Estimate, SE = `Std. Error`, p.value = `Pr(>|t|)`) %>%
  mutate(conf.low = estimate - 1.96 * SE,
         conf.high = estimate + 1.96 * SE,
         predictor = str_remove(term, "developmentYear_scaled:"))
print(mech_male_coef)

# male trends per decade at -1 SD, mean and +1 SD of local precipitation and temperature
emtrends_ppt <- emtrends(m_mech_m, ~ sex | ppt_within_scaled, var = "developmentYear_scaled",
                         at = list(ppt_within_scaled = c(-1, 0, 1)))
emtrends_ppt_df <- as.data.frame(summary(emtrends_ppt, infer = TRUE)) %>%
  mutate(pct_per_decade = (exp(developmentYear_scaled.trend / year_sd * 10) - 1) * 100,
         lower_pct = (exp(lower.CL / year_sd * 10) - 1) * 100,
         upper_pct = (exp(upper.CL / year_sd * 10) - 1) * 100)
print(emtrends_ppt_df %>% filter(sex == "male"))

emtrends_temp <- emtrends(m_mech_m, ~ sex | tmean_within_scaled, var = "developmentYear_scaled",
                          at = list(tmean_within_scaled = c(-1, 0, 1)))
emtrends_temp_df <- as.data.frame(summary(emtrends_temp, infer = TRUE)) %>%
  mutate(pct_per_decade = (exp(developmentYear_scaled.trend / year_sd * 10) - 1) * 100,
         lower_pct = (exp(lower.CL / year_sd * 10) - 1) * 100,
         upper_pct = (exp(upper.CL / year_sd * 10) - 1) * 100)
print(emtrends_temp_df %>% filter(sex == "male"))

#### Local environmental trends ####

# Did the conditions experienced by specimens change over time (deviations from grid-cell means)?

m_ppt_trend <- lm(ppt_within ~ developmentYear, data = df_main)
summary(m_ppt_trend)
ppt_slope   <- coef(m_ppt_trend)["developmentYear"] * 10 
ppt_r2      <- summary(m_ppt_trend)$r.squared
ppt_p       <- summary(m_ppt_trend)$coefficients["developmentYear", "Pr(>|t|)"]

m_tmean_trend <- lm(tmean_within ~ developmentYear, data = df_main)
summary(m_tmean_trend)
tmean_slope <- coef(m_tmean_trend)["developmentYear"] * 10
tmean_r2    <- summary(m_tmean_trend)$r.squared
tmean_p     <- summary(m_tmean_trend)$coefficients["developmentYear", "Pr(>|t|)"]

m_cropland_trend <- lm(cropland_within ~ developmentYear, data = df_main)
summary(m_cropland_trend)
cropland_slope <- coef(m_cropland_trend)["developmentYear"] * 10
cropland_r2    <- summary(m_cropland_trend)$r.squared
cropland_p     <- summary(m_cropland_trend)$coefficients["developmentYear", "Pr(>|t|)"]

m_urban_trend <- lm(urban_within ~ developmentYear, data = df_main)
summary(m_urban_trend)
urban_slope <- coef(m_urban_trend)["developmentYear"] * 10
urban_r2    <- summary(m_urban_trend)$r.squared
urban_p     <- summary(m_urban_trend)$coefficients["developmentYear", "Pr(>|t|)"]

local_trends <- data.frame(
  variable         = c("ppt_within", "tmean_within", "cropland_within", "urban_within"),
  slope_per_decade = c(ppt_slope, tmean_slope, cropland_slope, urban_slope),
  r_squared        = c(ppt_r2, tmean_r2, cropland_r2, urban_r2),
  p.value          = c(ppt_p, tmean_p, cropland_p, urban_p))
local_trends

#precip as % change per decade
(exp(ppt_slope) - 1) * 100

# precipitation trend in each grid cell (Fig. 3 map)
grid_trends <- data.frame()
for (g in unique(grid_climate_ppt$grid_id)) {
  m_cell <- lm(ppt_annual ~ year, data = grid_climate_ppt[grid_climate_ppt$grid_id == g, ])
  grid_trends <- rbind(grid_trends, data.frame(
    grid_id = g,
    slope   = coef(m_cell)["year"],
    p_value = summary(m_cell)$coefficients["year", "Pr(>|t|)"]))
}
grid_trends
sum(grid_trends$slope < 0)   # cells with a drying trend

#### Question 3: How do climate and land use relate to body size across space? ####

# main effects only
m_w1 <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
              tmean_scaled + log_ppt_scaled + urban_scaled + cropland_scaled +
              s(developmentYear_scaled) + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
            data = df_main, method = "fREML")

# genus x environment
m_w2 <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
              genus:tmean_scaled + genus:log_ppt_scaled + genus:urban_scaled + genus:cropland_scaled +
              s(developmentYear_scaled) + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
            data = df_main, method = "fREML")

# sex x environment
m_w3 <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
              tmean_scaled + log_ppt_scaled + urban_scaled + cropland_scaled +
              sex:tmean_scaled + sex:log_ppt_scaled + sex:urban_scaled + sex:cropland_scaled +
              s(developmentYear_scaled) + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
            data = df_main, method = "fREML")

# genus x sex and environment x sex
m_w4 <- bam(log_itd ~ genus + sex + s(genus, male, bs = "re") +
              genus:tmean_scaled + genus:log_ppt_scaled + genus:urban_scaled + genus:cropland_scaled +
              sex:tmean_scaled + sex:log_ppt_scaled + sex:urban_scaled + sex:cropland_scaled +
              s(developmentYear_scaled) + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
            data = df_main, method = "fREML")
AIC(m_w1, m_w2, m_w3, m_w4) # m_w3 is the best fit
summary(m_w3)
summary(m_w3)$r.sq
anova(m_w3)

driver_vif_terms <- c("sexmale:tmean_scaled", "sexmale:log_ppt_scaled", "sexmale:cropland_scaled", "sexmale:urban_scaled")
sapply(driver_vif_terms, check_vif, mat = model.matrix(m_w3))

# temperature and precipitation correlated, so test the two sex x climate terms jointly
m_w3_nosexclim <- update(m_w3, . ~ . - sex:tmean_scaled - sex:log_ppt_scaled)
anova(m_w3_nosexclim, m_w3, test = "Chisq")

plot(fitted(m_w3), residuals(m_w3), main = "Spatial model: residuals vs fitted")
qqnorm(residuals(m_w3)); qqline(residuals(m_w3))

# % change in body size per SD of each predictor, for each sex
em_temp_sex <- as.data.frame(summary(emtrends(m_w3, ~ sex, var = "tmean_scaled"), infer = TRUE)) %>%
  rename(slope = tmean_scaled.trend) %>% mutate(predictor = "Temperature")
em_ppt_sex <- as.data.frame(summary(emtrends(m_w3, ~ sex, var = "log_ppt_scaled"), infer = TRUE)) %>%
  rename(slope = log_ppt_scaled.trend) %>% mutate(predictor = "Precipitation")
em_crop_sex <- as.data.frame(summary(emtrends(m_w3, ~ sex, var = "cropland_scaled"), infer = TRUE)) %>%
  rename(slope = cropland_scaled.trend) %>% mutate(predictor = "Cropland")
em_urban_sex <- as.data.frame(summary(emtrends(m_w3, ~ sex, var = "urban_scaled"), infer = TRUE)) %>%
  rename(slope = urban_scaled.trend) %>% mutate(predictor = "Urbanisation")

# get slopes for each sex
sex_effects <- bind_rows(em_temp_sex, em_ppt_sex, em_crop_sex, em_urban_sex) %>%
  mutate(percent_per_sd = (exp(slope) - 1) * 100,
         lower_percent = (exp(lower.CL) - 1) * 100,
         upper_percent = (exp(upper.CL) - 1) * 100)

#### Bombus ####

# Separate species by size classes (estimated queen vs worker) where possible

# species with at least 30 female specimens
caste_species <- df_bombus %>%
  filter(sex == "female") %>%
  dplyr::count(scientificName) %>%
  filter(n >= 30) %>%
  pull(scientificName) %>%
  as.character()

df_bombus$size_class <- NA_character_
caste_summary <- tibble()

#loop through spp and fit to one or two distributions (one size class or two). decide whether spp are bimodal based on BIC (>10, and group means are more than 2SDs apart)
for (sp in caste_species) {
  rows <- which(df_bombus$scientificName == sp & df_bombus$sex == "female")
  x <- df_bombus$median_itd[rows]
  n <- length(x)

  # one group
  ll1 <- sum(dnorm(x, mean(x), sqrt(mean((x - mean(x))^2)), log = TRUE))
  bic1 <- -2 * ll1 + 2 * log(n)

  # two groups (EM): starting values, then 500 iterations
  mu <- unname(quantile(x, c(0.25, 0.85)))
  sds <- rep(sd(x) / 2, 2)
  w <- c(0.7, 0.3)
  for (i in 1:500) {
    d1 <- w[1] * dnorm(x, mu[1], sds[1])
    d2 <- w[2] * dnorm(x, mu[2], sds[2])
    r2 <- d2 / (d1 + d2)   # probability of belonging to group 2
    r1 <- 1 - r2
    w <- c(mean(r1), mean(r2))
    mu <- c(sum(r1 * x) / sum(r1), sum(r2 * x) / sum(r2))
    sds <- c(sqrt(sum(r1 * (x - mu[1])^2) / sum(r1)), sqrt(sum(r2 * (x - mu[2])^2) / sum(r2)))
  }
  ll2 <- sum(log(w[1] * dnorm(x, mu[1], sds[1]) + w[2] * dnorm(x, mu[2], sds[2])))
  bic2 <- -2 * ll2 + 5 * log(n)

  big <- which.max(mu)
  small <- which.min(mu)
  separation_sd <- abs(mu[2] - mu[1]) / sqrt(mean(sds^2))
  bimodal <- (bic1 - bic2) > 10 & separation_sd > 2

  if (bimodal) {
    p_large <- if (big == 2) r2 else r1
    df_bombus$size_class[rows] <- ifelse(p_large > 0.5, "queen-sized", "worker-sized")
  }

  caste_summary <- bind_rows(caste_summary, tibble(
    species = sp, n = n, dBIC = bic1 - bic2, separation_sd = separation_sd, bimodal = bimodal,
    small_mean = mu[small], small_sd = sds[small], small_w = w[small],
    large_mean = mu[big], large_sd = sds[big], large_w = w[big]))
}
print(caste_summary)
table(df_bombus$scientificName[!is.na(df_bombus$size_class)], df_bombus$size_class[!is.na(df_bombus$size_class)])

# queen-sized females vs all other females (and males)
df_bombus$queen_sized <- as.numeric(!is.na(df_bombus$size_class) & df_bombus$size_class == "queen-sized")

# one model for all Bombus: species as a fixed effect (17 species), queen-sized status as a fixed effect,
# and a species-specific male-female size difference (random slope of sex within species)
m_bombus_class <- bam(log_itd ~ scientificName + sex + queen_sized + developmentYear_scaled + sex:developmentYear_scaled +
                        s(scientificName, male, bs = "re") + s(grid_id, bs = "re"),
                      data = df_bombus, method = "fREML")
summary(m_bombus_class)
anova(m_bombus_class)

em_bombus <- emtrends(m_bombus_class, ~ sex, var = "developmentYear_scaled")
bombus_trend <- as.data.frame(summary(em_bombus, infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)
print(bombus_trend)

#### Supplement: sexual size dimorphism by genus ####

# genus x sex as a fixed effect, all seven genera, to estimate dimorphism in each genus
m_ssd_genus <- bam(log_itd ~ genus * sex + s(scientificName, bs = "re") + s(grid_id, bs = "re"),
                   data = df, method = "fREML")

# male size relative to female size in each genus (%)
ssd_genus_df <- as.data.frame(summary(pairs(emmeans(m_ssd_genus, ~ sex | genus), reverse = TRUE), infer = TRUE)) %>%
  mutate(ssd_percent = (exp(estimate) - 1) * 100,
         ssd_lower   = (exp(lower.CL) - 1) * 100,
         ssd_upper   = (exp(upper.CL) - 1) * 100)
print(ssd_genus_df)

#### Supplement: rerun analysis on all seven genera ####

# same models as above, fitted to all genera including Bombus
s_overall <- update(m_re4, data = df)
summary(emtrends(s_overall, ~ 1, var = "developmentYear_scaled"), infer = TRUE)

s_sex <- update(m_sex, data = df)
anova(s_sex)
s_sex_trend <- as.data.frame(summary(emtrends(s_sex, ~ sex, var = "developmentYear_scaled"), infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)
print(s_sex_trend)

# same model with Bombus queen-sized females accounted for (queen_sized = 0 for all other genera)
df$queen_sized <- 0
df$queen_sized[df$genus == "Bombus"] <- df_bombus$queen_sized   # same row order as df_bombus
s_sex_q <- update(s_sex, . ~ . + queen_sized)
anova(s_sex_q)
s_sex_q_trend <- as.data.frame(summary(emtrends(s_sex_q, ~ sex, var = "developmentYear_scaled"), infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)
print(s_sex_q_trend)

s_genus <- update(m_genus, data = df)
s_em_genus <- emtrends(s_genus, ~ genus, var = "developmentYear_scaled")
test(pairs(s_em_genus), joint = TRUE)
s_genus_trend <- as.data.frame(summary(s_em_genus, infer = TRUE)) %>%
  mutate(total_percent_change = (exp(developmentYear_scaled.trend / year_sd * year_span) - 1) * 100,
         total_lower = (exp(lower.CL / year_sd * year_span) - 1) * 100,
         total_upper = (exp(upper.CL / year_sd * year_span) - 1) * 100)
print(s_genus_trend)

s_mech_m <- update(m_mech_m, data = df %>% mutate(sex = relevel(sex, ref = "male")))
anova(s_mech_m)

s_w3 <- update(m_w3, data = df)
anova(s_w3)
s_w3_nosexclim <- update(s_w3, . ~ . - sex:tmean_scaled - sex:log_ppt_scaled)
anova(s_w3_nosexclim, s_w3, test = "Chisq")
