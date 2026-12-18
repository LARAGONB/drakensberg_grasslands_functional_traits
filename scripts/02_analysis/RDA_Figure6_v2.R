################################################################################
# RDA analyses
################################################################################
#
# Lina Aragón
# linamaragonb@gmail.com
# October 14, 2025
#
# Description
################################################################################


# SET UP #######################################################################

# Load packages ----------------------------------------------------------------
#install.packages("devtools", "tidyverse", "ggplot2", "plotly", "vegan", "ggvegan", "ggrepel", "glue", "viridis", "fixest", "lmtest", "corrplot") #install if needed
devtools::install_github("pmartinezarbizu/pairwiseAdonis/pairwiseAdonis")
pkgs <- c("devtools", "tidyverse", "ggplot2", "plotly", "vegan", "ggvegan", "ggrepel", "glue", "viridis",
          "fixest", "lmtest", "corrplot", "FactoMineR", "factoextra", "BiodiversityR",
          "cowplot", "pairwiseAdonis", "patchwork", "emmeans", "ggExtra", "multcomp",
          "multcompView", "RColorBrewer")
# lapply(pkgs, install.packages, character.only = TRUE)
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

## Load data ----
### Trait data -----
trait_data_wide <- read_csv("data/processed/v_PFCT7_clean_functional_traits_2023_wide.csv")

### Climate data ----
toms_data <- read_csv("data/processed/summarised_tomst_microclimate.csv")

ndvi_summer_2023 <- read_csv("data/raw/PFTC7_sites_ndvi_S2_2023-24_summer.csv") |> 
  rename(mean_ndvi_sum = mean)

ndvi_general_2023 <- read_csv("data/raw/PFTC7_sites_ndvi_S2_2023.csv") |>  
  rename(mean_ndvi_gen = mean)

### Soil data ----
soil <- read_csv("data/raw/xii_PFTC7_clean_soil_2023.csv")

# PROCESSING ###################################################################
## Trait -----
trait_data_sum <- trait_data_wide |> 
  mutate(
    srl = log(srl),
    rtd = log(rtd),
    leaf_thickness = log(leaf_thickness),
    sla = log(sla),
    bgb_agb = log(bgb_agb)) |> 
  dplyr::select(id, species, family, growth_form, elevation_m_asl,  # Keep metadata
                leaf_thickness, ldmc, sla, 
                bi, rd, rdmc, rtd, srl, 
                veg_height, root_depth, bgb_agb) |> 
  rename(LT = leaf_thickness, LDMC = ldmc, SLA = sla, 
         BI = bi, RD = rd, RDMC = rdmc, RTD = rtd, SRL = srl, 
         VHeight = veg_height, RDepth = root_depth, `BG:AG` = bgb_agb) |> 
  group_by(species, elevation_m_asl) |>
  summarise(
    across(c(LT:'BG:AG'),
           ~ mean(.x, na.rm = TRUE)), .groups = "drop")

## Environment -----
### Climate -----
ndvi_table <- ndvi_summer_2023 |> 
  left_join(ndvi_general_2023, by = join_by(elevation_m_asl == elevation_m_asl)) |> 
  dplyr::select(elevation_m_asl, mean_ndvi_sum, mean_ndvi_gen)

climate_table <- toms_data |> 
  left_join(ndvi_table, by = join_by(elevation_m_asl == elevation_m_asl)) |> 
  pivot_wider(names_from = climate_variable,
              values_from = c(mean,sd)) |> 
  dplyr::select(-starts_with("sd"))

### Soil -----
soil_table <- soil |> 
  filter(aspect %in% "west") |> 
  summarise(mean_value = mean(value, na.rm = TRUE), 
            .by = c(elevation_m_asl, variable)) |> 
  pivot_wider(names_from = variable,
              values_from = mean_value)

### Environment ----
environment_table <- climate_table |> 
  left_join(soil_table, by = join_by(elevation_m_asl == elevation_m_asl))

## Full table ----
full_table <- trait_data_sum |>  
  left_join(environment_table, by = join_by(elevation_m_asl == elevation_m_asl))

# ANALYZE ######################################################################
## Collinearity ----------------------------------------------------------------
cor_mat <- cor(environment_table %>% filter(elevation_m_asl != 2000), method = "pearson")

corALL <- correlation::correlation(environment_table %>% filter(elevation_m_asl != 2000),include_factors = TRUE, method = "pearson")
corALL |> 
  filter(r <= -0.7 | r >= 0.7)

# Vis for correlation plot
var_labels <- c(
  elevation_m_asl = "Elevation", mean_temperature_soil = "Soil temp.",
  mean_temperature_near_surface = "Near-surface temp.", mean_temperature_air = "Air temp.",
  mean_moisture_soil = "Soil moisture", mean_ndvi_sum = "Summer NDVI",
  mean_ndvi_gen = "Annual NDVI", ph = "pH", tp = "TP", tc = "TC", tn = "TN",
  cec = "CEC", clay = "Clay", sand = "Sand", silt = "Silt")

# Cluster on 1 - |r|
# using average linkage to group clusters together (complete will focus on the weakest pairing)
hc  <- hclust(as.dist(1 - abs(cor_mat)), method = "average")
ord <- c("elevation_m_asl", "ph", "tp",
         "mean_temperature_soil", "mean_temperature_near_surface", "mean_temperature_air",
         "mean_moisture_soil", "mean_ndvi_sum", "mean_ndvi_gen",
         "tc", "tn",
         "sand", "silt", "cec", "clay")

cor_long <- as_tibble(cor_mat, rownames = "Var1") |>
  pivot_longer(-Var1, names_to = "Var2", values_to = "r") |>
  mutate(Var1 = factor(Var1, levels = ord),
         Var2 = factor(Var2, levels = ord)) |>
  filter(as.integer(Var1) > as.integer(Var2)) 
cor_ord <- cor_mat[ord, ord]
dimnames(cor_ord) <- list(var_labels[ord], var_labels[ord])

# Cluster boundaries in plotted order
cl     <- cutree(hc, h = 1 - 0.7)[ord] # cut off at r = 0.7
plot(hc)
sizes  <- rle(as.vector(cl))$lengths
starts <- cumsum(c(1, head(sizes, -1)))
idx    <- c(starts, length(ord)) # start of each cluster + last variable

png("results/img/rda/cor_plot_2.png", 
    width = 8, height = 8, res = 300, units = 'in')
cp <- corrplot(cor_ord, method = "color", type = "full",
               col = colorRampPalette(rev(brewer.pal(11, "PiYG")))(200),
               addCoef.col = "black", number.cex = 0.8,
               tl.col = "black", tl.srt = 45, tl.cex = 0.8,
               mar = c(0, 0, 0, 0))

corrRect(cp, index = idx, col = "black", lwd = 2)
dev.off()

## Scale and center variables --------------------------------------------------
### Trait data ----
trait_scaled <- decostand(full_table |> 
                            dplyr::select(LT:'BG:AG'), method = "standardize")

### Environment data ----
environmental_scaled <- decostand(full_table |> 
                                    dplyr::select(starts_with(c("elevation", "mean")),
                                                  clay, cec, ph, sand, silt, tc, tn, tp), method = "standardize")

## Remove highly correlated variables ------------------------------------------
### Environment final ----
environmental_scaled_filtered <- environmental_scaled |> 
  dplyr::select(mean_temperature_soil, tn, clay)
env_spp <- cbind(environmental_scaled_filtered, species = full_table$species)

### With species ----
rda_m <- rda(trait_scaled ~ ., data = env_spp)
RsquareAdj(rda_m)
anova.cca(rda_m, permutations = 1000)
anova.cca(rda_m, permutations = 1000, by = "terms")
summary(rda_m)
vif.cca(rda_m)

### Constrained by spp: full model ----
rda_partial <- rda(trait_scaled ~ mean_temperature_soil + tn + clay + Condition(species), 
                   data = env_spp)
set.seed(4321)
anova.cca(rda_partial, permutations = 1000)
set.seed(4321)
anova.cca(rda_partial, permutations = 1000, by = "terms")
set.seed(4321)
anova.cca(rda_partial, permutations = 1000, by = "margin")
set.seed(4321)
anova.cca(rda_partial, permutations = 1000, by = "axis")
summary(rda_partial)
vif.cca(rda_partial)
RsquareAdj(rda_partial)$adj.r.squared*100

# Test out stepwise selection in both directions
rda_null <- rda(trait_scaled ~ Condition(species), data = env_spp)

set.seed(4321)
rda_step <- ordiR2step(object = rda_null,   scope = formula(rda_partial),   
                       direction = "both",   
                       R2scope = FALSE, 
                       Pin = 0.05, 
                       permutations = 1000)

### Constrained by spp: individual variables ----
#### Soil temperature ----
rda_temp <- rda(trait_scaled ~ mean_temperature_soil + Condition(species), 
                data = env_spp)
RsquareAdj(rda_temp)$adj.r.squared*100
set.seed(4321)
anova.cca(rda_temp, permutations = 1000)
summary(rda_temp)

# what % variance do species explain?
RsquareAdj(rda(trait_scaled ~ species, data = env_spp))

#### TN ----
rda_tn <- rda(trait_scaled ~ tn + Condition(species), 
              data = env_spp)
RsquareAdj(rda_tn)$adj.r.squared*100
set.seed(4321)
anova.cca(rda_tn, permutations = 1000)
summary(rda_tn)

#### Clay ----
rda_clay <- rda(trait_scaled ~ clay + Condition(species), 
                data = env_spp)
RsquareAdj(rda_clay)$adj.r.squared*100
set.seed(4321)
anova.cca(rda_clay, permutations = 1000)
summary(rda_clay)

### Extract scores ----
#### Site -----
site_scores <- scores(rda_temp, display = "sites", choices = 1)
# Add species labels to site scores
site_df <- as.data.frame(site_scores) |> 
  mutate(species = full_table$species,
         elevation = full_table$elevation_m_asl,
         species = fct_relevel(species, "Themeda triandra", after = 2))

#### Traits -----
trait_df <- as.data.frame(scores(rda_temp, display = "species", choices = 1)) |>
  rownames_to_column("trait") |>
  mutate(RDA1 = RDA1)

trait_df |> 
  filter(RDA1 <= -0.3 | RDA1 >= 0.3)

#### Correlate traits with RDA axis
trait_resid <- residuals(lm(as.matrix(trait_scaled) ~ species, data = env_spp))
lc_scores   <- scores(rda_temp, display = "lc", choices = 1)
trait_env_cor <- cor(trait_resid, lc_scores)

#### Env scores ----
env_scores <- scores(rda_temp, display = "bp", choices = 1, scaling = 0)[1, 1]
# soil temp corr with RDA1
env_scores

#### Panel a, trait loadings on RDA1
trait_groups <- c(LT = "Leaf", LDMC = "Leaf", SLA = "Leaf",
                  BI = "Root", RD = "Root", RDMC = "Root", RTD = "Root", SRL = "Root",
                  VHeight = "Plant size", RDepth = "Plant size", `BG:AG` = "Plant size")

group_colors <- c(Leaf = "#137A36", Root = "#7E3A0A", `Plant size` = "#0072B2")

load_df <- as.data.frame(scores(rda_temp, display = "species", choices = 1)) |>
  rownames_to_column("trait") |>
  mutate(group = factor(trait_groups[trait], levels = names(group_colors)),
         trait = fct_reorder(trait, RDA1))

p_load <- ggplot(load_df, aes(x = RDA1, y = trait, colour = group)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_segment(aes(x = 0, xend = RDA1, yend = trait), linewidth = 0.8) +
  geom_point(size = 3) +
  scale_colour_manual(values = group_colors, name = "Trait group") +
  annotate("text", x = -Inf, y = -Inf, label = "Warmer, lower",
           hjust = 0, vjust = 3.2, size = 3) +
  annotate("text", x = Inf, y = -Inf, label = "Colder, higher",
           hjust = 1, vjust = 3.2, size = 3) +
  coord_cartesian(clip = "off") +
  labs(x = "Loading on RDA1", y = NULL, tag = "A.") +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "bottom",
        legend.title = element_text(face = "bold"))

#### Panel b, species x site scores along the temperature gradient
site_df <- as.data.frame(site_scores) |>
  mutate(species = full_table$species,
         elevation = full_table$elevation_m_asl,
         soil_temp = full_table$mean_temperature_soil) |>
  arrange(species, desc(soil_temp)) # order points along the gradient

p_sites <- ggplot(site_df, aes(x = RDA1, y = soil_temp, colour = species)) +
  geom_vline(xintercept = 0, colour = "grey80") +
  geom_path(aes(group = species), linewidth = 1, alpha = 0.6) +
  geom_point(size = 3) +
  scale_colour_manual(values = species_colors, labels = species_labels,
                      name = "Species") +
  scale_y_reverse(
    sec.axis = sec_axis(~ ., breaks = unique(site_df$soil_temp),
                        labels = unique(site_df$elevation),
                        name = "Elevation (m asl)\n(for reference only)")) +
  labs(x = "Trait score on RDA1 per species",
       y = "Mean soil temperature (\u00b0C)", tag = "B.") +
  theme_classic(base_size = 11) +
  theme(axis.text = element_text(colour = "black"),
        legend.position = "bottom",
        legend.title = element_text(face = "bold"))

#### Combine ----
rda_fig <- p_load + p_sites + plot_layout(widths = c(1, 1.2))
rda_fig

ggsave('results/img/rda/trait_loading_and_trait_direction_RDA1.png',
       width = 10, height = 5, dpi = 300)



