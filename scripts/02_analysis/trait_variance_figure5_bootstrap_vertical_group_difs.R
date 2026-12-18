# 1. Packages ----
pkgs <- c("tidyverse", "lme4", "patchwork")
lapply(pkgs, library, character.only = TRUE)
remove(pkgs)

# 2. Load data ----
trait_data <- read_csv("data/processed/v_PFCT7_clean_functional_traits_2023.csv")

# 3. Trait definitions ----
# Order = order on the x-axis (Leaf, Roots, Plant size)
trait_info <- tribble(
  ~traits,               ~trait_label, ~trait_group,
  "leaf_thickness",      "LT",         "Leaf",
  "ldmc",                "LDMC",       "Leaf",
  "sla",                 "SLA",        "Leaf",
  "bi",                  "BI",         "Root",
  "rd",                  "RD",         "Root",
  "rdmc",                "RDMC",       "Root",
  "rtd",                 "RTD",        "Root",
  "srl",                 "SRL",        "Root",
  "veg_height",          "VHeight",    "Plant size",
  "reproductive_height", "RepHeight",  "Plant size",
  "root_depth",          "RDepth",     "Plant size",
  "bgb_agb",             "BG:AG",      "Plant size"
)

group_levels  <- c("Leaf", "Root", "Plant size")
source_levels <- c("Species", "ITV_between", "ITV_within")  # top -> bottom of each bar

# Colours (dark = Species, mid = ITV_between, light = ITV_within)
fill_cols <- c(
  "Leaf.Species"             = "#137A36",
  "Leaf.ITV_between"         = "#5BAD6F",
  "Leaf.ITV_within"          = "#9EE9A8",
  "Root.Species"            = "#7E3A0A",
  "Root.ITV_between"        = "#AB6546",
  "Root.ITV_within"         = "#E5987D",
  "Plant size.Species"       = "#0072B2",
  "Plant size.ITV_between"   = "#4F94D4",
  "Plant size.ITV_within"    = "#85BFFF"
)

trait_data_sub <- trait_data %>%
  filter(traits %in% trait_info$traits)

# 4. Variance partitioning (no growth form) ----
# Species / species within elevation (ITV_between) / residual (ITV_within)
var_model <- function(df) {
  lmer(value ~ (1 | species) + (1 | species:elevation_m_asl), data = df)
}

get_var_props <- function(fit) {
  vc <- as.data.frame(VarCorr(fit))
  props <- vc$vcov / sum(vc$vcov) * 100
  names(props) <- vc$grp
  props
}

rename_source <- function(x) {
  case_when(
    x == "species"                 ~ "Species",
    x == "species:elevation_m_asl" ~ "ITV_between",
    x == "Residual"                ~ "ITV_within"
  )
}

lmm_models <- trait_data_sub %>%
  group_by(traits) %>%
  nest() %>%
  mutate(
    model    = map(data, var_model),
    singular = map_lgl(model, isSingular)
  )

# Flag traits where a variance component was estimated at (or near) zero
lmm_models %>% filter(singular) %>% pull(traits)

# Point estimates (sum to 100%; saved in the table alongside the bootstrap CIs)
lmm_trait_variation <- lmm_models %>%
  mutate(props = map(model, ~ enframe(get_var_props(.x), name = "source", value = "proportion"))) %>%
  dplyr::select(traits, props) %>%
  unnest(props) %>%
  ungroup() %>%
  mutate(source = rename_source(source)) %>%
  left_join(trait_info, by = "traits") %>%
  mutate(
    trait_label  = factor(trait_label, levels = trait_info$trait_label),
    trait_group  = factor(trait_group, levels = group_levels),
    source       = factor(source, levels = source_levels),
    fill_key     = paste(trait_group, source, sep = ".")
  )

# 5. Bootstrapped 95% CIs for the variance components (plotted later) ----
boot_one_trait <- function(fit, nsim = 1000) {
  bootMer(fit, FUN = get_var_props, nsim = nsim, seed = 42,
          type = "parametric", .progress = "txt",
          parallel = 'no')
}

# bootstrap the models
set.seed(42)
lmm_models <- lmm_models %>%
  mutate(boot = map(model, boot_one_trait))

# extract 95 CIs for each trait
lmm_trait_variation_boot <- lmm_models %>%
  mutate(ci   = map(boot, ~ {
      out <- as_tibble(t(apply(.x$t, 2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE)),
                       .name_repair = "unique")
      names(out) <- c("lower", "median", "upper")
      out$source <- colnames(.x$t)
      out
    })
  ) %>%
  dplyr::select(traits, ci) %>%
  unnest(ci) %>%
  ungroup() %>%
  mutate(source = rename_source(source))

lmm_ci_points <- lmm_trait_variation_boot %>%
  left_join(trait_info, by = "traits") %>%
  mutate(
    trait_label = factor(trait_label, levels = trait_info$trait_label),
    trait_group = factor(trait_group, levels = group_levels),
    source      = factor(source, levels = source_levels),
    fill_key    = paste(trait_group, source, sep = ".")
  )

variance_table <- lmm_trait_variation %>%
  dplyr::select(traits, trait_label, trait_group, source, proportion) %>%
  left_join(lmm_trait_variation_boot, by = c("traits", "source")) %>%
  arrange(trait_label, source)

write_csv(variance_table, "results/trait_variance_partitioning_drop_gf.csv")

#### 5.2 # Test group variance differences using the bootstrap replicates
boot_long <- lmm_models %>%
  mutate(reps = map(boot, ~ as_tibble(.x$t) %>% mutate(rep = row_number()))) %>%
  dplyr::select(traits, reps) %>%
  unnest(reps) %>%
  pivot_longer(-c(traits, rep), names_to = 'source', values_to = 'prop') %>%
  mutate(source = rename_source(source)) %>%
  left_join(trait_info, by = 'traits')

boot_contrasts <- boot_long %>%
  group_by(rep, source, trait_group) %>%
  summarise(mean_prop = mean(prop), .groups = 'drop') %>%
  pivot_wider(names_from = trait_group, values_from = mean_prop) %>%
  mutate('Leaf - Root' = Leaf - Root,
         'Leaf - Plant size' = Leaf - `Plant size`, 
         'Root - Plant size' = Root - `Plant size`) %>%
  dplyr::select(rep, source, contains(' - ')) %>%
  pivot_longer(-c(rep, source), names_to = "contrast", values_to = "diff") %>%
  group_by(source, contrast) %>%
  summarise(estimate = median(diff),
            lower = quantile(diff, 0.025),
            upper = quantile(diff, 0.975),
            p_boot = 2 * min(mean(diff <= 0), mean(diff >= 0)),
            .groups = "drop") 
boot_contrasts
write_csv(boot_contrasts, 'results/tab/bootstrap_contrasts.csv')

boot_long %>%
  group_by(rep, source, trait_group) %>%
  summarise(mean_prop = mean(prop), .groups = "drop") %>%
  group_by(source, trait_group) %>%
  summarise(median = median(mean_prop),
            lower = quantile(mean_prop, 0.025),
            upper = quantile(mean_prop, 0.975), .groups = "drop")

# combining ITV 
boot_long %>%
  filter(source %in% c("ITV_between", "ITV_within")) %>%
  group_by(rep, traits, trait_group) %>%
  summarise(itv_total = sum(prop), .groups = "drop") %>% # per trait, per replicate
  group_by(rep, trait_group) %>%
  summarise(mean_itv = mean(itv_total), .groups = "drop") %>% # group mean per replicate
  group_by(trait_group) %>%
  summarise(median = median(mean_itv),
            lower  = quantile(mean_itv, 0.025),
            upper  = quantile(mean_itv, 0.975))

lmm_ci_points %>%
  group_by(source, trait_group) %>%
  summarise(min = min(median), max = max(median), .groups = "drop") %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))

lmm_ci_points %>%
  filter(traits %in% c("bgb_agb", "leaf_thickness", "rd", "root_depth", "veg_height")) %>%
  dplyr::select(traits, source, median, lower, upper) %>%
  mutate(across(where(is.numeric), ~ round(.x, 1)))

# 6. Labels above each trait: coefficient of variation (%) with bootstrapped 95% CI ----

# Pooled CV (sd / mean * 100) across all individuals of a trait.
# Matches the original calculation: 10,000 bootstrap resamples of individuals,
# seed 123; label = bootstrap median with 2.5% and 97.5% quantiles.
boot_cv <- function(data, n_boot = 10000) {
  replicate(n_boot, {
    resampled <- sample(data, size = length(data), replace = TRUE)
    (sd(resampled, na.rm = TRUE) / mean(resampled, na.rm = TRUE)) * 100
  })
}

set.seed(123)
bar_labels <- trait_data_sub %>%
  group_by(traits) %>%
  summarise(boot_vals = list(boot_cv(value)), .groups = "drop") %>%
  mutate(
    cv    = map_dbl(boot_vals, median, na.rm = TRUE),
    lower = map_dbl(boot_vals, quantile, probs = 0.025, na.rm = TRUE),
    upper = map_dbl(boot_vals, quantile, probs = 0.975, na.rm = TRUE)
  ) %>%
  dplyr::select(-boot_vals) %>%
  left_join(trait_info, by = "traits") %>%
  mutate(
    trait_label = factor(trait_label, levels = trait_info$trait_label),
    line1 = sprintf("%.1f", cv),
    line2 = sprintf("(%.1f-%.1f)", lower, upper)
  )

# 7. Main plot: bootstrap median + 95% CI, three sources side by side per trait ----
base_size <- 9

# thin dashed line between traits
trait_breaks <- seq(1.5, 11.5, by = 1)

p_main <- ggplot(lmm_ci_points,
                 aes(x = trait_label, y = median, colour = fill_key, group = source)) +
  geom_vline(xintercept = trait_breaks, colour = "grey85", linewidth = 0.4, lty = 2) +
  # geom_vline(xintercept = group_breaks, colour = "grey50", linewidth = 0.8) +
  geom_errorbar(aes(ymin = lower, ymax = upper),
                width = 0, linewidth = 0.5, position = position_dodge(width = 0.75)) +
  geom_point(aes(fill = fill_key), shape = 21, size = 2, stroke = 0.25,
             colour = "black", position = position_dodge(width = 0.75)) +
    geom_text(data = bar_labels, aes(x = trait_label, y = 108.5, label = line1),
              inherit.aes = FALSE, size = 2.1, color = 'black') +
    geom_text(data = bar_labels, aes(x = trait_label, y = 104.5, label = line2),
              inherit.aes = FALSE, size = 2.1, color = 'black') +
  scale_colour_manual(values = fill_cols, guide = "none") +
  scale_fill_manual(values = fill_cols, guide = "none") +
  scale_x_discrete(expand = expansion(add = 0.5)) +
  scale_y_continuous(breaks = seq(0, 100, 20),
                     expand = expansion(mult = c(0.02, 0))) +
  coord_cartesian(ylim = c(0, 100), clip = "off") +
  labs(x = NULL, y = "Percentage (%) of total variance") +
  theme_classic(base_size = base_size) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black"),
    axis.text.y      = element_text(colour = "black"),
    axis.line        = element_line(colour = "black", linewidth = 0.8),
    axis.ticks       = element_line(colour = "black", linewidth = 0.8),
    axis.ticks.length = unit(0.2, "cm"),
    plot.margin      = margin(t = 60, r = 5, b = 5, l = 5)
  )

# 8. Custom 3 x 3 legend (columns = trait group, rows = variance source) ----
legend_df <- expand_grid(
  trait_group = factor(group_levels, levels = group_levels),
  source      = factor(source_levels, levels = source_levels)
) %>%
  mutate(
    x        = as.numeric(trait_group),
    y        = 4 - as.numeric(source),   # Species on top
    fill_key = paste(trait_group, source, sep = ".")
  )

row_labels <- tibble(
  y     = 3:1,
  label = c("Species", "ITV[between]", "ITV[within]")
)

p_legend <- ggplot(legend_df, aes(x = x, y = y, fill = fill_key)) +
  # geom_tile(width = 0.8, height = 0.8) +
  geom_point(shape = 21, size = 4, stroke = 0.3, colour = "black") +
  annotate("text", x = 1:3 - 0.1, y = 3.55, label = group_levels,
           angle = 45, hjust = 0, vjust = 0,
           size = base_size / .pt, colour = "black") +
  geom_text(data = row_labels, aes(x = 3.55, y = y, label = label),
            inherit.aes = FALSE, hjust = 0, parse = TRUE,
            size = base_size / .pt, colour = "black") +
  scale_fill_manual(values = fill_cols, guide = "none") +
  coord_fixed(clip = "off", xlim = c(0.5, 3.5), ylim = c(0.5, 3.5)) +
  theme_void() +
  theme(plot.margin = margin(t = 5, r = 40, b = 5, l = 5))

# 9. Combine and save ----
p_variance <- p_main + p_legend + plot_layout(widths = c(4.5, 0.5))
p_variance

ggsave('results/img/trait_variance/variance_bootstrap_vertical.png',
       dpi = 320, width = 180, height = 110, units = 'mm')
