# =============================================================================
# FIGURES 1 AND 2 (SECTION 2): MOTIVATING EXAMPLES
#
# Figure 1 (hookworm): (a) prevalence map | (b) intensity map (mean EPG)
#                      (c) mean against variance of raw egg counts
# Figure 2 (LF):       (a) MF map | (b) ICT map | (c) ICT against MF prevalence
#
# Runs on the simulated data. The outline drawn for Kenya is that of the
# simulated study area; for the real data, use the county boundaries.
# =============================================================================
rm(list = ls())
library(ggplot2)
library(dplyr)
library(rnaturalearth)
library(patchwork)
source("scripts/hookworm/_data.R")          # sth (UTM), with raw and hkepg

lf <- read.csv("data/sim/lf_sim.csv")
lf$Prevalence <- lf$Positive / lf$Examined
lf <- st_as_sf(lf, coords = c("longitude", "latitude"), crs = 4326)

theme_paper <- theme_bw(base_size = 11) +
  theme(panel.grid.minor  = element_blank(),
        strip.background  = element_blank(),
        legend.key.size   = unit(0.4, "cm"))

prev_scale_pct <- function(name = "Prevalence\n(%)") {
  scale_colour_gradientn(
    colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
    name    = name
  )
}

# =============================================================================
# Boundaries
# =============================================================================
adm_hit <- st_transform(st_read("data/sim/ken_study_area.gpkg", quiet = TRUE), st_crs(sth))

sf::sf_use_s2(FALSE)
wa_sf <- ne_countries(country = c("Togo", "Benin", "Ghana", "Burkina Faso"),
                      scale = "medium", returnclass = "sf")
wa_sf <- st_transform(wa_sf, st_crs(lf))
lf$Country <- wa_sf$admin[unlist(lapply(st_intersects(lf, wa_sf),
                                        function(z) if (length(z)) z[1] else NA))]
sf::sf_use_s2(TRUE)

# =============================================================================
# School-level summaries
# =============================================================================
sth_schools <- sth |>
  st_drop_geometry() |>
  group_by(school_id) |>
  summarise(
    prev      = mean(raw > 0) * 100,
    intensity = mean(hkepg, na.rm = TRUE),   # mean EPG for panel (b)
    lon       = mean(x),
    lat       = mean(y),
    .groups   = "drop"
  ) |>
  st_as_sf(coords = c("lon", "lat"), crs = st_crs(sth))

# =============================================================================
# FIGURE 1 — HOOKWORM
# =============================================================================

# Panel a — prevalence map
p_a <- ggplot() +
  geom_sf(data = adm_hit, fill = "grey92", colour = "grey60", linewidth = 0.25) +
  geom_sf(data = sth_schools, aes(colour = prev), size = 1.5, alpha = 0.85) +
  scale_colour_gradientn(
    colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
    name    = "Prevalence\n(%)",
    breaks  = c(0, 10, 25, 50, 75)
  ) +
  labs(title = "(a) Hookworm prevalence") +
  theme_paper +
  theme(axis.title = element_blank(), legend.position = "right")

# Panel b — intensity map (mean EPG, log scale)
p_b <- ggplot() +
  geom_sf(data = adm_hit, fill = "grey92", colour = "grey60", linewidth = 0.25) +
  geom_sf(data = sth_schools, aes(colour = intensity + 1), size = 1.5, alpha = 0.85) +
  scale_colour_gradientn(
    colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#B2182B"),
    name    = "Mean EPG\n(log scale)",
    trans   = "log10",
    breaks  = c(1, 11, 101, 1001),
    labels  = c("0", "10", "100", "1000")
  ) +
  labs(title = "(b) Hookworm intensity (mean EPG)") +
  theme_paper +
  theme(axis.title = element_blank(), legend.position = "right")

# Panel c — mean against variance of raw egg counts (sum over the two smears)
mv_df <- sth |>
  st_drop_geometry() |>
  group_by(school_id, year) |>
  summarise(mu = mean(raw), v = var(raw), n = n(), .groups = "drop") |>
  filter(n >= 5, mu > 0, v > 0)

p_c <- ggplot(mv_df, aes(x = mu, y = v)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey40", linewidth = 0.6) +
  geom_point(colour = "#2166AC", size = 1.1, alpha = 0.45) +
  scale_x_log10(labels = scales::label_comma()) +
  scale_y_log10(labels = scales::label_comma()) +
  labs(x     = "Mean raw egg count (log scale)",
       y     = "Variance of raw egg count (log scale)",
       title = "(c) Overdispersion in raw egg counts") +
  theme_paper

fig_sth <- p_a | p_b | p_c
ggsave("figures/motivating_sth.png", fig_sth, width = 14, height = 5, dpi = 300)
ggsave("figures/motivating_sth.pdf", fig_sth, width = 14, height = 5, device = cairo_pdf)

# =============================================================================
# FIGURE 2 — LF
# =============================================================================

p_d <- ggplot() +
  geom_sf(data = wa_sf, fill = "grey92", colour = "grey60", linewidth = 0.25) +
  geom_sf(data = filter(lf, diagnostic == "par"), aes(colour = Prevalence * 100),
          shape = 16, size = 1.8, alpha = 0.85) +
  prev_scale_pct() +
  labs(title = "(a) MF locations") +
  theme_paper +
  theme(axis.title = element_blank(), legend.position = "right")

p_e <- ggplot() +
  geom_sf(data = wa_sf, fill = "grey92", colour = "grey60", linewidth = 0.25) +
  geom_sf(data = filter(lf, diagnostic == "ser"), aes(colour = Prevalence * 100),
          shape = 17, size = 1.8, alpha = 0.85) +
  prev_scale_pct() +
  labs(title = "(b) ICT locations") +
  theme_paper +
  theme(axis.title = element_blank(), legend.position = "right")

lf_wide <- lf |>
  st_drop_geometry() |>
  select(loc_id, Country, diagnostic, Prevalence) |>
  tidyr::pivot_wider(names_from = diagnostic, values_from = Prevalence, values_fn = mean) |>
  filter(!is.na(par), !is.na(ser))

country_shapes <- c("Benin" = 21, "Ghana" = 24, "Togo" = 22, "Burkina Faso" = 23)
country_fills  <- c("Benin" = "#1B7837", "Ghana" = "#762A83",
                    "Togo" = "#E66101", "Burkina Faso" = "#2166AC")

p_f <- ggplot(lf_wide, aes(x = par * 100, y = ser * 100, fill = Country, shape = Country)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", colour = "grey50", linewidth = 0.5) +
  geom_point(colour = "white", size = 2.8, stroke = 0.4, alpha = 0.9) +
  scale_fill_manual(values = country_fills, name = "Country") +
  scale_shape_manual(values = country_shapes, name = "Country") +
  labs(x = "MF prevalence (%)", y = "ICT prevalence (%)",
       title = "(c) MF vs ICT prevalence") +
  theme_paper +
  theme(legend.position = "right")

fig_lf <- p_d | p_e | p_f
ggsave("figures/motivating_lf.png", fig_lf, width = 14, height = 5, dpi = 300)
ggsave("figures/motivating_lf.pdf", fig_lf, width = 14, height = 5, device = cairo_pdf)
