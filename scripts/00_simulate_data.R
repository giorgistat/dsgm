# =============================================================================
# SIMULATED DATA FOR THE TWO APPLICATIONS
#
#   The survey data analysed in the paper cannot be shared. This script
#   simulates data sets with the same structure from the fitted models, so
#   that every analysis script in this repository runs unchanged.
#
#   Hookworm (Section 6.1): school surveys of children in south west Kenya,
#     simulated from the DSGM of Table 2 (polygamous mating, density-dependent
#     aggregation, negative binomial egg output, MDA acting on the burden).
#   LF (Section 6.2): MF and ICT prevalence surveys in Benin, Burkina Faso,
#     Ghana and Togo, simulated from the DSGM of Table 5 (Poisson burden, no
#     mating, MF detection depending on the volume of blood examined).
#
#   School and survey locations are random points, the MDA history is
#   invented, and the sample sizes are smaller than in the real data so that
#   the scripts run in reasonable time. Results obtained from these data are
#   not those reported in the paper.
#
#   Output (data/sim/):
#     sth_ken_sim.csv            one row per child
#     mda_coverage_sim.gpkg      treatment units with annual coverage cov13-cov23
#     ken_grid_pred.rds          2.5 km prediction grid (sf points, UTM)
#     ken_study_area.gpkg        outline of the simulated study area
#     lf_sim.csv                 one row per survey
# =============================================================================
rm(list = ls())
set.seed(20261216)
library(sf)
sf_use_s2(FALSE)

out_dir <- "data/sim"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Exponential correlation, as in the model fits
sim_gp <- function(xy, sigma2, phi) {
  R <- exp(-as.matrix(dist(xy)) / phi)
  as.numeric(sqrt(sigma2) * t(chol(R + diag(1e-8, nrow(R)))) %*% rnorm(nrow(R)))
}

countries <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")

# =============================================================================
# 1. HOOKWORM
# =============================================================================
hk <- list(
  n_schools   = 60,        # 145 in the real data
  n_visits    = 4,         # surveys per school (median 4 in the real data)
  n_children  = 60,        # children per survey (median 105 in the real data)
  years       = 2012:2018, # survey years
  mda_years   = 2013:2023, # MDA rounds, recorded annually
  n_units     = 25,        # treatment units in the invented MDA history
  p_treated   = 0.8,       # probability that a unit is treated in a given year
  ## Table 2
  beta0 = -2.082, sigma2 = 2.173, phi = 18.311, alpha = 120.621, nu = 0.616,
  omega0 = 0.266, xi = 0.763, delta = 0.933, kappa = 4.726,
  p_f = 0.5, v = 12        # duplicate Kato-Katz: EPG = 12 x raw count
)

## Study area: south west Kenya, without the Winam Gulf of Lake Victoria
kenya <- st_geometry(countries[countries$admin == "Kenya", ])
box   <- st_as_sfc(st_bbox(c(xmin = 34.05, ymin = -1.45, xmax = 35.55, ymax = 1.15),
                           crs = 4326))
gulf  <- st_sfc(st_polygon(list(cbind(
  c(33.9, 34.80, 34.80, 34.55, 34.30, 33.9, 33.9),
  c(-0.05, -0.05, -0.20, -0.45, -0.55, -0.55, -0.05)))), crs = 4326)
area_ll <- st_difference(st_intersection(kenya, box), gulf)
utm     <- RiskMapNTDtest::propose_utm(st_sf(geometry = area_ll))
area    <- st_transform(area_ll, utm)
st_write(st_sf(name = "study area", geometry = area),
         file.path(out_dir, "ken_study_area.gpkg"), delete_dsn = TRUE, quiet = TRUE)

## Schools and the spatial process (phi is in km)
schools <- st_sample(area, hk$n_schools, type = "random")
xy_km   <- st_coordinates(schools) / 1000
S       <- sim_gp(xy_km, hk$sigma2, hk$phi)

## Invented MDA history: Voronoi cells around random seeds, each treated in a
## given year with probability p_treated, with a coverage between 0.5 and 0.95
seeds <- st_union(st_sample(area, hk$n_units))
units <- st_intersection(st_cast(st_voronoi(seeds, st_as_sfc(st_bbox(area)))), area)
units <- st_sf(unit_id = seq_along(units), geometry = units)
for (yr in hk$mda_years) {
  treated <- rbinom(nrow(units), 1, hk$p_treated)
  units[[sprintf("cov%02d", yr - 2000)]] <- round(treated * runif(nrow(units), 0.5, 0.95), 2)
}
st_write(units, file.path(out_dir, "mda_coverage_sim.gpkg"), delete_dsn = TRUE, quiet = TRUE)

school_unit <- unlist(st_intersects(schools, units))[seq_along(schools)]
int_school  <- (as.matrix(st_drop_geometry(units)[school_unit, -1]) > 0) * 1

## MDA attenuation r(x, t) of Section 4.2: rounds strictly before the survey
attenuation <- function(t, int_row) {
  u <- hk$mda_years; keep <- u < t & int_row == 1
  prod(1 - hk$delta * exp(-(t - u[keep]) / hk$kappa))
}

## Polygamous mating: a host's females are mated if it harbours at least one male
sim_child <- function(mu) {
  n     <- length(mu)
  omega <- hk$omega0 * mu^hk$xi
  Lam   <- rgamma(n, shape = omega, rate = omega / mu)
  W     <- rpois(n, Lam)
  M     <- rpois(n, Lam * (1 - hk$p_f) / hk$p_f)
  Wm    <- W * (M >= 1)
  G     <- rgamma(n, shape = hk$nu, rate = hk$nu)
  rpois(n, hk$alpha / hk$v * Wm * G)
}

ll_school <- st_coordinates(st_transform(schools, 4326))
sth <- do.call(rbind, lapply(seq_len(hk$n_schools), function(i) {
  yrs <- sort(sample(hk$years, hk$n_visits))
  do.call(rbind, lapply(yrs, function(t) {
    mu <- exp(hk$beta0 + S[i]) * attenuation(t, int_school[i, ])
    n  <- hk$n_children
    data.frame(school_id  = sprintf("S%03d", i),
               longitude  = round(ll_school[i, 1], 6),
               latitude   = round(ll_school[i, 2], 6),
               surveydate = sprintf("%02d/%02d/%d", sample(1:28, n, TRUE),
                                    sample(1:12, 1), t),
               age        = sample(5:14, n, replace = TRUE),
               hkepg      = hk$v * sim_child(rep(mu, n)))
  }))
}))
write.csv(sth, file.path(out_dir, "sth_ken_sim.csv"), row.names = FALSE)

## 2.5 km prediction grid over the study area
grid_pred <- st_sf(geometry = st_centroid(st_make_grid(area, cellsize = 2500)))
grid_pred <- grid_pred[lengths(st_intersects(grid_pred, area)) > 0, ]
saveRDS(grid_pred, file.path(out_dir, "ken_grid_pred.rds"))

cat(sprintf("Hookworm: %d children, %d schools, %d surveys, prevalence %.1f%%, grid %d points\n",
            nrow(sth), hk$n_schools, hk$n_schools * hk$n_visits,
            100 * mean(sth$hkepg > 0), nrow(grid_pred)))

# =============================================================================
# 2. LYMPHATIC FILARIASIS
# =============================================================================
lf <- list(
  n_ict      = 400,        # ICT survey locations (989 surveys in the real data)
  n_mf       = 110,        # MF-only survey locations (292 MF surveys in the real data)
  n_both     = 10,         # locations surveyed with both diagnostics (15 in the real data)
  vol        = c(20, 100, 1000, 2000),   # blood volume examined by the MF smear (ul)
  vol_prob   = c(0.90, 0.05, 0.03, 0.02),
  ## Table 5
  beta0 = -1.528, sigma2 = 8.822, phi = 89.560, alpha = 0.650,
  gamma = 0.97, p_f = 0.5, v_ref = 20
)

wa_ll <- st_union(st_geometry(countries[countries$admin %in%
                                          c("Benin", "Burkina Faso", "Ghana", "Togo"), ]))
## Coordinates in kilometres (UTM zone 30N), as in the analysis of the real data
crs_km <- "+proj=utm +zone=30 +datum=WGS84 +units=km +no_defs"
wa     <- st_transform(wa_ll, crs_km)

n_loc <- lf$n_ict + lf$n_mf + lf$n_both
locs  <- st_sample(wa, n_loc, type = "random")
xy    <- st_coordinates(locs)
S_lf  <- sim_gp(xy, lf$sigma2, lf$phi)
mu    <- exp(lf$beta0 + S_lf)               # mean female worm burden

type <- c(rep("ser", lf$n_ict), rep("par", lf$n_mf), rep("both", lf$n_both))
ll   <- st_coordinates(st_transform(locs, 4326))

make_survey <- function(i, diag) {
  n <- sample(80:300, 1)
  if (diag == "par") {
    b <- sample(lf$vol, 1, prob = lf$vol_prob)
    p <- 1 - exp(-mu[i] * (1 - exp(-lf$alpha * b / lf$v_ref)))
  } else {
    b <- NA
    p <- lf$gamma * (1 - exp(-mu[i] / lf$p_f))
  }
  data.frame(loc_id = sprintf("L%04d", i), longitude = round(ll[i, 1], 6),
             latitude = round(ll[i, 2], 6),
             Method_1 = if (diag == "par") "Parasitological" else "Serological",
             diagnostic = diag, Blood_volume = b, Examined = n,
             Positive = rbinom(1, n, p))
}
lf_df <- do.call(rbind, lapply(seq_len(n_loc), function(i) {
  if (type[i] == "both") rbind(make_survey(i, "par"), make_survey(i, "ser"))
  else make_survey(i, type[i])
}))
write.csv(lf_df, file.path(out_dir, "lf_sim.csv"), row.names = FALSE)

cat(sprintf("LF: %d surveys (%d MF, %d ICT) at %d locations\n", nrow(lf_df),
            sum(lf_df$diagnostic == "par"), sum(lf_df$diagnostic == "ser"), n_loc))
print(aggregate(cbind(prev = Positive / Examined) ~ Method_1, data = lf_df, FUN = mean))
