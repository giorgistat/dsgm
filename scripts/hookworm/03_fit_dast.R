# =============================================================================
# SECTION 6.1, TABLE 3: DAST MODELS FOR THE DICHOTOMISED OUTCOMES
#
#   Four separate decay-adjusted spatio-temporal models (Giorgi et al., 2026),
#   one for each binary outcome: any, light, moderate and heavy intensity.
#   WHO cut-offs on the EPG scale, snapped to multiples of 12:
#     any      : EPG > 0
#     light    : 12   <= EPG <= 1992   (WHO 1-1999)
#     moderate : 2004 <= EPG <= 3996   (WHO 2000-3999)
#     heavy    : EPG >= 4008           (WHO >= 4000)
#   The penalties on delta and kappa are those used for the DSGM.
# =============================================================================
rm(list = ls())
set.seed(12345)
source("scripts/hookworm/_data.R")

n_iter <- 3            # MCML iterations per outcome

sth$hkw_pos   <- as.integer(sth$hkepg > 0)
sth$hkw_light <- as.integer(sth$hkepg >= 12   & sth$hkepg <= 1992)
sth$hkw_mod   <- as.integer(sth$hkepg >= 2004 & sth$hkepg <= 3996)
sth$hkw_high  <- as.integer(sth$hkepg >= 4008)

# -----------------------------------------------------------------------------
# Aggregate to surveys (location x year)
# -----------------------------------------------------------------------------
sth_agg <- aggregate(
  cbind(hkw_pos, hkw_light, hkw_mod, hkw_high, hkw_den = 1) ~ x + y + year,
  data = st_drop_geometry(sth), FUN = sum)
names(sth_agg)[names(sth_agg) == "hkw_den"] <- "n_tested"
sth_agg <- st_as_sf(sth_agg, coords = c("x", "y"), crs = data_utm, remove = FALSE)
message(sprintf("%d surveys, %d children", nrow(sth_agg), sum(sth_agg$n_tested)))

intervention_prev <- int_unique[match(paste(sth_agg$x, sth_agg$y),
                                      paste(unique_coords$x, unique_coords$y)), , drop = FALSE]

pen_prev <- make_penalty(alpha_a = 66.88, alpha_b = 11.8,
                         gamma_type = "lognormal", gamma_mean = log(5), gamma_sd = 1)

# -----------------------------------------------------------------------------
# Iterative MCML, one outcome at a time
# -----------------------------------------------------------------------------
outcomes <- c(any = "hkw_pos", light = "hkw_light", moderate = "hkw_mod", heavy = "hkw_high")
par_start <- list(beta = -3, sigma2 = 2, phi = 20, gamma = 5, alpha = 0.85)

fits <- list()
for (o in names(outcomes)) {
  message(sprintf("\n===== DAST: %s intensity =====", o))
  sth_agg$n_pos <- sth_agg[[outcomes[[o]]]]
  if (sum(sth_agg$n_pos) == 0) {
    warning("No positives for outcome '", o, "': model not fitted"); next
  }
  par_i <- par_start
  for (i in seq_len(n_iter)) {
    message(sprintf("--- %s: iteration %d ---", o, i))
    fit_o <- dast(
      n_pos ~ gp(),
      data        = sth_agg,
      den         = n_tested,
      time        = year,
      mda_times   = mda_times,
      int_mat     = intervention_prev,
      penalty     = penalty_to_dast(pen_prev),
      power_val   = 1,
      scale_to_km = TRUE,
      par0        = par_i,
      start_pars  = par_i)
    par_i <- as.list(coef(fit_o))
    print(round(unlist(par_i), 3))
  }
  saveRDS(fit_o, sprintf("output/fit_sth_dast_%s.rds", o))
  fits[[o]] <- fit_o
}

## Table 3: side-by-side estimates (alpha = delta, gamma = kappa)
print(round(sapply(fits, function(f) unlist(coef(f))), 3))
