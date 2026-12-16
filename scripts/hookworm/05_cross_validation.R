# =============================================================================
# SECTIONS 5.1 AND 6.1: CALIBRATION OF THE HOOKWORM DSGM
#
#   Ten test sets, each of 20% of the school locations, drawn at random with
#   a minimum separation of 5 km. The model is refitted to the remaining
#   locations with its parameters held at the full-data estimates, and the
#   held-out surveys are predicted. assess_pp() returns, for every held-out
#   child, the observed and predicted probability of a positive count, and
#   the AnPIT curve of the positive counts. Plotted by 07_fig8_calibration.R.
# =============================================================================
rm(list = ls())
library(sf)
library(RiskMapNTDtest)
set.seed(2026)

cv_iter     <- 10      # number of test sets
cv_frac     <- 0.2     # proportion of locations in each test set
cv_min_dist <- 5       # minimum separation between test locations, in km

fit_dsgm <- readRDS("output/fit_sth_dsgm.rds")
n_loc    <- nrow(unique(st_coordinates(fit_dsgm$data_sf)))

cv <- assess_pp(object = list(hookworm = fit_dsgm), keep_par_fixed = TRUE,
                iter = cv_iter, method = "regularized",
                n_size = round(cv_frac * n_loc), min_dist = cv_min_dist,
                control_sim = set_control_sim(n_sim = 1000, burnin = 200, thin = 1),
                which_metric = "AnPIT", plot_fold = FALSE)
saveRDS(cv, "output/cv_sth_dsgm.rds")
