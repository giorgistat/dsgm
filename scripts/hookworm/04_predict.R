# =============================================================================
# SECTION 6.1, PREDICTIVE TARGETS FOR FIGURE 7
#
#   DSGM: one spatial prediction, from which the prevalence of any infection
#   and of the WHO light, moderate and heavy intensity classes are derived
#   (Section 4.3), under the duplicate Kato-Katz protocol (v_ref = 12).
#   DAST: one spatial prediction per class, from its own fitted model.
#   All targets are evaluated at time_pred, given the MDA history of each
#   grid point.
# =============================================================================
rm(list = ls())
source("scripts/hookworm/_data.R")

v_ref     <- 12        # duplicate Kato-Katz
time_pred <- 2013      # year at which the cumulative MDA impact is evaluated
n_sim     <- 2000      # samples of S per prediction (increase for smoother maps)

## WHO classes on the EPG scale, as raw counts across the two smears
classes <- list(any = c(1, Inf), light = c(1, 166), moderate = c(167, 333),
                heavy = c(334, Inf))

grid_pred <- readRDS("data/sim/ken_grid_pred.rds")
intervention_grid <- int_matrix(grid_pred)

# =============================================================================
# 1. DSGM
# =============================================================================
fit_dsgm <- readRDS("output/fit_sth_dsgm.rds")
cf  <- fit_dsgm$model_params
pf  <- fit_dsgm$p_f
nu  <- cf$nu
r   <- cf$rho / v_ref                     # expected raw count per mated female
k_fun <- function(mu) cf$k * pmax(mu, 1e-10)^cf$omega1

ctrl <- set_control_sim(n_sim = n_sim, burnin = 500, thin = 1)
pred_S_dsgm <- pred_over_grid(fit_dsgm, grid_pred = grid_pred, control_sim = ctrl)

## P(lo <= Y <= hi) = sum_w P(W_mated = w | mu) P(lo <= Y <= hi | w),
## with Y | w ~ NB(r w, nu) and, under polygamous mating,
## P(W_mated = w) = NB(w; mu, k) - p_f^w NB(w; mu / p_f, k) for w >= 1.
## The class probability given w does not depend on mu, so it is computed
## once. The sum stops when the burden mass not yet visited falls below tol
## everywhere, or at w_cap.
make_class_target <- function(lo, hi, w_cap = 3000L, tol = 1e-8) {
  w   <- seq_len(w_cap)
  c_w <- stats::pnbinom(hi, size = nu, mu = r * w) -
    stats::pnbinom(lo - 1, size = nu, mu = r * w)
  function(lp) {
    mu  <- exp(lp)
    k   <- k_fun(mu)
    q1 <- mu / (mu + k);  p1 <- (k / (k + mu))^k
    mu2 <- mu / pf; q2 <- mu2 / (mu2 + k) * pf; p2 <- (k / (k + mu2))^k
    left <- 1 - p1                      # P(W > j - 1) for the female burden
    out  <- 0 * mu
    for (j in w) {
      p1   <- p1 * (j - 1 + k) / j * q1
      p2   <- p2 * (j - 1 + k) / j * q2
      out  <- out + (p1 - p2) * c_w[j]
      left <- left - p1
      if (j %% 20 == 0 && max(left) < tol) break
    }
    out
  }
}

f_classes <- lapply(classes, function(b) make_class_target(b[1], b[2]))
f_classes$worm_burden <- function(lp) exp(lp)

pred_classes_dsgm <- pred_target_grid(pred_S_dsgm, f_target = f_classes,
                                      mda_grid = intervention_grid, time_pred = time_pred)

## Only the predictive means are needed for the maps
mean_dsgm <- sapply(names(classes), function(o) pred_classes_dsgm$target[[o]]$mean)
saveRDS(mean_dsgm, "output/pred_classes_dsgm_means.rds")

## Check: "any" computed above should agree with the package's own target
pred_prev_dsgm <- pred_target_grid(pred_S_dsgm, mda_grid = intervention_grid,
                                   time_pred = time_pred, v_ref = v_ref)
cat("Largest difference between the two prevalence calculations:",
    signif(max(abs(pred_prev_dsgm$target$prevalence$mean - mean_dsgm[, "any"])), 3), "\n")
rm(pred_S_dsgm, pred_classes_dsgm, pred_prev_dsgm); invisible(gc())

# =============================================================================
# 2. DAST, one model per class
# =============================================================================
mean_dast <- sapply(names(classes), function(o) {
  f <- sprintf("output/fit_sth_dast_%s.rds", o)
  if (!file.exists(f)) { warning("Missing ", f); return(rep(NA_real_, nrow(grid_pred))) }
  fit_o <- readRDS(f)
  pred_S <- pred_over_grid(fit_o, grid_pred = grid_pred, type = "joint", control_sim = ctrl)
  pred_o <- pred_target_grid(pred_S, f_target = list(prevalence = function(x) plogis(x)),
                             mda_grid = intervention_grid, time_pred = time_pred)
  message("DAST done: ", o)
  pred_o$target$prevalence$mean
})
saveRDS(mean_dast, "output/pred_classes_dast_means.rds")
