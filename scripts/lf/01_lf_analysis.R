# =============================================================================
# SECTION 6.2: JOINT MODELLING OF MF AND ICT FOR LYMPHATIC FILARIASIS
#
#   1. data, with the blood volume examined by each MF survey
#   2. DSGM without mating and with a Poisson worm burden (Table 5); the MF
#      detection probability per female worm is 1 - exp(-alpha v_i), with
#      v_i the blood volume divided by the 20 ul reference volume
#   3. empirical MBG of Amoah et al. (2020) with MF as the gold standard,
#      and the likelihood ratio test for zeta = 0 (Table 6)
#   4. cross-validation: CRPS, SCRPS (Table 7) and AnPIT by diagnostic
#      (Figure 10)
#   5. predictive surfaces on a 10 km grid, plotted by 02_fig9_maps.R
#
#   Each step reads its saved output if it exists, so the script can be
#   rerun and only does the work that is still outstanding.
#
#   The empirical MBG is fitted without a volume term: a free coefficient on
#   log(v_i) is confounded with S_2(x) when almost every MF location carries
#   a single volume, and a coefficient fixed at one lets MF prevalence grow
#   without bound in the volume (see Section 6.2).
#
#   Coordinates are in kilometres, so scale_to_km = FALSE throughout.
# =============================================================================
rm(list = ls())
library(sf)
library(ggplot2)
library(RiskMapNTDtest)
set.seed(2026)

## ---- settings ---------------------------------------------------------------
f_data      <- "data/sim/lf_sim.csv"
crs_km      <- "+proj=utm +zone=30 +datum=WGS84 +units=km +no_defs"
v_reference <- 20      # reference blood volume in ul; alpha refers to this
gamma_ict   <- 0.97    # ICT sensitivity (Irvine et al., 2016)
n_iter      <- 5       # MCML iterations for the DSGM
n_samp      <- 2000    # Stan samples of S per iteration
fit_no_vol  <- TRUE    # also fit the DSGM ignoring blood volume, for comparison
make_maps   <- TRUE    # predictive surfaces (the most memory hungry step)
n_sim_map   <- 500     # simulations for the predictive surfaces
grid_km     <- 10      # prediction grid spacing in km
map_chunk   <- 2000    # grid points predicted at a time, to bound memory
cv_iter     <- 10      # number of test sets
cv_min_dist <- 0.05    # minimum separation of test locations; assess_pp
                       # multiplies it by 1000, so 50 km in these coordinates

f_dsgm       <- "output/lf_fit_dsgm.rds"
f_dsgm_novol <- "output/lf_fit_dsgm_novol.rds"
f_amoah      <- "output/lf_fit_amoah.rds"
f_amoah_ind  <- "output/lf_fit_amoah_zeta0.rds"
f_cv         <- "output/lf_cv.rds"
f_map        <- "output/lf_map_values.rds"
dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 1. Data
#    'diagnostic' ("par" or "ser") is the column dsgm() uses, Method_1 the one
#    passed to glgpm_mdiag().
# -----------------------------------------------------------------------------
lf <- read.csv(f_data)
lf <- st_transform(st_as_sf(lf, coords = c("longitude", "latitude"), crs = 4326), crs_km)
is_mf <- lf$Method_1 == "Parasitological"
bv    <- suppressWarnings(as.numeric(lf$Blood_volume))

## A recorded volume of zero is treated as missing. MF surveys without a
## usable volume carry no information on the detection rate and are dropped;
## for the antigen surveys the volume does not enter the model.
drop <- (!is.na(bv) & bv == 0) | (is_mf & (is.na(bv) | !is.finite(bv)))
cat("Surveys dropped for a missing or zero blood volume:", sum(drop), "\n")
lf    <- lf[!drop, ]
is_mf <- lf$Method_1 == "Parasitological"
lf$volfac <- ifelse(is_mf, as.numeric(lf$Blood_volume) / v_reference, 1)

n_loc <- nrow(unique(st_coordinates(lf)))
cat("Surveys:", nrow(lf), "(", sum(is_mf), "MF,", sum(!is_mf), "ICT ) at", n_loc, "locations\n")
cat("Volume factor among the MF surveys (reference =", v_reference, "ul):\n")
print(table(lf$volfac[is_mf]))

# -----------------------------------------------------------------------------
# 2. DSGM (no mating, Poisson burden). Package names: rho = alpha.
# -----------------------------------------------------------------------------
fit_lf_dsgm <- function(use_volume) {
  par_i <- list(beta = -1.5, k = 1, rho = 0.5, sigma2 = 5, phi = 80)
  for (i in seq_len(n_iter)) {
    message(sprintf("\n===== LF DSGM%s: iteration %d of %d =====",
                    if (use_volume) "" else " (volume ignored)", i, n_iter))
    fit <- if (use_volume)
      dsgm(Positive ~ gp(sf), data = lf, model = "lf_mdiag", den = Examined,
           worm_family = "poisson", mating = FALSE, p_f = 0.5,
           gamma_sens = gamma_ict, vol_factor = volfac, scale_to_km = FALSE,
           par0 = par_i, n_samples = n_samp, n_warmup = 1000)
    else
      dsgm(Positive ~ gp(sf), data = lf, model = "lf_mdiag", den = Examined,
           worm_family = "poisson", mating = FALSE, p_f = 0.5,
           gamma_sens = gamma_ict, scale_to_km = FALSE,
           par0 = par_i, n_samples = n_samp, n_warmup = 1000)
    par_i <- fit$model_params
    print(round(unlist(par_i[c("beta", "rho", "sigma2", "phi")]), 3))
  }
  fit
}

if (file.exists(f_dsgm)) fit_dsgm <- readRDS(f_dsgm) else {
  fit_dsgm <- fit_lf_dsgm(TRUE); saveRDS(fit_dsgm, f_dsgm)
}
cat("\n=== DSGM with blood volume (Table 5) ===\n"); print(summary(fit_dsgm))

if (fit_no_vol) {
  if (file.exists(f_dsgm_novol)) fit_novol <- readRDS(f_dsgm_novol) else {
    fit_novol <- fit_lf_dsgm(FALSE); saveRDS(fit_novol, f_dsgm_novol)
  }
  cat("\nDetection rate per female worm, alpha\n")
  cat("  ignoring blood volume:", round(fit_novol$model_params$rho, 3), "\n")
  cat("  with blood volume    :", round(fit_dsgm$model_params$rho, 3),
      "(per", v_reference, "ul)\n")
}

# -----------------------------------------------------------------------------
# 3. Empirical MBG (Amoah et al., 2020)
# -----------------------------------------------------------------------------
if (file.exists(f_amoah)) fit_amoah <- readRDS(f_amoah) else {
  fit_amoah <- glgpm_mdiag(Positive ~ 1, data = lf, den = Examined,
                           diagnostic = Method_1, gold = "Parasitological",
                           scale_to_km = FALSE)
  saveRDS(fit_amoah, f_amoah)
}
cat("\n=== Empirical MBG (Table 6) ===\n"); print(summary(fit_amoah))

if (file.exists(f_amoah_ind)) fit_ind <- readRDS(f_amoah_ind) else {
  fit_ind <- glgpm_mdiag(Positive ~ 1, data = lf, den = Examined,
                         diagnostic = Method_1, gold = "Parasitological",
                         scale_to_km = FALSE, fix_alpha = 0)
  saveRDS(fit_ind, f_amoah_ind)
}
lr <- 2 * (fit_amoah$log.lik - fit_ind$log.lik)
cat(sprintf("\nLikelihood ratio statistic for zeta = 0: %.2f on 1 df (p = %.3g)\n",
            lr, pchisq(lr, df = 1, lower.tail = FALSE)))

# -----------------------------------------------------------------------------
# 4. Cross-validation (Table 7 and Figure 10)
# -----------------------------------------------------------------------------
if (file.exists(f_cv)) cv <- readRDS(f_cv) else {
  cv <- assess_pp(object = list(lf_dsgm = fit_dsgm, lf_amoah = fit_amoah),
                  keep_par_fixed = TRUE, iter = cv_iter, method = "regularized",
                  n_size = round(0.2 * n_loc), min_dist = cv_min_dist,
                  control_sim = set_control_sim(n_sim = 1000, burnin = 200, thin = 1),
                  which_metric = c("CRPS", "SCRPS", "AnPIT"), plot_fold = FALSE)
  saveRDS(cv, f_cv)
}

sc <- t(sapply(names(cv$model), function(m)
  sapply(cv$model[[m]]$score, function(s) mean(unlist(s), na.rm = TRUE))))
rownames(sc) <- c(lf_dsgm = "DSGM", lf_amoah = "Empirical MBG")[rownames(sc)]
cat("\n=== Average scores over the test sets (Table 7) ===\n"); print(round(sc, 3))

## Figure 10: AnPIT curves by diagnostic
avg_curve <- function(curves, model, diag) {
  curves <- Filter(function(z) length(z) > 0 && !all(is.na(z)), curves)
  if (length(curves) == 0) return(NULL)
  v <- rowMeans(do.call(cbind, curves), na.rm = TRUE)
  data.frame(u = seq(0, 1, length.out = length(v)), value = v, model = model, diag = diag)
}
labs_mod <- c(lf_dsgm = "DSGM", lf_amoah = "Empirical MBG")
df <- do.call(rbind, lapply(names(labs_mod), function(m) rbind(
  avg_curve(cv$model[[m]]$AnPIT_gold, labs_mod[[m]], "MF"),
  avg_curve(cv$model[[m]]$AnPIT_alt,  labs_mod[[m]], "ICT"))))
df$diag  <- factor(df$diag,  levels = c("MF", "ICT"))
df$model <- factor(df$model, levels = c("DSGM", "Empirical MBG"))

p_anpit <- ggplot(df, aes(u, value, linetype = model)) +
  geom_line(colour = "black") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "red") +
  scale_linetype_manual(values = c("DSGM" = "solid", "Empirical MBG" = "dashed")) +
  facet_wrap(~ diag, nrow = 1) +
  labs(x = "u", y = "AnPIT(u)", linetype = "") +
  theme_minimal() + theme(legend.position = "bottom")
ggsave("figures/anpit_lf_by_diag.pdf", p_anpit, width = 10, height = 5)
ggsave("figures/anpit_lf_by_diag.png", p_anpit, width = 10, height = 5, dpi = 200)

# -----------------------------------------------------------------------------
# 5. Predictive surfaces (Figure 9)
#    Regular grid over the four countries, predicted in chunks keeping only the
#    predictive means. MF prevalence refers to the reference protocol, v = 1.
# -----------------------------------------------------------------------------
if (make_maps && !file.exists(f_map)) {
  countries <- rnaturalearth::ne_countries(country = c("Benin", "Burkina Faso", "Ghana", "Togo"),
                                           scale = "medium", returnclass = "sf")
  region    <- st_union(st_transform(st_make_valid(countries), crs_km))
  grid_pred <- st_sf(geometry = st_centroid(st_make_grid(region, cellsize = grid_km)))
  grid_pred <- grid_pred[lengths(st_intersects(grid_pred, region)) > 0, ]
  cat("\nPrediction grid:", nrow(grid_pred), "points\n")

  chunks <- split(seq_len(nrow(grid_pred)), ceiling(seq_len(nrow(grid_pred)) / map_chunk))
  map_df <- do.call(rbind, lapply(seq_along(chunks), function(j) {
    message("  chunk ", j, " of ", length(chunks))
    pr_j <- pred_over_grid(fit_dsgm, grid_pred = grid_pred[chunks[[j]], ],
                           control_sim = set_control_sim(n_sim = n_sim_map, burnin = 200, thin = 1),
                           messages = FALSE)
    tg_j <- pred_target_grid(pr_j, v_ref = 1)
    out <- data.frame(st_coordinates(tg_j$grid_pred),
                      mf   = tg_j$target$mf_prevalence$mean,
                      ict  = tg_j$target$antigen_prevalence$mean,
                      worm = tg_j$target$worm_burden$mean)
    rm(pr_j, tg_j); invisible(gc())
    out
  }))
  map_df$diff <- map_df$ict - map_df$mf
  saveRDS(map_df, f_map)
  print(summary(map_df[, c("mf", "ict", "diff", "worm")]))
}
