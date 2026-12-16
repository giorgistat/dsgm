# =============================================================================
# SECTION 6.1, TABLE 2: DSGM FOR HOOKWORM EGG COUNTS
#
#   Polygamous mating, density-dependent aggregation omega = omega0 mu^xi,
#   negative binomial egg output (nu), exact likelihood, and MDA acting on
#   the worm burden. Penalties as in the paper:
#     delta      ~ Beta(66.88, 11.8)     (egg reduction rate of albendazole)
#     log(kappa) ~ N(log 5, 1)
#     log(nu)    ~ N(log 0.8, 0.5^2)     (Truscott et al., 2019)
#   alpha is estimated without a penalty.
#
#   Monte Carlo maximum likelihood is iterated n_iter times, each iteration
#   sampling S at the previous estimates. Each iteration is saved, so the
#   script can be stopped and resumed with i_start.
#
#   Package parameter names: k = omega0, omega1 = xi, rho = alpha,
#   alpha_W = delta, gamma_W = kappa.
# =============================================================================
rm(list = ls())
set.seed(12345)
source("scripts/hookworm/_data.R")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
nu_mean    <- log(0.8); nu_sd    <- 0.5
delta_a    <- 66.88;    delta_b  <- 11.8
kappa_mean <- log(5);   kappa_sd <- 1

n_iter <- 6            # MCML iterations
i_start <- 1           # > 1 resumes from output/fit_sth_dsgm_<i_start - 1>.rds
n_samp <- 2000         # Stan samples of S per iteration

## Starting values. Any reasonable values will do: the MCML iterations move
## away from them.
par_i <- list(beta = -2, k = 0.3, rho = 100, sigma2 = 2, phi = 20,
              alpha_W = 0.85, gamma_W = 5, omega1 = 0.5, nu = 0.8)

pen <- penalty_to_dsgm(make_penalty(
  alpha_a = delta_a, alpha_b = delta_b,
  gamma_type = "lognormal", gamma_mean = kappa_mean, gamma_sd = kappa_sd,
  nu_mean = nu_mean, nu_sd = nu_sd))

f_iter <- function(i) sprintf("output/fit_sth_dsgm_%d.rds", i)
if (i_start > 1) par_i <- readRDS(f_iter(i_start - 1))$model_params

# -----------------------------------------------------------------------------
# MCML iterations
# -----------------------------------------------------------------------------
for (i in i_start:(i_start + n_iter - 1)) {
  message(sprintf("\n===== DSGM: iteration %d of %d =====", i, i_start + n_iter - 1))
  fit_i <- dsgm(
    raw ~ gp(sf),
    data             = sth,
    std_factor       = v,
    time             = year,
    mda_times        = mda_times,
    int_mat          = intervention,
    penalty          = pen,
    intensity_family = "exact",
    mating           = TRUE,
    p_f              = 0.5,
    vary_k           = TRUE,
    egg_overdisp     = TRUE,
    par0             = par_i,
    n_samples        = n_samp,
    n_warmup         = 1000,
    n_chains         = 1,
    adapt_delta      = 0.9,
    messages         = TRUE
  )
  par_i <- fit_i$model_params
  saveRDS(fit_i, f_iter(i))
  print(round(unlist(par_i), 4))
}

saveRDS(fit_i, "output/fit_sth_dsgm.rds")      # final fit, used by later scripts
print(summary(fit_i))

## Trace of the estimates over the iterations, to check that they have settled
est <- sapply(i_start:(i_start + n_iter - 1), function(i)
  unlist(readRDS(f_iter(i))$model_params))
colnames(est) <- paste0("it", i_start:(i_start + n_iter - 1))
print(round(est, 3))
