# =============================================================================
# SECTION 6.2, TABLE 4: OBSERVATION MODEL WITH AND WITHOUT MATING
#
#   Exploratory comparison, before the spatial fit, of the LF observation
#   model with and without polygamous mating, profiled over a grid of values
#   of the aggregation parameter omega (nu -> Inf, gamma = 0.97, p_f = 0.5).
#
#   S(x) is replaced by an independent random effect for each group of
#   locations g, log mu_g = beta0 + tau Z_g with Z_g ~ N(0, 1), integrated out
#   by Gauss-Hermite quadrature so that the log-likelihood is exact and
#   comparable across fits. A group is a location surveyed with both
#   diagnostics or, as a check, a cluster of locations within pool_km of each
#   other (single linkage) that contains both diagnostics.
#
#   For each omega, beta0, tau and alpha are estimated by maximum likelihood,
#   with several starting values for alpha because the likelihood is flat in
#   alpha once alpha is large.
# =============================================================================
rm(list = ls())
library(sf)

f_data     <- "data/sim/lf_sim.csv"
crs_km     <- "+proj=utm +zone=30 +datum=WGS84 +units=km +no_defs"
v_ref      <- 20            # reference blood volume (ul)
gamma_ict  <- 0.97
p_f        <- 0.5
pool_km    <- c(0, 5, 10)
omega_grid <- c(0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1, 2, 5, 10, Inf)
n_gh       <- 40            # quadrature nodes
log_alpha_bounds <- log(c(0.005, 15))   # 1 - exp(-15) = 1: the upper bound means alpha -> Inf
log_alpha_starts <- log(c(0.2, 1, 4))

# -----------------------------------------------------------------------------
# Data
# -----------------------------------------------------------------------------
lf <- read.csv(f_data)
lf <- st_transform(st_as_sf(lf, coords = c("longitude", "latitude"), crs = 4326), crs_km)
lf$is_mf  <- lf$Method_1 == "Parasitological"
lf$volfac <- ifelse(lf$is_mf, as.numeric(lf$Blood_volume) / v_ref, 1)
lf <- lf[!(lf$is_mf & !is.finite(lf$volfac)), ]

## Groups: identical coordinates for 0 km, single-linkage clusters otherwise
make_groups <- function(d) {
  xy  <- st_coordinates(lf)
  key <- paste(round(xy[, 1], 6), round(xy[, 2], 6))
  g <- if (d == 0) as.integer(factor(key)) else {
    u  <- !duplicated(key)
    cl <- cutree(hclust(dist(xy[u, ]), method = "single"), h = d)
    cl[match(key, key[u])]
  }
  both <- tapply(lf$is_mf, g, function(z) any(z) && any(!z))
  keep <- g %in% as.integer(names(both)[both])
  data.frame(g = g[keep], y = lf$Positive[keep], n = lf$Examined[keep],
             mf = lf$is_mf[keep], vf = lf$volfac[keep])
}

# -----------------------------------------------------------------------------
# Prevalences given the mean female burden mu (vector of quadrature values)
# -----------------------------------------------------------------------------
prev_mf <- function(mu, omega, a, mating) {
  q <- 1 - exp(-a)
  if (is.infinite(omega)) {
    p <- 1 - exp(-mu * q)
    if (mating) p <- (1 - exp(-mu * (1 - p_f) / p_f)) * p
    return(p)
  }
  if (!mating) return(1 - (omega / (omega + mu * q))^omega)
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  1 - eta^(-omega) - (omega / (omega + mu * q))^omega +
    (omega / (omega + mu * (1 / p_f - exp(-a))))^omega
}
prev_ict <- function(mu, omega) {
  if (is.infinite(omega)) return(gamma_ict * (1 - exp(-mu / p_f)))
  gamma_ict * (1 - (omega / (omega + mu / p_f))^omega)
}

## Gauss-Hermite rule for the standard normal (Golub-Welsch)
gh <- local({
  J <- matrix(0, n_gh, n_gh)
  b <- sqrt(seq_len(n_gh - 1))
  J[cbind(1:(n_gh - 1), 2:n_gh)] <- b
  J[cbind(2:n_gh, 1:(n_gh - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  list(z = e$values, logw = log(e$vectors[1, ]^2))
})

loglik <- function(th, omega, mating, d) {
  mu <- exp(pmin(th[1] + exp(th[2]) * gh$z, 30)) # mean female burden at each node
  alpha <- exp(th[3])
  ll <- 0
  for (grp in split(d, d$g)) {
    lj <- gh$logw
    for (s in seq_len(nrow(grp))) {
      p <- if (grp$mf[s]) prev_mf(mu, omega, alpha * grp$vf[s], mating) else prev_ict(mu, omega)
      p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
      lj <- lj + dbinom(grp$y[s], grp$n[s], p, log = TRUE)
    }
    m  <- max(lj)
    ll <- ll + m + log(sum(exp(lj - m)))
  }
  ll
}

fit_one <- function(omega, mating, d) {
  ## all combinations of starting values; a failed start is skipped
  starts <- expand.grid(b = c(-3, -1, 1), lt = log(c(0.5, 2)), la = log_alpha_starts)
  fits <- lapply(seq_len(nrow(starts)), function(k) {
    o <- try(nlminb(unlist(starts[k, ]), function(th) {
      v <- -loglik(th, omega, mating, d); if (is.finite(v)) v else 1e10 },
      lower = c(-10, log(0.05), log_alpha_bounds[1]),
      upper = c( 10, log(5),    log_alpha_bounds[2])), silent = TRUE)
    if (inherits(o, "try-error")) NULL else o
  })
  fits <- Filter(Negate(is.null), fits)
  o <- fits[[which.min(sapply(fits, `[[`, "objective"))]]
  o$par <- unname(o$par)
  c(omega = omega, loglik = -o$objective, beta0 = o$par[1], tau2 = exp(2 * o$par[2]),
    alpha = exp(o$par[3]), alpha_at_bound = o$par[3] > log_alpha_bounds[2] - 1e-3)
}

profile <- function(mating, d)
  as.data.frame(do.call(rbind, lapply(omega_grid, fit_one, mating = mating, d = d)),
                row.names = FALSE)

# -----------------------------------------------------------------------------
# Profiles and Table 4
# -----------------------------------------------------------------------------
res <- list(); tab <- NULL
for (km in pool_km) {
  d <- make_groups(km)
  n_g <- length(unique(d$g))
  if (n_g == 0) { message("No groups with both diagnostics at ", km, " km"); next }
  message(sprintf("Pooling %g km: %d groups, %d surveys", km, n_g, nrow(d)))
  pm <- profile(TRUE, d); pn <- profile(FALSE, d)
  res[[paste0(km, "km")]] <- list(profile = pm, profile_no_mating = pn)
  tab <- rbind(tab, data.frame(
    pooling_km        = km,
    groups            = n_g,
    omega_hat_mating  = pm$omega[which.max(pm$loglik)],
    omega_hat_none    = pn$omega[which.max(pn$loglik)],
    gain_without      = round(max(pn$loglik) - max(pm$loglik), 1),
    loss_at_infinity  = round(max(pn$loglik) - pn$loglik[is.infinite(pn$omega)], 1)))
}
dir.create("output", showWarnings = FALSE)
saveRDS(res, "output/lf_mating_profile.rds")
cat("\n=== Table 4 ===\n"); print(tab, row.names = FALSE)
