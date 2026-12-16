## =====================================================================
## Figure 4 (Section 4.1): functional relationship between MF and ICT
## prevalence under the joint diagnostic model, with polygamous mating
## and nu -> infinity. No data needed.
##
## Output: figures/diagnostic_curves.pdf
## =====================================================================

library(ggplot2)
library(patchwork)

## ---- Model quantities -------------------------------------------------

## MF prevalence, P(Y > 0 | S), polygamous mating, nu -> Inf.
## omega = Inf gives the Poisson limit.
prev_mf <- function(mu, omega, alpha, p_f = 0.5) {
  if (is.infinite(omega)) {
    return((1 - exp(-mu * (1 - p_f) / p_f)) *
             (1 - exp(-mu * (1 - exp(-alpha)))))
  }
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  1 - eta^(-omega) -
    (omega / (omega + mu * (1 - exp(-alpha))))^omega +
    (omega / (omega + mu * (1 / p_f - exp(-alpha))))^omega
}

## Antigen (ICT) prevalence, gamma * P(W* >= 1 | S).
prev_ict <- function(mu, omega, gamma, p_f = 0.5) {
  if (is.infinite(omega)) {
    return(gamma * (1 - exp(-mu / p_f)))
  }
  gamma * (1 - (omega / (omega + mu / p_f))^omega)
}

## ---- Settings (as in the figure caption) ------------------------------

gamma      <- 0.97                  # ICT sensitivity
mu_max     <- 1e40                  # largest mean female burden used to trace
                                    # the curves. Under strong aggregation
                                    # (small omega) prevalence approaches its
                                    # limit only at very large mean burdens, so
                                    # a wide grid is needed for every curve to
                                    # reach the top right corner.
p_f        <- 0.5                   # probability that a worm is female
alpha_vals <- c(0.05, 0.1, 0.5, 2)  # panel (a), omega fixed
omega_a    <- 0.5
omega_vals <- c(0.1, 0.5, 2, Inf)   # panel (b), alpha fixed
alpha_b    <- 0.1

## Trace the curve (MF prevalence, ICT prevalence) by varying mu
trace_curve <- function(omega, alpha, gamma, p_f = 0.5,
                        mu = 10^seq(-4, log10(mu_max), length.out = 4000)) {
  data.frame(mu    = mu,
             p_mf  = prev_mf(mu, omega, alpha, p_f),
             p_ict = prev_ict(mu, omega, gamma, p_f))
}

## ---- Panel (a): effect of alpha ----------------------------------------

df_a <- do.call(rbind, lapply(alpha_vals, function(a) {
  d <- trace_curve(omega = omega_a, alpha = a, gamma = gamma, p_f = p_f)
  d$group <- factor(a, levels = alpha_vals)
  d
}))

p_a <- ggplot(df_a, aes(p_mf, p_ict, colour = group)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              colour = "grey50") +
  geom_line(linewidth = 0.8) +
  scale_colour_viridis_d(name = expression(alpha[i]), end = 0.9) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(x = "MF prevalence", y = "ICT prevalence",
       title = bquote("(a)" ~ omega == .(omega_a))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

## ---- Panel (b): effect of omega ----------------------------------------

omega_lab <- ifelse(is.infinite(omega_vals), "Inf", as.character(omega_vals))

df_b <- do.call(rbind, lapply(seq_along(omega_vals), function(k) {
  d <- trace_curve(omega = omega_vals[k], alpha = alpha_b,
                   gamma = gamma, p_f = p_f)
  d$group <- factor(omega_lab[k], levels = omega_lab)
  d
}))

p_b <- ggplot(df_b, aes(p_mf, p_ict, colour = group)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              colour = "grey50") +
  geom_line(linewidth = 0.8) +
  scale_colour_viridis_d(name = expression(omega), end = 0.9,
                         labels = c(head(omega_lab, -1),
                                    expression(infinity))) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  labs(x = "MF prevalence", y = "ICT prevalence",
       title = bquote("(b)" ~ alpha[i] == .(alpha_b))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom")

## ---- Save ----------------------------------------------------------------

dir.create("figures", showWarnings = FALSE)
ggsave("figures/diagnostic_curves.pdf", p_a + p_b, width = 9, height = 5)
ggsave("figures/diagnostic_curves.png", p_a + p_b, width = 9, height = 5, dpi = 200)

## ---- Optional Monte Carlo check of the closed forms ----------------------
## Set run_check <- TRUE to compare the closed forms with simulation from
## the hierarchy: Lambda ~ Gamma, W, M ~ Poisson, mating, Poisson detection.

run_check <- FALSE
if (run_check) {
  set.seed(1)
  check_one <- function(mu, omega, alpha, gamma, p_f = 0.5, n = 1e6) {
    Lambda <- rgamma(n, shape = omega, rate = omega / mu)
    W <- rpois(n, Lambda)
    M <- rpois(n, Lambda * (1 - p_f) / p_f)
    W_tilde <- W * (M >= 1)
    Y <- rpois(n, alpha * W_tilde)
    ict <- rbinom(n, 1, gamma * ((W + M) >= 1))
    c(mf_sim = mean(Y > 0), mf_exact = prev_mf(mu, omega, alpha, p_f),
      ict_sim = mean(ict), ict_exact = prev_ict(mu, omega, gamma, p_f))
  }
  print(round(rbind(check_one(0.5, 0.5, 0.1, gamma),
                    check_one(3,   0.5, 2,   gamma),
                    check_one(1,   2,   0.1, gamma)), 4))
}
