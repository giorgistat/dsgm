# =============================================================================
# FIGURE 6 (SECTION 4.3): INTENSITY-PREVALENCE CURVES IMPLIED BY THE DSGM
#
#   Curve traced by (alpha * E[mated females], P(Y > 0)) as the mean female
#   burden mu varies, under polygamous mating, constant omega and nu -> Inf,
#   with v_ref = 1 so that alpha_ref = alpha. No data needed.
# =============================================================================
library(ggplot2)

p_f <- 0.5
mu  <- exp(seq(log(1e-3), log(1e4), length.out = 800))

mated_mean <- function(mu, omega) {
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  mu * (1 - eta^(-(omega + 1)))
}
prev <- function(mu, omega, alpha) {
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  1 - eta^(-omega) - (omega / (omega + mu * (1 - exp(-alpha))))^omega +
    (omega / (omega + mu * (1 / p_f - exp(-alpha))))^omega
}

alphas <- c(0.5, 5, 50)
omegas <- c(0.05, 0.1, 0.5, 1, 5)
df <- do.call(rbind, lapply(seq_along(alphas), function(i)
  do.call(rbind, lapply(omegas, function(o)
    data.frame(intensity = alphas[i] * mated_mean(mu, o), prevalence = prev(mu, o, alphas[i]),
               panel = sprintf("(%s) alpha = %g", letters[i], alphas[i]),
               omega = factor(o, levels = omegas))))))
df <- df[df$intensity >= 0.01 & df$intensity <= 1e4, ]

g <- ggplot(df, aes(intensity, 100 * prevalence, colour = omega)) +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ panel) +
  scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE)) +
  scale_colour_viridis_d(end = 0.9, name = expression(omega)) +
  labs(x = "Mean intensity (eggs per unit of material, log scale)", y = "Prevalence (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/prev_intensity_curve.pdf", g, width = 10, height = 4.4, device = cairo_pdf)
ggsave("figures/prev_intensity_curve.png", g, width = 10, height = 4.4, dpi = 200)
