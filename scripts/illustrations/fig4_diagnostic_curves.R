# =============================================================================
# FIGURE 4 (SECTION 4.1): MF AGAINST ANTIGEN PREVALENCE IMPLIED BY THE DSGM
#
#   Curves traced by letting the mean female burden mu vary over (0, Inf),
#   under polygamous mating, a negative binomial burden and nu -> Inf:
#     MF prevalence      : 1 - eta^-omega - [omega / (omega + mu (1 - e^-alpha))]^omega
#                              + [omega / (omega + mu (1 / p_f - e^-alpha))]^omega
#     antigen prevalence : gamma {1 - [omega / (omega + mu / p_f)]^omega}
#   with eta = 1 + (1 - p_f) mu / (p_f omega). No data needed.
# =============================================================================
library(ggplot2)

p_f   <- 0.5
gamma <- 0.97                       # ICT sensitivity
mu    <- exp(seq(log(1e-4), log(1e7), length.out = 1000))

prev_mf <- function(mu, omega, alpha) {
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  1 - eta^(-omega) - (omega / (omega + mu * (1 - exp(-alpha))))^omega +
    (omega / (omega + mu * (1 / p_f - exp(-alpha))))^omega
}
prev_ag <- function(mu, omega) gamma * (1 - (omega / (omega + mu / p_f))^omega)

curves <- function(alpha, omega, panel, label)
  data.frame(mf = prev_mf(mu, omega, alpha), ag = prev_ag(mu, omega),
             panel = panel, value = label)

## (a) varying alpha with omega = 0.5; (b) varying omega with alpha = 0.1
alphas <- c(0.01, 0.1, 1, 10)
omegas <- c(0.1, 0.5, 2, 10)
df <- rbind(
  do.call(rbind, lapply(alphas, function(a)
    curves(a, 0.5, "(a) omega = 0.5", sprintf("alpha = %g", a)))),
  do.call(rbind, lapply(omegas, function(o)
    curves(0.1, o, "(b) alpha = 0.1", sprintf("omega = %g", o)))))
df$value <- factor(df$value, levels = unique(df$value))

g <- ggplot(df, aes(100 * mf, 100 * ag, colour = value)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40") +
  geom_line(linewidth = 0.9) +
  facet_wrap(~ panel) +
  scale_colour_manual(values = c("#d7e3f4", "#8fb3de", "#3b78c2", "#0b3d7a",
                                 "#f8d5b5", "#f0a25e", "#d4631c", "#8a3205"), name = NULL) +
  coord_equal(xlim = c(0, 100), ylim = c(0, 100)) +
  labs(x = "MF prevalence (%)", y = "ICT prevalence (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

dir.create("figures", showWarnings = FALSE)
ggsave("figures/diagnostic_curves.pdf", g, width = 9, height = 5.2, device = cairo_pdf)
ggsave("figures/diagnostic_curves.png", g, width = 9, height = 5.2, dpi = 200)
