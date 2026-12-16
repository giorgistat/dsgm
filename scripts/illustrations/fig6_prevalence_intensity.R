## =====================================================================
## Figure 6 (Section 4.3): intensity-prevalence relationship, with
## polygamous mating and nu -> infinity. No data needed.
##
## Mean intensity on the standardised scale: alpha * mu_tilde
## Prevalence under the reference protocol: pi(mu; omega, alpha_ref, Inf)
##
## Output: figures/prev_intensity_curve.pdf
## =====================================================================

library(ggplot2)

## ---- Model quantities -------------------------------------------------

## Mean number of mated females, mu * {1 - eta^-(omega + 1)}
mean_mated <- function(mu, omega, p_f = 0.5) {
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  mu * (1 - eta^(-(omega + 1)))
}

## Prevalence of a positive count, nu -> Inf
prev_count <- function(mu, omega, alpha_ref, p_f = 0.5) {
  eta <- 1 + (1 - p_f) * mu / (p_f * omega)
  1 - eta^(-omega) -
    (omega / (omega + mu * (1 - exp(-alpha_ref))))^omega +
    (omega / (omega + mu * (1 / p_f - exp(-alpha_ref))))^omega
}

## ---- Settings ------------------------------------------------------------

p_f            <- 0.5
v_ref          <- 1                  # standardisation factor of the reference
                                     # protocol; alpha = v_ref * alpha_ref
alpha_ref_vals <- c(0.1, 1, 10)      # one panel each
omega_vals     <- c(0.05, 0.1, 0.5, 1, 5)
mu_grid        <- 10^seq(-3, 7, length.out = 3000)

## ---- Build curves ---------------------------------------------------------

df <- do.call(rbind, lapply(alpha_ref_vals, function(a_ref) {
  do.call(rbind, lapply(omega_vals, function(om) {
    data.frame(
      intensity = v_ref * a_ref * mean_mated(mu_grid, om, p_f),
      prevalence = prev_count(mu_grid, om, a_ref, p_f),
      omega = factor(om, levels = omega_vals),
      panel = a_ref
    )
  }))
}))

panel_labels <- setNames(
  paste0("(", letters[seq_along(alpha_ref_vals)], ")~alpha[ref]==",
         alpha_ref_vals),
  alpha_ref_vals
)
df$panel <- factor(df$panel, levels = alpha_ref_vals, labels = panel_labels)

## ---- Plot --------------------------------------------------------------

p <- ggplot(df, aes(intensity, prevalence, colour = omega)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~ panel, nrow = 1, labeller = label_parsed) +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE, big.mark = ",")) +
  scale_colour_viridis_d(name = expression(omega), end = 0.9) +
  coord_cartesian(xlim = c(1e-2, 1e4), ylim = c(0, 1)) +
  labs(x = expression("Mean intensity," ~ alpha * tilde(mu)),
       y = "Prevalence") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        strip.background = element_blank())

## ---- Save ----------------------------------------------------------------

dir.create("figures", showWarnings = FALSE)
ggsave("figures/prev_intensity_curve.pdf", p, width = 10, height = 4.5)
ggsave("figures/prev_intensity_curve.png", p, width = 10, height = 4.5, dpi = 200)
