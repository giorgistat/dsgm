# =============================================================================
# FIGURE 8: CALIBRATION OF THE HOOKWORM DSGM
#   (a) observed against predicted prevalence by held-out location,
#       coloured by test set
#   (b) AnPIT curve for the positive counts, averaged over the test sets
#   Reads the output of 05_cross_validation.R.
# =============================================================================
rm(list = ls())
library(RiskMapNTDtest)
library(ggplot2)

cv <- readRDS("output/cv_sth_dsgm.rds")

# -----------------------------------------------------------------------------
# (a) Prevalence. pos_cal holds, for each test set, the observed indicator
#     Y > 0, the predicted P(Y > 0) and a location identifier for each
#     held-out child.
# -----------------------------------------------------------------------------
pc <- cv$model[[1]]$pos_cal
loc_df <- do.call(rbind, lapply(seq_along(pc), function(i) {
  d <- data.frame(obs = pc[[i]]$obs_ind, pred = pc[[i]]$pred_prob, loc = pc[[i]]$loc_id)
  out <- aggregate(cbind(obs, pred) ~ loc, data = d, FUN = mean)
  out$test_set <- factor(i)
  out
}))

lim <- c(0, max(c(loc_df$obs, loc_df$pred)) * 1.05)
p_zero <- ggplot(loc_df, aes(pred, obs, colour = test_set)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "red") +
  geom_point(alpha = 0.8) +
  coord_cartesian(xlim = lim, ylim = lim) +
  labs(x = "Predicted hookworm prevalence", y = "Empirical hookworm prevalence",
       colour = "Test set") +
  theme_minimal() +
  theme(axis.title = element_text(size = 16), axis.text = element_text(size = 13))

ggsave("figures/hk_zero.pdf", p_zero, width = 7, height = 7)
ggsave("figures/hk_zero.png", p_zero, width = 7, height = 7, dpi = 200)

# -----------------------------------------------------------------------------
# (b) AnPIT for the positive counts
# -----------------------------------------------------------------------------
p_anpit <- plot_AnPIT(cv, mode = "average", which = "conditional") +
  ggtitle("") + xlab("u") + ylab("AnPIT(u)")

ggsave("figures/hk_anpit.pdf", p_anpit, width = 7, height = 7)
ggsave("figures/hk_anpit.png", p_anpit, width = 7, height = 7, dpi = 200)
