# =============================================================================
# SECTION 4: DOES AGGREGATION VARY WITH THE LEVEL OF INFECTION?
#
#   Exploratory check, not shown in the paper. A negative binomial is fitted
#   to the raw egg counts of each survey (location x year), and the log of its
#   shape parameter is regressed on the log of the mean EPG. A positive slope
#   supports density-dependent aggregation, omega = omega0 mu^xi, which is
#   used in the DSGM fit (02_fit_dsgm.R).
# =============================================================================
rm(list = ls())
library(MASS)
source("scripts/hookworm/_data.R")

min_pos <- 5           # minimum number of positives per survey

sth_df  <- st_drop_geometry(sth)
surveys <- split(sth_df, list(sth_df$x, sth_df$y, sth_df$year), drop = TRUE)

## Surveys with at least min_pos positives and two zeros, so that the shape
## parameter can be estimated
results <- lapply(surveys, function(g) {
  y <- g$raw
  if (length(y) < 10 || sum(y > 0) < min_pos || sum(y == 0) < 2) return(NULL)
  fit <- tryCatch(suppressWarnings(fitdistr(y, "negative binomial")),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  data.frame(n = length(y), mean_epg = v_kk * mean(y), prev = mean(y > 0),
             omega = unname(fit$estimate["size"]))
})
results_df <- do.call(rbind, Filter(Negate(is.null), results))
message(sprintf("%d of %d surveys with at least %d positives and a negative binomial fit",
                nrow(results_df), length(surveys), min_pos))

fit_lm <- lm(log(omega) ~ log(mean_epg), data = results_df)
print(summary(fit_lm)$coefficients)

pdf("figures/agg_vs_mean.pdf", width = 6, height = 6)
plot(log(results_df$mean_epg), log(results_df$omega),
     xlab = "Mean eggs per gram (log scale)",
     ylab = "Aggregation parameter (log scale)",
     pch = 20, cex = sqrt(results_df$n) / max(sqrt(results_df$n)) * 2)
abline(fit_lm, col = "red")
dev.off()
