# =============================================================================
# FIGURE 7: DSGM AND DAST PREDICTIONS FOR THE FOUR INTENSITY CLASSES
#
#   Rows of pairs: any / light / moderate / heavy intensity. Each DSGM/DAST
#   pair shares a colour scale. Reads the predictive means written by
#   04_predict.R. If the DAST predictions are missing, only the DSGM maps
#   are drawn.
#
#   The outline drawn over the maps is that of the simulated study area. For
#   the real data, set f_border to a file of county boundaries.
# =============================================================================
rm(list = ls())
library(sf)
library(terra)
library(ggplot2)
library(patchwork)
library(RColorBrewer)

f_border   <- "data/sim/ken_study_area.gpkg"
classes    <- c("any", "light", "moderate", "heavy")
labels     <- c(any = "any intensity", light = "light intensity",
                moderate = "moderate intensity", heavy = "heavy intensity")
bar_x_frac <- 0.04     # scale bar inset, as a fraction of the map extent
bar_y_frac <- 0.05

# =============================================================================
# 1. PREDICTED MEANS
# =============================================================================
grid_pred <- readRDS("data/sim/ken_grid_pred.rds")
grid_xy   <- st_coordinates(grid_pred)
crs_map   <- st_crs(grid_pred)

mean_dsgm <- readRDS("output/pred_classes_dsgm_means.rds")
has_dast  <- file.exists("output/pred_classes_dast_means.rds")
if (has_dast) {
  mean_dast <- readRDS("output/pred_classes_dast_means.rds")
  has_dast  <- !all(is.na(mean_dast))
}
if (!has_dast) message("DAST predictions not found: drawing the DSGM maps only")

make_df <- function(vals) {
  r  <- rast(cbind(grid_xy, vals), type = "xyz", crs = crs_map$wkt)
  df <- as.data.frame(r, xy = TRUE)
  names(df)[3] <- "prevalence"
  df$prevalence <- 100 * df$prevalence
  df
}

# =============================================================================
# 2. MAP FURNITURE: border, scale bar and north arrow
#    Drawn with geom_path and annotate, so that geom_raster keeps the only
#    fill scale and coord_equal can be used.
# =============================================================================
unit_km <- switch(crs_map$units, "m" = 1000, "km" = 1,
                  stop("Unexpected CRS units: ", crs_map$units, call. = FALSE))

bord    <- st_transform(st_read(f_border, quiet = TRUE), crs_map)
bord_cs <- st_coordinates(st_cast(st_geometry(bord), "MULTILINESTRING"))
bord_df <- data.frame(x = bord_cs[, "X"], y = bord_cs[, "Y"],
                      grp = interaction(bord_cs[, "L1"], bord_cs[, "L2"], drop = TRUE))

bb <- c(xmin = min(grid_xy[, 1]), xmax = max(grid_xy[, 1]),
        ymin = min(grid_xy[, 2]), ymax = max(grid_xy[, 2]))
w  <- unname(bb["xmax"] - bb["xmin"])
h  <- unname(bb["ymax"] - bb["ymin"])
cand   <- c(10, 25, 50, 100, 150, 200, 250, 500)
bar_km <- if (any(cand * unit_km <= 0.25 * w)) max(cand[cand * unit_km <= 0.25 * w]) else cand[1]
bar_len <- bar_km * unit_km

border_layer <- function()
  geom_path(data = bord_df, aes(x, y, group = grp), inherit.aes = FALSE,
            colour = "grey20", linewidth = 0.35)

scale_bar <- function() {
  x0 <- unname(bb["xmin"]) + bar_x_frac * w
  y0 <- unname(bb["ymin"]) + bar_y_frac * h
  th <- 0.012 * h
  list(
    annotate("rect", xmin = x0 - 0.012 * w, xmax = x0 + bar_len + 0.012 * w,
             ymin = y0 - 0.022 * h, ymax = y0 + 3.4 * th, fill = "white", alpha = 0.75, colour = NA),
    annotate("rect", xmin = x0, xmax = x0 + bar_len / 2, ymin = y0, ymax = y0 + th,
             fill = "grey15", colour = "grey15", linewidth = 0.25),
    annotate("rect", xmin = x0 + bar_len / 2, xmax = x0 + bar_len, ymin = y0, ymax = y0 + th,
             fill = "white", colour = "grey15", linewidth = 0.25),
    annotate("text", x = x0 + bar_len / 2, y = y0 + 2.1 * th,
             label = paste(bar_km, "km"), size = 3, colour = "grey15"))
}

north_arrow <- function() {
  xc <- unname(bb["xmax"]) - 0.08 * w
  yb <- unname(bb["ymax"]) - 0.19 * h
  list(
    annotate("rect", xmin = xc - 0.045 * w, xmax = xc + 0.045 * w,
             ymin = yb - 0.025 * h, ymax = yb + 0.175 * h, fill = "white", alpha = 0.75, colour = NA),
    annotate("polygon", x = xc + c(-0.02 * w, 0.02 * w, 0), y = yb + c(0, 0, 0.085 * h),
             fill = "grey15", colour = "grey15"),
    annotate("text", x = xc, y = yb + 0.13 * h, label = "N", size = 3.4,
             fontface = "bold", colour = "grey15"))
}

# =============================================================================
# 3. PANELS
# =============================================================================
theme_map <- theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(), legend.position = "right",
        axis.text = element_blank(), axis.ticks = element_blank(),
        plot.title = element_text(size = 13, hjust = 0.5, margin = margin(b = 3)),
        plot.margin = margin(2, 1, 2, 1),
        legend.title = element_text(size = 12), legend.text = element_text(size = 11))

make_panel <- function(df, title, zlim) {
  ggplot() +
    geom_raster(data = df, aes(x, y, fill = prevalence)) +
    scale_fill_gradientn(colours = brewer.pal(9, "YlOrRd"), limits = zlim,
                         name = "Prev. (%)", na.value = "transparent") +
    border_layer() + scale_bar() + north_arrow() +
    scale_x_continuous(expand = expansion(0)) +
    scale_y_continuous(expand = expansion(0)) +
    coord_equal(xlim = bb[c("xmin", "xmax")], ylim = bb[c("ymin", "ymax")]) +
    labs(title = title, x = NULL, y = NULL) + theme_map
}

## Each DSGM/DAST pair is its own unit with a shared, class-specific scale
pairs <- lapply(classes, function(o) {
  df_s <- make_df(mean_dsgm[, o])
  if (!has_dast)
    return(make_panel(df_s, paste0("DSGM, ", labels[[o]]), range(df_s$prevalence, na.rm = TRUE)))
  df_a <- make_df(mean_dast[, o])
  zlim <- range(c(df_s$prevalence, df_a$prevalence), na.rm = TRUE)
  pr <- (make_panel(df_s, paste0("DSGM, ", labels[[o]]), zlim) |
           make_panel(df_a, paste0("DAST, ", labels[[o]]), zlim)) +
    plot_layout(guides = "collect") & theme(legend.position = "right")
  wrap_elements(full = pr)
})
fig <- (pairs[[1]] | pairs[[2]]) / (pairs[[3]] | pairs[[4]])

# =============================================================================
# 4. SAVE, SIZED TO THE ASPECT RATIO OF THE STUDY AREA
# =============================================================================
data_asp   <- h / w
panel_w    <- 4
legend_w   <- 1
n_per_pair <- if (has_dast) 2 else 1
fig_width  <- 2 * (n_per_pair * panel_w + legend_w)
fig_height <- 2 * panel_w * data_asp + 0.6

ggsave("figures/dsgm_dast_comparison.png", fig, width = fig_width, height = fig_height, dpi = 300)
ggsave("figures/dsgm_dast_comparison.pdf", fig, width = fig_width, height = fig_height,
       device = cairo_pdf)
cat("Scale bar:", bar_km, "km\n")
