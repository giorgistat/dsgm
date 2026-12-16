# =============================================================================
# HOOKWORM DATA AND MDA HISTORY (sourced by the other hookworm scripts)
#
#   sth          sf data frame, one row per child aged 5-14, in UTM
#   data_utm     EPSG code of the UTM zone
#   mda_data_sf  treatment units with the annual coverage columns
#   cov_columns  names of the coverage columns (cov13, ..., cov23)
#   mda_times    years of the MDA rounds
#   int_matrix() 0/1 matrix of MDA rounds received at a set of points
#
#   To use your own data, change the two file paths below. The csv needs the
#   columns longitude, latitude, hkepg, age and surveydate (dd/mm/yyyy).
# =============================================================================
library(sf)
library(RiskMapNTDtest)

f_sth <- "data/sim/sth_ken_sim.csv"
f_mda <- "data/sim/mda_coverage_sim.gpkg"

age_min <- 5;  age_max <- 14                  # school-age children
v_kk    <- 12                                 # duplicate Kato-Katz: EPG = 12 x raw count

sth <- read.csv(f_sth)
sth <- sth[complete.cases(sth[, c("longitude", "latitude", "hkepg")]), ]
n_all <- nrow(sth)
sth$age <- as.numeric(sth$age)
sth <- sth[!is.na(sth$age) & sth$age >= age_min & sth$age <= age_max, ]
message(sprintf("Age restriction %d-%d: kept %d of %d children (%.1f%%)",
                age_min, age_max, nrow(sth), n_all, 100 * nrow(sth) / n_all))

sth <- st_as_sf(sth, coords = c("longitude", "latitude"), crs = 4326)
data_utm <- suppressWarnings(propose_utm(sth))
sth <- st_transform(sth, crs = data_utm)
sth$year <- as.numeric(substr(sth$surveydate, 7, 10))
sth$x    <- st_coordinates(sth)[, 1]
sth$y    <- st_coordinates(sth)[, 2]
sth$v    <- v_kk
sth$raw  <- round(sth$hkepg / sth$v)          # raw egg counts across both smears

mda_data_sf <- st_transform(st_read(f_mda, quiet = TRUE), crs = data_utm)
cov_columns <- names(mda_data_sf)[grepl("^cov", names(mda_data_sf), ignore.case = TRUE)]
mda_times   <- sort(as.numeric(sub("cov", "", tolower(cov_columns)))) + 2000

## MDA rounds received at each point: a round counts if the coverage of the
## treatment unit containing the point is positive in that year
int_matrix <- function(pts) {
  unit <- vapply(st_intersects(pts, mda_data_sf), function(z) if (length(z)) z[1] else NA_integer_,
                 integer(1))
  cov  <- as.matrix(st_drop_geometry(mda_data_sf)[unit, cov_columns, drop = FALSE])
  out  <- ifelse(cov > 0, 1L, 0L)
  out[is.na(out)] <- 0L
  out
}

## Same matrix for every child, computed once per location
unique_coords <- unique(data.frame(x = sth$x, y = sth$y))
int_unique    <- int_matrix(st_as_sf(unique_coords, coords = c("x", "y"), crs = data_utm))
intervention  <- int_unique[match(paste(sth$x, sth$y), paste(unique_coords$x, unique_coords$y)), ,
                            drop = FALSE]

n_surv <- nrow(unique(data.frame(x = sth$x, y = sth$y, year = sth$year)))
message(sprintf("%d children, %d locations, %d surveys", nrow(sth), nrow(unique_coords), n_surv))

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
