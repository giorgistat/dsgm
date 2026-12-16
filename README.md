# Integrating transmission modelling principles into model-based geostatistics for the analysis of helminth infection data

Emanuele Giorgi, Claudio Fronterre and Peter J. Diggle

Code for the paper, run on simulated data. Website: <https://giorgistat.github.io/dsgm/>
Preprint: arXiv link to follow <!-- TODO: add the arXiv URL -->

## Paper and code

Run every script from the top folder of the repository. Fitted models go to `output/` and figures to `figures/`.

| Section | Result | Script (in `scripts/`) |
|---|---|---|
| 2 | Figures 1 and 2 | `fig1_fig2_motivating.R` |
| 4.1 | Figure 4 | `illustrations/fig4_diagnostic_curves.R` |
| 4.2 | Figure 5 | `illustrations/fig5_mda_prevalence.R` |
| 4.3 | Figure 6 | `illustrations/fig6_prevalence_intensity.R` |
| 4 | Aggregation against mean intensity (not in the paper) | `hookworm/01_aggregation_check.R` |
| 6.1 | Table 2 | `hookworm/02_fit_dsgm.R` |
| 6.1 | Table 3 | `hookworm/03_fit_dast.R` |
| 6.1 | Figure 7 | `hookworm/04_predict.R`, then `hookworm/06_fig7_maps.R` |
| 5.1, 6.1 | Figure 8 | `hookworm/05_cross_validation.R`, then `hookworm/07_fig8_calibration.R` |
| 6.2 | Table 4 | `lf/00_table4_mating_profile.R` |
| 6.2 | Tables 5, 6 and 7, Figure 10 | `lf/01_lf_analysis.R` |
| 6.2 | Figure 9 | `lf/02_fig9_maps.R` |

`hookworm/_data.R` prepares the hookworm data and MDA history and is sourced by the other hookworm scripts.

## Requirements

- R (>= 4.3) with [RiskMapNTDtest](https://github.com/giorgistat/RiskMapNTDtest): `remotes::install_github("giorgistat/RiskMapNTDtest")` (tested with commit 9f88e76)
- A Stan backend: [cmdstanr](https://mc-stan.org/cmdstanr/) (used if available) or rstan
- sf, terra, ggplot2, patchwork, dplyr, tidyr, scales, RColorBrewer, gridExtra, MASS, rnaturalearth and rnaturalearthdata

## Data

The survey data analysed in the paper cannot be shared. `data/sim/` holds data sets with the same structure, simulated by `scripts/00_simulate_data.R` from the models fitted in the paper (Tables 2 and 5). Locations are random points within the study regions, the MDA history is invented, and the samples are smaller than in the real data, so results will differ from those in the paper.

| File | Contents |
|---|---|
| `sth_ken_sim.csv` | One row per child: `school_id`, `longitude`, `latitude`, `surveydate` (dd/mm/yyyy), `age`, `hkepg` |
| `mda_coverage_sim.gpkg` | Treatment units with annual MDA coverage `cov13`, ..., `cov23` |
| `ken_grid_pred.rds` | 2.5 km prediction grid (sf points, UTM 36S) |
| `ken_study_area.gpkg` | Outline of the simulated study area |
| `lf_sim.csv` | One row per survey: `loc_id`, `longitude`, `latitude`, `Method_1`, `diagnostic` (`par` or `ser`), `Blood_volume` (ul, MF only), `Examined`, `Positive` |

Requests for access to the real data may be made to the corresponding author.

## Citation

```bibtex
@article{giorgi2026dsgm,
  author  = {Giorgi, Emanuele and Fronterre, Claudio and Diggle, Peter J.},
  title   = {Integrating transmission modelling principles into model-based
             geostatistics for the analysis of helminth infection data},
  journal = {arXiv preprint arXiv:XXXX.XXXXX},
  year    = {2026}
}
```

## Funding

Geostatistics for Global Health project, Gates Foundation (grant INV-095716).
