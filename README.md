# Phenological divergence between flowering plants and Lepidoptera

R scripts for the analysis of flowering-plant and flower-visiting Lepidoptera phenology across Europe from 2000 to 2024. The workflow extracts grid-scale phenological metrics from occurrence records, estimates temporal trends, and analyses environmental sensitivity using gridded climate data.

The scripts were written for the manuscript:

> Phenological divergence between flowering plants and flower-visiting Lepidoptera under climate change across Europe

## Data

Occurrence records were obtained from GBIF for flowering angiosperms and adult Lepidoptera. Climate variables were derived from E-OBS and aggregated to 1 x 1 degree grid cells.


Main variables used in the environmental analyses:

- `tg`: mean air temperature
- `rr`: precipitation
- `fg`: mean wind speed
- `hu`: relative humidity
- `qq`: solar radiation

## Scripts

1. `01_extract_grid_based_phenological_metrics.R`
   Extracts Q10, Q50, Q90 and activity-window width for each species x grid cell x year.

2. `02_analyse_phenological_trends.R`
   Estimates continental- and grid-scale phenological trends using linear mixed-effects models.

3. `03_analyse_spatial_gradients.R`
   Tests latitudinal and longitudinal gradients in grid-scale phenological trends.

4. `04_analyse_environmental_sensitivity_ridge.R`
   Estimates grid-level environmental sensitivity with ridge regression.

5. `05_analyse_environmental_sensitivity_partial_correlation.R`
   Runs partial-correlation analyses as a complementary sensitivity analysis.

6. `06_calculate_environmental_sensitivity_gradients.R`
   Calculates spatial gradients in environmental sensitivity coefficients.

## Requirements

The scripts require R and the following packages:

- `data.table`
- `lme4`
- `lmerTest`
- `glmnet`
- `sandwich`
- `lmtest`


## Notes

The first script expects species-level CSV files with at least these columns:

- `decimalLatitude`
- `decimalLongitude`
- `year`
- `date`
- `doy`
- `species`

Phenological metrics are calculated within Europe (`32-72` degrees N, `-15-36` degrees E) for 2000-2024. Units with fewer than five records or fewer than three unique observation dates are excluded.

