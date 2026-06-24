# Estimate latitudinal and longitudinal gradients in grid-scale phenological trends.
# Input files are the grid-level outputs from 02_analyse_phenological_trends.R.

suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(lmtest)
})

# ----------------------------
# User settings
# ----------------------------
plant_grid_trends <- ".../plant_grid_trend_gridscale.csv"
insect_grid_trends <- ".../insect1_grid_trend.csv"

outdir <- ".../latlon_gradient"
outfile <- file.path(outdir, "latlon_gradient_by_metric.csv")

METRICS <- c("q10", "q50", "q90", "width")
MIN_N_GRIDS <- 10

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# Helper functions
# ----------------------------
fit_latlon_gradient <- function(df, dataset_label) {
  df <- as.data.table(df)
  names(df) <- tolower(names(df))

  required_cols <- c("metric", "grid_slope_days_per_year", "lat_bin", "lon_bin")
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(dataset_label, " missing columns: ", paste(missing_cols, collapse = ", "))
  }

  df[, metric := tolower(metric)]
  df[, grid_slope_days_per_year := as.numeric(grid_slope_days_per_year)]
  df[, lat_bin := as.numeric(lat_bin)]
  df[, lon_bin := as.numeric(lon_bin)]

  df <- df[
    is.finite(grid_slope_days_per_year) &
      is.finite(lat_bin) &
      is.finite(lon_bin)
  ]

  results <- list()

  for (metric_name in METRICS) {
    d_metric <- df[metric == metric_name]
    if (nrow(d_metric) < MIN_N_GRIDS) next

    model <- lm(grid_slope_days_per_year ~ lat_bin + lon_bin, data = d_metric)

    # HC3 standard errors reduce sensitivity to heteroscedasticity across grids.
    robust_vcov <- sandwich::vcovHC(model, type = "HC3")
    coef_table <- lmtest::coeftest(model, vcov. = robust_vcov)

    beta_lat <- coef_table["lat_bin", "Estimate"]
    se_lat <- coef_table["lat_bin", "Std. Error"]
    p_lat <- coef_table["lat_bin", "Pr(>|t|)"]

    beta_lon <- coef_table["lon_bin", "Estimate"]
    se_lon <- coef_table["lon_bin", "Std. Error"]
    p_lon <- coef_table["lon_bin", "Pr(>|t|)"]

    results[[metric_name]] <- data.table(
      dataset = dataset_label,
      metric = metric_name,
      n_grids = nrow(d_metric),
      beta_lat = beta_lat,
      ci_lat_low = beta_lat - 1.96 * se_lat,
      ci_lat_high = beta_lat + 1.96 * se_lat,
      p_lat = p_lat,
      beta_lon = beta_lon,
      ci_lon_low = beta_lon - 1.96 * se_lon,
      ci_lon_high = beta_lon + 1.96 * se_lon,
      p_lon = p_lon
    )
  }

  rbindlist(results, fill = TRUE)
}

# ----------------------------
# Run
# ----------------------------
plant_results <- fit_latlon_gradient(fread(plant_grid_trends), "plant")
insect_results <- fit_latlon_gradient(fread(insect_grid_trends), "insect")

all_results <- rbindlist(list(plant_results, insect_results), fill = TRUE)
all_results[, p_lat_BH := p.adjust(p_lat, method = "BH"), by = dataset]
all_results[, p_lon_BH := p.adjust(p_lon, method = "BH"), by = dataset]

fwrite(all_results, outfile)

cat("DONE\n")
cat("Spatial-gradient output: ", outfile, "\n", sep = "")
