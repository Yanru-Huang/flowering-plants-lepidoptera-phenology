# Calculate latitudinal and longitudinal gradients in environmental sensitivity.
# Input files should contain grid-level environmental sensitivity coefficients.

suppressPackageStartupMessages({
  library(data.table)
  library(sandwich)
  library(lmtest)
})

# ----------------------------
# User settings
# ----------------------------
# Example inputs can be ridge or partial-correlation grid-level coefficient tables.
plant_sensitivity_file <- ".../grid_ridge_coefficients.csv"
insect_sensitivity_file <- ".../grid_ridge_coefficientscsv"

out_dir <- ".../environmental_sensitivity_gradients"
outfile <- file.path(out_dir, "environmental_sensitivity_gradients.csv")

GROUP_ORDER <- c("Plant", "Insect")
RESPONSE_ORDER <- c("q10", "q50", "q90")
ENV_ORDER <- c("tg", "rr", "fg", "hu", "qq")

ENV_LABELS <- c(
  tg = "TEM",
  rr = "PRE",
  fg = "WIND",
  hu = "HU",
  qq = "RAD"
)

MIN_N_GRIDS <- 10

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# Helper functions
# ----------------------------
p_to_stars <- function(p) {
  fifelse(
    is.na(p), "",
    fifelse(
      p < 0.001, "***",
      fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", ""))
    )
  )
}

parse_grid_coordinates <- function(dt) {
  if (all(c("lat_bin", "lon_bin") %in% names(dt))) {
    dt[, lat_bin := as.numeric(lat_bin)]
    dt[, lon_bin := as.numeric(lon_bin)]
    return(dt)
  }

  if (!"gridid" %in% names(dt)) {
    stop("Input must contain either lat_bin/lon_bin columns or a gridid column.")
  }

  coords <- tstrsplit(as.character(dt$gridid), "_", fixed = TRUE)
  if (length(coords) < 2) {
    stop("gridid must be formatted as 'lat_lon' if lat_bin/lon_bin are absent.")
  }

  dt[, lat_bin := as.numeric(coords[[1]])]
  dt[, lon_bin := as.numeric(coords[[2]])]
  dt
}

standardize_sensitivity_file <- function(path, group_label) {
  dt <- fread(path)
  setnames(dt, names(dt), tolower(names(dt)))

  if (!"estimate" %in% names(dt)) {
    stop(path, " must contain an estimate column.")
  }

  required_cols <- c("gridid", "response", "env", "estimate")
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0) {
    stop(path, " missing columns: ", paste(missing_cols, collapse = ", "))
  }

  dt <- parse_grid_coordinates(dt)
  dt[, group := group_label]
  dt[, gridid := as.character(gridid)]
  dt[, response := tolower(trimws(as.character(response)))]
  dt[, env := tolower(trimws(as.character(env)))]
  dt[, estimate := as.numeric(estimate)]
  dt <- dt[
    response %in% RESPONSE_ORDER &
      env %in% ENV_ORDER &
      is.finite(estimate) &
      is.finite(lat_bin) &
      is.finite(lon_bin)
  ]
  dt
}

fit_gradient_one_group <- function(dt, group_label, response_name, env_name) {
  d <- dt[group == group_label & response == response_name & env == env_name]
  if (nrow(d) < MIN_N_GRIDS) return(NULL)

  model <- lm(estimate ~ lat_bin + lon_bin, data = d)
  robust_vcov <- sandwich::vcovHC(model, type = "HC3")
  coef_table <- lmtest::coeftest(model, vcov. = robust_vcov)

  beta_lat <- coef_table["lat_bin", "Estimate"]
  se_lat <- coef_table["lat_bin", "Std. Error"]
  p_lat <- coef_table["lat_bin", "Pr(>|t|)"]

  beta_lon <- coef_table["lon_bin", "Estimate"]
  se_lon <- coef_table["lon_bin", "Std. Error"]
  p_lon <- coef_table["lon_bin", "Pr(>|t|)"]

  data.table(
    group = group_label,
    response = response_name,
    response_label = toupper(response_name),
    env = env_name,
    env_label = ENV_LABELS[env_name],
    n_grids = nrow(d),
    beta_lat = as.numeric(beta_lat),
    ci_lat_low = as.numeric(beta_lat - 1.96 * se_lat),
    ci_lat_high = as.numeric(beta_lat + 1.96 * se_lat),
    p_lat = as.numeric(p_lat),
    beta_lon = as.numeric(beta_lon),
    ci_lon_low = as.numeric(beta_lon - 1.96 * se_lon),
    ci_lon_high = as.numeric(beta_lon + 1.96 * se_lon),
    p_lon = as.numeric(p_lon)
  )
}

# ----------------------------
# Calculate gradients
# ----------------------------
plant_dt <- standardize_sensitivity_file(plant_sensitivity_file, "Plant")
insect_dt <- standardize_sensitivity_file(insect_sensitivity_file, "Insect")
sensitivity_dt <- rbindlist(list(plant_dt, insect_dt), fill = TRUE)

gradient_results <- list()
for (group_label in GROUP_ORDER) {
  for (response_name in RESPONSE_ORDER) {
    for (env_name in ENV_ORDER) {
      result <- fit_gradient_one_group(
        sensitivity_dt,
        group_label,
        response_name,
        env_name
      )
      if (!is.null(result)) gradient_results[[length(gradient_results) + 1]] <- result
    }
  }
}

wide_results <- rbindlist(gradient_results, fill = TRUE)
if (nrow(wide_results) == 0) stop("No environmental-sensitivity gradients were estimated.")

wide_results[, p_lat_BH := p.adjust(p_lat, method = "BH"), by = group]
wide_results[, p_lon_BH := p.adjust(p_lon, method = "BH"), by = group]
wide_results[, stars_lat := p_to_stars(p_lat)]
wide_results[, stars_lon := p_to_stars(p_lon)]

long_lat <- wide_results[, .(
  group, predictor = "Latitude", response, response_label, env, env_label, n_grids,
  beta = beta_lat, ci_low = ci_lat_low, ci_high = ci_lat_high,
  p = p_lat, p_adj_BH = p_lat_BH, stars = stars_lat
)]

long_lon <- wide_results[, .(
  group, predictor = "Longitude", response, response_label, env, env_label, n_grids,
  beta = beta_lon, ci_low = ci_lon_low, ci_high = ci_lon_high,
  p = p_lon, p_adj_BH = p_lon_BH, stars = stars_lon
)]

long_results <- rbindlist(list(long_lon, long_lat), fill = TRUE)
long_results[, beta_label := fifelse(is.na(beta), "NA", sprintf("%.2f", beta))]
long_results[, beta_star_label := fifelse(stars == "", beta_label, paste0(beta_label, stars))]

long_results[, group := factor(group, levels = GROUP_ORDER)]
long_results[, predictor := factor(predictor, levels = c("Longitude", "Latitude"))]
long_results[, response := factor(response, levels = RESPONSE_ORDER)]
long_results[, env := factor(env, levels = ENV_ORDER)]
setorder(long_results, group, predictor, env, response)

fwrite(long_results, outfile)

cat("DONE\n")
cat("Gradient output: ", outfile, "\n", sep = "")
