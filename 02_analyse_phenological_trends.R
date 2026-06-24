# Estimate continental- and grid-scale phenological trends from grid-level metrics.
# Model: metric ~ year + grid-level random slope + species random intercept.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
})

# ----------------------------
# User settings
# ----------------------------
infile <- ".../plant_phenometrics_grid1deg_2000_2024.csv"

out_global <- ".../plant_global_trend.csv"
out_grid <- ".../plant_grid_trend.csv"

YEAR_MIN <- 2000
YEAR_MAX <- 2024
METRICS <- c("q10", "q50", "q90", "width")

MIN_YEARS_PER_GRID <- 5
MIN_N_GRIDS <- 20

model_control <- lmerControl(
  optimizer = "bobyqa",
  optCtrl = list(maxfun = 2e5)
)

# ----------------------------
# Read and check data
# ----------------------------
df <- fread(infile)

required_cols <- c(
  "species", "gridID", "lat_bin", "lon_bin",
  "year", "q10", "q50", "q90", "width"
)
missing_cols <- setdiff(required_cols, names(df))
if (length(missing_cols) > 0) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}

df <- df[year >= YEAR_MIN & year <= YEAR_MAX]
df[, year_c := year - mean(year, na.rm = TRUE)]

if ("n_rec" %in% names(df)) {
  df[, w := pmax(as.numeric(n_rec), 1)]
} else {
  df[, w := 1]
}

keep_grids <- df[
  ,
  .(n_years = uniqueN(year)),
  by = gridID
][n_years >= MIN_YEARS_PER_GRID, gridID]

df0 <- df[gridID %in% keep_grids]

# ----------------------------
# Helper functions
# ----------------------------
get_confint <- function(fit) {
  ci <- tryCatch(
    confint(fit, parm = "year_c", method = "Wald"),
    error = function(e) c(NA_real_, NA_real_)
  )
  c(low = as.numeric(ci[1]), high = as.numeric(ci[2]))
}

extract_grid_trends <- function(fit, fixed_slope, fixed_slope_se, d0, metric) {
  random_effects <- ranef(fit, condVar = TRUE)

  slope_component <- NA_character_
  for (component_name in names(random_effects)) {
    if ("year_c" %in% colnames(random_effects[[component_name]])) {
      slope_component <- component_name
      break
    }
  }
  if (is.na(slope_component)) {
    stop("No random-slope component containing 'year_c' was found.")
  }

  grid_random_effects <- random_effects[[slope_component]]
  post_var <- attr(grid_random_effects, "postVar")
  slope_index <- match("year_c", colnames(grid_random_effects))

  random_slope_var <- post_var[slope_index, slope_index, ]
  grid_slope <- as.numeric(fixed_slope + grid_random_effects[["year_c"]])
  grid_se <- sqrt(as.numeric(fixed_slope_se^2) + as.numeric(random_slope_var))
  p_raw <- 2 * (1 - pnorm(abs(grid_slope / grid_se)))

  out <- data.table(
    metric = metric,
    gridID = rownames(grid_random_effects),
    grid_slope_days_per_year = grid_slope,
    p_raw = p_raw
  )

  out[unique(d0[, .(gridID, lat_bin, lon_bin)]), on = "gridID"]
}

fit_metric <- function(metric, d0) {
  d <- d0[is.finite(get(metric))]
  n_grids <- uniqueN(d$gridID)

  empty_global <- function(method) {
    data.table(
      metric = metric,
      method = method,
      global_slope_days_per_year = NA_real_,
      CI_low = NA_real_,
      CI_high = NA_real_,
      p_value = NA_real_,
      n_grids = n_grids,
      n_obs = nrow(d),
      year_min = if (nrow(d) > 0) min(d$year) else NA_integer_,
      year_max = if (nrow(d) > 0) max(d$year) else NA_integer_
    )
  }

  if (n_grids < MIN_N_GRIDS || nrow(d) == 0) {
    return(list(global = empty_global("SKIPPED_insufficient_grids"), grid = NULL))
  }

  formula <- as.formula(
    paste0(metric, " ~ year_c + (1 + year_c | gridID) + (1 | species)")
  )

  fit <- tryCatch(
    lmer(formula, data = d, REML = TRUE, weights = d$w, control = model_control),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    return(list(global = empty_global("FAILED"), grid = NULL))
  }

  coefs <- summary(fit)$coefficients
  slope <- as.numeric(coefs["year_c", "Estimate"])
  slope_se <- as.numeric(coefs["year_c", "Std. Error"])
  p_value <- as.numeric(coefs["year_c", "Pr(>|t|)"])
  ci <- get_confint(fit)

  global <- data.table(
    metric = metric,
    method = "LMM_grid_random_slope + species_random_intercept",
    global_slope_days_per_year = slope,
    CI_low = ci["low"],
    CI_high = ci["high"],
    p_value = p_value,
    n_grids = n_grids,
    n_obs = nrow(d),
    year_min = min(d$year),
    year_max = max(d$year)
  )

  grid <- extract_grid_trends(
    fit = fit,
    fixed_slope = slope,
    fixed_slope_se = slope_se,
    d0 = d0,
    metric = metric
  )

  list(global = global, grid = grid)
}

# ----------------------------
# Run models
# ----------------------------
global_results <- list()
grid_results <- list()

for (metric in METRICS) {
  message("Fitting metric: ", metric)
  result <- fit_metric(metric, df0)
  global_results[[metric]] <- result$global
  if (!is.null(result$grid)) grid_results[[metric]] <- result$grid
}

global_trend <- rbindlist(global_results, fill = TRUE)
grid_trend <- rbindlist(grid_results, fill = TRUE)

global_trend[, p_adj_BH := NA_real_]
valid_global_p <- which(is.finite(global_trend$p_value))
if (length(valid_global_p) > 0) {
  global_trend$p_adj_BH[valid_global_p] <- p.adjust(
    global_trend$p_value[valid_global_p],
    method = "BH"
  )
}

if (nrow(grid_trend) > 0) {
  grid_trend[, p_adj_BH := p.adjust(p_raw, method = "BH"), by = metric]
}

global_cols <- c(
  "metric", "method", "global_slope_days_per_year", "CI_low", "CI_high",
  "p_value", "p_adj_BH", "n_grids", "n_obs", "year_min", "year_max"
)
grid_cols <- c(
  "gridID", "lat_bin", "lon_bin", "metric",
  "grid_slope_days_per_year", "p_raw", "p_adj_BH"
)

fwrite(global_trend[, ..global_cols], out_global)
fwrite(grid_trend[, ..grid_cols], out_grid)

cat("DONE\n")
cat("Global output: ", out_global, "\n", sep = "")
cat("Grid output: ", out_grid, "\n", sep = "")
