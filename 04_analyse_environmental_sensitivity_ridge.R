# Estimate grid-level environmental sensitivity with ridge regression.
# Input data should contain grid-scale phenological metrics and detrended environmental anomalies.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(glmnet)
})

# ----------------------------
# User settings
# ----------------------------
infile <- ".../plant_phenometrics_grid1deg_2000_2024.csv"
out_dir <- ".../plant_ridge_environmental_sensitivity"
outfile <- file.path(out_dir, "ridge_environmental_sensitivity.csv")

RESPONSES <- c("q10", "q50", "q90")
ENV_MEAN <- c("tg", "qq", "hu", "fg")
ENV_SUM <- c("rr")
ENV_ALL <- c(ENV_MEAN, ENV_SUM)
WINDOWS <- 0:6

MIN_N_ROWS <- 30
MIN_N_DETREND <- 5
MIN_SPECIES <- 3
MIN_YEARS_DETREND <- 3
MAX_KAPPA_CLEAN <- 1000

set.seed(123)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# Read and prepare data
# ----------------------------
dt <- fread(infile)
setnames(dt, names(dt), tolower(names(dt)))

required_cols <- c("species", "gridid", "year", RESPONSES)
missing_cols <- setdiff(required_cols, names(dt))
if (length(missing_cols) > 0) {
  stop("Missing columns: ", paste(missing_cols, collapse = ", "))
}

dt[, species := as.character(species)]
dt[, gridid := as.character(gridid)]
dt[, year := as.integer(year)]
for (response in RESPONSES) dt[[response]] <- as.numeric(dt[[response]])

# ----------------------------
# Helper functions
# ----------------------------
detrend_within_species_grid <- function(y, year) {
  out <- rep(NA_real_, length(y))
  ok <- is.finite(y) & !is.na(y) & is.finite(year) & !is.na(year)
  if (sum(ok) < MIN_N_DETREND) return(out)
  if (length(unique(year[ok])) < MIN_YEARS_DETREND) return(out)
  if (sd(y[ok], na.rm = TRUE) == 0) {
    out[ok] <- 0
    return(out)
  }
  fit <- tryCatch(lm(y ~ year, subset = ok), error = function(e) NULL)
  if (is.null(fit)) return(out)
  out[ok] <- residuals(fit)
  out
}

make_preseason_window <- function(data, env, response, window, fun_type) {
  cols <- paste0(env, "_", response, "_m", 0:window)
  missing_cols <- setdiff(cols, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing environmental columns: ", paste(missing_cols, collapse = ", "))
  }
  mat <- as.matrix(data[, ..cols])
  storage.mode(mat) <- "numeric"
  complete_rows <- apply(mat, 1, function(x) all(is.finite(x) & !is.na(x)))
  out <- rep(NA_real_, nrow(data))
  if (fun_type == "mean") {
    out[complete_rows] <- rowMeans(mat[complete_rows, , drop = FALSE])
  } else {
    out[complete_rows] <- rowSums(mat[complete_rows, , drop = FALSE])
  }
  out
}

fit_single_factor_window <- function(data, grid_value, response_name, predictor) {
  y_col <- paste0(response_name, "_dt")
  d <- copy(data[gridid == grid_value, .(
    species,
    y = get(y_col),
    x = get(predictor)
  )])
  d <- d[
    !is.na(species) &
      is.finite(y) & !is.na(y) &
      is.finite(x) & !is.na(x)
  ]
  if (nrow(d) < MIN_N_ROWS || uniqueN(d$species) < MIN_SPECIES) return(NULL)

  d[, pred_z := as.numeric(scale(x))]
  if (all(is.na(d$pred_z)) || sd(d$pred_z, na.rm = TRUE) == 0) return(NULL)

  fit <- tryCatch(
    lmer(
      y ~ pred_z + (1 | species),
      data = d,
      REML = FALSE,
      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
    ),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)

  data.table(
    gridid = grid_value,
    response = response_name,
    predictor = predictor,
    aic = AIC(fit)
  )
}

fit_ridge_one_grid <- function(data, best_windows, grid_value, response_name) {
  selected <- best_windows[gridid == grid_value & response == response_name]
  if (nrow(selected) < 2) return(NULL)

  predictor_cols <- selected$predictor
  y_col <- paste0(response_name, "_dt")
  d <- copy(data[gridid == grid_value, c("species", y_col, predictor_cols), with = FALSE])
  setnames(d, y_col, "y")

  complete_rows <- !is.na(d$species) & is.finite(d$y) & !is.na(d$y)
  for (col in predictor_cols) {
    complete_rows <- complete_rows & is.finite(d[[col]]) & !is.na(d[[col]])
  }
  d <- d[complete_rows]
  if (nrow(d) < MIN_N_ROWS || uniqueN(d$species) < MIN_SPECIES) return(NULL)

  z_cols <- character(0)
  for (predictor in predictor_cols) {
    z_col <- paste0(predictor, "_z")
    d[[z_col]] <- as.numeric(scale(d[[predictor]]))
    if (sd(d[[z_col]], na.rm = TRUE) > 0) z_cols <- c(z_cols, z_col)
  }
  if (length(z_cols) < 2) return(NULL)

  species_matrix <- model.matrix(~ species - 1, data = d)
  env_matrix <- as.matrix(d[, ..z_cols])
  x <- cbind(species_matrix, env_matrix)
  y <- d$y
  penalty_factor <- c(rep(0, ncol(species_matrix)), rep(1, ncol(env_matrix)))

  cv_fit <- tryCatch(
    cv.glmnet(
      x = x,
      y = y,
      alpha = 0,
      family = "gaussian",
      standardize = FALSE,
      intercept = TRUE,
      penalty.factor = penalty_factor,
      nfolds = min(5, nrow(d))
    ),
    error = function(e) NULL
  )
  if (is.null(cv_fit)) return(NULL)

  coef_table <- as.matrix(coef(cv_fit, s = "lambda.min"))
  coef_dt <- data.table(term = rownames(coef_table), estimate = as.numeric(coef_table[, 1]))
  coef_dt <- coef_dt[term %in% z_cols]

  map_dt <- data.table(predictor = predictor_cols, term = paste0(predictor_cols, "_z"))
  coef_dt <- merge(coef_dt, map_dt, by = "term", all.x = TRUE)
  coef_dt <- merge(coef_dt, selected[, .(predictor, env, window)], by = "predictor", all.x = TRUE)

  coef_dt[, gridid := grid_value]
  coef_dt[, response := response_name]
  coef_dt[, n := nrow(d)]
  coef_dt[, n_species := uniqueN(d$species)]
  coef_dt[, kappa_x := tryCatch(kappa(env_matrix), error = function(e) NA_real_)]
  coef_dt
}

# ----------------------------
# Run analysis
# ----------------------------
for (response in RESPONSES) {
  detrended_col <- paste0(response, "_dt")
  dt[, (detrended_col) := detrend_within_species_grid(get(response), year),
     by = .(species, gridid)]
}

for (response in RESPONSES) {
  for (env in ENV_MEAN) {
    for (window in WINDOWS) {
      window_col <- paste0(env, "_", response, "_w", window)
      dt[, (window_col) := make_preseason_window(.SD, env, response, window, "mean")]
    }
  }
  for (env in ENV_SUM) {
    for (window in WINDOWS) {
      window_col <- paste0(env, "_", response, "_w", window)
      dt[, (window_col) := make_preseason_window(.SD, env, response, window, "sum")]
    }
  }
}

grid_list <- unique(dt$gridid)
window_results <- list()

for (response in RESPONSES) {
  message("Selecting windows for response: ", response)
  for (env in ENV_ALL) {
    for (window in WINDOWS) {
      predictor <- paste0(env, "_", response, "_w", window)
      tmp <- rbindlist(
        lapply(grid_list, function(g) fit_single_factor_window(dt, g, response, predictor)),
        fill = TRUE
      )
      if (nrow(tmp) > 0) {
        tmp[, env := env]
        tmp[, window := paste0("w", window)]
        window_results[[length(window_results) + 1]] <- tmp
      }
    }
  }
}

all_windows <- rbindlist(window_results, fill = TRUE)
if (nrow(all_windows) == 0) stop("No valid single-factor window models were fitted.")

best_windows <- all_windows[
  order(gridid, response, env, aic),
  .SD[1],
  by = .(gridid, response, env)
]

ridge_results <- list()
for (response in RESPONSES) {
  message("Fitting ridge models for response: ", response)
  ridge_results[[response]] <- rbindlist(
    lapply(grid_list, function(g) fit_ridge_one_grid(dt, best_windows, g, response)),
    fill = TRUE
  )
}

ridge_coef <- rbindlist(ridge_results, fill = TRUE)
if (nrow(ridge_coef) == 0) stop("No valid ridge models were fitted.")

ridge_clean <- ridge_coef[
  !is.na(kappa_x) & kappa_x <= MAX_KAPPA_CLEAN
]

plot_dt <- ridge_clean[
  !is.na(env),
  .(
    n_grid = uniqueN(gridid),
    n_coef = .N,
    median_beta = median(estimate, na.rm = TRUE),
    q25_beta = quantile(estimate, 0.25, na.rm = TRUE, names = FALSE),
    q75_beta = quantile(estimate, 0.75, na.rm = TRUE, names = FALSE),
    prop_negative = mean(estimate < 0, na.rm = TRUE),
    prop_positive = mean(estimate > 0, na.rm = TRUE)
  ),
  by = .(response, env)
]

fwrite(plot_dt, outfile)
cat("DONE\n")
cat("Ridge model results: ", outfile, "\n", sep = "")
