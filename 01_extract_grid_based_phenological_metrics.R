# Prepare grid-scale phenological metrics from species-level occurrence files.
# Outputs Q10, Q50, Q90, and Width=Q90-Q10 width for each species x 1 deg grid x year.

suppressPackageStartupMessages({
  library(data.table)
})

# ----------------------------
# User settings
# ----------------------------
in_dir <- ".../insect1"
out_dir <- ".../insect1"

out_species_dir <- file.path(out_dir, "species_results")
final_out <- file.path(
  out_dir,
  "insect1_phenometrics_grid1deg_2000_2024.csv"
)

LAT_MIN <- 32
LAT_MAX <- 72
LON_MIN <- -15
LON_MAX <- 36

YEAR_MIN <- 2000
YEAR_MAX <- 2024

DOY_MIN <- 1
DOY_MAX <- 364

MIN_N_REC <- 5
MIN_N_DATE <- 3
MIN_WIDTH_DAYS <- 1
MAX_WIDTH_DAYS <- 250

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(out_species_dir, showWarnings = FALSE, recursive = TRUE)

# ----------------------------
# Helper functions
# ----------------------------
safe_name <- function(x) {
  x <- gsub("[\\\\/:*?\"<>|]", "_", x)
  x <- gsub("\\s+", " ", x)
  trimws(x)
}

process_one_species <- function(file_path) {
  dt <- tryCatch(fread(file_path), error = function(e) NULL)
  if (is.null(dt) || nrow(dt) == 0) return(NULL)

  required_cols <- c(
    "decimalLatitude", "decimalLongitude", "year", "date", "doy", "species"
  )
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0) {
    message(
      "Skip file with missing columns: ",
      paste(missing_cols, collapse = ", "),
      " | ",
      file_path
    )
    return(NULL)
  }

  dt[, decimalLatitude := as.numeric(decimalLatitude)]
  dt[, decimalLongitude := as.numeric(decimalLongitude)]
  dt[, year := as.integer(year)]
  dt[, doy := as.integer(doy)]
  dt[, date := as.IDate(date)]

  # Keep records within the study domain and phenological year range.
  dt <- dt[
    is.finite(decimalLatitude) & is.finite(decimalLongitude) &
      !is.na(year) & !is.na(doy) & !is.na(date) &
      decimalLatitude >= LAT_MIN & decimalLatitude <= LAT_MAX &
      decimalLongitude >= LON_MIN & decimalLongitude <= LON_MAX &
      year >= YEAR_MIN & year <= YEAR_MAX &
      doy >= DOY_MIN & doy <= DOY_MAX
  ]
  if (nrow(dt) == 0) return(NULL)

  # Assign records to 1 x 1 degree grid-cell centres.
  dt[, lat_bin := floor(decimalLatitude) + 0.5]
  dt[, lon_bin := floor(decimalLongitude) + 0.5]
  dt[, gridID := paste0(lat_bin, "_", lon_bin)]

  metrics <- dt[, {
    n_rec <- .N
    n_date <- uniqueN(date)

    if (n_rec < MIN_N_REC || n_date < MIN_N_DATE) {
      list(
        n_rec = n_rec, n_date = n_date,
        q10 = NA_real_, q50 = NA_real_, q90 = NA_real_, width = NA_real_
      )
    } else {
      q10 <- as.numeric(quantile(doy, 0.10, na.rm = TRUE, type = 7))
      q50 <- as.numeric(quantile(doy, 0.50, na.rm = TRUE, type = 7))
      q90 <- as.numeric(quantile(doy, 0.90, na.rm = TRUE, type = 7))
      list(
        n_rec = n_rec, n_date = n_date,
        q10 = q10, q50 = q50, q90 = q90, width = q90 - q10
      )
    }
  }, by = .(species, gridID, lat_bin, lon_bin, year)]

  metrics <- metrics[!is.na(width)]
  metrics[width >= MIN_WIDTH_DAYS & width <= MAX_WIDTH_DAYS]
}

# ----------------------------
# Run
# ----------------------------
files <- list.files(in_dir, pattern = "\\.csv$", full.names = TRUE, recursive = TRUE)
stopifnot(length(files) > 0)
message("Species files found: ", length(files))

out_files <- character(0)

for (i in seq_along(files)) {
  species_name <- tools::file_path_sans_ext(basename(files[i]))
  out_file <- file.path(
    out_species_dir,
    paste0(safe_name(species_name), "_phenometrics.csv")
  )

  # Existing species files are reused to support interrupted runs.
  if (file.exists(out_file)) {
    out_files <- c(out_files, out_file)
    next
  }

  message("[", i, "/", length(files), "] ", species_name)
  species_metrics <- process_one_species(files[i])
  if (is.null(species_metrics) || nrow(species_metrics) == 0) next

  fwrite(species_metrics, out_file)
  out_files <- c(out_files, out_file)
}

if (length(out_files) == 0) {
  message("No species-level outputs were generated.")
} else {
  merged_metrics <- rbindlist(lapply(out_files, fread), fill = TRUE)
  fwrite(merged_metrics, final_out)
  message("Merged output: ", final_out)
  message("Rows: ", nrow(merged_metrics))
}
