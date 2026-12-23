# ==============================================================================
# OPTIONAL AUDIT | Original variable-selection procedure + common 38-panel check
# Run from the replication root:
#   Rscript scripts/00_data/00_variable_selection.R
#
# Reproduces original 25M+5Q per-country correlation-screening until Feb 2026,
# 50-variable union, and fixed exclusion of 12 globally unavailable indicators.
# Compares result to data/information_set/predictor_panel.csv.
# Does NOT replace or modify the active predictor CSV, model code, or run_all.R.
# Selection scores, diagnostics and reconstructed CSVs go to results/audit/.
# This is NOT run as part of the one-click empirical replication.
# ==============================================================================

# Author: Davide Delfino
# Input: data/raw/*data.xlsx (sheet "info")
#        data/transformed/*data{M,Q}_NA_TR2.xlsx
# Output: results/audit/variable_selection/selected_variables_50_recomputed.csv
#         results/audit/variable_selection/selection_scores.csv
#         results/audit/variable_selection/initial_country_rankings.csv
#         results/audit/variable_selection/removed_monthly.csv
#
# Select 25 monthly and 5 quarterly indicators per country using absolute
# correlations with quarterly GDP. Take the union and remove the three
# lowest-scoring monthly indicators, leaving 35 monthly + 15 quarterly.
# Screening ends in February 2026. For screening only, mask real indicators
# and GDP over the COVID interval specified in config/settings.R.

source("config/settings.R")
stopifnot(requireNamespace("readxl", quietly = TRUE))

cfg <- replication_config
countries <- cfg$countries
raw_dir <- "data/raw"
adj_dir <- "data/transformed"
out_dir <- "results/audit/variable_selection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

start_est <- as.Date(cfg$start_est)
selection_end <- as.Date(cfg$selection_end)
covid_start <- as.Date(cfg$covid_start)
covid_end <- as.Date(cfg$covid_end)

as_date <- function(x) {
  if (inherits(x, "Date")) return(x)
  if (inherits(x, "POSIXt")) return(as.Date(x))
  if (is.numeric(x)) return(as.Date(x, origin = "1899-12-30"))
  as.Date(x)
}

read_transformed <- function(cc, freq) {
  suffix <- if (freq == "M") "M_NA_TR2" else "Q_NA_TR2"
  path <- file.path(adj_dir, paste0(cc, "data", suffix, ".xlsx"))
  if (!file.exists(path)) stop("Missing transformed data: ", path)
  
  df <- as.data.frame(readxl::read_excel(path))
  if (!"Time" %in% names(df)) stop("Missing Time field for ", cc, " ", freq)
  df$Time <- as_date(df$Time)
  df <- df[!is.na(df$Time) & df$Time >= start_est &
             df$Time <= selection_end, , drop = FALSE]
  if (nrow(df) == 0L) stop("No usable dates for ", cc, " ", freq)
  df
}

base_name <- function(x, cc) {
  sub(paste0("_", cc, "$"), "", x, ignore.case = TRUE)
}

# Map every monthly or quarterly date to the first day of its quarter.
quarter_start <- function(d) {
  d <- as_date(d)
  yy <- as.integer(format(d, "%Y"))
  mm <- as.integer(format(d, "%m"))
  first_month <- ((mm - 1L) %/% 3L) * 3L + 1L
  as.Date(sprintf("%04d-%02d-01", yy, first_month))
}

# Last calendar day of the corresponding quarter.
quarter_end_month <- function(d) {
  s <- quarter_start(d)
  yy <- as.integer(format(s, "%Y"))
  mm <- as.integer(format(s, "%m"))
  next_year <- yy + as.integer(mm == 10L)
  next_month <- ifelse(mm == 10L, 1L, mm + 3L)
  as.Date(sprintf("%04d-%02d-01", next_year, next_month)) - 1L
}

quarter_key <- function(d) as.character(quarter_start(d))

safe_corr <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 8L || stats::sd(x[ok]) == 0 || stats::sd(y[ok]) == 0) {
    return(NA_real_)
  }
  abs(stats::cor(x[ok], y[ok]))
}

read_metadata <- function(cc) {
  path <- file.path(raw_dir, paste0(cc, "data.xlsx"))
  if (!file.exists(path)) stop("Missing raw data: ", path)
  info <- as.data.frame(readxl::read_excel(path, sheet = "info"))
  required <- c("Name", "Class", "Aggregation")
  if (!all(required %in% names(info))) {
    stop("Missing metadata columns in ", cc, " legend")
  }
  keys <- tolower(trimws(as.character(info$Name)))
  if (anyNA(keys) || anyDuplicated(keys)) {
    stop("Missing or duplicated metadata identifiers for ", cc)
  }
  rownames(info) <- keys
  info
}

metadata_for <- function(info, nm, cc) {
  key <- tolower(trimws(nm))
  if (!key %in% rownames(info)) {
    stop("Missing metadata for ", cc, ": ", nm)
  }
  meta <- info[key, , drop = FALSE]
  if (is.na(meta$Class[1]) || is.na(meta$Aggregation[1])) {
    stop("Incomplete metadata for ", cc, ": ", nm)
  }
  meta
}

# Country-by-indicator correlations.
all_scores <- list()

for (cc in countries) {
  dm <- read_transformed(cc, "M")
  dq <- read_transformed(cc, "Q")
  info <- read_metadata(cc)
  
  target <- paste0("GDP_", cc)
  if (!target %in% names(dq)) stop("Missing GDP target: ", target)
  
  dq_start <- quarter_start(dq$Time)
  dq_end <- quarter_end_month(dq$Time)
  covid_q <- dq_end >= covid_start & dq_start <= covid_end
  
  y <- as.numeric(dq[[target]])
  y[covid_q] <- NA_real_
  
  m_names <- setdiff(names(dm), "Time")
  q_names <- setdiff(names(dq), c("Time", target))
  country_scores <- vector("list", length(m_names) + length(q_names))
  kk <- 0L
  
  # Monthly indicators are aggregated to quarterly frequency for screening.
  keys <- quarter_key(dm$Time)
  unique_keys <- unique(keys)
  target_keys <- quarter_key(dq$Time)
  
  for (nm in m_names) {
    kk <- kk + 1L
    x <- as.numeric(dm[[nm]])
    meta <- metadata_for(info, nm, cc)
    is_real <- tolower(trimws(as.character(meta$Class[1]))) %in% c("r", "real")
    
    if (is_real) {
      x[dm$Time >= covid_start & dm$Time <= covid_end] <- NA_real_
    }
    
    aggregation <- suppressWarnings(as.numeric(as.character(meta$Aggregation[1])))
    if (!is.finite(aggregation)) {
      stop("Invalid aggregation code for ", cc, ": ", nm)
    }
    flow <- aggregation == 2
    
    x_q <- vapply(unique_keys, function(k) {
      xk <- x[keys == k]
      if (flow) {
        if (length(xk) != 3L || !all(is.finite(xk))) return(NA_real_)
        sum(xk)
      } else {
        observed <- xk[is.finite(xk)]
        if (!length(observed)) return(NA_real_)
        mean(observed)
      }
    }, numeric(1))
    
    x_aligned <- x_q[match(target_keys, unique_keys)]
    country_scores[[kk]] <- data.frame(
      country = cc, base_name = base_name(nm, cc), frequency = "M",
      score = safe_corr(x_aligned, y), stringsAsFactors = FALSE
    )
  }
  
  for (nm in q_names) {
    kk <- kk + 1L
    x <- as.numeric(dq[[nm]])
    meta <- metadata_for(info, nm, cc)
    is_real <- tolower(trimws(as.character(meta$Class[1]))) %in% c("r", "real")
    if (is_real) x[covid_q] <- NA_real_
    
    country_scores[[kk]] <- data.frame(
      country = cc, base_name = base_name(nm, cc), frequency = "Q",
      score = safe_corr(x, y), stringsAsFactors = FALSE
    )
  }
  
  all_scores[[cc]] <- do.call(rbind, country_scores)
  cat("Screened:", cc, "\n")
}

scores <- do.call(rbind, all_scores[countries])
rownames(scores) <- NULL
if (anyDuplicated(scores[c("country", "base_name", "frequency")])) {
  stop("Repeated identifiers in the screening scores")
}

# Select 25 monthly and 5 quarterly indicators in each country.
initial <- do.call(rbind, lapply(countries, function(cc) {
  df <- scores[scores$country == cc & is.finite(scores$score), , drop = FALSE]
  do.call(rbind, lapply(c("M", "Q"), function(f) {
    d <- df[df$frequency == f, , drop = FALSE]
    d <- d[order(-d$score, d$base_name), , drop = FALSE]
    limit <- if (f == "M") cfg$initial_monthly else cfg$initial_quarterly
    if (nrow(d) < limit) stop("Too few usable ", f, " indicators in ", cc)
    head(d, limit)
  }))
}))
rownames(initial) <- NULL

# Union of the national selections, including series not available everywhere.
union <- unique(initial[c("base_name", "frequency")])
if (anyDuplicated(union$base_name)) {
  stop("The same indicator is classified as both monthly and quarterly")
}

valid_scores <- scores[is.finite(scores$score), , drop = FALSE]
mean_scores <- stats::aggregate(
  score ~ base_name + frequency, data = valid_scores, FUN = mean
)
union <- merge(union, mean_scores, by = c("base_name", "frequency"),
               all.x = TRUE, sort = FALSE)
if (anyNA(union$score)) stop("Missing correlation score after union")

# Remove the three monthly indicators with the lowest mean correlation.
monthly <- union[union$frequency == "M", , drop = FALSE]
quarterly <- union[union$frequency == "Q", , drop = FALSE]
monthly <- monthly[order(monthly$score, monthly$base_name), , drop = FALSE]

if (nrow(monthly) != 38L || nrow(quarterly) != 15L) {
  stop("Unexpected union: ", nrow(monthly), " monthly and ", nrow(quarterly),
       " quarterly indicators. Expected 38 and 15; inspect the rankings.")
}

removed_monthly <- head(monthly, 3L)
selected <- rbind(monthly[-seq_len(3L), , drop = FALSE], quarterly)
selected <- selected[order(
  factor(selected$frequency, levels = c("M", "Q")),
  -selected$score, selected$base_name
), , drop = FALSE]

selected$rank <- seq_len(nrow(selected))
selected$initial_union <- TRUE
selected <- selected[c("rank", "base_name", "frequency", "score", "initial_union")]

stopifnot(
  nrow(selected) == 50L,
  sum(selected$frequency == "M") == 35L,
  sum(selected$frequency == "Q") == 15L,
  !anyDuplicated(selected$base_name)
)

utils::write.csv(selected, file.path(out_dir, "selected_variables_50_recomputed.csv"),
                 row.names = FALSE)
utils::write.csv(scores, file.path(out_dir, "selection_scores.csv"),
                 row.names = FALSE)
utils::write.csv(initial, file.path(out_dir, "initial_country_rankings.csv"),
                 row.names = FALSE)
utils::write.csv(removed_monthly, file.path(out_dir, "removed_monthly.csv"),
                 row.names = FALSE)

cat("Union:", nrow(monthly), "monthly +", nrow(quarterly), "quarterly.\n")
cat("Excluded monthly indicators:",
    paste(removed_monthly$base_name, collapse = ", "), "\n")
cat("Saved:", sum(selected$frequency == "M"), "monthly +",
    sum(selected$frequency == "Q"), "quarterly =", nrow(selected),
    "fixed predictors.\n")


# -------------------------------------------------------------------------
# AUDIT ONLY: apply the fixed global exclusion rule and verify the active CSV.
# This script never overwrites data/information_set/predictor_panel.csv.
# -------------------------------------------------------------------------
excluded <- c(
  "TRNMN", "TRNNRG", "IPCOG", "THOURS", "GFAMG", "GFACON",
  "PPIING", "PPINRG", "PPICOG", "PPINDCOG", "PPICAG", "LTIRT"
)
if (length(excluded) != 12L || anyDuplicated(excluded) ||
    !setequal(excluded, intersect(excluded, selected$base_name))) {
  stop("The original 50-variable selection does not contain all 12 exclusions.")
}

selected_common <- selected[
  !selected$base_name %in% excluded, , drop = FALSE
]
selected_common$rank <- seq_len(nrow(selected_common))
rownames(selected_common) <- NULL

if (nrow(selected_common) != 38L ||
    sum(selected_common$frequency == "M") != 26L ||
    sum(selected_common$frequency == "Q") != 12L ||
    anyDuplicated(selected_common$base_name)) {
  stop("The 12 exclusions did not produce the expected 26M+12Q panel.")
}

active_file <- "data/information_set/predictor_panel.csv"
if (!file.exists(active_file)) {
  stop("The active predictor panel is missing: ", active_file)
}
active <- utils::read.csv(active_file, stringsAsFactors = FALSE,
                          check.names = FALSE)
required <- c("rank", "base_name", "frequency", "score", "initial_union")
if (!identical(names(active), required)) {
  stop("Unexpected active predictor-panel CSV schema.")
}
if (nrow(active) != 38L ||
    !identical(as.character(active$base_name),
               as.character(selected_common$base_name)) ||
    !identical(as.character(active$frequency),
               as.character(selected_common$frequency)) ||
    !identical(as.integer(active$rank), seq_len(38L))) {
  stop("The active predictor_panel.csv does not match the independently ",
       "reconstructed correlation-screened common panel.")
}

if (!isTRUE(all.equal(
      as.numeric(active$score), as.numeric(selected_common$score),
      tolerance = 1e-10, check.attributes = FALSE
    ))) {
  stop("The predictor-panel scores differ from the original screening.")
}
if (!identical(as.logical(active$initial_union),
               as.logical(selected_common$initial_union))) {
  stop("The original selection metadata differ from the active panel.")
}

# Each common predictor must have at least one finite transformed observation
# for all eight countries AND the EA aggregate (check full historical window).
for (cc in c(countries, "EA")) {
  for (freq in c("M", "Q")) {
    dat <- read_transformed(cc, freq)
    ids <- selected_common$base_name[selected_common$frequency == freq]
    for (id in ids) {
      col <- paste0(id, "_", cc)
      if (!col %in% names(dat)) {
        stop("Entirely unavailable indicator ", id, " in ", cc,
             " (missing column ", col, ").")
      }
      vals <- suppressWarnings(as.numeric(dat[[col]]))
      if (!any(is.finite(vals))) {
        stop("Entirely unavailable indicator ", id, " in ", cc,
             " (no observed finite values).")
      }
    }
  }
}

utils::write.csv(
  selected_common,
  file.path(out_dir, "predictor_panel_38_recomputed.csv"),
  row.names = FALSE
)
cat("\nPASS: Recomputed original 50-variable correlation screening;\n")
cat("PASS: Applied the 12 global exclusions (26M+12Q=38);\n")
cat("PASS: Exact indicator IDs, order and metadata match active CSV;\n")
cat("PASS: All 38 predictors have observations for DE FR IT ES NL BE AT PT EA.\n")
cat("Audit-only output directory:", out_dir, "\n")
