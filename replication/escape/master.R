#!/usr/bin/env Rscript
# =============================================================================
# Escape Mechanism Analysis — Master Script
# Forest Fires and Forced Labour in Brazil
# =============================================================================
# This master file runs the full escape-mechanism replication pipeline.
# Usage:  Rscript master.R          (runs all)
#         Rscript master.R analysis (runs 01 only)
#         Rscript master.R robust   (runs 02 only)
#         Rscript master.R stress   (runs 03 only)
#         Rscript master.R tables   (runs 04 only)
# =============================================================================

cat("=== Escape Mechanism Replication Pipeline ===\n")
cat(sprintf("Start time: %s\n", Sys.time()))
cat(sprintf("Working directory: %s\n", getwd()))

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
# BASE_DIR defaults to the Roar project root; ESCAPE_BASE_DIR overrides it
# (used by tests/ to run against synthetic data).
BASE_DIR   <- Sys.getenv("ESCAPE_BASE_DIR",
                         unset = "/storage/work/jfe4/forest_fires_and_trafficking")
PANEL_PATH <- file.path(BASE_DIR, "analysis_panel.csv.gz")
ESCAPE_PATH <- file.path(BASE_DIR, "code/escape_classification/output/escape/escape_quarterly.csv")
OUT_DIR    <- file.path(BASE_DIR, "replication/escape/output")
# Outputs of the Roar diagnostics job (muni_adjacency.csv, muni_geometry.csv,
# car_coverage_by_muni.csv). Checks that need them print SKIPPED if absent.
DIAG_DIR   <- file.path(BASE_DIR, "replication/escape/diagnostics/output")

set.seed(123)
N_BOOT     <- 500        # bootstrap iterations for CF-Poisson
N_BOOT_STATE <- 2000     # CF-Poisson state-block bootstrap draws (robustness, C-113)
STRESS_REP <- 100        # stressTestR replications per grid point
N_PERM     <- 2000       # P-c state x year block permutation draws (02, C-102)
S1_REP     <- 500        # S1 noise replications per grid point (03, C-118)
R6_REP     <- 200        # R6 systematic-injection replications per grid point (03, C-118)

# Create output directory
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# Libraries
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_nthreads(1)  # single-threaded for exact reproducibility
cat(sprintf("fixest threads: %d\n", getFixest_nthreads()))
# fixef.rm set explicitly: the default has changed across fixest releases.
# "perfect_fit" removes singletons (feols) and all-zero FE groups (fepois);
# the *_nosing models in 01 override it with fixef.rm = "none".
setFixest_estimation(fixef.rm = "perfect_fit")
cat(sprintf("fixest fixef.rm (set explicitly): %s\n", getFixest_estimation()$fixef.rm))
cat("\n--- sessionInfo() ---\n")
print(sessionInfo())

# ---------------------------------------------------------------------------
# Data loading and merge (shared across all scripts)
# ---------------------------------------------------------------------------
cat("\n=== Loading data ===\n")

stopifnot(file.exists(PANEL_PATH))
# Provenance: no repo script writes analysis_panel.csv.gz under this exact name,
# so log its hash to tie every run to the exact input file.
PANEL_MD5 <- unname(tools::md5sum(PANEL_PATH))
cat(sprintf("Panel file: %s\n", PANEL_PATH))
cat(sprintf("Panel md5: %s\n", PANEL_MD5))
panel <- fread(cmd = paste("gzip -dc", shQuote(PANEL_PATH)))
cat(sprintf("Panel: %d rows, %d cols\n", nrow(panel), ncol(panel)))

stopifnot(file.exists(ESCAPE_PATH))
escape <- fread(ESCAPE_PATH)
ESCAPE_MD5 <- unname(tools::md5sum(ESCAPE_PATH))
# Data fingerprint stamped on saved model objects and checked on reload (C-014)
DATA_MD5 <- paste0("panel:", PANEL_MD5, ";escape:", ESCAPE_MD5)
cat(sprintf("Escape md5: %s\n", ESCAPE_MD5))
cat(sprintf("Escape: %d rows, %d cols\n", nrow(escape), ncol(escape)))

# Type coercion for merge keys
panel[, code_muni := as.integer(code_muni_7)]
escape[, code_muni := as.integer(code_muni)]
panel[, year := as.integer(year)]
escape[, year := as.integer(year)]
panel[, quarter := as.integer(quarter)]
escape[, quarter := as.integer(quarter)]

# Merge-key validity and uniqueness (fail loudly)
key_cols <- c("code_muni", "year", "quarter")
for (k in key_cols) {
  if (anyNA(panel[[k]]))  stop(sprintf("Panel has NA merge key '%s' (%d rows) after integer coercion",
                                       k, sum(is.na(panel[[k]]))))
  if (anyNA(escape[[k]])) stop(sprintf("Escape has NA merge key '%s' (%d rows) after integer coercion",
                                       k, sum(is.na(escape[[k]]))))
}
n_dup_panel  <- sum(duplicated(panel,  by = key_cols))
n_dup_escape <- sum(duplicated(escape, by = key_cols))
if (n_dup_panel > 0)  stop(sprintf("Panel has %d duplicate (code_muni, year, quarter) keys", n_dup_panel))
if (n_dup_escape > 0) stop(sprintf("Escape has %d duplicate (code_muni, year, quarter) keys", n_dup_escape))

# Municipality code length must agree (e.g. 7-digit IBGE on both sides)
len_panel  <- sort(unique(nchar(as.character(panel$code_muni))))
len_escape <- sort(unique(nchar(as.character(escape$code_muni))))
if (length(len_panel) != 1 || length(len_escape) != 1 || len_panel != len_escape) {
  stop(sprintf("Municipality code length mismatch: panel %s digits, escape %s digits",
               paste(len_panel, collapse = "/"), paste(len_escape, collapse = "/")))
}

# Match rate: escape municipalities found in the panel, and vice versa (C-001)
esc_munis   <- unique(escape$code_muni)
panel_munis <- unique(panel$code_muni)
n_esc_match <- sum(esc_munis %in% panel_munis)
cat(sprintf("Escape munis matched in panel: %d / %d (%.2f%%)\n",
            n_esc_match, length(esc_munis), 100 * n_esc_match / length(esc_munis)))
if (n_esc_match < length(esc_munis)) {
  cat(sprintf("  Unmatched escape munis (first 20): %s\n",
              paste(head(setdiff(esc_munis, panel_munis), 20), collapse = ", ")))
}
cat(sprintf("Panel munis with >= 1 escape row: %d / %d\n",
            sum(panel_munis %in% esc_munis), length(panel_munis)))

# Failed MODIS tiles: report loudly (rows are zero-filled sums over successful tiles)
if ("n_failed_tiles" %in% names(escape)) {
  n_fail_rows <- escape[n_failed_tiles > 0, .N]
  if (n_fail_rows > 0) {
    cat(sprintf("WARNING: %d escape rows with n_failed_tiles > 0, in year-quarters: %s\n",
                n_fail_rows,
                paste(unique(escape[n_failed_tiles > 0, paste0(year, "Q", quarter)]), collapse = ", ")))
  } else {
    cat("n_failed_tiles: 0 in all escape rows\n")
  }
} else {
  cat("WARNING: escape file has no n_failed_tiles column; failed-tile months cannot be identified\n")
}

# Column-name collisions: a shared non-key column would get .x/.y suffixes
shared_cols <- intersect(setdiff(names(panel), key_cols), setdiff(names(escape), key_cols))
if (length(shared_cols) > 0) {
  stop(sprintf("Column-name collision between panel and escape: %s",
               paste(shared_cols, collapse = ", ")))
}

# Merge
merged <- merge(panel, escape,
                by = c("code_muni", "year", "quarter"),
                all.x = TRUE)
stopifnot(nrow(merged) == nrow(panel))
cat(sprintf("Merged (all years): %d rows (= panel rows)\n", nrow(merged)))
# Upper bound: last year covered by the escape classifier (C-122)
ESC_YEAR_MAX <- max(escape$year)
# Lower bound: first year covered by the escape classifier (C-001)
ESC_YEAR_MIN <- min(escape$year)
merged_esc <- merged[year >= 2012 & year >= ESC_YEAR_MIN & year <= ESC_YEAR_MAX]
cat(sprintf("Escape year coverage: %d-%d\n", ESC_YEAR_MIN, ESC_YEAR_MAX))
cat(sprintf("Merged (2012-%d): %d rows (%d panel rows after %d dropped)\n",
            ESC_YEAR_MAX, nrow(merged_esc), merged[year > ESC_YEAR_MAX, .N], ESC_YEAR_MAX))

# Every year-quarter in the sample must have escape rows; a quarter with none
# means the classifier did not run (or all tiles failed), not "no fire".
yq_sample <- unique(merged_esc[, paste0(year, "Q", quarter)])
yq_escape <- unique(escape[, paste0(year, "Q", quarter)])
yq_missing <- setdiff(yq_sample, yq_escape)
if (length(yq_missing) > 0) {
  stop(sprintf("Year-quarters in the sample with no escape rows: %s",
               paste(sort(yq_missing), collapse = ", ")))
}
# Match rate by year (share of panel rows with an escape row)
match_by_year <- merged_esc[, .(rows = .N, with_escape_row = sum(!is.na(n_total_scars))), by = year]
cat("Panel rows with an escape row, by year:\n")
print(match_by_year[order(year)])

# Fill NAs in escape variables with 0 (no fire = zero)
escape_vars <- c("n_total_scars", "n_escaped_scars", "n_contained_scars",
                 "n_uncovered_scars", "total_fire_area_km2", "escaped_area_km2",
                 "contained_area_km2", "uncovered_area_km2", "max_scar_km2",
                 "max_properties_crossed", "pct_escaped",
                 "escaped_binary", "escaped_intensive", "contained_binary")
for (v in escape_vars) {
  if (v %in% names(merged_esc)) {
    merged_esc[is.na(get(v)), (v) := 0]
  }
}

# Outcome lists
count_dvs  <- c("tf_count", "ue_count")
log1p_dvs  <- c("tf_log1p", "ue_log1p")
binary_dvs <- c("tf_binary", "ue_binary")

# Common complete-case sample for ALL models (C-011): every outcome, the
# instrument and every treatment/control variable used in 01-03.
model_vars <- c(count_dvs, log1p_dvs, binary_dvs, "vpd_max_q",
                "escaped_area_km2", "contained_area_km2", "total_fire_area_km2",
                "uncovered_area_km2", "max_properties_crossed", "escaped_intensive")
stopifnot(all(model_vars %in% names(merged_esc)))
cat("NA counts in model variables before the complete-case drop:\n")
print(merged_esc[, lapply(.SD, function(x) sum(is.na(x))), .SDcols = model_vars])
n_before_cc <- nrow(merged_esc)
merged_esc <- merged_esc[complete.cases(merged_esc[, ..model_vars])]
cat(sprintf("Common complete-case sample: %d rows (%d dropped)\n",
            nrow(merged_esc), n_before_cc - nrow(merged_esc)))

# FE variable
merged_esc[, yq := paste0(year, "Q", quarter)]

# State code (first 2 digits of municipality code)
merged_esc[, state_code := as.integer(substr(as.character(code_muni), 1, 2))]

cat(sprintf("Data ready: %d muni-quarters, %d unique munis, %d unique states\n",
            nrow(merged_esc),
            uniqueN(merged_esc$code_muni),
            uniqueN(merged_esc$state_code)))

# ---------------------------------------------------------------------------
# Parse command-line args to allow selective running
# ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
run_all <- length(args) == 0

# Directory of this master.R. source() first: the innermost source() frame on
# the call stack is the one evaluating master.R (a wrapper run with Rscript
# would otherwise win through --file=). Then --file= (Rscript master.R).
# Never fall back to a hard-coded path (it could source a stale copy).
ofile <- NULL
for (fr in rev(seq_len(sys.nframe()))) {
  of <- tryCatch(sys.frame(fr)$ofile, error = function(e) NULL)
  if (is.character(of) && length(of) == 1) { ofile <- of; break }
}
file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (!is.null(ofile)) {
  script_dir <- dirname(normalizePath(ofile))
} else if (length(file_arg) == 1) {
  script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
} else {
  stop("Cannot determine master.R location: run with Rscript master.R or source('master.R').")
}
cat(sprintf("Script dir: %s\n", script_dir))

run_script <- function(script_name) {
  path <- file.path(script_dir, script_name)
  cat(sprintf("\n\n>>> Sourcing %s <<<\n", script_name))
  stopifnot(file.exists(path))
  source(path, local = FALSE)
}

if (run_all || "analysis" %in% args) run_script("01_analysis.R")
if (run_all || "robust"   %in% args) run_script("02_robustness.R")
if (run_all || "stress"   %in% args) run_script("03_stress_test.R")
if (run_all || "tables"   %in% args) run_script("04_tables.R")

cat(sprintf("\n=== Pipeline complete: %s ===\n", Sys.time()))
