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
# ESCAPE_FILE / ESCAPE_OUT_DIR override the escape input and the output folder
# (e.g. the national 27-state CAR measure into its own folder, so the default
# 11-state outputs are untouched). Unset = the original paths.
ESCAPE_PATH <- Sys.getenv("ESCAPE_FILE",
                          unset = file.path(BASE_DIR, "code/escape_classification/output/escape/escape_quarterly.csv"))
OUT_DIR    <- Sys.getenv("ESCAPE_OUT_DIR",
                         unset = file.path(BASE_DIR, "replication/escape/output"))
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
N_RW       <- 1000       # Romano-Wolf bootstrap draws, provisional primary family (01, C-120)
CKPT_EVERY <- 250        # draws between checkpoints in P-c, D2 and RW (S1/R6: every grid point)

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
# The input fingerprint DATA_MD5 (stamps, checkpoints, all_models attr; C-014)
# is set after the script directory is known, below (round 3).
cat(sprintf("Escape md5: %s\n", ESCAPE_MD5))

# ---------------------------------------------------------------------------
# Output provenance and checkpoints
# ---------------------------------------------------------------------------
# Checkpoints (red-team N9): long loops (P-c permutation, D2 state bootstrap,
# Romano-Wolf, S1, R6) save their state, the RNG state and the progress to
# OUT_DIR/checkpoints/<name>.rds after each block of draws / grid point. On a
# rerun, a checkpoint whose DATA_MD5 and config match is loaded and the loop
# resumes after the last completed block with the saved RNG state, so the
# results equal those of an uninterrupted run. The config includes the md5 of
# the script that owns the loop, so a code change invalidates its checkpoints.
# Any mismatch -> ignored.
CKPT_DIR <- file.path(OUT_DIR, "checkpoints")
dir.create(CKPT_DIR, recursive = TRUE, showWarnings = FALSE)
code_md5_of <- function(f) {
  if (exists("script_dir") && file.exists(file.path(script_dir, f))) unname(tools::md5sum(file.path(script_dir, f))) else "unknown"
}
ckpt_load <- function(name, config) {
  p <- file.path(CKPT_DIR, paste0(name, ".rds"))
  if (!file.exists(p)) return(NULL)
  ck <- readRDS(p)
  if (!identical(ck$data_md5, DATA_MD5) || !identical(ck$config, config)) {
    cat(sprintf("  Checkpoint %s ignored (data or config mismatch); starting from scratch\n", name))
    return(NULL)
  }
  assign(".Random.seed", ck$rng, envir = globalenv())
  cat(sprintf("  Checkpoint %s loaded: resuming after %s\n", name, ck$progress))
  ck$state
}
ckpt_save <- function(name, config, state, progress) {
  p <- file.path(CKPT_DIR, paste0(name, ".rds"))
  tmp <- paste0(p, ".tmp")
  saveRDS(list(data_md5 = DATA_MD5, config = config, rng = get(".Random.seed", envir = globalenv()),
               state = state, progress = progress), tmp)
  file.rename(tmp, p)
  invisible(TRUE)
}
# Provenance stamps (C-014): every output file gets a sidecar <file>.md5stamp
# with the input-data fingerprint (DATA_MD5), the git HEAD of the code and the
# file's own md5. 04 checks the stamp of every file it reads and stops if the
# stamp is missing, from other data, or the file changed after stamping; a
# different git HEAD is only a warning (code may have moved on after 01-03 ran).
stamp_output <- function(path) {
  if (!file.exists(path)) stop(sprintf("stamp_output: %s does not exist", path))
  writeLines(c(paste0("data_md5: ", DATA_MD5),
               paste0("git_head: ", get0("GIT_HEAD", ifnotfound = "unknown")),
               paste0("file_md5: ", unname(tools::md5sum(path)))),
             paste0(path, ".md5stamp"))
  invisible(TRUE)
}
check_stamp <- function(path) {
  sp <- paste0(path, ".md5stamp")
  if (!file.exists(sp)) stop(sprintf("%s has no provenance stamp (%s missing); rerun the stage that writes it", basename(path), basename(sp)))
  st <- readLines(sp)
  val <- function(key) { v <- sub(paste0("^", key, ": "), "", st[startsWith(st, paste0(key, ": "))]); if (length(v) == 1) v else NA_character_ }
  if (!identical(val("data_md5"), DATA_MD5)) {
    stop(sprintf("%s provenance mismatch: built from data '%s', current data '%s'; rerun the stage that writes it",
                 basename(path), val("data_md5"), DATA_MD5))
  }
  if (!identical(val("file_md5"), unname(tools::md5sum(path)))) {
    stop(sprintf("%s provenance mismatch: file changed after it was stamped; rerun the stage that writes it", basename(path)))
  }
  head_now <- get0("GIT_HEAD", ifnotfound = "unknown")
  if (!identical(val("git_head"), head_now)) {
    cat(sprintf("  WARNING: %s was built at git HEAD %s; current HEAD %s\n", basename(path), val("git_head"), head_now))
  }
  invisible(TRUE)
}
# Stale outputs (round 3): each stage (01, 02, 03) first deletes its own
# outputs and their .md5stamp files (not checkpoints), so a stage that fails
# part-way cannot leave older stamped outputs for 04 to read.
clear_stage_outputs <- function(stage, files) {
  n_rm <- 0L
  for (f in files) {
    for (p in c(file.path(OUT_DIR, f), paste0(file.path(OUT_DIR, f), ".md5stamp"))) {
      if (file.exists(p)) {
        if (!file.remove(p)) stop(sprintf("%s: could not remove old output %s", stage, p))
        n_rm <- n_rm + 1L
      }
    }
  }
  cat(sprintf("  %s: removed %d old output / stamp file(s) before running (checkpoints kept)\n", stage, n_rm))
  invisible(n_rm)
}
# end provenance and checkpoints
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
# Escape municipalities must match the panel (user decision, 2026-12-10)
if (n_esc_match / length(esc_munis) < 0.99) {
  stop(sprintf("Escape match rate %.4f (%d / %d escape munis found in the panel) is below 0.99",
               n_esc_match / length(esc_munis), n_esc_match, length(esc_munis)))
}

# Failed MODIS tiles: report loudly (rows are zero-filled sums over successful tiles)
if (!("n_failed_tiles" %in% names(escape))) {
  stop("Escape file has no n_failed_tiles column: failed-tile quarters cannot be identified. Rerun 03_classify_fires.py / 04_aggregate_to_panel.py")
}
n_fail_rows <- escape[n_failed_tiles > 0, .N]
if (n_fail_rows > 0) {
  cat(sprintf("WARNING: %d escape rows with n_failed_tiles > 0, in year-quarters: %s\n",
              n_fail_rows,
              paste(unique(escape[n_failed_tiles > 0, paste0(year, "Q", quarter)]), collapse = ", ")))
} else {
  cat("n_failed_tiles: 0 in all escape rows\n")
}
# failed_tiles.csv (year, month, tile, error) is written by 03_classify_fires.py
# next to the escape output, only when a tile failed.
# ESCAPE_FAILED_TILES overrides it (e.g. reuse the 11-state run's file so the
# national run drops the same year-quarter and keeps N comparable).
FAILED_TILES_PATH <- Sys.getenv("ESCAPE_FAILED_TILES",
                                unset = file.path(dirname(ESCAPE_PATH), "failed_tiles.csv"))
cat(sprintf("Escape input: %s\nOutput dir: %s\nFailed tiles file: %s\n",
            ESCAPE_PATH, OUT_DIR, FAILED_TILES_PATH))
if (file.exists(FAILED_TILES_PATH)) {
  failed_tiles <- fread(FAILED_TILES_PATH)
  if (!all(c("year", "month", "tile") %in% names(failed_tiles))) {
    stop(sprintf("%s lacks year / month / tile columns", FAILED_TILES_PATH))
  }
  failed_tiles[, year := as.integer(year)]
  failed_tiles[, quarter := (as.integer(month) - 1L) %/% 3L + 1L]
  cat(sprintf("Failed tiles file: %s (%d tile-months)\n", FAILED_TILES_PATH, nrow(failed_tiles)))
} else if (n_fail_rows > 0) {
  stop(sprintf("%d escape rows have n_failed_tiles > 0 but %s is absent: cannot tell which states the failed tiles cover",
               n_fail_rows, FAILED_TILES_PATH))
} else {
  failed_tiles <- data.table(year = integer(), month = integer(), tile = character(), quarter = integer())
  cat("No failed_tiles.csv and no flagged rows: no failed tiles\n")
}
# Every flagged year-quarter must appear in failed_tiles.csv. (paste0 on zero
# rows returns "Q", not character(0), so empty selections are guarded; round 3.)
yq_flagged <- if (n_fail_rows > 0) unique(escape[n_failed_tiles > 0, paste0(year, "Q", quarter)]) else character(0)
yq_in_file <- if (nrow(failed_tiles) > 0) unique(failed_tiles[, paste0(year, "Q", quarter)]) else character(0)
if (length(setdiff(yq_flagged, yq_in_file)) > 0) {
  stop(sprintf("Year-quarters with n_failed_tiles > 0 missing from failed_tiles.csv: %s",
               paste(sort(setdiff(yq_flagged, yq_in_file)), collapse = ", ")))
}
# Stale or inconsistent failed_tiles.csv (round 3, code-reviewer N2): warn loudly.
# Its quarters are still dropped below (user decision, 2026-12-10).
yq_unflagged <- setdiff(yq_in_file, yq_flagged)
if (length(yq_unflagged) > 0) {
  msg <- sprintf("failed_tiles.csv lists year-quarters with no flagged escape rows: %s (stale file? these state-quarters are still dropped)",
                 paste(sort(yq_unflagged), collapse = ", "))
  cat(sprintf("\n******** WARNING: %s ********\n\n", msg)); warning(msg, call. = FALSE)
}
if (file.exists(FAILED_TILES_PATH) && file.mtime(FAILED_TILES_PATH) < file.mtime(ESCAPE_PATH)) {
  msg <- sprintf("failed_tiles.csv is older than escape_quarterly.csv (%s < %s): it may be from an earlier classifier run",
                 format(file.mtime(FAILED_TILES_PATH)), format(file.mtime(ESCAPE_PATH)))
  cat(sprintf("\n******** WARNING: %s ********\n\n", msg)); warning(msg, call. = FALSE)
}

# MODIS tile -> states, copied from TILE_STATE_MAP in
# code/escape_classification/03_classify_fires.py (keep the two in sync)
TILE_STATE_MAP <- list(
  h10v08 = c("RR", "AM"),
  h10v09 = c("AM"),
  h10v10 = c("AM", "AC"),
  h11v08 = c("RR", "AM"),
  h11v09 = c("AM"),
  h11v10 = c("AM", "RO", "AC"),
  h12v08 = c("RR", "AM", "AP", "PA"),
  h12v09 = c("AM", "PA", "MT"),
  h12v10 = c("MT", "RO", "MS", "GO"),
  h12v11 = c("MT", "MS", "PR", "SC", "RS"),
  h13v08 = c("AP", "PA", "MA"),
  h13v09 = c("PA", "MA", "TO", "PI", "MT", "GO"),
  h13v10 = c("TO", "GO", "MT", "MS", "MG", "BA", "DF", "PI", "MA"),
  h13v11 = c("SP", "PR", "SC", "RS", "MS", "MG"),
  h13v12 = c("RS"),
  h14v09 = c("MA", "PI", "CE", "RN", "PB", "PE", "AL", "SE", "BA"),
  h14v10 = c("BA", "MG", "ES", "RJ", "SE"),
  h14v11 = c("SP", "RJ", "ES", "MG", "PR")
)
# IBGE state codes (first 2 digits of the municipality code)
UF_IBGE <- c(RO = 11L, AC = 12L, AM = 13L, RR = 14L, PA = 15L, AP = 16L, TO = 17L,
             MA = 21L, PI = 22L, CE = 23L, RN = 24L, PB = 25L, PE = 26L, AL = 27L,
             SE = 28L, BA = 29L, MG = 31L, ES = 32L, RJ = 33L, SP = 35L, PR = 41L,
             SC = 42L, RS = 43L, MS = 50L, MT = 51L, GO = 52L, DF = 53L)
unknown_tiles <- setdiff(unique(failed_tiles$tile), names(TILE_STATE_MAP))
if (length(unknown_tiles) > 0) {
  stop(sprintf("failed_tiles.csv has tiles not in TILE_STATE_MAP: %s", paste(unknown_tiles, collapse = ", ")))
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

# Failed tiles (user decision, 2026-12-10): in each year-quarter with a failed
# tile, drop every municipality in a state covered by a failed tile
# (TILE_STATE_MAP is over-inclusive, so this can drop unaffected munis).
n_before_tiles <- nrow(merged_esc)
fail_yq <- unique(failed_tiles[, .(year, quarter)])
for (r in seq_len(nrow(fail_yq))) {
  y <- fail_yq$year[r]; q <- fail_yq$quarter[r]
  tiles_yq <- unique(failed_tiles[year == y & quarter == q, tile])
  states_yq <- character(0)
  for (tl in tiles_yq) states_yq <- c(states_yq, TILE_STATE_MAP[[tl]])
  states_yq <- sort(unique(states_yq))
  codes_yq <- unname(UF_IBGE[states_yq])
  drop_rows <- merged_esc$year == y & merged_esc$quarter == q &
    as.integer(substr(as.character(merged_esc$code_muni), 1, 2)) %in% codes_yq
  cat(sprintf("Failed-tile drop: %dQ%d tiles %s -> states %s: %d rows dropped\n",
              y, q, paste(tiles_yq, collapse = ","), paste(states_yq, collapse = ","), sum(drop_rows)))
  merged_esc <- merged_esc[!drop_rows]
}
cat(sprintf("Failed-tile drop total: %d rows dropped (%d -> %d)\n",
            n_before_tiles - nrow(merged_esc), n_before_tiles, nrow(merged_esc)))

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
# Code version for provenance stamps (C-014); "-dirty" if replication/escape has uncommitted changes
GIT_HEAD <- tryCatch(system2("git", c("-C", shQuote(script_dir), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE),
                     error = function(e) character(0), warning = function(w) character(0))
if (length(GIT_HEAD) != 1) {
  GIT_HEAD <- "unknown"
} else {
  dirty <- tryCatch(system2("git", c("-C", shQuote(script_dir), "status", "--porcelain", "--", "."), stdout = TRUE, stderr = FALSE),
                    error = function(e) character(0), warning = function(w) character(0))
  if (length(dirty) > 0) GIT_HEAD <- paste0(GIT_HEAD, "-dirty")
}
cat(sprintf("Git HEAD: %s\n", GIT_HEAD))

# Input fingerprint (C-014 / C-001, round 3), stamped on every output and
# checkpoint and checked on reload: panel, escape, failed_tiles.csv and the
# diagnostics inputs (md5, or "none" if absent), and master.R (configuration).
fp_md5 <- function(p) if (file.exists(p)) unname(tools::md5sum(p)) else "none"
DATA_MD5 <- paste0("panel:", PANEL_MD5, ";escape:", ESCAPE_MD5,
                   ";failed_tiles:", fp_md5(FAILED_TILES_PATH),
                   ";car_coverage:", fp_md5(file.path(DIAG_DIR, "car_coverage_by_muni.csv")),
                   ";adjacency:", fp_md5(file.path(DIAG_DIR, "muni_adjacency.csv")),
                   ";geometry:", fp_md5(file.path(DIAG_DIR, "muni_geometry.csv")),
                   ";master:", fp_md5(file.path(script_dir, "master.R")))
cat(sprintf("Input fingerprint (DATA_MD5): %s\n", DATA_MD5))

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
