#!/usr/bin/env Rscript
# =============================================================================
# 00_diagnostics.R: Roar diagnostics for the escape-mechanism review
# =============================================================================
# Read-only with respect to the pipeline. Loads the same inputs as master.R
# with its own code (does NOT source master.R or 01-04) and writes CSVs and a
# summary to diagnostics/output/. Settles the conditional severities in
# review/findings.md:
#   PROV  panel provenance (C-126)
#   D1b   escape coverage by state (C-104)
#   D2    merge match, coverage, key checks (C-001, C-005, C-006, C-011, C-016)
#   D3    first stages by fire type, RF/IV identity, composition test theta (C-101)
#   D4    inspected vs tf_binary; inspections and rescue files (C-108, P-d)
#   D5    nobs by model from the last run (C-007, C-011)
#   D9    serial and spatial dependence of residualised VPD (C-123)
#   D10   run health: bootstrap validity, LOO, AR edges, tipping NA (C-002, C-003, C-004, G-007)
#
# Usage:  Rscript 00_diagnostics.R
# Test:   ESCAPE_BASE=/path/to/synthetic Rscript 00_diagnostics.R
# =============================================================================

cat("=== Escape diagnostics ===\n")
cat(sprintf("Start: %s\n", Sys.time()))

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
setFixest_nthreads(1)
# Singleton removal as in the headline models (01_analysis.R sets
# fixef.rm = "singletons" on every headline feols call, C-121). Set once here so
# every feols call below uses it.
setFixest_estimation(fixef.rm = "singletons")
set.seed(123)

# Sections to run (E3): comma-separated subset of PROV,D1b,D3,D4,D5,D9, or ALL.
# D2 (merge checks) always runs because the sample is built from it.
DIAG_SECTIONS <- toupper(trimws(strsplit(Sys.getenv("DIAG_SECTIONS", "ALL"), ",")[[1]]))
run_section <- function(s) "ALL" %in% DIAG_SECTIONS || s %in% DIAG_SECTIONS
cat(sprintf("Sections: %s; fixef.rm: %s\n", paste(DIAG_SECTIONS, collapse = ","),
            getFixest_estimation()$fixef.rm))

# -----------------------------------------------------------------------------
# Paths (ESCAPE_BASE overrides for the synthetic test)
# -----------------------------------------------------------------------------
BASE_DIR    <- Sys.getenv("ESCAPE_BASE", "/storage/work/jfe4/forest_fires_and_trafficking")
PANEL_PATH  <- file.path(BASE_DIR, "analysis_panel.csv.gz")
# ESCAPE_DIR / ESCAPE_FILE: point at another escape measure, e.g. the national
# run's definitions (output/escape_national/definitions/escape_quarterly_D1_noCA.csv)
# DIAG_OUT_DIR: write diagnostics elsewhere so the main output is not overwritten
ESC_DIR     <- Sys.getenv("ESCAPE_DIR", file.path(BASE_DIR, "code/escape_classification/output/escape"))
ESCAPE_PATH <- Sys.getenv("ESCAPE_FILE", file.path(ESC_DIR, "escape_quarterly.csv"))
FAILED_PATH <- file.path(ESC_DIR, "failed_tiles.csv")
RUN_OUT     <- file.path(BASE_DIR, "replication/escape/output")          # last pipeline run
DIAG_OUT_MAIN <- file.path(BASE_DIR, "replication/escape/diagnostics/output")
DIAG_OUT    <- Sys.getenv("DIAG_OUT_DIR", DIAG_OUT_MAIN)
ADJ_PATH    <- file.path(DIAG_OUT_MAIN, "muni_adjacency.csv")              # from 01_geometry.py
N_BOOT_THETA <- as.integer(Sys.getenv("N_BOOT_THETA", "200"))

dir.create(DIAG_OUT, recursive = TRUE, showWarnings = FALSE)
summary_lines <- c("# Escape diagnostics summary", "",
                   sprintf("Run: %s", Sys.time()),
                   sprintf("BASE_DIR: %s", BASE_DIR), "")

save_tab <- function(dt, name) {
  fwrite(dt, file.path(DIAG_OUT, paste0(name, ".csv")))
  cat(sprintf("  wrote %s.csv (%d rows)\n", name, nrow(dt)))
}

# Environment record
writeLines(capture.output(sessionInfo()), file.path(DIAG_OUT, "sessionInfo_R.txt"))
summary_lines <- c(summary_lines,
                   sprintf("R %s; fixest %s; data.table %s", getRversion(),
                           packageVersion("fixest"), packageVersion("data.table")), "")

# IBGE UF codes (first two digits of 7-digit municipality code)
uf_map <- data.table(
  state_code = c(11,12,13,14,15,16,17,21,22,23,24,25,26,27,28,29,31,32,33,35,41,42,43,50,51,52,53),
  uf = c("RO","AC","AM","RR","PA","AP","TO","MA","PI","CE","RN","PB","PE","AL","SE","BA",
         "MG","ES","RJ","SP","PR","SC","RS","MS","MT","GO","DF"))
PRIORITY_STATES <- c("PA","MT","MA","TO","GO","MS","RO","AM","AC","RR","AP")  # 02_download_car.py:39

# =============================================================================
# PROV: panel provenance (C-126)
# =============================================================================
cat("\n--- PROV: panel provenance ---\n")
stopifnot(file.exists(PANEL_PATH), file.exists(ESCAPE_PATH))
fi <- file.info(PANEL_PATH)
prov <- data.table(path = PANEL_PATH, size_bytes = fi$size, mtime = as.character(fi$mtime),
                   md5 = unname(tools::md5sum(PANEL_PATH)))
# The recursive search for other panel files is slow (it walks the venv), so it
# runs only when PROV is selected; the md5 of the panel actually used is always recorded.
cand <- character(0)
if (run_section("PROV")) {
  cand <- list.files(BASE_DIR, pattern = "(analysis_panel|final_panel).*\\.csv(\\.gz)?$",
                     recursive = TRUE, full.names = TRUE)
  cand <- cand[!grepl("/(venv|output)/", cand) & normalizePath(cand) != normalizePath(PANEL_PATH)]
} else {
  cat("  Search for other panel files skipped (DIAG_SECTIONS)\n")
}
for (f in cand) {
  fi2 <- file.info(f)
  prov <- rbind(prov, data.table(path = f, size_bytes = fi2$size, mtime = as.character(fi2$mtime),
                                 md5 = unname(tools::md5sum(f))))
}
prov[, same_md5_as_used := md5 == md5[1]]
save_tab(prov, "prov_panel_candidates")

panel <- fread(PANEL_PATH)   # fread reads .gz directly
escape <- fread(ESCAPE_PATH)
save_tab(data.table(column = names(panel)), "prov_panel_columns")
cat(sprintf("Panel %d x %d; escape %d x %d\n", nrow(panel), ncol(panel), nrow(escape), ncol(escape)))
summary_lines <- c(summary_lines, "## PROV (C-126)",
  sprintf("- Panel: %d rows, %d cols, md5 %s, mtime %s", nrow(panel), ncol(panel), prov$md5[1], prov$mtime[1]),
  sprintf("- Other panel-like files with identical md5: %s",
          if (sum(prov$same_md5_as_used) > 1) paste(prov[same_md5_as_used == TRUE][-1, path], collapse = "; ") else "none"),
  "")

# =============================================================================
# D2: merge match, coverage, keys (C-001, C-005, C-006, C-011, C-016)
# =============================================================================
cat("\n--- D2: merge diagnostics ---\n")
stopifnot("code_muni_7" %in% names(panel), "code_muni" %in% names(escape))

d2 <- list()
d2$panel_code_nchar  <- panel[, .N, by = .(nchar = nchar(as.character(code_muni_7)))]
d2$escape_code_nchar <- escape[, .N, by = .(nchar = nchar(as.character(as.integer(code_muni))))]

panel[, code_muni := as.integer(code_muni_7)]
escape[, code_muni := as.integer(code_muni)]
for (v in c("year", "quarter")) {
  panel[, (v) := as.integer(get(v))]
  escape[, (v) := as.integer(get(v))]
}
n_na_key_panel  <- panel[, sum(is.na(code_muni) | is.na(year) | is.na(quarter))]
n_na_key_escape <- escape[, sum(is.na(code_muni) | is.na(year) | is.na(quarter))]
n_dup_panel  <- nrow(panel[, .N, by = .(code_muni, year, quarter)][N > 1])
n_dup_escape <- nrow(escape[, .N, by = .(code_muni, year, quarter)][N > 1])
collisions <- intersect(setdiff(names(panel), c("code_muni", "year", "quarter")), names(escape))

esc_years   <- range(escape$year)
panel_years <- range(panel$year)
escape[, in_escape := 1L]
m <- merge(panel, escape[, .(code_muni, year, quarter, in_escape)],
           by = c("code_muni", "year", "quarter"), all.x = TRUE)
merge_grew_rows <- nrow(m) - nrow(panel)   # > 0 only if escape has duplicate keys
if (n_dup_escape == 0) stopifnot(merge_grew_rows == 0)
m[is.na(in_escape), in_escape := 0L]

# Escape rows exist only for muni-quarters with fire, so the panel-side match
# rate is a fire rate, not a key-quality measure. Key quality = share of
# escape munis (and rows) found in the panel.
esc_munis_unmatched <- setdiff(unique(escape$code_muni), unique(panel$code_muni))
esc_rows_matched <- nrow(merge(escape[, .(code_muni, year, quarter)],
                               panel[, .(code_muni, year, quarter)],
                               by = c("code_muni", "year", "quarter")))
d2$match_by_year <- m[, .(panel_rows = .N, rows_with_escape_record = sum(in_escape),
                          share_with_escape_record = mean(in_escape)), by = year][order(year)]
d2$escape_rows_by_yq <- escape[, .N, by = .(year, quarter)][order(year, quarter)]
all_yq <- CJ(year = esc_years[1]:esc_years[2], quarter = 1:4)
missing_yq <- all_yq[!d2$escape_rows_by_yq, on = .(year, quarter)]

n_failed_rows <- if ("n_failed_tiles" %in% names(escape)) escape[n_failed_tiles > 0, .N] else NA_integer_
failed_by_year <- if ("n_failed_tiles" %in% names(escape)) escape[, .(rows = .N, rows_failed = sum(n_failed_tiles > 0)), by = year][order(year)] else data.table()
failed_log <- if (file.exists(FAILED_PATH)) fread(FAILED_PATH) else data.table()

panel_rows_after_escape <- panel[year > esc_years[2] & year >= 2012, .N]
panel_rows_before_escape_2012plus <- panel[year >= 2012 & year < esc_years[1], .N]

key_vars <- intersect(c("tf_count","ue_count","tf_log1p","ue_log1p","tf_binary","ue_binary","vpd_max_q"), names(panel))
d2$na_counts_2012plus <- panel[year >= 2012, lapply(.SD, function(x) sum(is.na(x))), .SDcols = key_vars]

state_codes <- sort(unique(as.integer(substr(as.character(panel$code_muni), 1, 2))))

d2_scalar <- data.table(
  metric = c("panel_years_min","panel_years_max","escape_years_min","escape_years_max",
             "n_na_key_panel","n_na_key_escape","n_dup_keys_panel","n_dup_keys_escape",
             "n_name_collisions","escape_munis_total","escape_munis_unmatched",
             "escape_rows_total","escape_rows_matched","escape_row_match_rate",
             "n_missing_year_quarters_in_escape","escape_rows_with_failed_tiles",
             "failed_tiles_log_rows","panel_rows_2012plus_after_escape_max_year",
             "panel_rows_2012plus_before_escape_min_year","n_state_codes",
             "state_codes_outside_ibge"),
  value = c(panel_years, esc_years, n_na_key_panel, n_na_key_escape, n_dup_panel, n_dup_escape,
            length(collisions), uniqueN(escape$code_muni), length(esc_munis_unmatched),
            nrow(escape), esc_rows_matched, esc_rows_matched / nrow(escape),
            nrow(missing_yq), n_failed_rows, nrow(failed_log), panel_rows_after_escape,
            panel_rows_before_escape_2012plus, length(state_codes),
            sum(!state_codes %in% uf_map$state_code)))
save_tab(d2_scalar, "d2_merge_scalars")
save_tab(d2$match_by_year, "d2_escape_record_share_by_year")
save_tab(d2$escape_rows_by_yq, "d2_escape_rows_by_year_quarter")
save_tab(missing_yq, "d2_missing_year_quarters")
save_tab(rbind(cbind(side = "panel", d2$panel_code_nchar), cbind(side = "escape", d2$escape_code_nchar)), "d2_code_nchar")
save_tab(data.table(collision = collisions), "d2_name_collisions")
save_tab(data.table(code_muni = esc_munis_unmatched), "d2_escape_munis_unmatched")
save_tab(d2$na_counts_2012plus, "d2_na_counts_2012plus")
if (nrow(failed_by_year) > 0) save_tab(failed_by_year, "d2_failed_tiles_by_year")
if (nrow(failed_log) > 0) save_tab(failed_log, "d2_failed_tiles_log")

summary_lines <- c(summary_lines, "## D2 merge (C-001, C-005, C-006, C-011, C-016)",
  sprintf("- Escape years %d-%d; panel years %d-%d", esc_years[1], esc_years[2], panel_years[1], panel_years[2]),
  sprintf("- Escape row match rate: %.4f (%d of %d); unmatched escape munis: %d",
          esc_rows_matched / nrow(escape), esc_rows_matched, nrow(escape), length(esc_munis_unmatched)),
  sprintf("- Duplicate keys: panel %d, escape %d; NA keys: panel %d, escape %d",
          n_dup_panel, n_dup_escape, n_na_key_panel, n_na_key_escape),
  sprintf("- Name collisions (C-005): %s", if (length(collisions)) paste(collisions, collapse = ", ") else "none"),
  sprintf("- Year-quarters with zero escape rows (all tiles failed or no fire anywhere): %d", nrow(missing_yq)),
  sprintf("- Escape rows with n_failed_tiles > 0: %s; failed-tile log rows: %d", n_failed_rows, nrow(failed_log)),
  sprintf("- Panel rows (2012+) after last escape year, which master.R zero-fills: %d", panel_rows_after_escape),
  sprintf("- State codes outside IBGE list (C-016): %d", sum(!state_codes %in% uf_map$state_code)),
  "")

# =============================================================================
# Build the analysis sample exactly as master.R does (as-run sample)
# =============================================================================
# Sample rules copied from master.R on fix/2026-12-10 @ aba9881 (lines 217-388):
# (1) escape year coverage: 2012 <= year, min(escape$year) <= year <= max(escape$year)
# (2) failed tiles: in each year-quarter listed in failed_tiles.csv, drop every
#     municipality in a state covered by a failed tile (TILE_STATE_MAP)
# (3) zero-fill escape variables
# (4) common complete-case sample over the 01-03 model variables (C-011)
# master.R's consistency stops (flagged quarters missing from failed_tiles.csv,
# sample quarters with no escape rows) are not repeated here: D2 reports them.
# DIAG_EXPECTED_N (default 284070 = headline N of the 2026-12-11/12 runs) is
# asserted at the end; set it to "" for the synthetic test.
cat("\n--- Building the headline analysis sample (replicates master.R on fix/2026-12-10) ---\n")
escape[, in_escape := NULL]
merged <- merge(panel, escape, by = c("code_muni", "year", "quarter"), all.x = TRUE)
stopifnot(nrow(merged) == nrow(panel))

# (1) year bounds
ESC_YEAR_MIN <- min(escape$year)
ESC_YEAR_MAX <- max(escape$year)
merged_esc <- merged[year >= 2012 & year >= ESC_YEAR_MIN & year <= ESC_YEAR_MAX]
cat(sprintf("  Years %d-%d: %d rows\n", max(2012L, ESC_YEAR_MIN), ESC_YEAR_MAX, nrow(merged_esc)))

# (2) failed-tile drop. TILE_STATE_MAP and UF_IBGE copied from master.R
# (which copies them from code/escape_classification/03_classify_fires.py).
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
UF_IBGE <- c(RO = 11L, AC = 12L, AM = 13L, RR = 14L, PA = 15L, AP = 16L, TO = 17L,
             MA = 21L, PI = 22L, CE = 23L, RN = 24L, PB = 25L, PE = 26L, AL = 27L,
             SE = 28L, BA = 29L, MG = 31L, ES = 32L, RJ = 33L, SP = 35L, PR = 41L,
             SC = 42L, RS = 43L, MS = 50L, MT = 51L, GO = 52L, DF = 53L)
if (nrow(failed_log) > 0) {
  stopifnot("failed_tiles.csv lacks year / month / tile" = all(c("year", "month", "tile") %in% names(failed_log)))
  ft <- copy(failed_log)
  ft[, year := as.integer(year)]
  ft[, quarter := (as.integer(month) - 1L) %/% 3L + 1L]
  unknown_tiles <- setdiff(unique(ft$tile), names(TILE_STATE_MAP))
  if (length(unknown_tiles) > 0) stop(sprintf("failed_tiles.csv has tiles not in TILE_STATE_MAP: %s", paste(unknown_tiles, collapse = ", ")))
  n_before_tiles <- nrow(merged_esc)
  fail_yq <- unique(ft[, .(year, quarter)])
  for (r in seq_len(nrow(fail_yq))) {
    y <- fail_yq$year[r]; q <- fail_yq$quarter[r]
    tiles_yq <- unique(ft[year == y & quarter == q, tile])
    states_yq <- character(0)
    for (tl in tiles_yq) states_yq <- c(states_yq, TILE_STATE_MAP[[tl]])
    states_yq <- sort(unique(states_yq))
    codes_yq <- unname(UF_IBGE[states_yq])
    drop_rows <- merged_esc$year == y & merged_esc$quarter == q &
      as.integer(substr(as.character(merged_esc$code_muni), 1, 2)) %in% codes_yq
    cat(sprintf("  Failed-tile drop: %dQ%d states %s: %d rows\n", y, q, paste(states_yq, collapse = ","), sum(drop_rows)))
    merged_esc <- merged_esc[!drop_rows]
  }
  cat(sprintf("  Failed-tile drop total: %d rows (%d -> %d)\n",
              n_before_tiles - nrow(merged_esc), n_before_tiles, nrow(merged_esc)))
} else {
  cat("  No failed_tiles.csv rows: no failed-tile drop\n")
}

# (3) zero-fill escape variables (no escape row = no fire)
merged_esc[, has_escape_row := as.integer(!is.na(total_fire_area_km2))]
escape_vars <- c("n_total_scars","n_escaped_scars","n_contained_scars","n_uncovered_scars",
                 "total_fire_area_km2","escaped_area_km2","contained_area_km2","uncovered_area_km2",
                 "max_scar_km2","max_properties_crossed","pct_escaped",
                 "escaped_binary","escaped_intensive","contained_binary")
for (v in escape_vars) {
  if (v %in% names(merged_esc)) merged_esc[is.na(get(v)), (v) := 0]
}

# (4) common complete-case sample (master.R model_vars)
model_vars <- c("tf_count", "ue_count", "tf_log1p", "ue_log1p", "tf_binary", "ue_binary", "vpd_max_q",
                "escaped_area_km2", "contained_area_km2", "total_fire_area_km2",
                "uncovered_area_km2", "max_properties_crossed", "escaped_intensive")
stopifnot("model variables missing from the merged data" = all(model_vars %in% names(merged_esc)))
n_before_cc <- nrow(merged_esc)
merged_esc <- merged_esc[complete.cases(merged_esc[, ..model_vars])]
cat(sprintf("  Complete-case drop: %d rows\n", n_before_cc - nrow(merged_esc)))
merged_esc[, yq := paste0(year, "Q", quarter)]
merged_esc[, state_code := as.integer(substr(as.character(code_muni), 1, 2))]
merged_esc <- merge(merged_esc, uf_map, by = "state_code", all.x = TRUE)
cat(sprintf("Headline sample: %d rows, %d munis, %d year-quarters\n",
            nrow(merged_esc), uniqueN(merged_esc$code_muni), uniqueN(merged_esc$yq)))
EXPECTED_N <- Sys.getenv("DIAG_EXPECTED_N", "284070")
if (nzchar(EXPECTED_N) && nrow(merged_esc) != as.integer(EXPECTED_N)) {
  stop(sprintf("Diagnostics sample has %d rows; headline N is %s. The sample rules no longer match master.R.",
               nrow(merged_esc), EXPECTED_N))
}
summary_lines <- c(summary_lines, "## Sample",
  sprintf("- Headline sample rebuilt: %d rows, %d munis, %d year-quarters (expected N: %s)",
          nrow(merged_esc), uniqueN(merged_esc$code_muni), uniqueN(merged_esc$yq),
          if (nzchar(EXPECTED_N)) EXPECTED_N else "not checked"), "")
stopifnot(all(c("escaped_area_km2","contained_area_km2","uncovered_area_km2",
                "total_fire_area_km2","vpd_max_q") %in% names(merged_esc)))

# =============================================================================
# D1b: escape coverage by state (C-104)
# =============================================================================
if (run_section("D1b")) {
  cat("\n--- D1b: coverage by state ---\n")
  d1b <- merged_esc[, .(
    rows = .N,
    fire_rows = sum(total_fire_area_km2 > 0),
    total_area = sum(total_fire_area_km2),
    escaped_area = sum(escaped_area_km2),
    contained_area = sum(contained_area_km2),
    uncovered_area = sum(uncovered_area_km2)
  ), by = .(state_code, uf)][order(state_code)]
  d1b[, uncovered_share := fifelse(total_area > 0, uncovered_area / total_area, NA_real_)]
  d1b[, escaped_share := fifelse(total_area > 0, escaped_area / total_area, NA_real_)]
  fire_noncar <- merged_esc[total_fire_area_km2 > 0,
                            .(share_fire_rows_no_car_match = mean(escaped_area_km2 + contained_area_km2 == 0)),
                            by = state_code]
  d1b <- merge(d1b, fire_noncar, by = "state_code", all.x = TRUE)
  d1b[, priority_state := uf %in% PRIORITY_STATES]
  d1b[, structural_zero_suspect := !is.na(uncovered_share) & uncovered_share > 0.99]
  save_tab(d1b, "d1b_coverage_by_state")
  n_struct <- d1b[structural_zero_suspect == TRUE, .N]
  summary_lines <- c(summary_lines, "## D1b coverage by state (C-104)",
    sprintf("- States with uncovered share > 0.99 (structural-zero suspects): %d (%s)",
            n_struct, paste(d1b[structural_zero_suspect == TRUE, uf], collapse = ", ")),
    sprintf("- Rows in those states: %d of %d (%.1f%%)",
            d1b[structural_zero_suspect == TRUE, sum(rows)], nrow(merged_esc),
            100 * d1b[structural_zero_suspect == TRUE, sum(rows)] / nrow(merged_esc)),
    "- Cross-check with D1 (CAR directories on disk) in 01_geometry output.", "")
} else {
  cat("\n--- D1b: skipped (DIAG_SECTIONS) ---\n")
}

# =============================================================================
# D3: first stages by fire type, RF/IV identity, composition test (C-101)
# =============================================================================
if (run_section("D3")) {
  cat("\n--- D3: first stages and composition test ---\n")
  area_sum_gap <- merged_esc[, max(abs(escaped_area_km2 + contained_area_km2 + uncovered_area_km2 - total_fire_area_km2))]
  cat(sprintf("  max |esc+con+unc - total| = %.3e\n", area_sum_gap))

  fire_types <- c("escaped_area_km2", "contained_area_km2", "uncovered_area_km2", "total_fire_area_km2")
  d3_fs <- data.table()
  for (ft in fire_types) {
    fs <- feols(as.formula(paste(ft, "~ vpd_max_q | code_muni + yq")),
                data = merged_esc, cluster = ~code_muni + yq)
    d3_fs <- rbind(d3_fs, data.table(
      fire_type = ft, pi = coef(fs)["vpd_max_q"], se = se(fs)["vpd_max_q"],
      t = tstat(fs)["vpd_max_q"], F_cluster = tstat(fs)["vpd_max_q"]^2, nobs = nobs(fs),
      mean_dep = mean(merged_esc[[ft]])))
  }
  save_tab(d3_fs, "d3_first_stages")

  outcomes <- intersect(c("tf_count","ue_count","tf_binary","ue_binary","tf_log1p","ue_log1p"), names(merged_esc))
  d3_rf <- data.table()
  for (y in outcomes) {
    rf_mod <- feols(as.formula(paste(y, "~ vpd_max_q | code_muni + yq")),
                    data = merged_esc, cluster = ~code_muni + yq)
    rf_b <- unname(coef(rf_mod)["vpd_max_q"])
    row <- data.table(outcome = y, rf = rf_b, rf_se = se(rf_mod)["vpd_max_q"],
                      rf_p = pvalue(rf_mod)["vpd_max_q"], nobs = nobs(rf_mod))
    for (ft in c("escaped_area_km2", "contained_area_km2", "total_fire_area_km2")) {
      iv <- feols(as.formula(paste(y, "~ 1 | code_muni + yq |", ft, "~ vpd_max_q")),
                  data = merged_esc, cluster = ~code_muni + yq)
      b <- unname(coef(iv)[paste0("fit_", ft)])
      pi_ft <- d3_fs[fire_type == ft, pi]
      short <- sub("_area_km2|_fire_area_km2", "", ft)
      row[, (paste0("iv_", short)) := b]
      row[, (paste0("iv_", short, "_p")) := pvalue(iv)[paste0("fit_", ft)]]
      row[, (paste0("identity_gap_", short)) := b * pi_ft - rf_b]
    }
    d3_rf <- rbind(d3_rf, row, fill = TRUE)
  }
  save_tab(d3_rf, "d3_reduced_forms_and_iv")

  # Composition parameter theta: does VPD shift the escaped SHARE of fire?
  sbar <- merged_esc[, sum(escaped_area_km2) / sum(total_fire_area_km2)]
  merged_esc[, comp_y := escaped_area_km2 - sbar * total_fire_area_km2]
  th <- feols(comp_y ~ vpd_max_q | code_muni + yq, data = merged_esc, cluster = ~code_muni + yq)
  theta_hat <- coef(th)["vpd_max_q"]

  # Cluster bootstraps with sbar re-estimated in every draw (seed 123)
  boot_theta <- function(cluster_var, B) {
    set.seed(123)
    ids <- unique(merged_esc[[cluster_var]])
    out <- rep(NA_real_, B)
    for (b in seq_len(B)) {
      draw <- data.table(cl = sample(ids, replace = TRUE))
      setnames(draw, "cl", cluster_var)
      bd <- merged_esc[draw, on = cluster_var, allow.cartesian = TRUE]
      s_b <- bd[, sum(escaped_area_km2) / sum(total_fire_area_km2)]
      bd[, cy := escaped_area_km2 - s_b * total_fire_area_km2]
      fit <- tryCatch(feols(cy ~ vpd_max_q | code_muni + yq, data = bd), error = function(e) NULL)
      if (!is.null(fit)) out[b] <- coef(fit)["vpd_max_q"]
      if (b %% 50 == 0) cat(sprintf("    %s bootstrap %d/%d\n", cluster_var, b, B))
    }
    out
  }
  bt_muni  <- boot_theta("code_muni", N_BOOT_THETA)
  bt_state <- boot_theta("state_code", N_BOOT_THETA)
  d3_theta <- data.table(
    sbar = sbar, theta = theta_hat, theta_se_cluster = se(th)["vpd_max_q"],
    theta_p_cluster = pvalue(th)["vpd_max_q"],
    boot_muni_valid = sum(!is.na(bt_muni)),
    boot_muni_ci_low = quantile(bt_muni, 0.025, na.rm = TRUE), boot_muni_ci_high = quantile(bt_muni, 0.975, na.rm = TRUE),
    boot_state_valid = sum(!is.na(bt_state)),
    boot_state_ci_low = quantile(bt_state, 0.025, na.rm = TRUE), boot_state_ci_high = quantile(bt_state, 0.975, na.rm = TRUE),
    pi_esc_over_pi_tot = d3_fs[fire_type == "escaped_area_km2", pi] / d3_fs[fire_type == "total_fire_area_km2", pi],
    area_sum_gap = area_sum_gap)
  save_tab(d3_theta, "d3_composition_theta")
  merged_esc[, comp_y := NULL]

  fs_txt <- paste(sprintf("%s pi=%.4g (F=%.1f)", sub("_area_km2|_fire_area_km2", "", d3_fs$fire_type),
                          d3_fs$pi, d3_fs$F_cluster), collapse = "; ")
  summary_lines <- c(summary_lines, "## D3 first stages and composition (C-101)",
    sprintf("- First stages: %s", fs_txt),
    sprintf("- pi_esc / pi_tot = %.3f vs sbar (escaped share of fire area) = %.3f", d3_theta$pi_esc_over_pi_tot, sbar),
    sprintf("- theta = %.4g; cluster p = %.3g; muni-boot 95%% CI [%.4g, %.4g]; state-boot 95%% CI [%.4g, %.4g]",
            theta_hat, d3_theta$theta_p_cluster, d3_theta$boot_muni_ci_low, d3_theta$boot_muni_ci_high,
            d3_theta$boot_state_ci_low, d3_theta$boot_state_ci_high),
    sprintf("- Max RF/IV identity gap: %.3e (should be ~0)",
            max(abs(unlist(d3_rf[, .SD, .SDcols = patterns("^identity_gap")])), na.rm = TRUE)),
    "- Reading: pi_con and pi_unc both ~0 suggests the exclusion problem is small; theta CI excluding 0 means VPD shifts the mix toward escape; theta ~0 means escape adds nothing beyond total fire.",
    "")
} else {
  cat("\n--- D3: skipped (DIAG_SECTIONS) ---\n")
}

# =============================================================================
# D4: inspected vs tf_binary; inspections and rescue files (C-108, P-d)
# =============================================================================
if (run_section("D4")) {
  cat("\n--- D4: enforcement variables ---\n")
  d4 <- data.table(metric = character(), value = character())
  if (all(c("inspected", "tf_binary") %in% names(panel))) {
    ct <- panel[, .N, by = .(inspected, tf_binary)][order(inspected, tf_binary)]
    save_tab(ct, "d4_inspected_by_tf_binary")
    d4 <- rbind(d4, data.table(
      metric = c("sum_inspected", "sum_tf_binary", "identical_vectors"),
      value = c(as.character(panel[, sum(inspected, na.rm = TRUE)]),
                as.character(panel[, sum(tf_binary, na.rm = TRUE)]),
                as.character(panel[, isTRUE(all.equal(as.integer(inspected), as.integer(tf_binary)))]))))
  } else {
    d4 <- rbind(d4, data.table(metric = "inspected_in_panel", value = "FALSE"))
  }
  if (all(c("n_operations", "tf_count") %in% names(panel))) {
    d4 <- rbind(d4, data.table(metric = "rows_ops_pos_tf_zero",
                               value = panel[n_operations > 0 & tf_count == 0, .N]))
  }
  insp_path <- file.path(BASE_DIR, "inspections_by_mun_month.dta")
  resc_path <- file.path(BASE_DIR, "rescues_by_source.dta")
  d4 <- rbind(d4, data.table(metric = c("inspections_file_exists", "rescues_file_exists"),
                             value = c(file.exists(insp_path), file.exists(resc_path))))
  if (file.exists(insp_path) && requireNamespace("haven", quietly = TRUE)) {
    insp <- as.data.table(haven::read_dta(insp_path))
    save_tab(data.table(column = names(insp)), "d4_inspections_columns")
    ycol <- intersect(c("year", "ano", "Year"), names(insp))
    d4 <- rbind(d4, data.table(metric = c("inspections_rows", "inspections_year_range"),
                               value = c(nrow(insp), if (length(ycol)) paste(range(insp[[ycol[1]]], na.rm = TRUE), collapse = "-") else "no year column")))
  }
  if (file.exists(resc_path) && requireNamespace("haven", quietly = TRUE)) {
    resc <- as.data.table(haven::read_dta(resc_path, n_max = 1000))
    save_tab(data.table(column = names(resc)), "d4_rescues_columns")
    sector_cols <- grep("sector|setor|cnae|ativ|urban|rural", names(resc), ignore.case = TRUE, value = TRUE)
    d4 <- rbind(d4, data.table(metric = "rescues_sector_like_columns",
                               value = if (length(sector_cols)) paste(sector_cols, collapse = ";") else "none"))
  }
  save_tab(d4, "d4_enforcement")
  summary_lines <- c(summary_lines, "## D4 enforcement (C-108, P-d)",
                     paste0("- ", d4$metric, ": ", d4$value), "")
} else {
  cat("\n--- D4: skipped (DIAG_SECTIONS) ---\n")
}

# =============================================================================
# D5 and D10: nobs by model; run health from the last pipeline run
# =============================================================================
if (run_section("D5")) {
  cat("\n--- D5/D10: last-run model objects ---\n")
  d5 <- data.table()
  for (f in c("all_models.rds", "robust_models.rds")) {
    p <- file.path(RUN_OUT, f)
    if (!file.exists(p)) { cat(sprintf("  %s not found\n", f)); next }
    mods <- readRDS(p)
    for (nm in names(mods)) {
      md <- mods[[nm]]
      if (is.null(md) || !inherits(md, "fixest")) {
        d5 <- rbind(d5, data.table(file = f, model = nm, nobs = NA_integer_, n_munis = NA_integer_, status = "NULL/failed"))
        next
      }
      nmun <- if (!is.null(md$fixef_sizes) && "code_muni" %in% names(md$fixef_sizes)) md$fixef_sizes[["code_muni"]] else NA_integer_
      d5 <- rbind(d5, data.table(file = f, model = nm, nobs = nobs(md), n_munis = nmun, status = "ok"))
    }
  }
  if (nrow(d5) > 0) {
    d5[, share_of_sample := nobs / nrow(merged_esc)]
    save_tab(d5, "d5_nobs_by_model")
  }

  d10 <- data.table(metric = character(), value = character())
  bpath <- file.path(RUN_OUT, "cf_bootstrap_results.rds")
  if (file.exists(bpath)) {
    br <- readRDS(bpath)
    for (nm in names(br)) {
      d10 <- rbind(d10, data.table(metric = paste0("cf_boot_valid_", nm),
                                   value = sum(!is.na(br[[nm]][, "escaped_area_km2"]))))
    }
  }
  lpath <- file.path(RUN_OUT, "leave_one_out_state.csv")
  if (file.exists(lpath)) {
    loo <- fread(lpath)
    d10 <- rbind(d10, data.table(metric = "loo_rows_expected_vs_found",
                                 value = sprintf("%d of %d", nrow(loo), 4L * uniqueN(merged_esc$state_code))))
  }
  apath <- file.path(RUN_OUT, "ar_confidence_sets.rds")
  if (file.exists(apath)) {
    ar <- readRDS(apath)
    for (nm in names(ar)) {
      a <- ar[[nm]]
      lo_edge <- a$point - 5 * abs(a$point); hi_edge <- a$point + 5 * abs(a$point)
      at_edge <- isTRUE(abs(a$ci_low - lo_edge) < 1e-12 * max(1, abs(lo_edge))) ||
                 isTRUE(abs(a$ci_high - hi_edge) < 1e-12 * max(1, abs(hi_edge)))
      d10 <- rbind(d10, data.table(metric = paste0("ar_at_grid_edge_", nm), value = at_edge))
    }
  }
  tpath <- file.path(RUN_OUT, "stress_tipping_summary.csv")
  if (file.exists(tpath)) {
    tp <- fread(tpath)
    d10 <- rbind(d10, data.table(metric = c("tipping_rows", "tipping_na"),
                                 value = c(nrow(tp), sum(is.na(tp$tipping_sd)))))
  }
  if (nrow(d5) > 0 && "naive_ols_count_tf" %in% d5$model) {
    am <- readRDS(file.path(RUN_OUT, "all_models.rds"))
    nb <- am[["naive_ols_count_tf"]]
    if (!is.null(nb)) d10 <- rbind(d10, data.table(metric = "naive_ols_count_tf_p", value = signif(pvalue(nb)["escaped_area_km2"], 4)))
  }
  save_tab(d10, "d10_run_health")
  summary_lines <- c(summary_lines, "## D5/D10 last run (C-007, C-002, C-003, C-004, G-007)",
    if (nrow(d5) > 0) sprintf("- Models: %d; NULL/failed: %d; min nobs share: %.3f (PPML expected lower)",
                              nrow(d5), d5[status != "ok", .N], d5[status == "ok", min(share_of_sample)]) else "- No model RDS files found",
    paste0("- ", d10$metric, ": ", d10$value), "")
} else {
  cat("\n--- D5: skipped (DIAG_SECTIONS) ---\n")
}

# =============================================================================
# D9: serial and spatial dependence (C-123)
# =============================================================================
if (run_section("D9")) {
  cat("\n--- D9: dependence ---\n")
  merged_esc[, vpd_resid := residuals(feols(vpd_max_q ~ 1 | code_muni + yq, data = merged_esc), na.rm = FALSE)]
  rf_tf <- feols(tf_binary ~ vpd_max_q | code_muni + yq, data = merged_esc)
  merged_esc[, rf_resid := residuals(rf_tf, na.rm = FALSE)]
  sq <- merged_esc[, .(vpd_resid = mean(vpd_resid, na.rm = TRUE), rf_resid = mean(rf_resid, na.rm = TRUE)),
                   by = .(state_code, year, quarter)][order(state_code, year, quarter)]
  d9_ar <- data.table()
  for (s in sort(unique(sq$state_code))) {
    x <- sq[state_code == s]
    if (nrow(x) < 8) next
    d9_ar <- rbind(d9_ar, data.table(
      state_code = s,
      ar1_vpd = acf(x$vpd_resid, lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2],
      ar1_rf  = acf(x$rf_resid,  lag.max = 1, plot = FALSE, na.action = na.pass)$acf[2]))
  }
  save_tab(d9_ar, "d9_state_quarter_ar1")

  moran_mean <- NA_real_
  if (file.exists(ADJ_PATH)) {
    adj <- fread(ADJ_PATH)   # columns: code_muni_a, code_muni_b (undirected, each pair once)
    stopifnot(all(c("code_muni_a", "code_muni_b") %in% names(adj)))
    yqs <- sort(unique(merged_esc$yq))
    d9_moran <- data.table()
    for (q in yqs) {
      z <- merged_esc[yq == q & !is.na(vpd_resid), .(code_muni, z = vpd_resid - mean(vpd_resid))]
      e <- merge(merge(adj, z, by.x = "code_muni_a", by.y = "code_muni"), z,
                 by.x = "code_muni_b", by.y = "code_muni", suffixes = c("_a", "_b"))
      if (nrow(e) == 0) next
      n <- nrow(z); W <- 2 * nrow(e)
      I <- (n / W) * (2 * sum(e$z_a * e$z_b)) / sum(z$z^2)
      d9_moran <- rbind(d9_moran, data.table(yq = q, moran_I = I, n = n, edges = nrow(e)))
    }
    save_tab(d9_moran, "d9_moran_vpd_resid")
    moran_mean <- mean(d9_moran$moran_I)
  }
  summary_lines <- c(summary_lines, "## D9 dependence (C-123)",
    sprintf("- Median state AR(1): residualised VPD %.3f; RF residual %.3f",
            median(d9_ar$ar1_vpd, na.rm = TRUE), median(d9_ar$ar1_rf, na.rm = TRUE)),
    sprintf("- Mean Moran's I of residualised VPD across quarters: %s",
            if (is.na(moran_mean)) "not computed (no adjacency file yet)" else sprintf("%.3f", moran_mean)),
    "- Thresholds (robustness plan): AR(1) > 0.5 or Moran's I > 0.3 means C-123 is Major and Conley/state SEs are needed.", "")
} else {
  cat("\n--- D9: skipped (DIAG_SECTIONS) ---\n")
}

writeLines(summary_lines, file.path(DIAG_OUT, "summary_R.md"))
cat(sprintf("\n=== Diagnostics complete: %s ===\n", Sys.time()))
