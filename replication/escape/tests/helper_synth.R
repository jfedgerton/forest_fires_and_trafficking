# =============================================================================
# helper_synth.R -- shared synthetic-data harness for replication/escape tests
# =============================================================================
# Sourced by tests/test_*.R. Writes a synthetic panel + escape file into a
# temporary BASE_DIR and runs master.R against it via ESCAPE_BASE_DIR.
# Real data are on Roar only; nothing here touches them.
# Seed 123 throughout.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})

# test_dir must be defined by the calling test before sourcing this file
stopifnot(exists("test_dir"))
ESC_DIR <- normalizePath(file.path(test_dir, ".."))
MASTER  <- file.path(ESC_DIR, "master.R")
stopifnot(file.exists(MASTER))

n_fail <- 0L
check <- function(ok, msg) {
  ok <- isTRUE(ok)
  cat(sprintf("  [%s] %s\n", if (ok) "PASS" else "FAIL", msg))
  if (!ok) n_fail <<- n_fail + 1L
  invisible(ok)
}
finish <- function(test_name) {
  if (n_fail > 0L) {
    cat(sprintf("\n%s: %d check(s) FAILED\n", test_name, n_fail))
    quit(status = 1, save = "no")
  }
  cat(sprintf("\n%s: all checks passed\n", test_name))
}

# ---------------------------------------------------------------------------
# Synthetic data: 3 states x 30 munis (7-digit codes), quarterly panel
# ---------------------------------------------------------------------------
make_synth <- function(seed = 123, years = 2010:2025, esc_years = 2012:2024,
                       n_per_state = 30L) {
  set.seed(seed)
  munis <- integer(0)
  for (s in c(11L, 12L, 13L)) {
    munis <- c(munis, s * 100000L + seq_len(n_per_state) * 10L + 5L)
  }
  panel <- CJ(code_muni_7 = munis, year = as.integer(years), quarter = 1:4)
  muni_fe <- data.table(code_muni_7 = munis, a = rnorm(length(munis), 0, 0.5))
  panel <- merge(panel, muni_fe, by = "code_muni_7")
  panel[, vpd_max_q := 1 + 0.3 * quarter + a + rnorm(.N)]
  # Fire areas (km2), driven by vpd
  panel[, fire_on := runif(.N) < 0.7]
  panel[, total := fifelse(fire_on, pmax(0, 0.8 * vpd_max_q + rnorm(.N)), 0)]
  panel[, esc_share := rbeta(.N, 2, 3)]
  panel[, escaped := total * esc_share]
  panel[, contained := (total - escaped) * 0.7]
  panel[, uncovered := total - escaped - contained]
  # Outcomes
  panel[, tf_count := rpois(.N, exp(-1.2 + 0.3 * escaped + a))]
  panel[, ue_count := rpois(.N, exp(-1.0 + 0.2 * escaped + a))]
  panel[, tf_log1p := log1p(tf_count)]
  panel[, ue_log1p := log1p(ue_count)]
  panel[, tf_binary := as.integer(tf_count > 0)]
  panel[, ue_binary := as.integer(ue_count > 0)]

  escape <- panel[total > 0 & year %in% esc_years,
                  .(code_muni = code_muni_7, year, quarter,
                    n_total_scars = 3L, n_escaped_scars = 1L,
                    n_contained_scars = 1L, n_uncovered_scars = 1L,
                    total_fire_area_km2 = total, escaped_area_km2 = escaped,
                    contained_area_km2 = contained, uncovered_area_km2 = uncovered,
                    max_scar_km2 = total / 2, max_properties_crossed = 2L,
                    pct_escaped = escaped / total,
                    escaped_binary = as.integer(escaped > 0),
                    escaped_intensive = log1p(escaped),
                    contained_binary = as.integer(contained > 0),
                    n_failed_tiles = 0L)]
  panel <- panel[, .(code_muni_7, year, quarter, vpd_max_q,
                     tf_count, ue_count, tf_log1p, ue_log1p, tf_binary, ue_binary)]
  list(panel = panel, escape = escape)
}

write_synth <- function(base, sd) {
  dir.create(file.path(base, "code/escape_classification/output/escape"),
             recursive = TRUE, showWarnings = FALSE)
  fwrite(sd$panel, file.path(base, "analysis_panel.csv.gz"), compress = "gzip")
  fwrite(sd$escape, file.path(base, "code/escape_classification/output/escape/escape_quarterly.csv"))
  invisible(base)
}

new_base <- function(tag) {
  b <- file.path(tempdir(), paste0("esc_", tag, "_", as.integer(runif(1) * 1e8)))
  dir.create(b, recursive = TRUE)
  normalizePath(b)
}

# Run master.R (sourced, so objects can be saved) against a synthetic BASE_DIR.
# stages: e.g. "none" (load + merge only), "analysis", "robust", "tables".
run_master <- function(base, stages = "none", save = c("merged_esc"),
                       wd = tempdir()) {
  out_rds <- file.path(base, "objs.rds")
  if (file.exists(out_rds)) file.remove(out_rds)
  save_vec <- paste0("c(", paste(sprintf('"%s"', save), collapse = ","), ")")
  expr <- sprintf('source("%s"); saveRDS(mget(intersect(%s, ls())), "%s")',
                  MASTER, save_vec, out_rds)
  old <- setwd(wd); on.exit(setwd(old))
  res <- suppressWarnings(system2("Rscript", c("-e", shQuote(expr), stages),
                                  env = paste0("ESCAPE_BASE_DIR=", base),
                                  stdout = TRUE, stderr = TRUE))
  status <- attr(res, "status"); if (is.null(status)) status <- 0L
  objs <- if (file.exists(out_rds)) readRDS(out_rds) else NULL
  list(status = status, out = res, objs = objs)
}

# Evaluate the top-level expressions of `file` whose first line lies between the
# first line matching start_pat and the first later line matching end_pat.
eval_block <- function(file, start_pat, end_pat, env) {
  lines <- readLines(file)
  s <- grep(start_pat, lines)[1]
  if (is.na(s)) stop("eval_block: start pattern not found: ", start_pat)
  e <- grep(end_pat, lines); e <- e[e > s][1]
  if (is.na(e)) stop("eval_block: end pattern not found: ", end_pat)
  ex <- parse(file, keep.source = TRUE)
  sr <- attr(ex, "srcref")
  n_run <- 0L
  for (k in seq_along(ex)) {
    first <- sr[[k]][1]
    if (first >= s && first <= e) {
      eval(ex[[k]], envir = env)
      n_run <- n_run + 1L
    }
  }
  if (n_run == 0L) stop("eval_block: no expressions in range")
  invisible(n_run)
}

# Load master.R's provenance / checkpoint helpers into a test environment that
# already has OUT_DIR and DATA_MD5 (used when evaluating script blocks).
prep_01_env <- function(env) {
  if (is.null(env$OUT_DIR)) stop("prep_01_env: env$OUT_DIR not set")
  if (is.null(env$DATA_MD5)) env$DATA_MD5 <- "test"
  if (is.null(env$CKPT_EVERY)) env$CKPT_EVERY <- 250L
  eval_block(MASTER, "^# Output provenance and checkpoints", "^# end provenance and checkpoints", env)
  invisible(env)
}

# For evaluating 04 blocks on outputs produced inside a test: load the helpers
# and stamp (with env$DATA_MD5) any .rds/.csv in OUT_DIR that has no stamp yet,
# standing in for the stage that would have written it.
prep_04_env <- function(env) {
  prep_01_env(env)
  for (f in list.files(env$OUT_DIR, pattern = "\\.(rds|csv)$", full.names = TRUE)) {
    if (!file.exists(paste0(f, ".md5stamp"))) env$stamp_output(f)
  }
  invisible(env)
}
