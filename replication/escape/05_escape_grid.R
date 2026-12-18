# =============================================================================
# 05_escape_grid.R: association of escaped fire with trafficking across every
# operationalization (Jared, 2026-12-15: "if null, a sharp null; if
# significant, is it a measurement decision?").
#
# Grid: 7 escape definitions (D0-D6, national 27-state CAR)
#     x 5 forms (area km2, any escaped fire, log(1+area), share of burned area,
#                number of escaped scars)
#     x 12 outcome specs, 6 each for TF and UE: binary (OLS), count (OLS),
#       log(1 + count) (OLS), count (Poisson/PPML), and count among
#       municipality-quarters with at least one rescue (OLS and PPML)
#     x 5 timings (same quarter, lag 1, lag 2, lag 4 = same quarter a year
#       earlier, fire season Q3-Q4 only)
#     plus size thresholds (TF >= 7, 14, 28; UE >= 3, 7; OLS, see THRESHOLDS)
#   = 2,550 regressions: y ~ x | code_muni + yq, SEs two-way clustered by
#     municipality and year-quarter (same as naive_ols_* / naive_ppml_* in
#     01_analysis.R). PPML drops municipalities with no cases (smaller N);
#     its 1-SD effect is 100 * (exp(b * sd_x) - 1), a percent change.
#
# Sample: master.R's own data preparation (sourced, no stage run) for each
# definition, with 2020Q3 kept (no failed-tile drop). The share form uses
# only municipality-quarters with burned area > 0 (share undefined otherwise).
#
# Check: D2 / area / tf_count / same quarter must equal naive_ols_count_tf in
# output_national_D2/all_models.rds.
#
# Run: Rscript 05_escape_grid.R   (from replication/escape; writes
#      output_escape_grid/escape_grid.csv)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

# master.R runs every stage when it sees no trailing args; "none" matches no
# stage, so sourcing it only prepares the data.
if (!identical(commandArgs(trailingOnly = TRUE), "none")) {
  stop("Run as: Rscript 05_escape_grid.R none  (otherwise master.R would run all stages)")
}

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
DEF_DIR <- file.path(BASE, "code/escape_classification/output/escape_national/definitions")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
# Daily (space-time) scars, 2026-12-17: ESCAPE_GRID_TAG=daily_W<k> reads
# ESCAPE_DEF_DIR and writes escape_grid_<tag>.csv; escape_grid.csv untouched.
GRID_TAG <- Sys.getenv("ESCAPE_GRID_TAG", "")
if (nzchar(GRID_TAG)) {
  DEF_DIR <- Sys.getenv("ESCAPE_DEF_DIR")
  stopifnot(nzchar(DEF_DIR), dir.exists(DEF_DIR), !grepl("escape_national/definitions$", DEF_DIR))
}
GRID_FILE <- if (nzchar(GRID_TAG)) sprintf("escape_grid_%s.csv", GRID_TAG) else "escape_grid.csv"
cat("definitions:", DEF_DIR, " -> ", GRID_FILE, "\n")
dir.create(GRID_OUT, recursive = TRUE, showWarnings = FALSE)
MASTER <- file.path(BASE, "replication/escape/master.R")
EXPECTED_N <- 289640L

cat("=== 05_escape_grid.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")

defs <- c("D0_base", "D1_noCA", "D2_ov1px", "D3_ovhalfpx", "D4_date", "D5_spill",
          "D6_ov5px")  # D6: overlap >= 5 px, sensitivity check (2026-12-15)

# form name -> column in the escape file
forms <- c(area   = "escaped_area_km2",
           binary = "escaped_binary",
           log    = "escaped_intensive",
           share  = "pct_escaped",
           count  = "n_escaped_scars")
# Step 3 (Jared, 2026-12-15): the same grid for contained and total fire, to
# see whether any association is specific to escape. Total fire does not
# depend on the escape definition, so it runs once (definition "all"); its
# share form would be 1 and is left out.
exposure_forms <- list(
  escaped   = forms,
  contained = c(area = "contained_area_km2", binary = "contained_binary", log = "contained_log1p",
                share = "pct_contained", count = "n_contained_scars"),
  total     = c(area = "total_fire_area_km2", binary = "total_binary", log = "total_log1p",
                count = "n_total_scars"))
fire_cols <- unique(unlist(exposure_forms))

# outcome spec -> (outcome column, estimator, conditional on a rescue)
outcome_specs <- list()
for (o in c("tf", "ue")) {
  outcome_specs[[paste0(o, "_binary")]]         <- list(y = paste0(o, "_binary"), est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_count")]]          <- list(y = paste0(o, "_count"),  est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_log1p")]]          <- list(y = paste0(o, "_log1p"),  est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_count_ppml")]]     <- list(y = paste0(o, "_count"),  est = "ppml", cond = FALSE)
  outcome_specs[[paste0(o, "_count_pos")]]      <- list(y = paste0(o, "_count"),  est = "ols",  cond = TRUE)
  outcome_specs[[paste0(o, "_count_pos_ppml")]] <- list(y = paste0(o, "_count"),  est = "ppml", cond = TRUE)
}
# Size thresholds (Jared, 2026-12-15): binary "at least k rescued", OLS.
# Rule fixed before estimation: k = median, 75th and 90th percentile of the
# count among municipality-quarters with a rescue (2012-2024, N = 289,640),
# dropping any k = 1 (that is *_binary). Distribution checked on the outcome
# only: TF positives 1,709, p50 7, p75 14, p90 28; UE positives 7,612,
# p50 1, p75 3, p90 7.
THRESHOLDS <- list(tf = c(7L, 14L, 28L), ue = c(3L, 7L))
for (o in names(THRESHOLDS)) {
  for (k in THRESHOLDS[[o]]) {
    outcome_specs[[paste0(o, "_ge", k)]] <- list(y = paste0(o, "_ge", k), est = "ols", cond = FALSE)
  }
}
# Ordinal outcome (Jared, 2026-12-15): rescue count in ordered bands with the
# same cutpoints, TF 0 / 1-6 / 7-13 / 14-27 / 28+ (band 0-4), UE 0 / 1-2 /
# 3-6 / 7+ (band 0-3), estimated by OLS on the band number (Jared: OLS for
# now). Effect is % of the mean band, like the other OLS cells.
ORD_CUTS <- list(tf = c(1L, THRESHOLDS$tf), ue = c(1L, THRESHOLDS$ue))
for (o in names(ORD_CUTS)) {
  outcome_specs[[paste0(o, "_ordinal")]] <- list(y = paste0(o, "_band"), est = "ols", cond = FALSE)
}
outcomes <- names(outcome_specs)
# lead4 = fire in the same quarter one year LATER: a placebo (future fire
# cannot cause rescues now; a "significant" lead points to seasonality).
timings  <- c("t", "lag1", "lag2", "lag4", "season", "lead4")
lags     <- c(1L, 2L, 4L)

results <- list()

for (d in defs) {
  cat(sprintf("\n########## %s ##########\n", d))
  esc_file <- file.path(DEF_DIR, sprintf("escape_quarterly_%s.csv", d))
  stopifnot(file.exists(esc_file))

  # master.R data preparation only: the trailing arg "none" matches no stage.
  Sys.setenv(ESCAPE_FILE = esc_file,
             ESCAPE_OUT_DIR = file.path(GRID_OUT, paste0("master_scratch_assoc", if (nzchar(GRID_TAG)) paste0("_", GRID_TAG) else "")),
             ESCAPE_FAILED_TILES = file.path(BASE, "NONE_2020Q3_kept"))
  if (exists("merged_esc", envir = globalenv())) rm("merged_esc", envir = globalenv())
  source(MASTER, local = FALSE)
  dt <- copy(get("merged_esc", envir = globalenv()))

  if (nrow(dt) != EXPECTED_N) stop(sprintf("%s: %d rows, expected %d", d, nrow(dt), EXPECTED_N))
  for (o in names(THRESHOLDS)) {
    for (k in THRESHOLDS[[o]]) {
      dt[, paste0(o, "_ge", k) := as.integer(get(paste0(o, "_count")) >= k)]
    }
    # band number = how many cutpoints the count reaches (0 = no rescue)
    dt[, paste0(o, "_band") := findInterval(get(paste0(o, "_count")), ORD_CUTS[[o]])]
  }
  stopifnot(dt[tf_count == 0, all(tf_band == 0)], dt[tf_count >= 28, all(tf_band == 4)],
            dt[tf_count %in% 7:13, all(tf_band == 2)], dt[ue_count >= 7, all(ue_band == 3)])
  if (uniqueN(dt[, .(code_muni, year, quarter)]) != nrow(dt)) stop("duplicate muni-quarter keys")
  dt[, contained_log1p := log1p(contained_area_km2)]
  dt[, pct_contained := fifelse(total_fire_area_km2 > 0, contained_area_km2 / total_fire_area_km2, 0)]
  dt[, total_binary := as.integer(total_fire_area_km2 > 0)]
  dt[, total_log1p := log1p(total_fire_area_km2)]
  stopifnot(dt[, all(pct_escaped + pct_contained <= 1 + 1e-9)])
  for (v in fire_cols) {
    if (!(v %in% names(dt))) stop(sprintf("%s: column %s missing", d, v))
    if (anyNA(dt[[v]])) stop(sprintf("%s: NA in %s", d, v))
  }

  # Lags within municipality (panel is balanced: 5,570 munis x 52 quarters).
  setorder(dt, code_muni, year, quarter)
  dt[, t_index := year * 4L + quarter]
  for (k in lags) {
    dt[, gap := t_index - shift(t_index, k), by = code_muni]
    for (v in fire_cols) {
      dt[, paste0(v, "_lag", k) := shift(get(v), k), by = code_muni]
    }
    # A lag must be exactly k quarters back.
    dt[!is.na(gap) & gap != k, (paste0(fire_cols, "_lag", k)) := NA]
    dt[, gap := NULL]
  }
  # Lead (placebo): exactly 4 quarters ahead.
  dt[, gap := shift(t_index, 4L, type = "lead") - t_index, by = code_muni]
  for (v in fire_cols) dt[, paste0(v, "_lead4") := shift(get(v), 4L, type = "lead"), by = code_muni]
  dt[!is.na(gap) & gap != 4L, (paste0(fire_cols, "_lead4")) := NA]
  dt[, gap := NULL]

  for (tm in timings) {
   for (ex in names(exposure_forms)) {
    if (ex == "total" && d != defs[1]) next
    def_lab <- if (ex == "total") "all" else d
    fms <- exposure_forms[[ex]]
    for (f in names(fms)) {
      x <- fms[[f]]
      fire <- "total_fire_area_km2"
      if (startsWith(tm, "lag") || tm == "lead4") { x <- paste0(x, "_", tm); fire <- paste0(fire, "_", tm) }

      sub <- dt[!is.na(get(x))]
      if (tm == "season") sub <- sub[quarter %in% c(3L, 4L)]
      if (f == "share") sub <- sub[get(fire) > 0]

      for (y in outcomes) {
        spec <- outcome_specs[[y]]
        is_ppml <- spec$est == "ppml"
        yvar <- spec$y
        dsub <- if (spec$cond) sub[get(yvar) > 0] else sub
        fml <- as.formula(sprintf("%s ~ %s | code_muni + yq", yvar, x))
        # A cell can fail without anything being wrong (no within variation
        # left in a rescue-only subset, PPML not converging): record the
        # reason and keep going; all failed cells are listed at the end.
        status <- "ok"
        fit <- tryCatch({
          if (is_ppml) {
            fepois(fml, data = dsub, cluster = ~ code_muni + yq,
                   fixef.rm = "perfect", notes = FALSE, warn = FALSE)
          } else {
            feols(fml, data = dsub, cluster = ~ code_muni + yq,
                  fixef.rm = "singletons", notes = FALSE, warn = FALSE)
          }
        }, error = function(e) { status <<- paste("error:", conditionMessage(e)); NULL })
        if (!is.null(fit) && is_ppml && !fit$convStatus) status <- "PPML did not converge"
        if (!is.null(fit) && status == "ok" && !(x %in% rownames(coeftable(fit)))) status <- "x dropped (collinear)"

        if (status != "ok") {
          results[[length(results) + 1]] <- data.table(
            exposure = ex, definition = def_lab, timing = tm, form = f, outcome = y,
            estimator = spec$est, conditional = spec$cond, status = status)
          next
        }
        ct <- coeftable(fit)
        est <- ct[x, 1]; se <- ct[x, 2]
        est_sample <- dsub[obs(fit)]
        sd_x <- sd(est_sample[[x]])
        mean_y <- mean(est_sample[[yvar]])
        if (is_ppml) {
          # PPML: percent change in the expected count for a 1 SD increase
          # PPML: percent change in the expected count for a 1 SD increase
          eff    <- 100 * (exp(est * sd_x) - 1)
          eff_lo <- 100 * (exp((est - 1.96 * se) * sd_x) - 1)
          eff_hi <- 100 * (exp((est + 1.96 * se) * sd_x) - 1)
        } else {
          # OLS: effect of a 1 SD increase in x, as % of the outcome mean
          eff    <- 100 * est * sd_x / mean_y
          eff_lo <- 100 * (est - 1.96 * se) * sd_x / mean_y
          eff_hi <- 100 * (est + 1.96 * se) * sd_x / mean_y
        }
        results[[length(results) + 1]] <- data.table(
          exposure = ex, definition = def_lab, timing = tm, form = f, outcome = y,
          estimator = spec$est, conditional = spec$cond, status = status,
          estimate = est, se = se, p = ct[x, 4],
          ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
          n = nobs(fit), n_munis = uniqueN(est_sample$code_muni),
          sd_x = sd_x, mean_y = mean_y,
          sd_effect_pct = eff, sd_effect_pct_lo = eff_lo, sd_effect_pct_hi = eff_hi)
      }
    }
   }
    cat(sprintf("  %s: %s done\n", d, tm))
  }
}

grid <- rbindlist(results, fill = TRUE)
n_expected <- length(timings) * length(outcomes) *
  (length(defs) * (length(exposure_forms$escaped) + length(exposure_forms$contained)) + length(exposure_forms$total))
stopifnot(nrow(grid) == n_expected)

# Check against the main run (D2, area, tf_count, same quarter).
if (!nzchar(GRID_TAG)) {
main_models <- readRDS(file.path(BASE, "replication/escape/output_national_D2/all_models.rds"))
ref <- coef(main_models[["naive_ols_count_tf"]])[["escaped_area_km2"]]
mine <- grid[exposure == "escaped" & definition == "D2_ov1px" & timing == "t" & form == "area" & outcome == "tf_count", estimate]
cat(sprintf("\nCheck vs main run naive_ols_count_tf: main %.10g, grid %.10g\n", ref, mine))
if (abs(ref - mine) > 1e-10 * max(1, abs(ref))) stop("grid does not reproduce the main-run estimate")
ref_p <- coef(main_models[["naive_ppml_tf"]])[["escaped_area_km2"]]
mine_p <- grid[exposure == "escaped" & definition == "D2_ov1px" & timing == "t" & form == "area" & outcome == "tf_count_ppml", estimate]
cat(sprintf("Check vs main run naive_ppml_tf: main %.10g, grid %.10g\n", ref_p, mine_p))
if (abs(ref_p - mine_p) > 1e-6 * max(1e-8, abs(ref_p))) stop("grid PPML does not reproduce the main-run estimate")
} else {
  # Daily scars change grouping, not burned area: total-fire cells in area,
  # binary and log form must equal the monthly grid's (count form differs).
  mon <- fread(file.path(GRID_OUT, "escape_grid.csv"))[exposure == "total" & form %in% c("area", "binary", "log") & status == "ok"]
  cmpt <- merge(mon[, .(timing, form, outcome, est_m = estimate)],
                grid[exposure == "total" & form %in% c("area", "binary", "log") & status == "ok",
                     .(timing, form, outcome, estimate)], by = c("timing", "form", "outcome"))
  rel <- max(abs(cmpt$estimate - cmpt$est_m) / pmax(1e-8, abs(cmpt$est_m)))
  cat(sprintf("\nTotal-fire cells vs monthly grid: %d of %d matched, max rel diff %.2e\n", nrow(cmpt), nrow(mon), rel))
  if (nrow(cmpt) != nrow(mon) || rel > 1e-4) stop("total-fire cells differ from the monthly grid: burned area changed")
}

fwrite(grid, file.path(GRID_OUT, GRID_FILE))
cat(sprintf("Wrote %s (%d rows)\n", file.path(GRID_OUT, GRID_FILE), nrow(grid)))

cat("\nSignificant at 5% (two-way clustered):\n")
print(grid[status == "ok" & p < 0.05, .(definition, timing, form, outcome, estimate = signif(estimate, 3),
                       p = round(p, 4), sd_effect_pct = round(sd_effect_pct, 1))])
cat(sprintf("\n%d of %d cells significant at 5%%; %d at 10%%\n",
            grid[status == "ok" & p < 0.05, .N], nrow(grid), grid[status == "ok" & p < 0.10, .N]))
cat("\nCells that did not estimate:\n")
print(grid[status != "ok", .N, by = .(outcome, timing, form, status)])
# The unconditional OLS cells must all estimate.
if (grid[status != "ok" & estimator == "ols" & conditional == FALSE, .N] > 0) stop("an unconditional OLS cell failed")
# D0-D5 must match the previous run (escape_grid_prev.csv), so adding D6 and
# the ordinal outcome changed nothing else.
prev_f <- file.path(GRID_OUT, "escape_grid_prev.csv")
if (!nzchar(GRID_TAG) && file.exists(prev_f)) {
  prev <- fread(prev_f)[status == "ok"]
  cmpg <- merge(prev[, .(definition, timing, form, outcome, est_prev = estimate)],
                grid[status == "ok" & exposure == "escaped" & timing != "lead4",
                     .(definition, timing, form, outcome, estimate)],
                by = c("definition", "timing", "form", "outcome"))
  cat(sprintf("\nPrevious-run cells matched: %d of %d\n", nrow(cmpg), nrow(prev)))
  if (nrow(cmpg) != nrow(prev) || max(abs(cmpg$estimate - cmpg$est_prev) / pmax(1e-8, abs(cmpg$est_prev))) > 1e-6)
    stop("D0-D5 cells differ from the previous run")
}
cat("\nsessionInfo:\n"); print(sessionInfo())
