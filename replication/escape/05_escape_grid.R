# =============================================================================
# 05_escape_grid.R: association of escaped fire with trafficking across every
# operationalization (Jared, 2026-12-15: "if null, a sharp null; if
# significant, is it a measurement decision?").
#
# Grid: 6 escape definitions (D0-D5, national 27-state CAR)
#     x 5 forms (area km2, any escaped fire, log(1+area), share of burned area,
#                number of escaped scars)
#     x 8 outcome specs: OLS on tf_count, tf_log1p, tf_binary, ue_count,
#       ue_log1p, ue_binary, plus Poisson (PPML, fepois) on tf_count, ue_count
#     x 4 timings (same quarter, lag 1, lag 2, fire season Q3-Q4 only)
#   = 960 regressions: y ~ x | code_muni + yq, SEs two-way clustered by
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
dir.create(GRID_OUT, recursive = TRUE, showWarnings = FALSE)
MASTER <- file.path(BASE, "replication/escape/master.R")
EXPECTED_N <- 289640L

cat("=== 05_escape_grid.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")

defs <- c("D0_base", "D1_noCA", "D2_ov1px", "D3_ovhalfpx", "D4_date", "D5_spill")

# form name -> column in the escape file
forms <- c(area   = "escaped_area_km2",
           binary = "escaped_binary",
           log    = "escaped_intensive",
           share  = "pct_escaped",
           count  = "n_escaped_scars")

outcomes <- c("tf_count", "tf_log1p", "tf_binary", "ue_count", "ue_log1p", "ue_binary",
              "tf_count_ppml", "ue_count_ppml")
timings  <- c("t", "lag1", "lag2", "season")

results <- list()

for (d in defs) {
  cat(sprintf("\n########## %s ##########\n", d))
  esc_file <- file.path(DEF_DIR, sprintf("escape_quarterly_%s.csv", d))
  stopifnot(file.exists(esc_file))

  # master.R data preparation only: the trailing arg "none" matches no stage.
  Sys.setenv(ESCAPE_FILE = esc_file,
             ESCAPE_OUT_DIR = file.path(GRID_OUT, "master_scratch"),
             ESCAPE_FAILED_TILES = file.path(BASE, "NONE_2020Q3_kept"))
  if (exists("merged_esc", envir = globalenv())) rm("merged_esc", envir = globalenv())
  source(MASTER, local = FALSE)
  dt <- copy(get("merged_esc", envir = globalenv()))

  if (nrow(dt) != EXPECTED_N) stop(sprintf("%s: %d rows, expected %d", d, nrow(dt), EXPECTED_N))
  if (uniqueN(dt[, .(code_muni, year, quarter)]) != nrow(dt)) stop("duplicate muni-quarter keys")
  for (v in c(forms, "total_fire_area_km2")) {
    if (!(v %in% names(dt))) stop(sprintf("%s: column %s missing", d, v))
    if (anyNA(dt[[v]])) stop(sprintf("%s: NA in %s", d, v))
  }

  # Lags within municipality (panel is balanced: 5,570 munis x 52 quarters).
  setorder(dt, code_muni, year, quarter)
  dt[, t_index := year * 4L + quarter]
  dt[, gap1 := t_index - shift(t_index, 1L), by = code_muni]
  dt[, gap2 := t_index - shift(t_index, 2L), by = code_muni]
  for (v in c(forms, "total_fire_area_km2")) {
    dt[, paste0(v, "_lag1") := shift(get(v), 1L), by = code_muni]
    dt[, paste0(v, "_lag2") := shift(get(v), 2L), by = code_muni]
  }
  # A lag must be exactly 1 (or 2) quarters back.
  dt[!is.na(gap1) & gap1 != 1L, (paste0(c(forms, "total_fire_area_km2"), "_lag1")) := NA]
  dt[!is.na(gap2) & gap2 != 2L, (paste0(c(forms, "total_fire_area_km2"), "_lag2")) := NA]

  for (tm in timings) {
    for (f in names(forms)) {
      x <- forms[[f]]
      fire <- "total_fire_area_km2"
      if (tm == "lag1") { x <- paste0(x, "_lag1"); fire <- paste0(fire, "_lag1") }
      if (tm == "lag2") { x <- paste0(x, "_lag2"); fire <- paste0(fire, "_lag2") }

      sub <- dt[!is.na(get(x))]
      if (tm == "season") sub <- sub[quarter %in% c(3L, 4L)]
      if (f == "share") sub <- sub[get(fire) > 0]

      for (y in outcomes) {
        is_ppml <- endsWith(y, "_ppml")
        yvar <- sub("_ppml$", "", y)
        fml <- as.formula(sprintf("%s ~ %s | code_muni + yq", yvar, x))
        if (is_ppml) {
          fit <- fepois(fml, data = sub, cluster = ~ code_muni + yq,
                        fixef.rm = "perfect", notes = FALSE, warn = FALSE)
          if (!fit$convStatus) stop(sprintf("%s %s %s %s: PPML did not converge", d, tm, f, y))
        } else {
          fit <- feols(fml, data = sub, cluster = ~ code_muni + yq,
                       fixef.rm = "singletons", notes = FALSE, warn = FALSE)
        }
        ct <- coeftable(fit)
        if (nrow(ct) != 1) stop(sprintf("%s %s %s %s: %d coefficients", d, tm, f, y, nrow(ct)))
        est <- ct[1, 1]; se <- ct[1, 2]
        est_sample <- sub[obs(fit)]
        sd_x <- sd(est_sample[[x]])
        mean_y <- mean(est_sample[[yvar]])
        if (is_ppml) {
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
          definition = d, timing = tm, form = f, outcome = y,
          estimator = if (is_ppml) "ppml" else "ols",
          estimate = est, se = se, p = ct[1, 4],
          ci_lo = est - 1.96 * se, ci_hi = est + 1.96 * se,
          n = nobs(fit), n_munis = uniqueN(est_sample$code_muni),
          sd_x = sd_x, mean_y = mean_y,
          sd_effect_pct = eff, sd_effect_pct_lo = eff_lo, sd_effect_pct_hi = eff_hi)
      }
    }
    cat(sprintf("  %s: %s done\n", d, tm))
  }
}

grid <- rbindlist(results)
stopifnot(nrow(grid) == length(defs) * length(forms) * length(outcomes) * length(timings))

# Check against the main run (D2, area, tf_count, same quarter).
main_models <- readRDS(file.path(BASE, "replication/escape/output_national_D2/all_models.rds"))
ref <- coef(main_models[["naive_ols_count_tf"]])[["escaped_area_km2"]]
mine <- grid[definition == "D2_ov1px" & timing == "t" & form == "area" & outcome == "tf_count", estimate]
cat(sprintf("\nCheck vs main run naive_ols_count_tf: main %.10g, grid %.10g\n", ref, mine))
if (abs(ref - mine) > 1e-10 * max(1, abs(ref))) stop("grid does not reproduce the main-run estimate")
ref_p <- coef(main_models[["naive_ppml_tf"]])[["escaped_area_km2"]]
mine_p <- grid[definition == "D2_ov1px" & timing == "t" & form == "area" & outcome == "tf_count_ppml", estimate]
cat(sprintf("Check vs main run naive_ppml_tf: main %.10g, grid %.10g\n", ref_p, mine_p))
if (abs(ref_p - mine_p) > 1e-6 * max(1e-8, abs(ref_p))) stop("grid PPML does not reproduce the main-run estimate")

fwrite(grid, file.path(GRID_OUT, "escape_grid.csv"))
cat(sprintf("Wrote %s (%d rows)\n", file.path(GRID_OUT, "escape_grid.csv"), nrow(grid)))

cat("\nSignificant at 5% (two-way clustered):\n")
print(grid[p < 0.05, .(definition, timing, form, outcome, estimate = signif(estimate, 3),
                       p = round(p, 4), sd_effect_pct = round(sd_effect_pct, 1))])
cat(sprintf("\n%d of %d cells significant at 5%%; %d at 10%%\n",
            grid[p < 0.05, .N], nrow(grid), grid[p < 0.10, .N]))
cat("\nsessionInfo:\n"); print(sessionInfo())
