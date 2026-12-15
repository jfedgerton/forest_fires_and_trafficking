# =============================================================================
# 09_fire_pct_grid.R: is FIRE itself (not escaped fire) associated with
# trafficking? Exposure = percent of the municipality burned in the quarter
# (percent_area_burned: MODIS MCD64A1 burned area, no double counting within
# the quarter, / municipality area * 100; FIRE in code/00_config.R). All
# burned area, not only fire on CAR properties. Jared, 2026-12-15.
#
# Specified before running:
#   Exposure percent_area_burned (level), one form only
#   Timing   t, lag1, lag2, lag4, season (Q3-Q4 only), lead4 (placebo)
#   Outcome  the 19 outcome specs of 05_escape_grid.R (binary, count, log1p,
#            count PPML, count among rescue quarters OLS/PPML, thresholds,
#            ordinal band)
#   FE       base = code_muni + yq; muni_qoy = code_muni^quarter + yq
#   SEs      two-way clustered by municipality and year-quarter
#   Sample   master.R preparation with the D2 escape file (same N = 289,640)
#
# Effect sizes: 1 SD of x as in 05 (raw SD), and also the within SD of x
# after removing each spec's FE (sd_x_within, sd_effect_pct_within), so the
# muni_qoy magnitudes are not overstated (red-team, 2026-12-15).
#
# Run: Rscript 09_fire_pct_grid.R none   (from replication/escape)
# Out: output_escape_grid/fire_pct_grid.csv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

if (!identical(commandArgs(trailingOnly = TRUE), "none")) {
  stop("Run as: Rscript 09_fire_pct_grid.R none  (otherwise master.R would run all stages)")
}

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
DEF_DIR <- file.path(BASE, "code/escape_classification/output/escape_national/definitions")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
MASTER <- file.path(BASE, "replication/escape/master.R")
EXPECTED_N <- 289640L
X0 <- "percent_area_burned"

cat("=== 09_fire_pct_grid.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")

# ---- outcome specs: identical to 05_escape_grid.R ----
outcome_specs <- list()
for (o in c("tf", "ue")) {
  outcome_specs[[paste0(o, "_binary")]]         <- list(y = paste0(o, "_binary"), est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_count")]]          <- list(y = paste0(o, "_count"),  est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_log1p")]]          <- list(y = paste0(o, "_log1p"),  est = "ols",  cond = FALSE)
  outcome_specs[[paste0(o, "_count_ppml")]]     <- list(y = paste0(o, "_count"),  est = "ppml", cond = FALSE)
  outcome_specs[[paste0(o, "_count_pos")]]      <- list(y = paste0(o, "_count"),  est = "ols",  cond = TRUE)
  outcome_specs[[paste0(o, "_count_pos_ppml")]] <- list(y = paste0(o, "_count"),  est = "ppml", cond = TRUE)
}
THRESHOLDS <- list(tf = c(7L, 14L, 28L), ue = c(3L, 7L))
for (o in names(THRESHOLDS)) {
  for (k in THRESHOLDS[[o]]) {
    outcome_specs[[paste0(o, "_ge", k)]] <- list(y = paste0(o, "_ge", k), est = "ols", cond = FALSE)
  }
}
ORD_CUTS <- list(tf = c(1L, THRESHOLDS$tf), ue = c(1L, THRESHOLDS$ue))
for (o in names(ORD_CUTS)) {
  outcome_specs[[paste0(o, "_ordinal")]] <- list(y = paste0(o, "_band"), est = "ols", cond = FALSE)
}
stopifnot(length(outcome_specs) == 19)
timings  <- c("t", "lag1", "lag2", "lag4", "season", "lead4")
fe_specs <- c(base = "code_muni + yq", muni_qoy = "code_muni^quarter + yq")

# ---- data: master.R preparation only, D2 sample ----
esc_file <- file.path(DEF_DIR, "escape_quarterly_D2_ov1px.csv")
stopifnot(file.exists(esc_file))
Sys.setenv(ESCAPE_FILE = esc_file,
           ESCAPE_OUT_DIR = file.path(GRID_OUT, "master_scratch_firepct"),
           ESCAPE_FAILED_TILES = file.path(BASE, "NONE_2020Q3_kept"))
source(MASTER, local = FALSE)
dt <- copy(get("merged_esc", envir = globalenv()))

if (nrow(dt) != EXPECTED_N) stop(sprintf("%d rows, expected %d", nrow(dt), EXPECTED_N))
if (uniqueN(dt[, .(code_muni, year, quarter)]) != nrow(dt)) stop("duplicate muni-quarter keys")
if (!(X0 %in% names(dt))) stop("percent_area_burned missing from merged_esc")
if (anyNA(dt[[X0]])) stop("NA in percent_area_burned")
stopifnot(dt[, all(get(X0) >= 0)])
cat(sprintf("percent_area_burned: mean %.3f, sd %.3f, max %.2f, share > 0 %.3f, share > 100 %.5f\n",
            mean(dt[[X0]]), sd(dt[[X0]]), max(dt[[X0]]), mean(dt[[X0]] > 0), mean(dt[[X0]] > 100)))
for (o in names(THRESHOLDS)) {
  for (k in THRESHOLDS[[o]]) dt[, paste0(o, "_ge", k) := as.integer(get(paste0(o, "_count")) >= k)]
  dt[, paste0(o, "_band") := findInterval(get(paste0(o, "_count")), ORD_CUTS[[o]])]
}
stopifnot(dt[tf_count == 0, all(tf_band == 0)], dt[tf_count >= 28, all(tf_band == 4)],
          dt[ue_count >= 7, all(ue_band == 3)])

# Lags and lead, exactly k quarters away within municipality (computed here,
# not taken from the panel's own _lag columns, so all timings use one rule).
setorder(dt, code_muni, year, quarter)
dt[, t_index := year * 4L + quarter]
for (k in c(1L, 2L, 4L)) {
  dt[, gap := t_index - shift(t_index, k), by = code_muni]
  dt[, paste0(X0, "_lag", k) := shift(get(X0), k), by = code_muni]
  dt[!is.na(gap) & gap != k, paste0(X0, "_lag", k) := NA]
  dt[, gap := NULL]
}
dt[, gap := shift(t_index, 4L, type = "lead") - t_index, by = code_muni]
dt[, paste0(X0, "_lead4") := shift(get(X0), 4L, type = "lead"), by = code_muni]
dt[!is.na(gap) & gap != 4L, paste0(X0, "_lead4") := NA]
dt[, gap := NULL]
# The panel's own lag1 must agree with ours where both exist.
if ("percent_area_burned_lag1" %in% names(dt)) {
  chk <- dt[!is.na(percent_area_burned_lag1) & !is.na(get(paste0(X0, "_lag1")))]
  stopifnot(nrow(chk) > 0, max(abs(chk$percent_area_burned_lag1 - chk[[paste0(X0, "_lag1")]])) < 1e-8)
  cat(sprintf("lag1 agrees with the panel's percent_area_burned_lag1 on %d rows\n", nrow(chk)))
}

results <- list()
for (fe_name in names(fe_specs)) {
  fe <- fe_specs[[fe_name]]
  for (tm in timings) {
    x <- if (tm %in% c("t", "season")) X0 else paste0(X0, "_", tm)
    sub <- dt[!is.na(get(x))]
    if (tm == "season") sub <- sub[quarter %in% c(3L, 4L)]
    for (o in names(outcome_specs)) {
      sp <- outcome_specs[[o]]
      dsub <- if (sp$cond) sub[get(sp$y) > 0] else sub
      fml <- as.formula(sprintf("%s ~ %s | %s", sp$y, x, fe))
      status <- "ok"
      fit <- tryCatch({
        if (sp$est == "ppml") {
          fepois(fml, data = dsub, cluster = ~ code_muni + yq, fixef.rm = "perfect", notes = FALSE, warn = FALSE)
        } else {
          feols(fml, data = dsub, cluster = ~ code_muni + yq, fixef.rm = "singletons", notes = FALSE, warn = FALSE)
        }
      }, error = function(e) { status <<- paste("error:", conditionMessage(e)); NULL })
      if (!is.null(fit) && sp$est == "ppml" && !fit$convStatus) status <- "PPML did not converge"
      if (!is.null(fit) && status == "ok" && !(x %in% rownames(coeftable(fit)))) status <- "x dropped (collinear)"
      row <- data.table(fe = fe_name, exposure = "pct_burned", timing = tm, outcome = o,
                        estimator = sp$est, conditional = sp$cond, status = status)
      if (status == "ok") {
        ct <- coeftable(fit); b <- ct[x, 1]; s <- ct[x, 2]
        es <- dsub[obs(fit)]
        sd_x <- sd(es[[x]]); my <- mean(es[[sp$y]])
        # within SD: x after removing this spec's fixed effects, same sample
        xw <- feols(as.formula(sprintf("%s ~ 1 | %s", x, fe)), data = es, notes = FALSE, warn = FALSE)
        sd_w <- sd(resid(xw))
        eff_fun <- function(bb, sdv) if (sp$est == "ppml") 100 * (exp(bb * sdv) - 1) else 100 * bb * sdv / my
        row <- cbind(row, data.table(
          estimate = b, se = s, p = ct[x, 4], ci_lo = b - 1.96 * s, ci_hi = b + 1.96 * s,
          n = nobs(fit), n_munis = uniqueN(es$code_muni), sd_x = sd_x, sd_x_within = sd_w, mean_y = my,
          sd_effect_pct = eff_fun(b, sd_x), sd_effect_pct_lo = eff_fun(b - 1.96 * s, sd_x),
          sd_effect_pct_hi = eff_fun(b + 1.96 * s, sd_x),
          sd_effect_pct_within = eff_fun(b, sd_w), sd_effect_pct_within_lo = eff_fun(b - 1.96 * s, sd_w),
          sd_effect_pct_within_hi = eff_fun(b + 1.96 * s, sd_w)))
      }
      results[[length(results) + 1]] <- row
    }
    cat(sprintf("  %s / %s done\n", fe_name, tm))
  }
}
res <- rbindlist(results, fill = TRUE)
stopifnot(nrow(res) == length(fe_specs) * length(timings) * length(outcome_specs))
if (res[status != "ok" & estimator == "ols" & conditional == FALSE, .N] > 0) stop("an unconditional OLS cell failed")

fwrite(res, file.path(GRID_OUT, "fire_pct_grid.csv"))
cat(sprintf("Wrote fire_pct_grid.csv (%d rows)\n", nrow(res)))
cat("\nCells that did not estimate:\n"); print(res[status != "ok", .N, by = .(fe, outcome, status)])
cat("\nSignificant at 5% by FE and timing:\n")
print(dcast(res[status == "ok", .(sig = sum(p < .05), pos = sum(p < .05 & estimate > 0), n = .N), by = .(fe, timing)],
            timing ~ fe, value.var = c("sig", "pos", "n")))
cat("\nAll cells, effect of 1 SD (raw) and p:\n")
print(res[status == "ok", .(fe, timing, outcome, eff = round(sd_effect_pct, 1),
                            eff_within = round(sd_effect_pct_within, 1), p = round(p, 4), n)], nrows = 500)
cat("\nsessionInfo:\n"); print(sessionInfo())
