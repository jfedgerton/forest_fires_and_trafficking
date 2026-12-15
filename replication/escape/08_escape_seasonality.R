# =============================================================================
# 08_escape_seasonality.R: does the any-rescue association (and its placebo)
# survive municipality-specific seasonality? (salvage option 1, Jared
# 2026-12-15)
#
# Hypothesis being tested: the positive any-rescue association, the failed
# lead4 placebo (fire a year LATER "predicts" rescues) and the odd VPD
# reduced-form timing (VPD a year earlier as large as same quarter; two
# quarters earlier negative) reflect municipality-specific seasonal timing
# that national year-quarter FE do not absorb.
#
# Specified before running (2026-12-15):
#   FE      base     = code_muni + yq             (as in 05/07; must reproduce)
#           muni_qoy = code_muni^quarter + yq     (each municipality its own
#                      seasonal profile: four quarter-of-year means)
#   Fire    D2_ov1px escaped and contained, and total fire ("all"); the same
#           forms as 05_escape_grid.R (total has no share form)
#   VPD     reduced forms for vpd_max_q, vpd_mean_q, vpd_excess3_q
#   Timing  t, lag1, lag2, lag4, lead4 (placebo)
#   Outcome tf/ue binary, log1p, count (OLS) and count (PPML)
#   SEs     two-way clustered by municipality and year-quarter
#
# Reading: if the same-quarter association survives muni_qoy and the lead4
# placebo goes away, something is left to explain. If both go away, the
# any-rescue result was seasonality. If both survive, seasonality is not the
# explanation.
#
# Checks: every base cell must equal the matching cell of escape_grid.csv
# (fire) or escape_iv_rf.csv (VPD, timings it has).
#
# Run: Rscript 08_escape_seasonality.R none   (from replication/escape)
# Out: output_escape_grid/escape_seasonality.csv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

if (!identical(commandArgs(trailingOnly = TRUE), "none")) {
  stop("Run as: Rscript 08_escape_seasonality.R none  (otherwise master.R would run all stages)")
}

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
DEF_DIR <- file.path(BASE, "code/escape_classification/output/escape_national/definitions")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
MASTER <- file.path(BASE, "replication/escape/master.R")
EXPECTED_N <- 289640L
D <- "D2_ov1px"

cat("=== 08_escape_seasonality.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")

exposure_forms <- list(
  escaped   = c(area = "escaped_area_km2", binary = "escaped_binary", log = "escaped_intensive",
                share = "pct_escaped", count = "n_escaped_scars"),
  contained = c(area = "contained_area_km2", binary = "contained_binary", log = "contained_log1p",
                share = "pct_contained", count = "n_contained_scars"),
  total     = c(area = "total_fire_area_km2", binary = "total_binary", log = "total_log1p",
                count = "n_total_scars"))
vpds <- c("vpd_max_q", "vpd_mean_q", "vpd_excess3_q")
fire_cols <- unique(c(unlist(exposure_forms), "total_fire_area_km2"))
shift_vars <- c(fire_cols, vpds)

# outcome label -> (column, estimator)
outcome_specs <- list(
  tf_binary     = list(y = "tf_binary", est = "ols"),
  tf_log1p      = list(y = "tf_log1p",  est = "ols"),
  tf_count      = list(y = "tf_count",  est = "ols"),
  tf_count_ppml = list(y = "tf_count",  est = "ppml"),
  ue_binary     = list(y = "ue_binary", est = "ols"),
  ue_log1p      = list(y = "ue_log1p",  est = "ols"),
  ue_count      = list(y = "ue_count",  est = "ols"),
  ue_count_ppml = list(y = "ue_count",  est = "ppml"))
timings <- c("t", "lag1", "lag2", "lag4", "lead4")
fe_specs <- c(base = "code_muni + yq", muni_qoy = "code_muni^quarter + yq")

# ---- data: master.R preparation only, D2 ----
esc_file <- file.path(DEF_DIR, sprintf("escape_quarterly_%s.csv", D))
stopifnot(file.exists(esc_file))
Sys.setenv(ESCAPE_FILE = esc_file,
           ESCAPE_OUT_DIR = file.path(GRID_OUT, "master_scratch_season"),
           ESCAPE_FAILED_TILES = file.path(BASE, "NONE_2020Q3_kept"))
source(MASTER, local = FALSE)
dt <- copy(get("merged_esc", envir = globalenv()))

if (nrow(dt) != EXPECTED_N) stop(sprintf("%d rows, expected %d", nrow(dt), EXPECTED_N))
if (uniqueN(dt[, .(code_muni, year, quarter)]) != nrow(dt)) stop("duplicate muni-quarter keys")
stopifnot(dt[, all(quarter %in% 1:4)])
dt[, contained_log1p := log1p(contained_area_km2)]
dt[, pct_contained := fifelse(total_fire_area_km2 > 0, contained_area_km2 / total_fire_area_km2, 0)]
dt[, total_binary := as.integer(total_fire_area_km2 > 0)]
dt[, total_log1p := log1p(total_fire_area_km2)]
for (v in c(shift_vars, unique(sapply(outcome_specs, `[[`, "y")))) {
  if (!(v %in% names(dt))) stop(sprintf("column %s missing", v))
  if (anyNA(dt[[v]])) stop(sprintf("NA in %s", v))
}

# Lags and lead, exactly k quarters away within municipality.
setorder(dt, code_muni, year, quarter)
dt[, t_index := year * 4L + quarter]
for (k in c(1L, 2L, 4L)) {
  dt[, gap := t_index - shift(t_index, k), by = code_muni]
  for (v in shift_vars) dt[, paste0(v, "_lag", k) := shift(get(v), k), by = code_muni]
  dt[!is.na(gap) & gap != k, (paste0(shift_vars, "_lag", k)) := NA]
  dt[, gap := NULL]
}
dt[, gap := shift(t_index, 4L, type = "lead") - t_index, by = code_muni]
for (v in shift_vars) dt[, paste0(v, "_lead4") := shift(get(v), 4L, type = "lead"), by = code_muni]
dt[!is.na(gap) & gap != 4L, (paste0(shift_vars, "_lead4")) := NA]
dt[, gap := NULL]

# ---- one regression -> one row ----
fit_cell <- function(yvar, est, x, data, fe) {
  fml <- as.formula(sprintf("%s ~ %s | %s", yvar, x, fe))
  status <- "ok"
  fit <- tryCatch({
    if (est == "ppml") {
      fepois(fml, data = data, cluster = ~ code_muni + yq, fixef.rm = "perfect", notes = FALSE, warn = FALSE)
    } else {
      feols(fml, data = data, cluster = ~ code_muni + yq, fixef.rm = "singletons", notes = FALSE, warn = FALSE)
    }
  }, error = function(e) { status <<- paste("error:", conditionMessage(e)); NULL })
  if (!is.null(fit) && est == "ppml" && !fit$convStatus) status <- "PPML did not converge"
  if (!is.null(fit) && status == "ok" && !(x %in% rownames(coeftable(fit)))) status <- "x dropped (collinear)"
  if (status != "ok") return(data.table(status = status))
  ct <- coeftable(fit); b <- ct[x, 1]; s <- ct[x, 2]
  es <- data[obs(fit)]
  sd_x <- sd(es[[x]]); my <- mean(es[[yvar]])
  if (est == "ppml") {
    eff <- 100 * (exp(b * sd_x) - 1); lo <- 100 * (exp((b - 1.96 * s) * sd_x) - 1); hi <- 100 * (exp((b + 1.96 * s) * sd_x) - 1)
  } else {
    eff <- 100 * b * sd_x / my; lo <- 100 * (b - 1.96 * s) * sd_x / my; hi <- 100 * (b + 1.96 * s) * sd_x / my
  }
  data.table(status = status, estimate = b, se = s, p = ct[x, 4], n = nobs(fit),
             n_munis = uniqueN(es$code_muni), sd_x = sd_x, mean_y = my,
             sd_effect_pct = eff, sd_effect_pct_lo = lo, sd_effect_pct_hi = hi)
}

results <- list()
for (fe_name in names(fe_specs)) {
  fe <- fe_specs[[fe_name]]
  for (tm in timings) {
    sfx <- if (tm == "t") "" else paste0("_", tm)
    fire <- paste0("total_fire_area_km2", sfx)

    # Fire exposures
    for (ex in names(exposure_forms)) {
      fms <- exposure_forms[[ex]]
      for (f in names(fms)) {
        x <- paste0(fms[[f]], sfx)
        sub <- dt[!is.na(get(x))]
        if (f == "share") sub <- sub[get(fire) > 0]
        for (o in names(outcome_specs)) {
          sp <- outcome_specs[[o]]
          r <- fit_cell(sp$y, sp$est, x, sub, fe)
          results[[length(results) + 1]] <- cbind(
            data.table(fe = fe_name, exposure = ex, definition = if (ex == "total") "all" else D,
                       timing = tm, form = f, outcome = o, estimator = sp$est), r)
        }
      }
    }
    # VPD reduced forms
    for (z0 in vpds) {
      z <- paste0(z0, sfx)
      sub <- dt[!is.na(get(z))]
      for (o in names(outcome_specs)) {
        sp <- outcome_specs[[o]]
        r <- fit_cell(sp$y, sp$est, z, sub, fe)
        results[[length(results) + 1]] <- cbind(
          data.table(fe = fe_name, exposure = "vpd_rf", definition = z0,
                     timing = tm, form = "level", outcome = o, estimator = sp$est), r)
      }
    }
    cat(sprintf("  %s / %s done\n", fe_name, tm))
  }
}
res <- rbindlist(results, fill = TRUE)
n_fire <- length(timings) * length(outcome_specs) * length(unlist(exposure_forms))
n_vpd  <- length(timings) * length(outcome_specs) * length(vpds)
stopifnot(nrow(res) == length(fe_specs) * (n_fire + n_vpd))

# ---- checks: base FE must reproduce the earlier runs ----
grid <- fread(file.path(GRID_OUT, "escape_grid.csv"))[status == "ok"]
cmp <- merge(res[fe == "base" & exposure != "vpd_rf" & status == "ok",
                 .(exposure, definition, timing, form, outcome, estimate)],
             grid[, .(exposure, definition, timing, form, outcome, est_grid = estimate)],
             by = c("exposure", "definition", "timing", "form", "outcome"))
cat(sprintf("\nBase fire cells matched to escape_grid.csv: %d of %d\n",
            nrow(cmp), res[fe == "base" & exposure != "vpd_rf", .N]))
if (nrow(cmp) != res[fe == "base" & exposure != "vpd_rf", .N]) stop("not every base fire cell found in escape_grid.csv")
if (max(abs(cmp$estimate - cmp$est_grid) / pmax(1e-8, abs(cmp$est_grid))) > 1e-6) stop("base fire cells differ from escape_grid.csv")

rf <- fread(file.path(GRID_OUT, "escape_iv_rf.csv"))
cmp_rf <- merge(res[fe == "base" & exposure == "vpd_rf" & estimator == "ols",
                    .(timing, instrument = definition, outcome, estimate)],
                rf[, .(timing, instrument, outcome, est_rf = estimate)],
                by = c("timing", "instrument", "outcome"))
cat(sprintf("Base VPD cells matched to escape_iv_rf.csv: %d (timings it has)\n", nrow(cmp_rf)))
if (nrow(cmp_rf) == 0) stop("no VPD reduced-form cells matched")
if (max(abs(cmp_rf$estimate - cmp_rf$est_rf) / pmax(1e-8, abs(cmp_rf$est_rf))) > 1e-6) stop("base VPD cells differ from escape_iv_rf.csv")

fwrite(res, file.path(GRID_OUT, "escape_seasonality.csv"))
cat(sprintf("Wrote escape_seasonality.csv (%d rows)\n", nrow(res)))
cat("\nCells that did not estimate:\n"); print(res[status != "ok", .N, by = .(fe, outcome, status)])
if (res[status != "ok" & estimator == "ols", .N] > 0) stop("an OLS cell failed")

cat("\nKey cells (TF binary, log form or VPD max), base vs muni_qoy:\n")
print(dcast(res[outcome == "tf_binary" & ((form == "log") | definition == "vpd_max_q") & status == "ok"],
            exposure + definition + timing ~ fe, value.var = c("sd_effect_pct", "p")))
cat("\nsessionInfo:\n"); print(sessionInfo())
