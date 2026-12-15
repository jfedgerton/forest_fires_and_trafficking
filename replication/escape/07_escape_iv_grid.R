# =============================================================================
# 07_escape_iv_grid.R: VPD-instrumented escaped fire and trafficking across
# every operationalization (Jared, 2026-12-15: the goal is to rule out the
# escaped-fire pathway; anticipate what could be asked).
#
# Grid: 7 escape definitions (D0-D6, national 27-state CAR)
#     x 5 forms of escaped fire (area km2, any escaped, log(1+area), share of
#       burned area, number of escaped scars), the endogenous variable
#     x 3 VPD instruments, one at a time (just identified): vpd_max_q (main:
#       quarterly mean of daily-max VPD), vpd_mean_q, vpd_excess3_q (all three
#       are VPD_ALL in code/00_config.R)
#     x 5 timings: escaped fire at t / t-1 / t-2 / t-4 instrumented by VPD at
#       the same lag, and t restricted to fire season (Q3-Q4)
#     x 13 OLS outcomes: TF any rescue, ordinal band, >= 7/14/28, count,
#       log(1+count); UE any rescue, ordinal band, >= 3/7, count, log(1+count)
#   = 525 IV fits x 13 outcomes = 6,825 2SLS estimates.
# Left out on purpose (Jared): Poisson (needs a control function; RF is null)
# and counts among rescue quarters (an instrument on an outcome-selected
# sample is not valid).
#
# Spec as 01_analysis.R iv_*: y ~ 1 | code_muni + yq | x ~ z, SEs two-way
# clustered by municipality and year-quarter, fixef.rm = "singletons".
# Each cell also reports the first stage (coefficient, SE, Wald F = ivwald1,
# two-way clustered). With one instrument the weak-IV-robust (Anderson-Rubin)
# test of the IV coefficient is the reduced-form test of the instrument, so
# the reduced forms (VPD -> outcome; they do not depend on the escape
# definition or form) are written too, for every instrument, timing and
# outcome.
#
# Sample: master.R's data preparation for each definition, 2020Q3 kept. The
# share form uses municipality-quarters with burned area > 0.
#
# Check: D2 / area / vpd_max_q / t / tf_count must equal iv_count_tf in
# output_national_D2/all_models.rds.
#
# Run: Rscript 07_escape_iv_grid.R none   (from replication/escape; writes
#      output_escape_grid/escape_iv_grid.csv and escape_iv_rf.csv)
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

# master.R runs every stage when it sees no trailing args; "none" matches no
# stage, so sourcing it only prepares the data.
if (!identical(commandArgs(trailingOnly = TRUE), "none")) {
  stop("Run as: Rscript 07_escape_iv_grid.R none  (otherwise master.R would run all stages)")
}

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
DEF_DIR <- file.path(BASE, "code/escape_classification/output/escape_national/definitions")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
dir.create(GRID_OUT, recursive = TRUE, showWarnings = FALSE)
MASTER <- file.path(BASE, "replication/escape/master.R")
EXPECTED_N <- 289640L

cat("=== 07_escape_iv_grid.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")

defs <- c("D0_base", "D1_noCA", "D2_ov1px", "D3_ovhalfpx", "D4_date", "D5_spill", "D6_ov5px")

forms <- c(area   = "escaped_area_km2",
           binary = "escaped_binary",
           log    = "escaped_intensive",
           share  = "pct_escaped",
           count  = "n_escaped_scars")

vpds <- c("vpd_max_q", "vpd_mean_q", "vpd_excess3_q")

# Outcomes (same coding as 05_escape_grid.R)
THRESHOLDS <- list(tf = c(7L, 14L, 28L), ue = c(3L, 7L))
ORD_CUTS <- list(tf = c(1L, THRESHOLDS$tf), ue = c(1L, THRESHOLDS$ue))
outcomes <- c()
for (o in c("tf", "ue")) {
  outcomes <- c(outcomes, paste0(o, "_binary"), paste0(o, "_band"),
                paste0(o, "_ge", THRESHOLDS[[o]]), paste0(o, "_count"), paste0(o, "_log1p"))
}
stopifnot(length(outcomes) == 13L)
# grid label for the band outcome matches 05_escape_grid.R ("_ordinal")
outcome_label <- function(y) sub("_band$", "_ordinal", y)

timings <- c("t", "lag1", "lag2", "lag4", "season")
lags    <- c(1L, 2L, 4L)

results <- list()
rf_results <- list()

for (d in defs) {
  cat(sprintf("\n########## %s ##########\n", d))
  esc_file <- file.path(DEF_DIR, sprintf("escape_quarterly_%s.csv", d))
  stopifnot(file.exists(esc_file))

  Sys.setenv(ESCAPE_FILE = esc_file,
             ESCAPE_OUT_DIR = file.path(GRID_OUT, "master_scratch"),
             ESCAPE_FAILED_TILES = file.path(BASE, "NONE_2020Q3_kept"))
  if (exists("merged_esc", envir = globalenv())) rm("merged_esc", envir = globalenv())
  source(MASTER, local = FALSE)
  dt <- copy(get("merged_esc", envir = globalenv()))

  if (nrow(dt) != EXPECTED_N) stop(sprintf("%s: %d rows, expected %d", d, nrow(dt), EXPECTED_N))
  if (uniqueN(dt[, .(code_muni, year, quarter)]) != nrow(dt)) stop("duplicate muni-quarter keys")
  for (o in names(THRESHOLDS)) {
    for (k in THRESHOLDS[[o]]) {
      dt[, paste0(o, "_ge", k) := as.integer(get(paste0(o, "_count")) >= k)]
    }
    dt[, paste0(o, "_band") := findInterval(get(paste0(o, "_count")), ORD_CUTS[[o]])]
  }
  stopifnot(dt[tf_count == 0, all(tf_band == 0)], dt[tf_count >= 28, all(tf_band == 4)],
            dt[ue_count >= 7, all(ue_band == 3)])
  for (v in c(forms, vpds, outcomes, "total_fire_area_km2")) {
    if (!(v %in% names(dt))) stop(sprintf("%s: column %s missing", d, v))
    if (anyNA(dt[[v]])) stop(sprintf("%s: NA in %s", d, v))
  }

  # Lags within municipality, exactly k quarters back.
  setorder(dt, code_muni, year, quarter)
  dt[, t_index := year * 4L + quarter]
  lag_vars <- c(forms, vpds, "total_fire_area_km2")
  for (k in lags) {
    dt[, gap := t_index - shift(t_index, k), by = code_muni]
    for (v in lag_vars) dt[, paste0(v, "_lag", k) := shift(get(v), k), by = code_muni]
    dt[!is.na(gap) & gap != k, (paste0(lag_vars, "_lag", k)) := NA]
    dt[, gap := NULL]
  }

  for (tm in timings) {
    for (z0 in vpds) {
      z <- if (startsWith(tm, "lag")) paste0(z0, "_", tm) else z0

      # Reduced forms: once (they do not depend on the definition or form).
      if (d == defs[1]) {
        rsub <- dt[!is.na(get(z))]
        if (tm == "season") rsub <- rsub[quarter %in% c(3L, 4L)]
        rf <- feols(as.formula(sprintf("c(%s) ~ %s | code_muni + yq", paste(outcomes, collapse = ","), z)),
                    data = rsub, cluster = ~ code_muni + yq, fixef.rm = "singletons",
                    notes = FALSE, warn = FALSE)
        for (j in seq_along(outcomes)) {
          ct <- coeftable(rf[[j]])
          es <- rsub[obs(rf[[j]])]
          sd_z <- sd(es[[z]]); my <- mean(es[[outcomes[j]]]); b <- ct[z, 1]; s <- ct[z, 2]
          rf_results[[length(rf_results) + 1]] <- data.table(
            timing = tm, instrument = z0, outcome = outcome_label(outcomes[j]),
            estimate = b, se = s, p = ct[z, 4], n = nobs(rf[[j]]), sd_z = sd_z, mean_y = my,
            sd_effect_pct = 100 * b * sd_z / my,
            sd_effect_pct_lo = 100 * (b - 1.96 * s) * sd_z / my,
            sd_effect_pct_hi = 100 * (b + 1.96 * s) * sd_z / my)
        }
      }

      for (f in names(forms)) {
        x <- forms[[f]]
        fire <- "total_fire_area_km2"
        if (startsWith(tm, "lag")) { x <- paste0(x, "_", tm); fire <- paste0(fire, "_", tm) }
        sub <- dt[!is.na(get(x)) & !is.na(get(z))]
        if (tm == "season") sub <- sub[quarter %in% c(3L, 4L)]
        if (f == "share") sub <- sub[get(fire) > 0]

        fml <- as.formula(sprintf("c(%s) ~ 1 | code_muni + yq | %s ~ %s",
                                  paste(outcomes, collapse = ","), x, z))
        status <- "ok"
        fit <- tryCatch(feols(fml, data = sub, cluster = ~ code_muni + yq,
                              fixef.rm = "singletons", notes = FALSE, warn = FALSE),
                        error = function(e) { status <<- paste("error:", conditionMessage(e)); NULL })
        if (is.null(fit)) {
          for (y in outcomes) results[[length(results) + 1]] <- data.table(
            definition = d, timing = tm, form = f, instrument = z0, outcome = outcome_label(y), status = status)
          next
        }
        f1 <- fit[[1]]
        fs_ct <- coeftable(f1$iv_first_stage[[x]])
        fs_F <- fitstat(f1, "ivwald1")[[1]]
        for (j in seq_along(outcomes)) {
          y <- outcomes[j]
          ct <- coeftable(fit[[j]])
          xn <- paste0("fit_", x)
          if (!(xn %in% rownames(ct))) {
            results[[length(results) + 1]] <- data.table(
              definition = d, timing = tm, form = f, instrument = z0, outcome = outcome_label(y),
              status = "x dropped (collinear)")
            next
          }
          b <- ct[xn, 1]; s <- ct[xn, 2]
          es <- sub[obs(fit[[j]])]
          sd_x <- sd(es[[x]]); my <- mean(es[[y]])
          results[[length(results) + 1]] <- data.table(
            definition = d, timing = tm, form = f, instrument = z0, outcome = outcome_label(y),
            status = "ok", estimate = b, se = s, p = ct[xn, 4],
            ci_lo = b - 1.96 * s, ci_hi = b + 1.96 * s,
            n = nobs(fit[[j]]), n_munis = uniqueN(es$code_muni), sd_x = sd_x, mean_y = my,
            sd_effect_pct = 100 * b * sd_x / my,
            sd_effect_pct_lo = 100 * (b - 1.96 * s) * sd_x / my,
            sd_effect_pct_hi = 100 * (b + 1.96 * s) * sd_x / my,
            fs_coef = fs_ct[z, 1], fs_se = fs_ct[z, 2], fs_p = fs_ct[z, 4],
            fs_F = fs_F$stat, fs_F_p = fs_F$p)
        }
      }
    }
    cat(sprintf("  %s: %s done\n", d, tm))
  }
}

grid <- rbindlist(results, fill = TRUE)
rfg <- rbindlist(rf_results)
stopifnot(nrow(grid) == length(defs) * length(forms) * length(vpds) * length(timings) * length(outcomes),
          nrow(rfg) == length(vpds) * length(timings) * length(outcomes))

# Check against the main run (D2, area, vpd_max_q, t, tf_count).
main_models <- readRDS(file.path(BASE, "replication/escape/output_national_D2/all_models.rds"))
ref <- coef(main_models[["iv_count_tf"]])[["fit_escaped_area_km2"]]
mine <- grid[definition == "D2_ov1px" & timing == "t" & form == "area" & instrument == "vpd_max_q" &
             outcome == "tf_count", estimate]
cat(sprintf("\nCheck vs main run iv_count_tf: main %.10g, grid %.10g\n", ref, mine))
if (abs(ref - mine) > 1e-8 * max(1e-8, abs(ref))) stop("IV grid does not reproduce the main-run estimate")

fwrite(grid, file.path(GRID_OUT, "escape_iv_grid.csv"))
fwrite(rfg, file.path(GRID_OUT, "escape_iv_rf.csv"))
cat(sprintf("Wrote escape_iv_grid.csv (%d rows) and escape_iv_rf.csv (%d rows)\n", nrow(grid), nrow(rfg)))

ok <- grid[status == "ok"]
cat(sprintf("\n%d of %d IV cells significant at 5%%; %d at 10%%\n",
            ok[p < 0.05, .N], nrow(grid), ok[p < 0.10, .N]))
cat("\nFirst-stage F (one per definition x form x instrument x timing), by timing and instrument:\n")
print(unique(ok[, .(definition, timing, form, instrument, fs_F)])[
  , .(min_F = round(min(fs_F), 1), median_F = round(median(fs_F), 1), n_F_lt10 = sum(fs_F < 10)),
  by = .(timing, instrument)])
cat("\nReduced forms significant at 5% (by timing x instrument):\n")
print(rfg[, .(n_sig = sum(p < 0.05), pos = sum(p < 0.05 & estimate > 0), neg = sum(p < 0.05 & estimate < 0)),
          by = .(timing, instrument)])
cat("\nCells that did not estimate:\n")
print(grid[status != "ok", .N, by = .(timing, form, status)])
cat("\nsessionInfo:\n"); print(sessionInfo())
