# C-113: CF-Poisson keeps the municipality bootstrap as headline, adds a
# state-block bootstrap (robustness), and reports percentile CIs throughout
# (no normal-theory p-values). Synthetic data, seed 123; bootstrap sizes reduced.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C113\n")
f01 <- file.path(ESC_DIR, "01_analysis.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c113"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
# 9 pseudo-states of unequal size so state-block draws are informative
me[, state_code := as.integer(factor(code_muni)) %% 9L + 1L]
set.seed(123)
me[, tf_count := rpois(.N, exp(-1 + 0.3 * escaped_area_km2))]

run_d <- function(me, nb = 60L, nbs = 150L) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$all_models <- list(); env$N_BOOT <- nb; env$N_BOOT_STATE <- nbs
  env$OUT_DIR <- new_base("c113out")
  env$draw_rows <- list()
  env$feols <- function(fml, data, ...) {
    if ("boot_id" %in% names(data) && length(env$draw_rows) < 5 && "state_code" %in% names(data) &&
        !anyDuplicated(data[, .(boot_id, code_muni, yq)]) && uniqueN(data$boot_id) < 20)
      env$draw_rows[[length(env$draw_rows) + 1]] <- copy(data[, .(boot_id, state_code, code_muni, yq)])
    fixest::feols(fml, data = data, ...)
  }
  set.seed(123)
  res <- tryCatch({ out <- capture.output(eval_block(f01, "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", env)); "ok" },
                  error = function(e) conditionMessage(e))
  env$res <- res; env$out <- if (exists("out")) out else character(0)
  env
}
env <- run_d(me)
check(env$res == "ok", sprintf("(1) PART D + D2 run (%s)", env$res))
out <- env$out
check(!any(grepl("p=", out, fixed = TRUE)) && any(grepl("95% percentile CI", out, fixed = TRUE)),
      "(2) log reports percentile CIs and no normal-theory p-values")
sf <- file.path(env$OUT_DIR, "cf_bootstrap_state_results.rds")
bs <- if (file.exists(sf)) readRDS(sf) else NULL
check(!is.null(bs) && all(c("tf", "ue") %in% names(bs)) &&
        identical(attr(bs$tf, "n_boot"), 150L) &&
        identical(attr(bs$tf, "n_valid"), as.integer(sum(!is.na(bs$tf[, "escaped_area_km2"])))),
      "(3) state-block results saved with n_valid / n_boot")

# State-block draws contain whole states: rows of each drawn state = that state's full size
sizes <- me[, .N, by = state_code]
whole <- length(env$draw_rows) > 0
for (d in env$draw_rows) {
  per_draw <- d[, .(n = .N, st = state_code[1]), by = boot_id]
  chk <- merge(per_draw, sizes, by.x = "st", by.y = "state_code")
  if (nrow(chk) != nrow(per_draw) || any(chk$n != chk$N) || uniqueN(d$boot_id) != uniqueN(me$state_code)) whole <- FALSE
}
check(whole, sprintf("(4) each of %d captured draws = %d whole states (all rows of each drawn state)",
                     length(env$draw_rows), uniqueN(me$state_code)))

# Percentile CI covers the planted CF coefficient (exogenous escaped area, beta = 0.3)
q <- sort(bs$tf[, "escaped_area_km2"]); n <- length(q)
h <- (n - 1) * 0.025 + 1; lo <- q[floor(h)] + (h - floor(h)) * (q[ceiling(h)] - q[floor(h)])
h <- (n - 1) * 0.975 + 1; hi <- q[floor(h)] + (h - floor(h)) * (q[ceiling(h)] - q[floor(h)])
check(lo < 0.3 && hi > 0.3, sprintf("(5) state-block 95%% percentile CI [%.3f, %.3f] covers planted 0.3", lo, hi))
check(any(grepl(sprintf("[%.6e, %.6e]", lo, hi), out, fixed = TRUE)),
      "(6) logged state-block CI equals hand type-7 percentile")

# 04 table: both CIs and both valid counts
env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$all_models <- env$all_models
eval_block(f04, "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_cf_poisson.tex"))
check(any(grepl("state-block bootstrap", tl)) && any(grepl("municipality bootstrap (headline)", tl, fixed = TRUE)) &&
        any(grepl(sprintf("[%.4f, %.4f]", lo, hi), tl, fixed = TRUE)),
      "(7) CF table: headline municipality CI and state-block CI")
check(any(grepl("Valid bootstrap replications (state block)", tl, fixed = TRUE)) && any(grepl("/ 150", tl, fixed = TRUE)),
      "(8) CF table reports valid state-block replications")

# Outcome positive in one pseudo-state only: many state draws omit it -> < 95% valid -> stop()
me2 <- copy(me); me2[state_code != 1L, tf_count := 0L]
env2 <- run_d(me2, nb = 30L, nbs = 60L)
check(env2$res != "ok" && grepl("state-block bootstrap \\(tf\\).*< 95%", env2$res),
      sprintf("(9) < 95%% valid state-block draws -> stop() (%s)", substr(env2$res, 1, 90)))
finish("test_C113")
