# G-007: stressTestR::tipping_points() returns a one-row result with
# tipping_value = NA when no grid value meets the criterion (R/summary.R at
# 7bb3420). That must be reported as "not found in [0, max grid]", not NA.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_G007\n")

env <- new.env()
env$OUT_DIR <- new_base("g007")
env$error_grid <- c(0, 0.25, 0.5, 1, 2)
env$stress_results <- list(treat_found = list(v = 0.5), outcome_none = list(v = NA_real_))
# Mock with the package's documented return shape (one row per slice)
env$tipping_points <- function(s, parameter, ...) {
  data.frame(parameter = parameter, tipping_value = s$v,
             .scenario = if (is.na(s$v)) NA_integer_ else 3L,
             probability = if (is.na(s$v)) NA_real_ else 0.6,
             n = if (is.na(s$v)) 0L else 100L)
}
out <- capture.output(eval_block(file.path(ESC_DIR, "03_stress_test.R"),
                                 "^tp_results <- list", "Tipping-point summary saved", env))
tps <- fread(file.path(env$OUT_DIR, "stress_tipping_summary.csv"))
check(isTRUE(tps[model == "treat_found", tipping_sd] == 0.5), "found tipping value kept (0.5)")
check(isTRUE(is.infinite(tps[model == "outcome_none", tipping_sd])), "no tipping point -> Inf, not NA")
check(any(grepl("outcome_none.*not found in \\[0, 2\\]", out)), "03 log prints 'not found in [0, 2]'")

env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR; env4$STRESS_REP <- 100L
env4$tab_dir <- file.path(env$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 14:", "04_tables.R complete", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_stress_tipping.tex"))
row_none <- tl[grepl("outcome none", tl, fixed = TRUE)]
check(length(row_none) == 1 && grepl("not found in [0, 2]", row_none, fixed = TRUE),
      "04 table prints 'not found in [0, 2]'")
check(!any(grepl("& NA", tl, fixed = TRUE)), "04 table has no NA cells")
finish("test_G007")
