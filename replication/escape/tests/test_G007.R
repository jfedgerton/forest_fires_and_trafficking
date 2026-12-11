# G-007: stressTestR::tipping_points() returns a one-row result with
# tipping_value = NA when no grid value meets the criterion (R/summary.R at
# 7bb3420). That must be reported as "not found in [0, max grid]", not NA.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_G007\n")

env <- new.env()
env$OUT_DIR <- new_base("g007"); prep_01_env(env); env$stress_failed <- character(0)
env$error_grid <- c(0, 0.25, 0.5, 1, 2)
env$STRESS_REP <- 4L
# s$results: one row per (grid point, replication) with error_sd and p.value
mk_res <- function(p_na_at = numeric(0), n_na_at = list()) {
  r <- data.frame(error_sd = rep(env$error_grid, each = env$STRESS_REP), replication = rep(1:4, 5),
                  estimate = 1, std.error = 0.1, p.value = 0.01)
  for (g in p_na_at) r$p.value[r$error_sd == g] <- NA
  for (nm in names(n_na_at)) r$p.value[which(r$error_sd == as.numeric(nm))[seq_len(n_na_at[[nm]])]] <- NA
  r
}
env$stress_results <- list(treat_found = list(v = 0.5, results = mk_res(n_na_at = list("1" = 1L))),
                           outcome_none = list(v = NA_real_, results = mk_res()))
# Mock with the package's documented return shape (one row per slice)
env$tipping_points <- function(s, parameter, ...) {
  data.frame(parameter = parameter, tipping_value = s$v,
             .scenario = if (is.na(s$v)) NA_integer_ else 3L,
             probability = if (is.na(s$v)) NA_real_ else 0.6,
             n = if (is.na(s$v)) 0L else 100L)
}
out <- capture.output(eval_block(file.path(ESC_DIR, "03_stress_test.R"),
                                 "^tp_results <- list", "Tipping-point summary saved", env))
check(any(grepl("treat_found.*error_sd = 1: 3 / 4 fits ok \\(1 dropped\\)", out)),
      "(round 2) dropped fits per grid point are logged (treat_found, error_sd = 1: 3 / 4, 1 dropped)")
tps <- fread(file.path(env$OUT_DIR, "stress_tipping_summary.csv"))
check(isTRUE(tps[model == "treat_found", tipping_sd] == 0.5), "found tipping value kept (0.5)")
check(isTRUE(is.infinite(tps[model == "outcome_none", tipping_sd])), "no tipping point -> Inf, not NA")
check(any(grepl("outcome_none.*not found in \\[0, 2\\]", out)), "03 log prints 'not found in [0, 2]'")

# (round 2) All fits failed at one grid point: NA tipping from that cannot be
# "not found"; 03 must stop (counting non-NA p.value in s$results per grid point).
env_z <- new.env()
env_z$OUT_DIR <- new_base("g007z"); env_z$error_grid <- env$error_grid; env_z$STRESS_REP <- 4L; prep_01_env(env_z); env_z$stress_failed <- character(0)
env_z$tipping_points <- env$tipping_points
env_z$stress_results <- list(outcome_allfail = list(v = NA_real_, results = mk_res(p_na_at = 2)))
res_z <- tryCatch({ capture.output(eval_block(file.path(ESC_DIR, "03_stress_test.R"),
                                              "^tp_results <- list", "Tipping-point summary saved", env_z)); "no error" },
                  error = function(e) conditionMessage(e))
check(res_z != "no error" && grepl("no successful fits", res_z),
      sprintf("(round 2) grid point with 0 successful fits -> stop() (got '%s')", res_z))
check(!file.exists(file.path(env_z$OUT_DIR, "stress_tipping_summary.csv")),
      "(round 2) no tipping summary written when a grid point has 0 successful fits")
# s$results missing -> stop (cannot verify)
env_z$stress_results <- list(no_results = list(v = NA_real_))
res_m <- tryCatch({ capture.output(eval_block(file.path(ESC_DIR, "03_stress_test.R"),
                                              "^tp_results <- list", "Tipping-point summary saved", env_z)); "no error" },
                  error = function(e) conditionMessage(e))
check(res_m != "no error", "(round 2) stress result without s$results -> stop()")

env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR; env4$STRESS_REP <- 100L
env4$tab_dir <- file.path(env$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
prep_04_env(env4)
eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 14:", "04_tables.R complete", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_stress_tipping.tex"))
row_none <- tl[grepl("outcome none", tl, fixed = TRUE)]
check(length(row_none) == 1 && grepl("not found in [0, 2]", row_none, fixed = TRUE),
      "04 table prints 'not found in [0, 2]'")
check(!any(grepl("& NA", tl, fixed = TRUE)), "04 table has no NA cells")
finish("test_G007")
