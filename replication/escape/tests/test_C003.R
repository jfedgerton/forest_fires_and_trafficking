# C-003: failed fits must not vanish silently.
#  - CF bootstrap: failures logged, valid count saved with the results,
#    stop() if < 95% of draws are valid; 04 reports the valid count.
#  - LOO-by-state summary: no "all significant" claim when fits failed/absent.
#  - Tipping points: errors logged and the run stops if any are missing.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C003\n")

# (1) Clean data: valid count saved as attributes and printed in tab_cf_poisson.tex
base <- new_base("c003a"); write_synth(base, make_synth())
r <- run_master(base, "analysis", save = c("all_models", "DATA_MD5"))
check(r$status == 0, "(1) analysis runs")
bf <- file.path(base, "replication/escape/output/cf_bootstrap_results.rds")
cb <- if (file.exists(bf)) readRDS(bf) else NULL
for (lab in c("tf", "ue")) {
  m <- cb[[lab]]
  nv_hand <- if (is.null(m)) NA else sum(!is.na(m[, "escaped_area_km2"]))
  check(!is.null(m) && identical(attr(m, "n_valid"), as.integer(nv_hand)) &&
          identical(attr(m, "n_boot"), 500L),
        sprintf("(1) %s: n_valid / n_boot attributes saved and equal hand count", lab))
}
# 04 is evaluated block-wise: its TABLE 2 etable call fails under fixest 0.14.2
# (fitstat 'r2.within'), an unrelated pre-existing issue.
env1 <- new.env()
env1$OUT_DIR <- file.path(base, "replication/escape/output")
env1$tab_dir <- file.path(env1$OUT_DIR, "tables"); dir.create(env1$tab_dir, showWarnings = FALSE)
env1$N_BOOT <- 500L
env1$all_models <- r$objs$all_models
env1$DATA_MD5 <- r$objs$DATA_MD5; prep_01_env(env1)
r_ok_models <- r$objs$all_models; r_ok_md5 <- r$objs$DATA_MD5
env1$write_tex <- function(et, filename) writeLines(et, file.path(env1$tab_dir, filename))
try(eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", env1))
tex <- file.path(env1$tab_dir, "tab_cf_poisson.tex")
tl <- if (file.exists(tex)) readLines(tex) else character(0)
check(any(grepl("Valid bootstrap replications", tl)) && any(grepl("500 / 500", tl, fixed = TRUE)),
      "(1) CF table reports valid / requested replications")

# (2) Outcome nonzero in only one municipality: ~37% of draws omit it -> fepois
#     fails -> below 95% valid -> stop(), with failures logged. Evaluated on the
#     CF block (PART D) directly; a full run stops there too (2b).
sd <- make_synth()
keep <- min(sd$panel$code_muni_7)
sd$panel[code_muni_7 != keep, `:=`(tf_count = 0L, tf_log1p = 0, tf_binary = 0L)]
base <- new_base("c003b"); write_synth(base, sd)
r0 <- run_master(base, "none", save = c("merged_esc", "count_dvs"))
env2 <- new.env()
env2$merged_esc <- copy(r0$objs$merged_esc); env2$count_dvs <- r0$objs$count_dvs
env2$all_models <- list(); env2$N_BOOT <- 60L; env2$OUT_DIR <- new_base("c003b_out")
if (exists("prep_01_env")) prep_01_env(env2)
set.seed(123)
out2 <- character(0)
res2 <- tryCatch({ out2 <- capture.output(eval_block(file.path(ESC_DIR, "01_analysis.R"), "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", env2)); "no error" },
                 error = function(e) conditionMessage(e))
check(grepl("valid bootstrap draws", res2, ignore.case = TRUE), sprintf("(2) < 95%% valid CF draws -> stop() (got '%s')", substr(res2, 1, 80)))
check(any(grepl("Bootstrap failure", out2, fixed = TRUE)) || exists("boot_fail_msgs", envir = env2) && length(env2$boot_fail_msgs) > 0,
      "(2) failure messages recorded")
r <- run_master(base, "analysis")
# Since the C-120 follow-up the Romano-Wolf block runs after the headline save
# and is non-fatal, so the full run now stops at the headline CF bootstrap
check(r$status != 0 && any(grepl("CF bootstrap \\(tf\\): only .* valid bootstrap draws", r$out)),
      "(2b) full analysis run on the same data stops at the headline CF bootstrap (< 95% valid)")

# (3) LOO summary guard (evaluated from 02_robustness.R on hand-built inputs)
f02 <- file.path(ESC_DIR, "02_robustness.R")
mk_loo <- function(n_states_ok, pvals) {
  data.table(state_dropped = seq_len(n_states_ok), dv = "tf", spec = "iv_count",
             coef_escaped = 0.1, se_escaped = 0.01, pval_escaped = pvals, n_obs = 100L)
}
fake_iv <- feols(y ~ 1 | f | x ~ z, data = data.frame(y = rnorm(50), x = rnorm(50), z = rnorm(50), f = rep(1:5, 10)))
names(fake_iv$coefficients) <- "fit_escaped_area_km2"
env <- new.env()
env$all_models <- list(iv_count_tf = fake_iv, iv_count_ue = fake_iv)
env$states <- 1:3
env$loo_results <- mk_loo(0, numeric(0))[0]
env$loo_failures <- data.table(state_dropped = integer(), dv = character(), spec = character(), error = character())
out <- capture.output(try(eval_block(f02, "^# Summary", "^# Save robust models", env), silent = TRUE))
check(!any(grepl("All significant at .05: TRUE", out, fixed = TRUE)),
      "(3a) zero successful LOO fits -> no 'All significant: TRUE'")
env$loo_results <- mk_loo(2, c(0.01, 0.02))
env$loo_failures <- data.table(state_dropped = 3L, dv = "tf", spec = "iv_count", error = "boom")
out <- capture.output(try(eval_block(f02, "^# Summary", "^# Save robust models", env), silent = TRUE))
check(!any(grepl("All significant at .05: TRUE", out, fixed = TRUE)) &&
        any(grepl("2 / 3", out, fixed = TRUE)),
      "(3b) 2 of 3 states fitted -> reports 2 / 3, no complete-coverage claim")
env$loo_results <- mk_loo(3, c(0.01, 0.02, 0.03))
env$loo_failures <- env$loo_failures[0]
out <- capture.output(eval_block(f02, "^# Summary", "^# Save robust models", env))
check(any(grepl("All significant at .05: TRUE", out, fixed = TRUE)),
      "(3c) all states fitted and significant -> TRUE reported")

# (4) Tipping points: an error in tipping_points() must not be dropped silently
f03 <- file.path(ESC_DIR, "03_stress_test.R")
env <- new.env()
env$OUT_DIR <- new_base("c003d")
env$error_grid <- c(0, 0.25, 0.5, 1, 2)
env$STRESS_REP <- 2L; prep_01_env(env); env$stress_failed <- character(0)
ok_res <- data.frame(error_sd = rep(env$error_grid, each = 2), p.value = 0.01)
env$stress_results <- list(treat_a = list(ok = TRUE, results = ok_res), treat_b = list(ok = FALSE, results = ok_res))
env$tipping_points <- function(s, ...) {
  if (!s$ok) stop("mock tipping failure")
  data.frame(parameter = "error_sd", tipping_value = 0.5, .scenario = 3L, probability = 0.6, n = 100L)
}
res4 <- tryCatch({
  out4 <- capture.output(eval_block(f03, "^tp_results <- list", "Tipping-point summary saved", env))
  "no error"
}, error = function(e) conditionMessage(e))
check(grepl("tipping", res4, ignore.case = TRUE) && res4 != "no error",
      "(4) a failed tipping_points() call stops the run")

# (5) Round 2: 04 TABLE 5 must stop when the full-sample CF fit is missing
#     (no fallback cell)
env5 <- new.env()
env5$OUT_DIR <- env1$OUT_DIR; env5$tab_dir <- env1$tab_dir; env5$N_BOOT <- 500L
env5$all_models <- r_ok_models[setdiff(names(r_ok_models), "cf_poisson_tf")]
env5$write_tex <- env1$write_tex
env5$DATA_MD5 <- r_ok_md5
if (exists("prep_04_env")) prep_04_env(env5)
res5 <- tryCatch({ eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", env5); "no error" },
                 error = function(e) conditionMessage(e))
check(res5 != "no error" && grepl("cf_poisson_tf", res5),
      sprintf("(5) missing cf_poisson_tf -> 04 stops (got '%s')", res5))

# (6) Round 2: a stress_test() call that errors must be recorded and stop the
#     run at the C-003 guard (not vanish from the list as NULL)
env6 <- new.env()
env6$OUT_DIR <- new_base("c003f"); env6$STRESS_REP <- 2L
env6$merged_esc <- data.table(x = 1); env6$count_dvs <- c("tf_count", "ue_count"); env6$binary_dvs <- c("tf_binary", "ue_binary")
env6$parameter_grid <- function(...) NULL
env6$measurement_error <- function(d, ...) d
env6$stress_test <- function(..., assumptions) {
  if (grepl("PPML", assumptions) && grepl("tf_count", assumptions)) stop("mock stress_test failure")
  list(ok = TRUE, results = data.frame(error_sd = rep(c(0, 0.25, 0.5, 1, 2), each = 2), p.value = 0.01))
}
prep_01_env(env6)
env6$tipping_points <- function(s, ...) data.frame(parameter = "error_sd", tipping_value = 0.5, .scenario = 3L, probability = 0.6, n = 2L)
res6 <- tryCatch({ capture.output(eval_block(f03, "^# Error SD grid", "Tipping-point summary saved", env6)); "no error" },
                 error = function(e) conditionMessage(e))
check(res6 != "no error" && grepl("treat_ppml_count_tf", res6) && grepl("outcome_ppml_count_tf", res6),
      sprintf("(6) failed stress_test() calls named in a stop() (got '%s')", res6))

finish("test_C003")
