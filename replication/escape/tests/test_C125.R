# C-125: leave-one-state-out results reported for UE as well as TF, and described
# as an influence check (not a test of identification) in log and table.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C125\n")

f02 <- file.path(ESC_DIR, "02_robustness.R")
loo <- rbindlist(list(
  data.table(state_dropped = 1:3, dv = "tf", spec = "iv_count",  coef_escaped = c(.11, .12, .13), se_escaped = .01, pval_escaped = .01, n_obs = 100L),
  data.table(state_dropped = 1:3, dv = "tf", spec = "iv_binary", coef_escaped = c(.01, .02, .03), se_escaped = .01, pval_escaped = .01, n_obs = 100L),
  data.table(state_dropped = 1:3, dv = "ue", spec = "iv_count",  coef_escaped = c(.21, .22, .23), se_escaped = .01, pval_escaped = c(.01, .2, .01), n_obs = 100L),
  data.table(state_dropped = 1:3, dv = "ue", spec = "iv_binary", coef_escaped = c(.31, .32, .33), se_escaped = .01, pval_escaped = .01, n_obs = 100L)))
fake_iv <- feols(y ~ 1 | f | x ~ z, data = data.frame(y = rnorm(50), x = rnorm(50), z = rnorm(50), f = rep(1:5, 10)))
names(fake_iv$coefficients) <- "fit_escaped_area_km2"
env <- new.env()
env$all_models <- list(iv_count_tf = fake_iv, iv_count_ue = fake_iv)
env$states <- 1:3
env$loo_results <- loo
env$loo_failures <- data.table(state_dropped = integer(), dv = character(), spec = character(), error = character())
out <- capture.output(eval_block(f02, "^# Summary", "^# Save robust models", env))
check(any(grepl("LOO summary (IV count, UE)", out, fixed = TRUE)) &&
        any(grepl("[0.210000, 0.230000]", out, fixed = TRUE)),
      "02 log reports UE IV-count LOO range")
check(any(grepl("LOO summary (IV binary, UE)", out, fixed = TRUE)) &&
        any(grepl("[0.310000, 0.330000]", out, fixed = TRUE)),
      "02 log reports UE IV-binary LOO range")
src02 <- readLines(f02)
check(any(grepl("influence check", src02[grep("CHECK 8", src02)], ignore.case = TRUE)),
      "02 CHECK 8 header describes an influence check")

# 04 TABLE 13 block
od <- new_base("c125"); fwrite(loo, file.path(od, "leave_one_out_state.csv"))
env4 <- new.env(); env4$OUT_DIR <- od
env4$tab_dir <- file.path(od, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
prep_04_env(env4)
eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 13:", "^# TABLE 14:", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_loo_state.tex"))
check(any(grepl("Panel B: UE", tl, fixed = TRUE)) && any(grepl("0.2200", tl, fixed = TRUE)),
      "04 LOO table has a UE panel with UE estimates")
check(any(grepl("influence", tl, ignore.case = TRUE)) && any(grepl("not a test of identification", tl, fixed = TRUE)),
      "04 LOO table labelled as an influence check")
finish("test_C125")
