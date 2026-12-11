# N9 (red-team runtime): checkpoints in P-c (02), D2 state bootstrap and
# Romano-Wolf (01), S1 and R6 (03). A run that crashes after k checkpoint saves
# and is rerun must give results identical to an uninterrupted run, refitting
# only the draws after the last checkpoint. A checkpoint built from other data
# (DATA_MD5) is ignored. Also: bootstrap draws copy only the needed columns.
# Synthetic data, seed 123; loop sizes reduced.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_N9\n")
f01 <- file.path(ESC_DIR, "01_analysis.R"); f02 <- file.path(ESC_DIR, "02_robustness.R"); f03 <- file.path(ESC_DIR, "03_stress_test.R")

base <- new_base("n9"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)

run_block <- function(file, start, end, od, crash_after = 0L, md5 = "test", pre = NULL) {
  env <- new.env()
  env$merged_esc <- copy(me); env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$all_models <- list(); env$robust_models <- list()
  env$OUT_DIR <- od; env$DATA_MD5 <- md5; env$CKPT_EVERY <- 10L; env$DIAG_DIR <- file.path(od, "no_diag")
  env$N_PERM <- 30L; env$N_BOOT_STATE <- 30L; env$N_RW <- 200L; env$S1_REP <- 3L; env$R6_REP <- 3L
  prep_01_env(env)
  if (crash_after > 0L) {
    real_save <- env$ckpt_save; n_save <- 0L
    env$ckpt_save <- function(...) { real_save(...); n_save <<- n_save + 1L; if (n_save >= crash_after) stop("simulated crash") }
  }
  nfit <- 0L; cols_seen <- 0L
  env$feols <- function(fml, data, ...) { nfit <<- nfit + 1L; if ("boot_id" %in% names(data)) cols_seen <<- max(cols_seen, ncol(data)); fixest::feols(fml, data = data, ...) }
  env$fepois <- function(fml, data, ...) { nfit <<- nfit + 1L; if ("boot_id" %in% names(data)) cols_seen <<- max(cols_seen, ncol(data)); fixest::fepois(fml, data = data, ...) }
  set.seed(42)
  out <- character(0)
  # pre: block evaluated first (RW: the family models of PART C2 before PART C3)
  res <- tryCatch({ out <- capture.output(if (!is.null(pre)) eval_block(file, pre[1], pre[2], env), eval_block(file, start, end, env)); "ok" },
                  error = function(e) conditionMessage(e))
  list(env = env, res = res, out = out, nfit = nfit, cols = cols_seen)
}
resume_test <- function(tag, file, start, end, crash_after, get_result, pre = NULL) {
  odA <- new_base(paste0("n9A_", tag)); odB <- new_base(paste0("n9B_", tag))
  a <- run_block(file, start, end, odA, pre = pre)
  check(a$res == "ok", sprintf("[%s] uninterrupted run (%s)", tag, a$res))
  b1 <- run_block(file, start, end, odB, crash_after = crash_after, pre = pre)
  check(grepl("simulated crash", b1$res), sprintf("[%s] run crashes after %d checkpoint saves", tag, crash_after))
  b2 <- run_block(file, start, end, odB, pre = pre)
  check(b2$res == "ok" && any(grepl("Checkpoint .* loaded", b2$out)), sprintf("[%s] rerun loads the checkpoint (%s)", tag, b2$res))
  ra <- tryCatch(get_result(a), error = function(e) NULL); rb <- tryCatch(get_result(b2), error = function(e) NULL)
  check(!is.null(ra) && identical(ra, rb), sprintf("[%s] resumed results identical to the uninterrupted run", tag))
  check(b2$nfit < a$nfit, sprintf("[%s] resumed run refits fewer models (%d < %d)", tag, b2$nfit, a$nfit))
  c3 <- run_block(file, start, end, odB, md5 = "other data", pre = pre)
  check(c3$res == "ok" && any(grepl("Checkpoint .* ignored", c3$out)) && identical(tryCatch(get_result(c3), error = function(e) NULL), ra),
        sprintf("[%s] checkpoint from other data ignored; full rerun gives the same results", tag))
  a
}

# P-c (02): 30 draws, checkpoint every 10
a <- resume_test("P-c", f02, "^# Consecutive quarter index", "Placebos done", 2L,
                 function(x) readRDS(file.path(x$env$OUT_DIR, "placebo_permutation_draws.rds"))$t_rf)
# RW (01)
# RW (01): PART C3, after the family models of PART C2; N_RW = 200 (the sd(t*)
# band is non-fatal now, but 30 draws tripped it by chance); results compared
# on the draws, p_rw and the status
a <- resume_test("RW", f01, "^# PART C3: ROMANO-WOLF", "^# PART D1B: CF IV-POISSON, POISSON", 2L,
                 function(x) list(readRDS(file.path(x$env$OUT_DIR, "rw_primary_family_draws.rds"))$t_star,
                                  fread(file.path(x$env$OUT_DIR, "rw_primary_family.csv"))$p_rw,
                                  fread(file.path(x$env$OUT_DIR, "rw_primary_family_status.csv"))$status[1]),
                 pre = c("^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION"))
check(identical(fread(file.path(a$env$OUT_DIR, "rw_primary_family_status.csv"))$status[1], "ok"),
      "[RW] status ok with N_RW = 200")
check(a$cols <= 4L + 2L * length(r$objs$count_dvs) + 2L, sprintf("[RW] bootstrap data carry only needed columns (max %d)", a$cols))
# D2 (01): two outcomes x 30 draws; crash in the second outcome
a <- resume_test("D2", f01, "^# PART D2: CF IV-POISSON, STATE-BLOCK", "01_analysis.R complete", 4L,
                 function(x) x$env$boot_results_state)
check(a$cols <= 8L, sprintf("[D2] state-bootstrap draws carry only needed columns (max %d)", a$cols))
# S1 + R6 (03): S1 has 16 grid points; crash at 18 saves = inside R6
a <- resume_test("S1+R6", f03, "^# PART C: S1", "R6 done", 18L,
                 function(x) list(readRDS(file.path(x$env$OUT_DIR, "stress_s1_draws.rds"))$draws,
                                  readRDS(file.path(x$env$OUT_DIR, "stress_r6_draws.rds"))$draws))
# Headline CF (PART D) draws: only needed columns copied
env_d <- new.env(); env_d$merged_esc <- copy(me); env_d$count_dvs <- r$objs$count_dvs; env_d$all_models <- list()
env_d$N_BOOT <- 5L; env_d$OUT_DIR <- new_base("n9D"); prep_01_env(env_d)
cols_d <- 0L
env_d$feols <- function(fml, data, ...) { if ("boot_id" %in% names(data)) cols_d <<- max(cols_d, ncol(data)); fixest::feols(fml, data = data, ...) }
set.seed(123)
invisible(capture.output(try(eval_block(f01, "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", env_d), silent = TRUE)))
check(cols_d > 0L && cols_d <= 8L, sprintf("[D] municipality-bootstrap draws carry only needed columns (max %d; panel has %d)", cols_d, ncol(me)))
# Code change invalidates checkpoints: with script_dir pointing at a copy whose
# 02 differs, the P-c checkpoint from the original code is ignored
odC <- new_base("n9C")
x1 <- run_block(f02, "^# Consecutive quarter index", "Placebos done", odC)
alt <- new_base("n9alt"); writeLines(c(readLines(f02), "# changed"), file.path(alt, "02_robustness.R"))
env_c <- new.env()
env_c$merged_esc <- copy(me); env_c$count_dvs <- r$objs$count_dvs; env_c$binary_dvs <- r$objs$binary_dvs
env_c$robust_models <- list(); env_c$OUT_DIR <- odC; env_c$DATA_MD5 <- "test"; env_c$CKPT_EVERY <- 10L; env_c$N_PERM <- 30L
prep_01_env(env_c); env_c$script_dir <- alt
out_c <- capture.output(eval_block(f02, "^# Consecutive quarter index", "Placebos done", env_c))
check(x1$res == "ok" && any(grepl("Checkpoint pc_permutation ignored", out_c)), "[code] checkpoint from different code (script md5) ignored")
finish("test_N9")
