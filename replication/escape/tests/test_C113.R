# C-113: CF-Poisson keeps the municipality bootstrap as headline, adds a
# state-block bootstrap (robustness), and reports percentile CIs throughout
# (no normal-theory p-values). Round 2: Poisson first-stage CF variant (PPML
# first stage, generalized residual y - exp(xb)) in the same municipality
# bootstrap; set.seed(123) at D2 start; states of failed D2 draws logged;
# few-cluster note in Table 5; D2 runs after all_models.rds and the headline
# CF results are saved. Synthetic data, seed 123; bootstrap sizes reduced.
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
  # Record the municipality order of each bootstrap draw seen by fepois (PART D
  # second stage; PART D1B first stage) to check D1B reuses PART D's draws
  env$fep_draws <- list(D = list(), D1B = list())
  env$fepois <- function(fml, data, ...) {
    if ("boot_id" %in% names(data) && !("state_code" %in% names(data))) {
      key <- if ("resid_fs" %in% names(data)) "D" else if (!("resid_ppmlfs" %in% names(data))) "D1B" else ""
      if (key != "") env$fep_draws[[key]][[length(env$fep_draws[[key]]) + 1]] <- data$code_muni
    }
    fixest::fepois(fml, data = data, ...)
  }
  env$DATA_MD5 <- "test"
  if (exists("prep_01_env")) prep_01_env(env)
  set.seed(123)
  res <- tryCatch({ out <- capture.output({
                      eval_block(f01, "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", env)
                      eval_block(f01, "^# PART D1B: CF IV-POISSON, POISSON", "^# PART D2: CF IV-POISSON, STATE-BLOCK", env)
                      eval_block(f01, "^# PART D2: CF IV-POISSON, STATE-BLOCK", "01_analysis.R complete", env) }); "ok" },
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

# (10) Poisson first-stage CF variant (PART D1B, after the headline save; round 3)
pf <- file.path(env$OUT_DIR, "cf_ppmlfs_results.rds")
pr <- if (file.exists(pf)) readRDS(pf) else NULL
check(!is.null(pr) && identical(pr$tf$status, "ok") && all(c("escaped_area_km2", "resid_ppmlfs") %in% colnames(pr$tf$bmat)) &&
        identical(pr$tf$n_valid, as.integer(sum(!is.na(pr$tf$bmat[, "escaped_area_km2"])))) &&
        ncol(readRDS(file.path(env$OUT_DIR, "cf_bootstrap_results.rds"))$tf) == 2L,
      "(10a) cf_ppmlfs_results.rds stores the PPML-first-stage variant with its own n_valid (headline bmat 2 columns)")
check(length(env$fep_draws$D) == 2L * 60L && length(env$fep_draws$D1B) == 2L * 60L &&
        identical(env$fep_draws$D, env$fep_draws$D1B),
      "(10c) D1B reuses PART D's municipality draws (same rows, same order, all 120 draws)")
mp <- if (!is.null(pr)) pr$tf else NULL
# Independent: PPML first stage by glm with dummies, generalized residual y - fitted
dd <- as.data.frame(me)
g_fs <- glm(escaped_area_km2 ~ vpd_max_q + factor(code_muni) + factor(yq), family = quasipoisson(), data = dd)
dd$gres <- dd$escaped_area_km2 - fitted(g_fs)
cf_hand <- fixest::fepois(tf_count ~ escaped_area_km2 + gres | code_muni + yq, data = dd)
check(!is.null(mp) && isTRUE(all.equal(unname(mp$coef["escaped_area_km2"]), unname(coef(cf_hand)["escaped_area_km2"]), tolerance = 1e-5)),
      "(10b) full-sample PPML-first-stage CF equals glm first stage + generalized residual by hand")
# (11) D2 sets seed 123 itself: same state-block draws whatever the prior RNG state
env_a <- new.env(); env_b <- new.env()
for (e in list(env_a, env_b)) {
  e$merged_esc <- copy(me); e$count_dvs <- r$objs$count_dvs; e$N_BOOT_STATE <- 40L; e$OUT_DIR <- new_base("c113d2")
  e$DATA_MD5 <- "test"; if (exists("prep_01_env")) prep_01_env(e)
}
set.seed(1); invisible(capture.output(eval_block(f01, "^# PART D2: CF IV-POISSON, STATE-BLOCK", "01_analysis.R complete", env_a)))
set.seed(999); invisible(capture.output(eval_block(f01, "^# PART D2: CF IV-POISSON, STATE-BLOCK", "01_analysis.R complete", env_b)))
check(identical(env_a$boot_results_state$tf, env_b$boot_results_state$tf), "(11) D2 draws identical regardless of prior RNG state")

# 04 table: both CIs and both valid counts
env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$all_models <- env$all_models
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_cf_poisson.tex"))
check(any(grepl("Poisson first stage", tl)) && any(grepl(sprintf("%.4f", mp$coef["escaped_area_km2"]), tl, fixed = TRUE)),
      "(13a) CF table reports the Poisson-first-stage variant")
# (16) N for every CF row. Independent PPML N: iteratively drop municipalities and
# year-quarters whose escaped area (first stage) or outcome (second stage) is all zero
nd <- as.data.table(dd)[, .(code_muni, yq, escaped_area_km2, tf_count)]
repeat {
  n0 <- nrow(nd)
  nd <- nd[code_muni %in% nd[, sum(escaped_area_km2), by = code_muni][V1 > 0, code_muni] &
             yq %in% nd[, sum(escaped_area_km2), by = yq][V1 > 0, yq]]
  if (nrow(nd) == n0) break
}
repeat {
  n0 <- nrow(nd)
  nd <- nd[code_muni %in% nd[, sum(tf_count), by = code_muni][V1 > 0, code_muni] &
             yq %in% nd[, sum(tf_count), by = yq][V1 > 0, yq]]
  if (nrow(nd) == n0) break
}
check(any(grepl(sprintf("N (Poisson first stage; ever-escaped municipalities) & %s", format(nrow(nd), big.mark = ",")), tl, fixed = TRUE)),
      sprintf("(16a) CF table: PPML-first-stage N equals hand count %d", nrow(nd)))
n_head <- nobs(fixest::fepois(tf_count ~ escaped_area_km2 | code_muni + yq, data = me))
check(any(grepl(sprintf("N (OLS first stage, headline) & %s", format(n_head, big.mark = ",")), tl, fixed = TRUE)),
      sprintf("(16b) CF table: headline N row (%d)", n_head))
check(any(grepl("ever-escaped", tl)), "(16c) CF table note: PPML-first-stage row on ever-escaped municipalities only")
check(any(grepl("few clusters", tl, ignore.case = TRUE)) && any(grepl("27", tl)),
      "(13b) CF table note: few-cluster (about 27 states) caveat for state-block percentile CIs")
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
# (12) failed-draw states logged; (14) headline saved before D2 stops
env3 <- new.env()
env3$merged_esc <- copy(me2); env3$count_dvs <- r$objs$count_dvs; env3$binary_dvs <- r$objs$binary_dvs
# N_RW: PART C3 (Romano-Wolf, C-120 follow-up) now runs between the save and D1B;
# the family models (PART C2) are not in this block, so C3 records a non-fatal failure
env3$all_models <- list(); env3$N_BOOT <- 30L; env3$N_BOOT_STATE <- 60L; env3$N_RW <- 50L; env3$OUT_DIR <- new_base("c113full")
env3$DATA_MD5 <- "test"; if (exists("prep_01_env")) prep_01_env(env3)
out3 <- character(0)
res3 <- tryCatch({ out3 <- capture.output(eval_block(f01, "^# PART D: CONTROL FUNCTION", "01_analysis.R complete", env3)); "ok" },
                 error = function(e) conditionMessage(e))
check(grepl("state-block bootstrap", res3), sprintf("(14a) D2 stop() reached in a full 01 run from PART D (%s)", substr(res3, 1, 60)))
am3 <- file.path(env3$OUT_DIR, "all_models.rds")
check(file.exists(am3) && !is.null(readRDS(am3)$cf_poisson_tf) && !is.null(readRDS(am3)$hr_count_tf) &&
        file.exists(file.path(env3$OUT_DIR, "cf_bootstrap_results.rds")),
      "(14b) all_models.rds (with CF and horse race) and headline CF results saved before D2 stops")
check(file.exists(file.path(env3$OUT_DIR, "cf_bootstrap_state_failed_draws.rds")),
      "(12) states of failed state-block draws saved (cf_bootstrap_state_failed_draws.rds)")
check(file.exists(file.path(env3$OUT_DIR, "cf_ppmlfs_results.rds")),
      "(14c) PPML-first-stage variant saved before D2 stops")

# (17) PPML first-stage failures are recorded and not fatal; 04 prints "not available (see log)"

env5 <- local({
  e <- new.env()
  e$merged_esc <- copy(me); e$count_dvs <- r$objs$count_dvs; e$binary_dvs <- r$objs$binary_dvs
  e$all_models <- list(); e$N_BOOT <- 10L; e$OUT_DIR <- new_base("c113fail"); e$DATA_MD5 <- "test"
  e$fepois <- function(fml, data, ...) {
    if (identical(deparse(fml[[2]]), "escaped_area_km2")) stop("injected PPML first-stage failure")
    fixest::fepois(fml, data = data, ...)
  }
  prep_01_env(e)
  e$res <- tryCatch({ e$out <- capture.output({
    eval_block(f01, "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", e)
    eval_block(f01, "^# PART D1B: CF IV-POISSON, POISSON", "^# PART D2: CF IV-POISSON, STATE-BLOCK", e) }); "ok" },
    error = function(err) conditionMessage(err))
  e
})
check(env5$res == "ok", sprintf("(17a) D1B with every PPML first stage failing does not stop (%s)", env5$res))
ff <- file.path(env5$OUT_DIR, "cf_ppmlfs_failures.csv")
fl <- if (file.exists(ff)) fread(ff) else NULL
check(!is.null(fl) && all(c("bootstrap draw", "valid draws", "full sample") %in% fl$stage) && any(grepl("injected", fl$error)),
      "(17b) failures recorded in cf_ppmlfs_failures.csv (draws, valid-draw shortfall, full sample)")
check(any(grepl("WARNING: Poisson first-stage variant (tf) not available", env5$out, fixed = TRUE)), "(17c) failure logged")
run_t5 <- function(od, am) {
  e4 <- new.env(); e4$OUT_DIR <- od
  e4$tab_dir <- file.path(od, "tables"); dir.create(e4$tab_dir, showWarnings = FALSE)
  e4$write_tex <- function(et, filename) writeLines(et, file.path(e4$tab_dir, filename))
  e4$all_models <- am
  # D2 not run here: borrow the state-block results file from the main run
  if (!file.exists(file.path(od, "cf_bootstrap_state_results.rds")))
    file.copy(file.path(env$OUT_DIR, "cf_bootstrap_state_results.rds"), od)
  prep_04_env(e4)
  res <- tryCatch({ capture.output(eval_block(f04, "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", e4)); "ok" },
                  error = function(err) conditionMessage(err))
  list(res = res, tl = if (file.exists(file.path(e4$tab_dir, "tab_cf_poisson.tex"))) readLines(file.path(e4$tab_dir, "tab_cf_poisson.tex")) else character(0))
}
t5 <- run_t5(env5$OUT_DIR, env5$all_models)
check(t5$res == "ok" && any(grepl("not available (see log)", t5$tl, fixed = TRUE)),
      sprintf("(17d) 04 Table 5 prints 'not available (see log)' for a failed variant (%s)", t5$res))
od6 <- new_base("c113nofile")
for (f in c("cf_bootstrap_results.rds", "cf_bootstrap_state_results.rds")) file.copy(file.path(env$OUT_DIR, f), od6)
t6 <- run_t5(od6, env$all_models)
check(t6$res == "ok" && any(grepl("not available (see log)", t6$tl, fixed = TRUE)),
      sprintf("(17e) 04 Table 5 without cf_ppmlfs_results.rds: 'not available (see log)', no stop (%s)", t6$res))
am7 <- env$all_models; am7$cf_poisson_ue <- NULL
t7 <- run_t5(od6, am7)
check(grepl("no cf_poisson_ue", t7$res), sprintf("(17f) 04 still stops when the headline cf_poisson is missing (%s)", substr(t7$res, 1, 70)))
finish("test_C113")
