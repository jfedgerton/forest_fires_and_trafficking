# C-103: reduced form and IV with municipality + state^year-quarter FE
# (appendix-only robustness column). Round 2: the IV is the total-fire IV
# (total_fire_area_km2 instrumented by VPD). Synthetic data, seed 123.
# Planted: a state x year-quarter shock moves both VPD and the outcome; VPD has
# no effect within state-quarter. Baseline RF should pick up the shock; the
# uf^yq RF should not.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C103\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c103"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
set.seed(123)
shock <- unique(me[, .(state_code, yq)])[, s := rnorm(.N, 0, 1)]
me <- merge(me, shock, by = c("state_code", "yq"))
me[, vpd_max_q := vpd_max_q + 2 * s]
me[, tf_count := rpois(.N, exp(-1 + 0.6 * s))]
me[, tf_binary := as.integer(tf_count > 0)]
me[, s := NULL]

env <- new.env()
env$merged_esc <- me
env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
env$robust_models <- list()
out <- capture.output(eval_block(f02, "^# CHECK 9: STATE x YEAR-QUARTER", "uf\\^yq FE check done", env))
rm_ <- env$robust_models
need <- c(outer(c("ufyq_rf_base_", "ufyq_rf_", "ufyq_ivtot_"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste0))
check(all(need %in% names(rm_)) && !any(sapply(rm_[need], is.null)), "(1) 12 models built (RF base, RF uf^yq, IV uf^yq x 2 forms x 2 outcomes)")
check(all(sapply(rm_[need], nobs) == nrow(me)), sprintf("(2) N = full sample (%d) in every model", nrow(me)))

# Independent check: lm with explicit municipality and state x year-quarter dummies
me[, syq := paste(state_code, yq)]
lm_fit <- lm(tf_count ~ vpd_max_q + factor(code_muni) + factor(syq), data = me)
check(isTRUE(all.equal(unname(coef(rm_$ufyq_rf_count_tf)["vpd_max_q"]), unname(coef(lm_fit)["vpd_max_q"]), tolerance = 1e-8)),
      "(3) uf^yq RF coefficient equals lm with municipality and state x yq dummies")
check(fixest::pvalue(rm_$ufyq_rf_base_count_tf)["vpd_max_q"] < 0.05,
      "(4a) baseline RF picks up the planted state-quarter shock (p < .05)")
check(fixest::pvalue(rm_$ufyq_rf_count_tf)["vpd_max_q"] > 0.05,
      sprintf("(4b) uf^yq RF removes it (p = %.3f > .05)", fixest::pvalue(rm_$ufyq_rf_count_tf)["vpd_max_q"]))
check(!is.null(rm_$ufyq_ivtot_count_tf) && identical(rm_$ufyq_ivtot_count_tf$fixef_vars, c("code_muni", "state_code^yq")) &&
        identical(names(coef(rm_$ufyq_ivtot_count_tf)), "fit_total_fire_area_km2"),
      "(5) IV uses municipality + state^yq FE with TOTAL fire area instrumented")
# Independent: just-identified IV = RF / FS (separate lm fits with dummies)
lm_fs <- lm(total_fire_area_km2 ~ vpd_max_q + factor(code_muni) + factor(syq), data = me)
check(!is.null(rm_$ufyq_ivtot_count_tf) &&
        isTRUE(all.equal(unname(coef(rm_$ufyq_ivtot_count_tf)[1]), unname(coef(lm_fit)["vpd_max_q"] / coef(lm_fs)["vpd_max_q"]), tolerance = 1e-8)),
      "(5b) uf^yq total-fire IV = lm RF / lm FS")

# 04 appendix table
env4 <- new.env(); env4$OUT_DIR <- new_base("c103out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- rm_
env4$all_models <- list(iv_total_count_tf = feols(tf_count ~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q, me))
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 11B:", "^# TABLE 11C:", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_app_ufyq_tf.tex"))
check(any(grepl("Appendix", tl)) && any(grepl("not a headline", tl)), "(6) 04 writes appendix-labelled uf^yq table")
check(any(grepl("total fire area", tl, ignore.case = TRUE)) && !any(grepl("escaped area", tl, ignore.case = TRUE)) &&
        sum(grepl("fit_total_fire_area_km2|total\\\\_fire\\\\_area", tl)) >= 1,
      "(6b) 04 uf^yq table: IV columns are the total-fire IV (baseline and uf^yq)")
finish("test_C103")
