# C-107: start-year sensitivity (2014 / 2016 / 2019) for the RF and IV.
# Round 2: the IV is the total-fire IV.
# Synthetic data, seed 123. Planted: VPD affects TF only from 2016 on.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C107\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c107"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
set.seed(123)
me[, tf_count := rpois(.N, exp(-1 + fifelse(year >= 2016, 0.5, 0) * vpd_max_q))]
me[, tf_binary := as.integer(tf_count > 0)]

env <- new.env()
env$merged_esc <- me
env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
env$robust_models <- list()
out <- capture.output(eval_block(f02, "^# CHECK 10: START-YEAR", "Start-year sensitivity done", env))
rm_ <- env$robust_models
need <- c(outer(paste0("start", c(2014, 2016, 2019)),
                c(outer(c("_rf_", "_ivtot_"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste0)), paste0))
check(all(need %in% names(rm_)) && !any(sapply(rm_[need], is.null)), sprintf("(1) %d start-year models built", length(need)))
for (y0 in c(2014L, 2016L, 2019L)) {
  m <- rm_[[paste0("start", y0, "_rf_count_tf")]]
  n_hand <- me[year >= y0, .N]
  check(nobs(m) == n_hand, sprintf("(2) start %d: N = rows with year >= %d (%d)", y0, y0, n_hand))
}
sub16 <- me[year >= 2016]
lm16 <- lm(tf_count ~ vpd_max_q + factor(code_muni) + factor(yq), data = sub16)
check(isTRUE(all.equal(unname(coef(rm_$start2016_rf_count_tf)["vpd_max_q"]), unname(coef(lm16)["vpd_max_q"]), tolerance = 1e-8)),
      "(3) start-2016 RF equals lm with dummies on year >= 2016")
full <- feols(tf_count ~ vpd_max_q | code_muni + yq, me)
check(coef(rm_$start2016_rf_count_tf)["vpd_max_q"] > 1.5 * coef(full)["vpd_max_q"],
      sprintf("(4) planted post-2016 effect: start-2016 RF (%.3f) > 1.5 x full-sample RF (%.3f)",
              coef(rm_$start2016_rf_count_tf)["vpd_max_q"], coef(full)["vpd_max_q"]))

fs16 <- lm(total_fire_area_km2 ~ vpd_max_q + factor(code_muni) + factor(yq), data = sub16)
m_iv <- rm_$start2016_ivtot_count_tf
check(!is.null(m_iv) && identical(names(coef(m_iv)), "fit_total_fire_area_km2") &&
        isTRUE(all.equal(unname(coef(m_iv)[1]), unname(coef(lm16)["vpd_max_q"] / coef(fs16)["vpd_max_q"]), tolerance = 1e-8)),
      "(4b) start-2016 IV is the total-fire IV (= lm RF / lm FS on year >= 2016)")

env4 <- new.env(); env4$OUT_DIR <- new_base("c107out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- rm_
env4$all_models <- list(iv_total_count_tf = feols(tf_count ~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q, me))
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 11C:", "^# TABLE 11D:", env4)
check(all(file.exists(file.path(env4$tab_dir, c("tab_start_year_rf_tf.tex", "tab_start_year_ivtot_ue.tex")))),
      "(5) 04 writes start-year tables (RF and total-fire IV)")
tl <- readLines(file.path(env4$tab_dir, "tab_start_year_ivtot_tf.tex"))
check(any(grepl("Total Fire Area", tl)) && !any(grepl("Escaped", tl)) && sum(grepl("total\\\\_fire\\\\_area", tl)) >= 1,
      "(5b) IV start-year table is labelled and built from the total-fire IV")
finish("test_C107")
