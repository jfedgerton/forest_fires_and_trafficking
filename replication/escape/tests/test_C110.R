# C-110: horse race includes uncovered area, reports a Wald test of
# beta_escaped = beta_contained, and is labelled associational.
# Synthetic data, seed 123. Independent check of the Wald test by
# reparameterisation: y ~ E + (E + C) + U gives beta_E - beta_C directly.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C110\n")
f01 <- file.path(ESC_DIR, "01_analysis.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c110"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
set.seed(123)
# The helper sets uncovered = (3/7) * contained exactly; break that collinearity
me[, uncovered_area_km2 := uncovered_area_km2 * runif(.N, 0, 2)]
# TF: escaped and contained have EQUAL effects; UE: escaped only
me[, tf_count := rpois(.N, exp(-1 + 0.3 * (escaped_area_km2 + contained_area_km2)))]
me[, ue_count := rpois(.N, exp(-1 + 0.6 * escaped_area_km2))]
me[, tf_binary := as.integer(tf_count > 0)]; me[, ue_binary := as.integer(ue_count > 0)]

run_e <- function(me) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$all_models <- list()
  env$OUT_DIR <- new_base("c110out"); prep_01_env(env)
  invisible(capture.output(eval_block(f01, "^# PART E: HORSE RACE", "^# PART F:", env)))
  env
}
env <- run_e(me)
am <- env$all_models
hr_names <- c(outer(c("hr_count_", "hr_ppml_", "hr_binary_", "hr_count_nosing_", "hr_ppml_nosing_"), c("tf", "ue"), paste0))
check(all(hr_names %in% names(am)) && !any(sapply(am[hr_names], is.null)), "(1) all 10 horse-race models built")
check(all(sapply(am[hr_names], function(m) "uncovered_area_km2" %in% names(coef(m)))), "(2) uncovered area included in every horse-race model")
w <- fread(file.path(env$OUT_DIR, "hr_wald_tests.csv"))
check(nrow(w) == 10 && setequal(w$model, hr_names), "(3) Wald test saved for every horse-race model")

# Independent reparameterisation (OLS and PPML)
me[, esc_plus_con := escaped_area_km2 + contained_area_km2]
rp_ols <- feols(tf_count ~ escaped_area_km2 + esc_plus_con + uncovered_area_km2 | code_muni + yq, me, cluster = ~code_muni + yq)
rp_ppml <- fepois(ue_count ~ escaped_area_km2 + esc_plus_con + uncovered_area_km2 | code_muni + yq, me, cluster = ~code_muni + yq)
check(isTRUE(all.equal(w[model == "hr_count_tf", diff_esc_minus_con], unname(coef(rp_ols)["escaped_area_km2"]), tolerance = 1e-6)) &&
        isTRUE(all.equal(w[model == "hr_count_tf", p_value], unname(pvalue(rp_ols)["escaped_area_km2"]), tolerance = 1e-6)),
      "(4a) OLS Wald difference and p match the reparameterised regression")
check(isTRUE(all.equal(w[model == "hr_ppml_ue", diff_esc_minus_con], unname(coef(rp_ppml)["escaped_area_km2"]), tolerance = 1e-5)) &&
        isTRUE(all.equal(w[model == "hr_ppml_ue", p_value], unname(pvalue(rp_ppml)["escaped_area_km2"]), tolerance = 1e-5)),
      "(4b) PPML Wald difference and p match the reparameterised regression")
check(w[model == "hr_ppml_tf", p_value] > 0.05, sprintf("(5a) planted equal effects (TF) -> PPML Wald p > .05 (%.3f)", w[model == "hr_ppml_tf", p_value]))
check(w[model == "hr_ppml_ue", p_value] < 0.01, sprintf("(5b) planted escaped-only effect (UE) -> PPML Wald p < .01 (%.2g)", w[model == "hr_ppml_ue", p_value]))

src01 <- readLines(f01)
check(any(grepl("ASSOCIATIONAL", src01[grep("PART E", src01)[1] + 1])), "(6) 01 Part E labelled associational")
env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$all_models <- am
prep_04_env(env4)
eval_block(f04, "^# TABLE 6: HORSE RACE", "^# TABLE 7:", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_horse_race.tex"))
check(any(grepl("Associational", tl)) && any(grepl("Wald", tl)) && any(grepl(sprintf("%.4f", w[model == "hr_count_tf", p_value]), tl, fixed = TRUE)),
      "(7) 04 horse-race table: associational title and Wald p row")
finish("test_C110")
