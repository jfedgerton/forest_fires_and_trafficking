# C-011: one common complete-case sample for all models (every outcome, the
# instrument and every treatment variable), not only the binary outcomes.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C011\n")

sd <- make_synth()
set.seed(123)
idx_in <- which(sd$panel$year %in% 2012:2024)
sd$panel[sample(idx_in, 5), tf_count := NA]
sd$panel[sample(idx_in, 7), vpd_max_q := NA]
sd$panel[sample(idx_in, 3), ue_log1p := NA]
sd$panel[sample(idx_in, 4), ue_binary := NA]
model_vars <- c("tf_count", "ue_count", "tf_log1p", "ue_log1p", "tf_binary", "ue_binary", "vpd_max_q")
n_expected <- sd$panel[year %in% 2012:2024][complete.cases(sd$panel[year %in% 2012:2024, ..model_vars]), .N]

base <- new_base("c011"); write_synth(base, sd)
r <- run_master(base, "none", save = c("merged_esc"))
check(r$status == 0, "runs")
me <- r$objs$merged_esc
check(nrow(me) == n_expected, sprintf("N = complete cases on all model vars (%d); got %d", n_expected, nrow(me)))
na_any <- sapply(model_vars, function(v) sum(is.na(me[[v]])))
check(all(na_any == 0), "no NA in any outcome or the instrument")
trt <- c("escaped_area_km2", "contained_area_km2", "total_fire_area_km2",
         "uncovered_area_km2", "max_properties_crossed", "escaped_intensive")
check(all(sapply(trt, function(v) sum(is.na(me[[v]]))) == 0), "no NA in treatment variables")
check(any(grepl("Common complete-case sample", r$out, fixed = TRUE)), "drop logged")
finish("test_C011")
