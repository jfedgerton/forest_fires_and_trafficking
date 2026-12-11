# C-109: lag 1 and lag 2 exposure models (RF on lagged VPD, IV with lagged
# escaped area instrumented by lagged VPD) for TF and UE.
# Synthetic data, seed 123. Planted: TF responds to VPD at t-1 only.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C109\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c109"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
# Drop a few rows so the panel has gaps (lags must be NA across a gap)
set.seed(123)
me <- me[-sample(.N, 40)]
# Independent previous-quarter keys
prev_key <- function(y, q, k) { t <- y * 4L + (q - 1L) - k; list(y = t %/% 4L, q = t %% 4L + 1L) }
p1 <- prev_key(me$year, me$quarter, 1L)
src <- me[, .(code_muni, year, quarter, v = vpd_max_q)]
lag1_hand <- merge(data.table(code_muni = me$code_muni, year = p1$y, quarter = p1$q, row = seq_len(nrow(me))),
                   src, by = c("code_muni", "year", "quarter"), all.x = TRUE)[order(row), v]
me[, tf_count := rpois(.N, exp(-1 + 0.5 * fifelse(is.na(lag1_hand), 0, lag1_hand)))]
me[, tf_binary := as.integer(tf_count > 0)]

env <- new.env()
env$merged_esc <- copy(me)
env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
env$robust_models <- list()
captured <- NULL
env$feols <- function(fml, data, ...) {
  if (is.null(captured) && "vpd_max_q_lag2" %in% names(data))
    captured <<- copy(data[, .(code_muni, year, quarter, vpd_max_q_lag1, vpd_max_q_lag2, escaped_area_km2_lag1)])
  fixest::feols(fml, data = data, ...)
}
out <- capture.output(eval_block(f02, "^# CHECK 11: LAGGED EXPOSURE", "Lagged exposure done", env))
rm_ <- env$robust_models
need <- c(outer(paste0("lag", 1:2), c(outer(c("_rf_", "_iv_"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste0)), paste0))
check(all(need %in% names(rm_)) && !any(sapply(rm_[need], is.null)), sprintf("(1) %d lag models built", length(need)))

# Lags: every non-NA value comes from quarter t-k of the same municipality
check(!is.null(captured), "(2) lagged columns captured")
setkey(captured, code_muni, year, quarter)
check(isTRUE(all.equal(captured$vpd_max_q_lag1, lag1_hand[order(me$code_muni, me$year, me$quarter)])),
      "(2a) VPD lag 1 = VPD at t-1 of same muni, NA across gaps")
p2 <- prev_key(captured$year, captured$quarter, 2L)
lag2_hand <- merge(data.table(code_muni = captured$code_muni, year = p2$y, quarter = p2$q, row = seq_len(nrow(captured))),
                   src, by = c("code_muni", "year", "quarter"), all.x = TRUE)[order(row), v]
check(isTRUE(all.equal(captured$vpd_max_q_lag2, lag2_hand)), "(2b) VPD lag 2 = VPD at t-2 of same muni")
check(nobs(rm_$lag1_rf_count_tf) == sum(!is.na(lag1_hand)) && nobs(rm_$lag2_rf_count_tf) == sum(!is.na(lag2_hand)),
      sprintf("(3) N = rows with lagged exposure (lag1 %d, lag2 %d)", sum(!is.na(lag1_hand)), sum(!is.na(lag2_hand))))
b1 <- coef(rm_$lag1_rf_count_tf)["vpd_max_q_lag1"]; b2 <- coef(rm_$lag2_rf_count_tf)["vpd_max_q_lag2"]
check(fixest::pvalue(rm_$lag1_rf_count_tf)["vpd_max_q_lag1"] < 0.01 && abs(b2) < 0.25 * abs(b1),
      sprintf("(4) planted lag-1 effect recovered at lag 1 (%.3f), not at lag 2 (%.3f)", b1, b2))
check(names(coef(rm_$lag2_iv_count_ue)) == "fit_escaped_area_km2_lag2", "(5) IV lag 2 instruments lagged escaped area")
check(!any(grepl("_lag[12]$", names(env$merged_esc))), "(6) lag columns removed from merged_esc")

env4 <- new.env(); env4$OUT_DIR <- new_base("c109out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- rm_
eval_block(f04, "^# TABLE 11D:", "^# TABLE 12:", env4)
check(all(file.exists(file.path(env4$tab_dir, c("tab_lagged_exposure_tf.tex", "tab_lagged_exposure_ue.tex")))),
      "(7) 04 writes lagged-exposure tables for TF and UE")
finish("test_C109")
