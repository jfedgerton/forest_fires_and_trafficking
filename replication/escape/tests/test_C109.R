# C-109: lag 1 and lag 2 exposure models (RF on lagged VPD, IV with lagged
# exposure instrumented by lagged VPD) for TF and UE. Round 2: the IV is the
# total-fire IV (lagged total fire area), and a joint RF with VPD at t, t-1,
# t-2 is added (separate-lag models kept).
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
    captured <<- copy(data[, .SD, .SDcols = intersect(c("code_muni", "year", "quarter", "vpd_max_q_lag1", "vpd_max_q_lag2"), names(data))])
  fixest::feols(fml, data = data, ...)
}
out <- capture.output(eval_block(f02, "^# CHECK 11: LAGGED EXPOSURE", "Lagged exposure done", env))
rm_ <- env$robust_models
need <- c(c(outer(paste0("lag", 1:2), c(outer(c("_rf_", "_ivtot_"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste0)), paste0)),
          paste0("lagj_rf_", c("count_tf", "binary_tf", "count_ue", "binary_ue")))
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
check(!is.null(rm_$lag2_ivtot_count_ue) && identical(names(coef(rm_$lag2_ivtot_count_ue)), "fit_total_fire_area_km2_lag2"),
      "(5) IV lag 2 instruments lagged TOTAL fire area")
# Joint RF: equals lm with dummies on rows where both lags exist
mj <- rm_$lagj_rf_count_tf
lag2_all <- merge(data.table(code_muni = me$code_muni, year = prev_key(me$year, me$quarter, 2L)$y,
                             quarter = prev_key(me$year, me$quarter, 2L)$q, row = seq_len(nrow(me))),
                  src, by = c("code_muni", "year", "quarter"), all.x = TRUE)[order(row), v]
dj <- data.frame(y = me$tf_count, v0 = me$vpd_max_q, v1 = lag1_hand, v2 = lag2_all, m = factor(me$code_muni), q = factor(me$yq))
dj <- dj[stats::complete.cases(dj), ]
lmj <- lm(y ~ v0 + v1 + v2 + m + q, data = dj)
check(!is.null(mj) && nobs(mj) == nrow(dj) &&
        isTRUE(all.equal(unname(coef(mj)[c("vpd_max_q", "vpd_max_q_lag1", "vpd_max_q_lag2")]),
                         unname(coef(lmj)[c("v0", "v1", "v2")]), tolerance = 1e-8)),
      sprintf("(5b) joint RF (VPD t, t-1, t-2) equals lm with dummies on rows with both lags (N = %d)", nrow(dj)))
check(!is.null(mj) && fixest::pvalue(mj)["vpd_max_q_lag1"] < 0.01 && abs(coef(mj)["vpd_max_q"]) < 0.25 * abs(coef(mj)["vpd_max_q_lag1"]),
      "(5c) joint RF attributes the planted effect to t-1")
check(!any(grepl("_lag[12]$", names(env$merged_esc))), "(6) lag columns removed from merged_esc")

env4 <- new.env(); env4$OUT_DIR <- new_base("c109out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- rm_
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 11D:", "^# TABLE 12:", env4)
check(all(file.exists(file.path(env4$tab_dir, c("tab_lagged_exposure_tf.tex", "tab_lagged_exposure_ue.tex")))),
      "(7) 04 writes lagged-exposure tables for TF and UE")
tl <- readLines(file.path(env4$tab_dir, "tab_lagged_exposure_tf.tex"))
check(any(grepl("joint", tl, ignore.case = TRUE)) && any(grepl("total fire", tl, ignore.case = TRUE)) &&
        sum(grepl("vpd\\\\_max\\\\_q\\\\_lag2|vpd_max_q_lag2", tl)) >= 1,
      "(7b) lagged-exposure table includes the joint RF and notes the total-fire IV")
# (8) Round 3: first-stage F on the lag-IV columns; persistence note.
# Independent: the first stage fitted separately; with one instrument and
# clustered SEs the first-stage Wald F is the squared clustered t of lagged VPD.
fs_hand <- function(k) {
  m <- fixest::feols(as.formula(sprintf("total_fire_area_km2_lag%d ~ vpd_max_q_lag%d | code_muni + yq", k, k)),
                     data = merge(me, captured_all, by = c("code_muni", "year", "quarter")), cluster = ~code_muni + yq)
  unname(fixest::tstat(m)[1])^2
}
captured_all <- NULL
for (k in 1:2) {
  pk <- prev_key(me$year, me$quarter, k)
  srcf <- me[, .(code_muni, year, quarter, f = total_fire_area_km2, v = vpd_max_q)]
  lk <- merge(data.table(code_muni = me$code_muni, year = pk$y, quarter = pk$q, oy = me$year, oq = me$quarter),
              srcf, by = c("code_muni", "year", "quarter"), all.x = TRUE)
  lk <- lk[, .(code_muni, year = oy, quarter = oq, f, v)]
  setnames(lk, c("f", "v"), paste0(c("total_fire_area_km2_lag", "vpd_max_q_lag"), k))
  captured_all <- if (is.null(captured_all)) lk else merge(captured_all, lk, by = c("code_muni", "year", "quarter"))
}
fsl <- grep("1st stage", tl, value = TRUE)
fsv <- sub("^[^&]*&", "", fsl)
nums <- as.numeric(unlist(regmatches(fsv, gregexpr("[0-9]+\\.?[0-9]*", fsv))))
f1 <- fs_hand(1); f2 <- fs_hand(2)
check(length(fsl) >= 1 && any(abs(nums / f1 - 1) < 5e-3) && any(abs(nums / f2 - 1) < 5e-3),
      sprintf("(8a) lag-IV columns report the first-stage F (hand %.2f lag 1, %.2f lag 2)", f1, f2))
check(any(grepl("VPD is persistent", tl)) && any(grepl("joint reduced form", tl, ignore.case = TRUE)),
      "(8b) note: separate-lag columns reflect VPD persistence; read with the joint RF")
finish("test_C109")
