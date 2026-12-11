# C-102: the contained-fire IV is relabelled (not a placebo), and three placebos
# are added: P-a lead VPD, P-b lagged-outcome timing, P-c state x year block
# permutation. Round 2: P-b adds a VPD(t-1) control; P-c applies ONE common
# year permutation to all states, reports the RF t only (no IV-t), is labelled
# an inference check (not a placebo) and logs nobs per draw.
# Synthetic data, seed 123; N_PERM reduced for speed.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C102\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")
src02 <- readLines(f02)

# (1) Relabel: no model key "placebo_*" is built on contained fire; header says NOT a placebo
chk3 <- src02[grep("^# CHECK 3:", src02)]
check(length(chk3) == 1 && grepl("NOT a placebo", chk3), "(1a) CHECK 3 header: contained-fire IV, NOT a placebo")
keys_contained <- unique(unlist(regmatches(src02, gregexpr('"(placebo|contained_check)_[a-z_]*"', src02))))
check(any(grepl("contained_check_iv_count_", keys_contained)) &&
        !any(grepl('"placebo_(fs_contained|naive_count_|iv_count_|iv_binary_)', src02)),
      "(1b) contained-fire models keyed contained_check_*, no placebo_* contained keys")

# Synthetic merged sample from master.R
base <- new_base("c102"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs", "log1p_dvs", "DATA_MD5"))
check(r$status == 0, "master (load + merge) runs")
me0 <- r$objs$merged_esc

new_env <- function(me) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$robust_models <- list()
  env$OUT_DIR <- new_base("c102out"); prep_01_env(env)
  env$N_PERM <- 99L
  env
}

# (2) Lead and lagged-outcome construction: every non-NA value comes from t+1 / t-1
#     of the same municipality (independent next/previous-quarter arithmetic)
env <- new_env(me0)
eval_block(f02, "^# Consecutive quarter index", "^rm\\(lag_src\\)", env)
m <- env$merged_esc
nxt <- me0[, .(code_muni, y_prev = fifelse(quarter == 1L, year - 1L, year),
               q_prev = fifelse(quarter == 1L, 4L, quarter - 1L), vpd_next = vpd_max_q)]
chk <- merge(m[, .(code_muni, year, quarter, vpd_lead1)], nxt,
             by.x = c("code_muni", "year", "quarter"), by.y = c("code_muni", "y_prev", "q_prev"), all.x = TRUE)
check(isTRUE(all.equal(chk$vpd_lead1, chk$vpd_next)) && sum(!is.na(chk$vpd_lead1)) > 0,
      sprintf("(2a) VPD lead = VPD at t+1 of same muni (%d non-NA rows), NA otherwise", sum(!is.na(chk$vpd_lead1))))
prv <- me0[, .(code_muni, y_next = fifelse(quarter == 4L, year + 1L, year),
               q_next = fifelse(quarter == 4L, 1L, quarter + 1L), tf_prev = as.numeric(tf_count))]
chk <- merge(m[, .(code_muni, year, quarter, tf_count_lag1)], prv,
             by.x = c("code_muni", "year", "quarter"), by.y = c("code_muni", "y_next", "q_next"), all.x = TRUE)
check(isTRUE(all.equal(chk$tf_count_lag1, chk$tf_prev)) && sum(is.na(chk$tf_count_lag1)) == uniqueN(me0$code_muni),
      "(2b) outcome lag = outcome at t-1 of same muni; NA only in each muni's first quarter")
prv_v <- me0[, .(code_muni, y_next = fifelse(quarter == 4L, year + 1L, year),
                 q_next = fifelse(quarter == 4L, 1L, quarter + 1L), v_prev = vpd_max_q)]
chk <- merge(m[, .SD, .SDcols = intersect(c("code_muni", "year", "quarter", "vpd_lag1"), names(m))], prv_v,
             by.x = c("code_muni", "year", "quarter"), by.y = c("code_muni", "y_next", "q_next"), all.x = TRUE)
check("vpd_lag1" %in% names(chk) && isTRUE(all.equal(chk$vpd_lag1, chk$v_prev)),
      "(2c) VPD lag (P-b control) = VPD at t-1 of same muni, NA otherwise")

# (3) Full CHECK 3 + 3B with a planted reduced-form effect of VPD_t only
#     (the helper's synthetic RF is weak, t ~ 0.6). A feols wrapper records the
#     permuted VPD of the first draws.
set.seed(123)
me_rf <- copy(me0)[, tf_count := rpois(.N, exp(-1 + 0.5 * vpd_max_q))]
env <- new_env(me_rf)
captured <- list()
env$feols <- function(fml, data, ...) {
  if ("vpd_perm" %in% names(data) && length(captured) < 5)
    captured[[length(captured) + 1]] <<- copy(data[, .(code_muni, state_code, year, quarter, vpd_resid, vpd_perm)])
  fixest::feols(fml, data = data, ...)
}
out3 <- capture.output(eval_block(f02, "^# CHECK 3: CONTAINED", "^cat\\(\"  Placebos done", env))
check(!is.null(env$robust_models$contained_check_iv_count_tf), "(3a) contained_check IV model built")
pt <- fread(file.path(env$OUT_DIR, "placebo_timing.csv"))
check(nrow(pt) == 8, sprintf("(3b) 8 timing-placebo rows (P-a, P-b x count/binary x TF/UE); got %d", nrow(pt)))
n_lead_hand <- me0[, .(code_muni, t = year * 4L + quarter)][, .N] - uniqueN(me0$code_muni)
check(all(pt[placebo == "P-a lead VPD(t+1)", n_obs] == n_lead_hand),
      sprintf("(3c) P-a N = rows with a t+1 observation (%d)", n_lead_hand))
check(all(pt[placebo == "P-a lead VPD(t+1)" & form == "count", flag] == "pass"),
      "(3d) no planted lead effect -> P-a passes (count, TF and UE)")
mb <- env$robust_models$placebo_lagdv_count_tf
check(!is.null(mb) && setequal(names(coef(mb)), c("vpd_max_q", "vpd_lag1")),
      "(3d2) P-b: outcome(t-1) on VPD(t) with a VPD(t-1) control")

# Permutation structure: within each state, one source year per target year,
# same for all munis and quarters; source years are a permutation of the years
perm_ok <- TRUE; perm_common <- TRUE; src_first <- NULL
draws <- Filter(function(d) !isTRUE(all.equal(d$vpd_perm, d$vpd_resid)), captured)
check(length(draws) >= 2, sprintf("(3e) captured %d permuted draws", length(draws)))
for (d in draws) {
  lk <- d[, .(code_muni, src_year = year, quarter, src = vpd_resid)]
  for (st in unique(d$state_code)) {
    ds <- d[state_code == st]
    yrs <- sort(unique(ds$year))
    src_of <- integer(0)
    for (y in yrs) {
      dy <- ds[year == y]
      cand <- NA_integer_
      for (s in yrs) {
        mm <- merge(dy[, .(code_muni, quarter, vpd_perm)], lk[src_year == s], by = c("code_muni", "quarter"))
        if (nrow(mm) == nrow(dy) && isTRUE(all.equal(mm$vpd_perm, mm$src))) { cand <- s; break }
      }
      src_of <- c(src_of, cand)
    }
    if (anyNA(src_of) || !identical(sort(src_of), yrs)) perm_ok <- FALSE
    if (!exists("src_first") || is.null(src_first)) src_first <- src_of
    else if (!identical(src_of, src_first)) perm_common <- FALSE
  }
  src_first <- NULL
}
check(perm_ok, "(3f) each permuted draw maps whole state-year 4-quarter blocks to a permutation of years")
check(perm_common, "(3f2) the same year permutation is applied to every state")

ps <- fread(file.path(env$OUT_DIR, "placebo_permutation.csv"))
check(nrow(ps) == 4 && all(ps$statistic == "rf") && all(ps$n_valid == 99L),
      "(3g) 4 permutation p-values (4 DVs, RF only; no IV-t), 99 valid draws each")
rf_hand <- feols(tf_count ~ vpd_max_q | code_muni + yq, data = me_rf, cluster = ~code_muni + yq)
check(isTRUE(all.equal(ps[dv == "tf_count" & statistic == "rf", t_obs], unname(tstat(rf_hand)["vpd_max_q"]))),
      "(3h) observed RF t equals t of outcome on raw VPD (FWL)")
check(ps[dv == "tf_count" & statistic == "rf", p_perm] <= 0.05,
      sprintf("(3i) strong planted RF effect -> small permutation p (%.3f)", ps[dv == "tf_count" & statistic == "rf", p_perm]))
dr <- readRDS(file.path(env$OUT_DIR, "placebo_permutation_draws.rds"))
p_hand <- (1 + sum(abs(dr$t_rf[, "ue_binary"]) >= abs(dr$t_obs_rf[["ue_binary"]]))) / 100
check(isTRUE(all.equal(ps[dv == "ue_binary" & statistic == "rf", p_perm], p_hand)), "(3j) p = (1 + #|t*|>=|t|)/(1+B) from saved draws")
check(!is.null(dr$nobs) && length(dr$nobs) == 99L && all(dr$nobs == nrow(me_rf)) && any(grepl("nobs", out3)),
      "(3j2) nobs per draw saved and logged (balanced synthetic panel: every draw uses all rows)")
check(any(grepl("inference check", out3, ignore.case = TRUE)), "(3j3) log labels P-c an inference check")
check(!any(c("vpd_lead1", "vpd_lag1", "vpd_resid", "t_index", "tf_count_lag1") %in% names(env$merged_esc)),
      "(3k) helper columns removed from merged_esc")

# (4) Null outcome (independent of VPD): permutation p not small
set.seed(123)
me_null <- copy(me0)[, tf_count := rpois(.N, 1)]
env <- new_env(me_null)
invisible(capture.output(eval_block(f02, "^# CHECK 3: CONTAINED", "^cat\\(\"  Placebos done", env)))
ps0 <- fread(file.path(env$OUT_DIR, "placebo_permutation.csv"))
check(ps0[dv == "tf_count" & statistic == "rf", p_perm] > 0.05,
      sprintf("(4) null outcome -> permutation p > .05 (%.3f)", ps0[dv == "tf_count" & statistic == "rf", p_perm]))

# (5) Planted lead effect: outcome driven by VPD(t+1) -> P-a flags FAIL
me_lead <- copy(me0)
me_lead[, t_i := year * 4L + quarter]
me_lead[me_lead[, .(code_muni, t_i = t_i - 1L, vn = vpd_max_q)], vnext := i.vn, on = .(code_muni, t_i)]
set.seed(123)
me_lead[, tf_count := rpois(.N, exp(-1 + 0.6 * fifelse(is.na(vnext), 0, vnext)))]
me_lead[, c("t_i", "vnext") := NULL]
env <- new_env(me_lead); env$N_PERM <- 20L
invisible(capture.output(eval_block(f02, "^# CHECK 3: CONTAINED", "^cat\\(\"  Placebos done", env)))
pt5 <- fread(file.path(env$OUT_DIR, "placebo_timing.csv"))
check(pt5[placebo == "P-a lead VPD(t+1)" & dv == "tf" & form == "count", flag] == "FAIL",
      "(5) planted lead effect -> P-a FAIL")

# (6) 04 tables: contained-fire table labelled not a placebo; placebo tables written
env4 <- new.env(); env4$OUT_DIR <- env$OUT_DIR
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir, showWarnings = FALSE)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- env$robust_models
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 8: CONTAINED", "^# TABLE 9:", env4)
t8 <- readLines(file.path(env4$tab_dir, "tab_contained_check.tex"))
check(any(grepl("Not a Placebo", t8)) && !file.exists(file.path(env4$tab_dir, "tab_placebo_contained.tex")),
      "(6a) contained-fire table titled 'Not a Placebo'; old placebo table not written")
check(file.exists(file.path(env4$tab_dir, "tab_placebo_timing.tex")) &&
        any(grepl("Permutation", readLines(file.path(env4$tab_dir, "tab_placebo_permutation.tex")))),
      "(6b) timing-placebo and permutation tables written")
tp <- readLines(file.path(env4$tab_dir, "tab_placebo_permutation.tex"))
check(any(grepl("Inference Check", tp)) && !any(grepl("Placebo P-c", tp)) && !any(grepl("Total-fire IV", tp)) &&
        any(grepl("same", tp) & grepl("all states", tp)),
      "(6c) permutation table: 'Inference Check', RF only, common permutation across states noted")
finish("test_C102")
