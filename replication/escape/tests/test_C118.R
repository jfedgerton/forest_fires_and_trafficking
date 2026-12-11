# C-118 (round-2 redesign):
#   S1: noise in VPD (k x within-muni SD of VPD) perturbing the RF and the
#       total-fire IV; false-negative-only error in outcomes (binary: positive ->
#       0 with prob r; counts: binomial thinning at rate r), r in
#       {0.05, 0.1, 0.2, 0.3}; no treatment noise.
#   R6: P2 (F = 0 without fire, ECDF over fire > 0 rows otherwise), P4
#       (symmetric date shift), P1 (forward move escaped -> contained by
#       binomial thinning of escaped scars, w = (1 - cov)(1 + 1[year < 2014]) / 2;
#       SKIPPED without the coverage file); P3 dropped.
#   Tables: mean estimate / baseline beside the significance share; baselines
#   that are already not significant are flagged.
# Synthetic data, seed 123; replication counts reduced. Known-answer checks:
#   - false-negative deletion / thinning at rate r scales the linear RF by (1 - r)
#   - noise in the instrument attenuates RF and FS alike, so the IV stays centred
#   - P4 conserves municipality totals; P2 never deletes events in zero-fire rows
#   - P1 conserves total fire area and moves whole scars
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C118\n")
f03 <- if (nzchar(Sys.getenv("TEST_F03"))) Sys.getenv("TEST_F03") else file.path(ESC_DIR, "03_stress_test.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c118"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
set.seed(123)
me[, tf_count := rpois(.N, exp(-1 + 0.5 * vpd_max_q))]
me[, ue_count := rpois(.N, exp(-1.2 + 0.4 * vpd_max_q))]
me[, tf_binary := as.integer(tf_count > 0)]; me[, ue_binary := as.integer(ue_count > 0)]
me[, uncovered_area_km2 := uncovered_area_km2 * runif(.N, 0, 2)]
me[, n_escaped_scars := fifelse(escaped_area_km2 > 0, 1L + rpois(.N, 2), 0L)]
munis <- sort(unique(me$code_muni))
cov <- data.table(code_muni = munis, car_cov_share = round(runif(length(munis)), 3))
cov[1:3, car_cov_share := NA_real_]                 # NA -> treated as not covered
cov[4:6, car_cov_share := 1]                        # fully covered -> w = 0 from 2014
diag_dir <- new_base("c118diag"); fwrite(cov, file.path(diag_dir, "car_coverage_by_muni.csv"))

calls <- list()
make_env <- function(me, fail_every = 0L, diag = diag_dir) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$OUT_DIR <- new_base("c118out"); env$S1_REP <- 20L; env$R6_REP <- 20L; env$DIAG_DIR <- diag
  env$DATA_MD5 <- "test"
  if (exists("prep_01_env")) prep_01_env(env)
  n_call <- 0L
  env$feols <- function(fml, data, ...) {
    n_call <<- n_call + 1L
    if (fail_every > 0L && n_call %% fail_every == 0L) stop("injected failure")
    if (fail_every == 0L && identical(diag, diag_dir)) calls[[length(calls) + 1L]] <<- data
    fixest::feols(fml, data = data, ...)
  }
  env
}
run_cd <- function(env) {
  out <- character(0)
  res <- tryCatch({ out <- capture.output(eval_block(f03, "^# PART C: S1", "R6 done", env)); "ok" },
                  error = function(e) conditionMessage(e))
  list(res = res, out = out)
}
env <- make_env(me)
x <- run_cd(env)
check(x$res == "ok", sprintf("(1) PART C (S1) and PART D (R6) run (%s)", x$res))
od <- env$OUT_DIR
rd <- function(f) if (file.exists(file.path(od, f))) fread(file.path(od, f)) else data.table()
s1 <- rd("stress_s1_summary.csv"); s1t <- rd("stress_s1_tipping.csv")
r6 <- rd("stress_r6_summary.csv"); r6t <- rd("stress_r6_tipping.csv")
dr1 <- if (file.exists(file.path(od, "stress_s1_draws.rds"))) readRDS(file.path(od, "stress_s1_draws.rds")) else list()

# --- S1 ---
mm <- me[, .(m = mean(vpd_max_q)), by = code_muni]
sdw_vpd <- sd(me$vpd_max_q - mm$m[match(me$code_muni, mm$code_muni)])
check(isTRUE(all.equal(unname(dr1$sd_within[["vpd_max_q"]]), sdw_vpd)), "(2) within-muni SD of VPD equals a hand group-demeaned SD")
check(nrow(s1) > 0 && setequal(unique(s1$perturbation), c("vpd_noise", "count_thin", "binary_fn")) &&
        all(s1[, setequal(unique(estimator), c("rf", "iv_total")), by = perturbation]$V1),
      "(3) perturbations vpd_noise / count_thin / binary_fn (no treatment noise), each on RF and total-fire IV")
check(nrow(s1) > 0 && setequal(unique(s1[perturbation != "vpd_noise", grid_value]), c(0, 0.05, 0.1, 0.2, 0.3)),
      "(3b) false-negative rates {0.05, 0.1, 0.2, 0.3}")
b_rf <- coef(lm(tf_binary ~ vpd_max_q + factor(code_muni) + factor(yq), me))["vpd_max_q"]
check(nrow(s1) > 0 && isTRUE(all.equal(s1[perturbation == "binary_fn" & estimator == "rf" & dv == "tf_binary" & grid_value == 0, baseline_estimate],
                       unname(b_rf), tolerance = 1e-8)), "(4) S1 baseline RF equals lm with dummies")
rat_b <- if (nrow(s1) > 0) s1[perturbation == "binary_fn" & estimator == "rf" & dv == "tf_binary" & grid_value == 0.1, mean_estimate] / b_rf else NA
check(isTRUE(abs(rat_b - 0.9) < 0.04), sprintf("(5a) binary deletion r = 0.1 scales the RF by (1 - r) = 0.9 (got %.3f)", rat_b))
b_rfc <- coef(lm(tf_count ~ vpd_max_q + factor(code_muni) + factor(yq), me))["vpd_max_q"]
rat_c <- if (nrow(s1) > 0) s1[perturbation == "count_thin" & estimator == "rf" & dv == "tf_count" & grid_value == 0.2, mean_estimate] / b_rfc else NA
check(isTRUE(abs(rat_c - 0.8) < 0.04), sprintf("(5b) count thinning r = 0.2 scales the RF by (1 - r) = 0.8 (got %.3f)", rat_c))
iv0 <- if (nrow(s1) > 0) s1[perturbation == "vpd_noise" & estimator == "iv_total" & dv == "tf_count" & grid_value == 0, baseline_estimate] else NA
ivk <- if (nrow(s1) > 0) s1[perturbation == "vpd_noise" & estimator == "iv_total" & dv == "tf_count" & grid_value == 0.5, mean_estimate] else NA
check(isTRUE(abs(ivk / iv0 - 1) < 0.1), sprintf("(6a) VPD noise k = 0.5: total-fire IV stays centred (ratio %.3f)", ivk / iv0))
# RF attenuation = residual var of VPD / (residual var + noise var), independent hand value
v_res <- var(resid(lm(vpd_max_q ~ factor(code_muni) + factor(yq), me)))
lam <- v_res / (v_res + (1 * sdw_vpd)^2)
rfk <- if (nrow(s1) > 0) s1[perturbation == "vpd_noise" & estimator == "rf" & dv == "tf_count" & grid_value == 1, mean_over_baseline] else NA
check(isTRUE(abs(rfk - lam) < 0.08), sprintf("(6b) VPD noise k = 1 attenuates the RF by ~%.3f (got %.3f)", lam, rfk))
orig <- copy(me); setkey(orig, code_muni, yq)
ratios_v <- c(); thin_ok <- TRUE; thin_share <- c(); fn_ok <- TRUE; fn_share <- c()
for (d in calls) {
  if ("escaped_area_km2" %in% names(d)) next          # R6 calls
  dd <- merge(d, orig[, .(code_muni, yq, v0 = vpd_max_q, c0 = tf_count, b0 = tf_binary)], by = c("code_muni", "yq"))
  if (any(dd$vpd_max_q != dd$v0)) ratios_v <- c(ratios_v, sd(dd$vpd_max_q - dd$v0) / sdw_vpd)
  if (any(dd$tf_count != dd$c0)) {
    if (any(dd$tf_count > dd$c0) || any(dd$tf_count != round(dd$tf_count))) thin_ok <- FALSE
    thin_share <- c(thin_share, 1 - sum(dd$tf_count) / sum(dd$c0))
  }
  if (any(dd$tf_binary != dd$b0)) {
    if (any(dd$tf_binary == 1 & dd$b0 == 0)) fn_ok <- FALSE
    fn_share <- c(fn_share, mean(dd[b0 == 1, tf_binary == 0]))
  }
}
near <- function(x, grid, tol) length(x) > 0 && all(sapply(x, function(z) min(abs(z - grid)) < tol))
check(near(ratios_v, c(0.1, 0.25, 0.5, 1, 2), 0.05 * 2), "(7a) VPD noise SD = k x within-muni SD of VPD, k in grid")
check(thin_ok && near(thin_share, c(0.05, 0.1, 0.2, 0.3), 0.04), "(7b) count thinning: counts only fall, integer; share removed = r in grid")
check(fn_ok && near(fn_share, c(0.05, 0.1, 0.2, 0.3), 0.05), "(7c) binary: only 1 -> 0 changes (false negatives), share of positives deleted = r")
check(nrow(s1) > 0 && all(s1$n_valid[s1$grid_value > 0] == 20L) && all(grepl("^not found in \\[0, |^[0-9.]+$", s1t$tipping)),
      "(8) 20 valid replications per grid point; tipping is a grid value or 'not found in [0, max]'")
check(nrow(s1) > 0 && all(c("mean_over_baseline", "baseline_sig") %in% names(s1)) &&
        isTRUE(all.equal(s1$mean_over_baseline, s1$mean_estimate / s1$baseline_estimate)),
      "(8b) S1 summary has mean / baseline and a baseline-significance flag")

# --- R6 ---
check(nrow(r6) > 0 && setequal(unique(r6$process), c("P1", "P2", "P4")) && any(grepl("P3 DROPPED", x$out)),
      "(9) R6 runs P1, P2, P4; log states P3 dropped")
check(nrow(r6) > 0 && setequal(unique(r6[process == "P1", statistic]), "hr_wald"),
      "(9b) P1 computes only the horse-race Wald (RF and total IV invariant to P1)")
conserved <- TRUE; p2_ok <- TRUE; n_p4 <- 0L; n_p2 <- 0L; zero_fire_deleted <- 0L
p1_ok <- TRUE; n_p1 <- 0L; mv_share <- c(); w_exp <- c()
cv <- cov$car_cov_share[match(orig$code_muni, cov$code_muni)]; cv[is.na(cv)] <- 0
orig[, w := (1 - cv) * (1 + as.numeric(year < 2014)) / 2]
for (d in calls) {
  if (!("escaped_area_km2" %in% names(d))) next
  dd <- merge(d[, .(code_muni, yq, tf_count, tf_binary, e1 = escaped_area_km2, c1 = contained_area_km2, t1 = total_fire_area_km2)],
              orig[, .(code_muni, yq, c0 = tf_count, f = total_fire_area_km2, e0 = escaped_area_km2, k0 = contained_area_km2, ns = n_escaped_scars, w)],
              by = c("code_muni", "yq"))
  if (any(abs(dd$e1 - dd$e0) > 1e-12)) {                    # P1
    n_p1 <- n_p1 + 1L
    mvd <- dd$e0 - dd$e1
    k <- ifelse(dd$e0 > 0, mvd / dd$e0 * dd$ns, 0)
    if (any(abs(dd$t1 - dd$f) > 1e-12) || any(abs((dd$c1 - dd$k0) - mvd) > 1e-9) || any(mvd < -1e-12) ||
        any(abs(k - round(k)) > 1e-6) || any(mvd[dd$w == 0] > 1e-12) || any(dd$tf_count != dd$c0)) p1_ok <- FALSE
    if (n_p1 <= 20) { mv_share <- c(mv_share, sum(mvd) / sum(dd$e0)); w_exp <- c(w_exp, sum(dd$w * dd$e0) / sum(dd$e0)) }
    next
  }
  if (all(dd$tf_count == dd$c0)) next
  if (!all(dd$tf_binary == as.integer(dd$tf_count > 0))) conserved <- FALSE
  if (sum(dd$tf_count) == sum(dd$c0)) {                      # P4: moved, not deleted
    n_p4 <- n_p4 + 1L
    tot <- dd[, .(a = sum(tf_count), b = sum(c0)), by = code_muni]
    if (any(tot$a != tot$b)) conserved <- FALSE
  } else {                                                    # P2: deletions only
    n_p2 <- n_p2 + 1L
    if (any(dd$tf_count > dd$c0) || any(dd$tf_count != 0 & dd$tf_count != dd$c0)) p2_ok <- FALSE
    zero_fire_deleted <- zero_fire_deleted + dd[c0 > 0 & f == 0 & tf_count == 0, .N]
  }
}
check(n_p4 > 0 && conserved, sprintf("(10) P4 (%d perturbed datasets): municipality totals conserved; binary = count > 0", n_p4))
check(n_p2 > 0 && p2_ok, sprintf("(11a) P2 (%d datasets): only whole positive events deleted, none added", n_p2))
n_zf <- me[tf_count > 0 & total_fire_area_km2 == 0, .N]
check(n_zf > 0 && zero_fire_deleted == 0L,
      sprintf("(11b) P2 never deletes events in zero-fire rows (F = 0; %d such positive rows)", n_zf))
check(n_p1 > 0 && p1_ok,
      sprintf("(12a) P1 (%d datasets): total fire unchanged, escaped -> contained only, whole scars, none where w = 0, outcomes untouched", n_p1))
# delta values used in the P1 datasets are unknown per call; compare the moved
# share with delta * expected w only through the summary: moved share / w_exp in grid
ratio_p1 <- mv_share / w_exp
check(near(ratio_p1, c(0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1), 0.04), "(12b) P1 moved area share = delta x area-weighted w (delta in grid)")
# Baseline Wald from R6 equals the reparameterised regression (independent)
me[, epc := escaped_area_km2 + contained_area_km2]
rp <- feols(tf_count ~ escaped_area_km2 + epc + uncovered_area_km2 | code_muni + yq, me, cluster = ~code_muni + yq)
check(nrow(r6) > 0 && isTRUE(all.equal(r6[process == "P2" & statistic == "hr_wald" & dv == "tf_count" & delta == 0, baseline_p],
                       unname(pvalue(rp)["escaped_area_km2"]), tolerance = 1e-6)), "(12c) R6 baseline Wald p equals the reparameterised regression")
check(nrow(r6t) > 0 && all(r6t[process == "P4", plausibility_bound] == "0.2") && all(grepl("^not found in \\[0, |^[0-9.]+$", r6t$tipping_delta)) &&
        all(c("mean_over_baseline", "baseline_sig") %in% names(r6)),
      "(13) R6 tipping table: P4 bound 0.2; tipping is a grid value or 'not found'; summary has mean / baseline")

# P1 skipped without the coverage file; P2/P4 still run
env_s <- make_env(me, diag = new_base("c118nodiag")); env_s$S1_REP <- 2L; env_s$R6_REP <- 2L
xs <- run_cd(env_s)
r6s <- if (file.exists(file.path(env_s$OUT_DIR, "stress_r6_summary.csv"))) fread(file.path(env_s$OUT_DIR, "stress_r6_summary.csv")) else data.table(process = character())
check(xs$res == "ok" && any(grepl("P1 SKIPPED", xs$out)) && setequal(unique(r6s$process), c("P2", "P4")),
      "(13b) coverage file absent -> P1 SKIPPED, P2 and P4 run")

# --- Failure handling ---
env_f <- make_env(me, fail_every = 7L)
xf <- run_cd(env_f)
check(grepl("< 95%|more than 5%", xf$res), sprintf("(14) > 5%% failed fits -> stop() (%s)", substr(xf$res, 1, 80)))
me_bad <- copy(me); me_bad[which(tf_count > 0)[1], tf_binary := 0L]
env_b <- make_env(me_bad); env_b$S1_REP <- 2L
xb <- run_cd(env_b)
check(grepl("R6: tf_binary is not equal to", xb$res), "(15) binary inconsistent with count -> R6 stop()")

# P1 with escaped area but no escaped scars -> P1 not run, P2/P4 saved, stop at the end
me_sc <- copy(me); me_sc[which(escaped_area_km2 > 0)[1:3], n_escaped_scars := 0L]
env_sc <- make_env(me_sc, diag = file.path(diag_dir, ".")); env_sc$S1_REP <- 2L; env_sc$R6_REP <- 2L
xsc <- run_cd(env_sc)
r6sc <- if (file.exists(file.path(env_sc$OUT_DIR, "stress_r6_summary.csv"))) fread(file.path(env_sc$OUT_DIR, "stress_r6_summary.csv")) else data.table(process = character())
check(grepl("P1 not run: 3 rows", xsc$res) && setequal(unique(r6sc$process), c("P2", "P4")),
      sprintf("(15b) escaped area without scars -> P1 not run, P2/P4 saved, stop() at the end (%s)", substr(xsc$res, 1, 60)))

# --- 04 tables ---
env4 <- new.env(); env4$OUT_DIR <- od; env4$S1_REP <- 20L; env4$R6_REP <- 20L
env4$tab_dir <- file.path(od, "tables"); dir.create(env4$tab_dir, showWarnings = FALSE)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
if (exists("prep_04_env")) prep_04_env(env4)
res4 <- tryCatch({ eval_block(f04, "^# TABLE 15: S1", "04_tables.R complete", env4); "ok" }, error = function(e) conditionMessage(e))
check(res4 == "ok" && file.exists(file.path(env4$tab_dir, "tab_stress_s1.tex")) && file.exists(file.path(env4$tab_dir, "tab_stress_r6.tex")),
      sprintf("(16) 04 writes S1 and R6 tipping tables (%s)", res4))
rdt <- function(f) if (file.exists(file.path(env4$tab_dir, f))) readLines(file.path(env4$tab_dir, f)) else character(0)
t1s <- rdt("tab_stress_s1_summary.tex"); t6s <- rdt("tab_stress_r6_summary.tex")
row_b <- s1[perturbation == "binary_fn" & estimator == "rf" & dv == "tf_binary" & grid_value == 0.1]
check(length(t1s) > 0 && nrow(row_b) == 1 && any(grepl(sprintf("%.3f & %.3f", row_b$mean_over_baseline, row_b$share_not_sig), t1s, fixed = TRUE)),
      "(17a) S1 summary table: mean / baseline beside share not significant")
check(length(t6s) > 0 && any(grepl("P1", t6s)) && any(grepl("P3", t6s)), "(17b) R6 summary table written; notes P1 and P3 dropped")
any_ns <- any(!s1$baseline_sig)
check(!any_ns || any(grepl("baseline n.s.", t1s, fixed = TRUE)), "(17c) baselines not significant are flagged in the S1 table")

# --- Round 3 (red-team N4): S1 logs the muni + yq residual SD of VPD and its
#     ratio to sd_within, reports the RF attenuation lambda, and the table uses
#     median / baseline for the IV (mean kept in the CSV) ---
sd_res_hand <- sd(resid(lm(vpd_max_q ~ factor(code_muni) + factor(yq), me)))
check(isTRUE(all.equal(unname(dr1$sd_resid_fe), sd_res_hand, tolerance = 1e-8)),
      "(18a) saved muni + yq residual SD of VPD equals lm-with-dummies residual SD")
check(any(grepl(sprintf("%.6f", sd_res_hand), x$out, fixed = TRUE)) && any(grepl(sprintf("%.4f", sd_res_hand / sdw_vpd), x$out, fixed = TRUE)),
      "(18b) log reports the residual SD and its ratio to the within-muni SD")
lam_k <- function(k) v_res / (v_res + (k * sdw_vpd)^2)
lr <- if ("lambda_rf" %in% names(s1)) s1[perturbation == "vpd_noise" & estimator == "rf"] else data.table()
check(nrow(lr) > 0 && isTRUE(all.equal(lr$lambda_rf, lam_k(lr$grid_value), tolerance = 1e-6)) &&
        all(is.na(s1[!(perturbation == "vpd_noise" & estimator == "rf"), lambda_rf])),
      "(18c) lambda_rf = residual var / (residual var + (k sd_w)^2) on vpd_noise RF rows, NA elsewhere")
med_hand <- if (length(dr1) > 0) dr1$draws[perturbation == "vpd_noise" & estimator == "iv_total" & dv == "tf_count" & grid_value == 0.5, median(estimate)] / iv0 else NA
row_iv <- s1[perturbation == "vpd_noise" & estimator == "iv_total" & dv == "tf_count" & grid_value == 0.5]
check("median_over_baseline" %in% names(s1) && isTRUE(all.equal(row_iv$median_over_baseline, med_hand)) && "mean_over_baseline" %in% names(s1),
      "(18d) CSV keeps mean / baseline and adds median / baseline (hand median)")
check(length(t1s) > 0 && nrow(row_iv) == 1 && any(grepl(sprintf("vpd noise & iv total & tf\\_count%s & 0.5 & %.3f & ", ns_flag_t <- if (isTRUE(row_iv$baseline_sig)) "" else " (baseline n.s.)", row_iv$median_over_baseline), t1s, fixed = TRUE)) &&
        any(grepl("median", t1s, ignore.case = TRUE)),
      "(18e) S1 summary table: IV rows show median / baseline")
row_rf1 <- s1[perturbation == "vpd_noise" & estimator == "rf" & dv == "tf_count" & grid_value == 1]
check(length(t1s) > 0 && nrow(row_rf1) == 1 && any(grepl(sprintf("%.3f & %.3f & %.3f", row_rf1$mean_over_baseline, row_rf1$share_not_sig, row_rf1$lambda_rf), t1s, fixed = TRUE)),
      "(18f) S1 summary table: RF vpd-noise rows show lambda beside mean / baseline")
finish("test_C118")
