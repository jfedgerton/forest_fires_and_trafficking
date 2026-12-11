# C-118: S1 (noise in within-municipality SD units; perturb RF and total-fire IV;
# symmetric flips for binary outcomes) and R6 systematic injection (P2, P4; P1
# and P3 not implemented, need a decision). Synthetic data, seed 123; replication
# counts reduced. Known-answer checks:
#   - symmetric flips at rate r attenuate a linear-probability slope by (1 - 2r)
#   - classical noise in the endogenous regressor leaves the IV centred on baseline
#   - P4 moves events between adjacent quarters, so municipality totals are conserved
#   - P2 only deletes positive events, more often where fire is high
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C118\n")
f03 <- file.path(ESC_DIR, "03_stress_test.R")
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

calls <- list()
make_env <- function(me, fail_every = 0L) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$OUT_DIR <- new_base("c118out"); env$S1_REP <- 20L; env$R6_REP <- 20L
  n_call <- 0L
  env$feols <- function(fml, data, ...) {
    n_call <<- n_call + 1L
    if (fail_every > 0L && n_call %% fail_every == 0L) stop("injected failure")
    if (fail_every == 0L) calls[[length(calls) + 1L]] <<- data
    fixest::feols(fml, data = data, ...)
  }
  env
}
run_cd <- function(env) {
  tryCatch({ out <- capture.output(eval_block(f03, "^# PART C: S1", "R6 done", env)); list(res = "ok", out = out) },
           error = function(e) list(res = conditionMessage(e), out = character(0)))
}
env <- make_env(me)
x <- run_cd(env)
check(x$res == "ok", sprintf("(1) PART C (S1) and PART D (R6) run (%s)", x$res))
od <- env$OUT_DIR
s1 <- fread(file.path(od, "stress_s1_summary.csv")); s1t <- fread(file.path(od, "stress_s1_tipping.csv"))
r6 <- fread(file.path(od, "stress_r6_summary.csv")); r6t <- fread(file.path(od, "stress_r6_tipping.csv"))
dr1 <- readRDS(file.path(od, "stress_s1_draws.rds"))

# --- S1 ---
sdw_hand <- c()
for (v in c("total_fire_area_km2", "tf_count", "ue_count")) {
  mm <- me[, .(m = mean(get(v))), by = code_muni]
  dev <- me[[v]] - mm$m[match(me$code_muni, mm$code_muni)]
  sdw_hand[v] <- sd(dev)
}
check(isTRUE(all.equal(dr1$sd_within[names(sdw_hand)], sdw_hand)), "(2) within-municipality SDs equal a hand group-demeaned SD")
check(setequal(unique(s1$estimator[s1$perturbation == "count_noise"]), c("rf", "iv_total")) &&
        unique(s1$estimator[s1$perturbation == "treat_noise"]) == "iv_total",
      "(3) estimators: RF and total-fire IV (treatment noise: IV only)")
b_rf <- coef(lm(tf_binary ~ vpd_max_q + factor(code_muni) + factor(yq), me))["vpd_max_q"]
check(isTRUE(all.equal(s1[perturbation == "binary_flip" & estimator == "rf" & dv == "tf_binary" & grid_value == 0, baseline_estimate],
                       unname(b_rf), tolerance = 1e-8)), "(4) S1 baseline RF equals lm with dummies")
rf_fl <- s1[perturbation == "binary_flip" & estimator == "rf" & dv == "tf_binary" & grid_value == 0.1, mean_estimate]
check(abs(rf_fl / b_rf - 0.8) < 0.05, sprintf("(5) flips at r = 0.1 attenuate the RF slope by (1 - 2r) = 0.8 (got %.3f)", rf_fl / b_rf))
iv0 <- s1[perturbation == "treat_noise" & dv == "tf_count" & grid_value == 0, baseline_estimate]
ivk <- s1[perturbation == "treat_noise" & dv == "tf_count" & grid_value == 0.5, mean_estimate]
check(abs(ivk / iv0 - 1) < 0.1, sprintf("(6) classical treatment noise (k = 0.5): IV stays centred on baseline (ratio %.3f)", ivk / iv0))
# Noise scale in the perturbed data: SD of the added noise / sd_w is a grid value
orig <- copy(me); setkey(orig, code_muni, yq)
ratios_t <- c(); ratios_c <- c(); flips <- c()
for (d in calls) {
  if ("escaped_area_km2" %in% names(d)) next          # R6 calls
  dd <- merge(d, orig[, .(code_muni, yq, t0 = total_fire_area_km2, c0 = tf_count, b0 = tf_binary)], by = c("code_muni", "yq"))
  if (any(dd$total_fire_area_km2 != dd$t0)) ratios_t <- c(ratios_t, sd(dd$total_fire_area_km2 - dd$t0) / sdw_hand[["total_fire_area_km2"]])
  if (any(dd$tf_count != dd$c0)) ratios_c <- c(ratios_c, sd(dd$tf_count - dd$c0) / sdw_hand[["tf_count"]])
  if (any(dd$tf_binary != dd$b0)) flips <- c(flips, mean(dd$tf_binary != dd$b0))
}
near <- function(x, grid) all(sapply(x, function(z) min(abs(z - grid) / grid) < 0.1))
check(length(ratios_t) > 0 && near(ratios_t, c(0.1, 0.25, 0.5, 1, 2)), "(7a) treatment noise SD = k x within-muni SD, k in grid")
check(length(ratios_c) > 0 && near(ratios_c, c(0.1, 0.25, 0.5, 1, 2)), "(7b) count noise SD = k x within-muni SD, k in grid")
n_rows <- nrow(me)
near_binom <- function(x, grid) all(sapply(x, function(z) min(abs(z - grid) / sqrt(grid * (1 - grid) / n_rows)) < 4))
check(length(flips) > 0 && near_binom(flips, c(0.01, 0.02, 0.05, 0.1)) && all(sapply(calls, function(d) all(d[["tf_binary"]] %in% c(0, 1)))),
      "(7c) binary flip share = r in grid; binaries stay 0/1")
check(all(s1$n_valid[s1$grid_value > 0] == 20L) && all(grepl("^not found in \\[0, |^[0-9.]+$", s1t$tipping)),
      "(8) 20 valid replications per grid point; tipping is a grid value or 'not found in [0, max]'")

# --- R6 ---
check(setequal(unique(r6$process), c("P2", "P4")) && any(grepl("P1 and P3 NOT implemented", x$out)),
      "(9) R6 runs P2 and P4; log states P1 and P3 not implemented")
conserved <- TRUE; p2_ok <- TRUE; n_p4 <- 0L; n_p2 <- 0L; f_del <- c(); f_pos <- c()
Fq <- ecdf(me$total_fire_area_km2)
for (d in calls) {
  if (!("escaped_area_km2" %in% names(d))) next
  dd <- merge(d[, .(code_muni, yq, tf_count, tf_binary)], orig[, .(code_muni, yq, c0 = tf_count, f = total_fire_area_km2)], by = c("code_muni", "yq"))
  if (all(dd$tf_count == dd$c0)) next
  if (!all(dd$tf_binary == as.integer(dd$tf_count > 0))) conserved <- FALSE
  if (sum(dd$tf_count) == sum(dd$c0)) {                      # P4: moved, not deleted
    n_p4 <- n_p4 + 1L
    tot <- dd[, .(a = sum(tf_count), b = sum(c0)), by = code_muni]
    if (any(tot$a != tot$b)) conserved <- FALSE
  } else {                                                    # P2: deletions only
    n_p2 <- n_p2 + 1L
    if (any(dd$tf_count > dd$c0) || any(dd$tf_count != 0 & dd$tf_count != dd$c0)) p2_ok <- FALSE
    f_del <- c(f_del, Fq(dd[c0 > 0 & tf_count == 0, f])); f_pos <- c(f_pos, Fq(dd[c0 > 0, f]))
  }
}
check(n_p4 > 0 && conserved, sprintf("(10) P4 (%d perturbed datasets): municipality totals conserved; binary = count > 0", n_p4))
check(n_p2 > 0 && p2_ok, sprintf("(11a) P2 (%d datasets): only whole positive events deleted, none added", n_p2))
check(mean(f_del) > mean(f_pos), sprintf("(11b) P2 deletes high-fire events more often (mean F deleted %.2f > positives %.2f)", mean(f_del), mean(f_pos)))
# Baseline Wald from R6 equals the reparameterised regression (independent)
me[, epc := escaped_area_km2 + contained_area_km2]
rp <- feols(tf_count ~ escaped_area_km2 + epc + uncovered_area_km2 | code_muni + yq, me, cluster = ~code_muni + yq)
check(isTRUE(all.equal(r6[process == "P2" & statistic == "hr_wald" & dv == "tf_count" & delta == 0, baseline_p],
                       unname(pvalue(rp)["escaped_area_km2"]), tolerance = 1e-6)), "(12) R6 baseline Wald p equals the reparameterised regression")
check(all(r6t[process == "P4", plausibility_bound] == "0.2") && all(grepl("^not found in \\[0, |^[0-9.]+$", r6t$tipping_delta)),
      "(13) R6 tipping table: P4 bound 0.2; tipping is a grid value or 'not found in [0, max]'")

# --- Failure handling ---
env_f <- make_env(me, fail_every = 7L)
xf <- run_cd(env_f)
check(grepl("< 95%|more than 5%", xf$res), sprintf("(14) > 5%% failed fits -> stop() (%s)", substr(xf$res, 1, 80)))
me_bad <- copy(me); me_bad[which(tf_count > 0)[1], tf_binary := 0L]
env_b <- make_env(me_bad); env_b$S1_REP <- 2L
xb <- run_cd(env_b)
check(grepl("R6: tf_binary is not equal to", xb$res), "(15) binary inconsistent with count -> R6 stop()")

# --- 04 tables ---
env4 <- new.env(); env4$OUT_DIR <- od; env4$S1_REP <- 20L; env4$R6_REP <- 20L
env4$tab_dir <- file.path(od, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
eval_block(f04, "^# TABLE 15: S1", "04_tables.R complete", env4)
check(file.exists(file.path(env4$tab_dir, "tab_stress_s1.tex")) && file.exists(file.path(env4$tab_dir, "tab_stress_r6.tex")),
      "(16) 04 writes S1 and R6 tables")
finish("test_C118")
