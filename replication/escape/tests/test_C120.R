# C-120 (round 2 decision): RF + total-fire IV across TF/UE x count/binary are
# the PROVISIONAL primary family, with Romano-Wolf adjusted p-values from a
# municipality-cluster bootstrap (seed 123). Evaluates 01 PART C2 on synthetic
# data where TF responds to VPD and UE is pure noise.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C120\n")
f01 <- file.path(ESC_DIR, "01_analysis.R")

set.seed(123)
d <- CJ(code_muni = 1:120, t = 1:24); d[, yq := paste0("Q", t)]
d[, state_code := 10L + (code_muni - 1L) %/% 40L]
d[, vpd_max_q := rnorm(.N) + 0.2 * (t %% 4)]
d[, total_fire_area_km2 := pmax(0, 1 + 0.8 * vpd_max_q + rnorm(.N))]
d[, escaped_area_km2 := 0.4 * total_fire_area_km2]
d[, tf_count := rpois(.N, exp(-0.5 + 0.4 * total_fire_area_km2))]
d[, ue_count := rpois(.N, exp(-0.5))]                       # null outcome
d[, tf_binary := as.integer(tf_count > 0)]; d[, ue_binary := as.integer(ue_count > 0)]

run_c2 <- function(nrw) {
  env <- new.env()
  env$merged_esc <- copy(d); env$all_models <- list()
  env$count_dvs <- c("tf_count", "ue_count"); env$binary_dvs <- c("tf_binary", "ue_binary")
  env$OUT_DIR <- new_base("c120"); env$N_RW <- nrw; env$DATA_MD5 <- "test"
  if (exists("prep_01_env")) prep_01_env(env)
  # Models (PART C2), then the Romano-Wolf block (PART C3, after the all_models save)
  out <- capture.output(eval_block(f01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION", env),
                        eval_block(f01, "^# PART C3: ROMANO-WOLF", "^# PART D1B: CF IV-POISSON, POISSON", env))
  list(env = env, out = out)
}
r <- tryCatch(run_c2(199L), error = function(e) { cat("  error:", conditionMessage(e), "\n"); NULL })
check(!is.null(r), "PART C2 block runs")
if (!is.null(r)) {
  am <- r$env$all_models
  fam <- c(outer(c("rf", "iv_total"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste, sep = "_"))
  check(all(fam %in% names(am)) && !any(sapply(am[fam], is.null)), "(a) 8 family models in all_models")
  # Independent: just-identified IV = RF / FS (separate OLS fits)
  rf <- coef(feols(tf_count ~ vpd_max_q | code_muni + yq, d))[[1]]
  fs <- coef(feols(total_fire_area_km2 ~ vpd_max_q | code_muni + yq, d))[[1]]
  check(abs(coef(am$iv_total_count_tf)[[1]] - rf / fs) < 1e-8, "(a) iv_total_count_tf = RF / FS")
  rw_file <- file.path(r$env$OUT_DIR, "rw_primary_family.csv")
  rw <- if (file.exists(rw_file)) fread(rw_file) else NULL
  check(!is.null(rw) && nrow(rw) == 8 && all(rw$B == 199L) && all(grepl("provisional", rw$family, ignore.case = TRUE)),
        "(b) rw_primary_family.csv: 8 rows, B stated, labelled provisional")
  check(any(grepl("PROVISIONAL", r$out)), "(b) log labels the family provisional")
  dr <- readRDS(file.path(r$env$OUT_DIR, "rw_primary_family_draws.rds"))
  tstar <- dr$t_star[stats::complete.cases(dr$t_star), , drop = FALSE]
  tobs <- abs(dr$t_obs)
  # Independent stepdown: for hypothesis j, adjusted p = max over k with
  # |t_k| >= |t_j| of P(max_{i: |t_i| <= |t_k|} |t*_i| >= |t_k|)
  B <- nrow(tstar); p_ind <- numeric(length(tobs))
  for (j in seq_along(tobs)) {
    cand <- which(tobs >= tobs[j])
    p_ind[j] <- max(sapply(cand, function(k) {
      S <- which(tobs <= tobs[k]); (1 + sum(apply(abs(tstar[, S, drop = FALSE]), 1, max) >= tobs[k])) / (1 + B)
    }))
  }
  names(p_ind) <- names(dr$t_obs)
  rw_p <- setNames(rw$p_rw, paste(rw$estimator, rw$form, rw$dv, sep = "_"))[names(p_ind)]
  check(isTRUE(all.equal(unname(rw_p), unname(p_ind))), "(c) RW p equal an independent stepdown on the saved draws")
  p_single <- sapply(seq_along(tobs), function(j) (1 + sum(abs(tstar[, j]) >= tobs[j])) / (1 + B))
  check(all(unname(rw_p) >= p_single - 1e-12), "(c) RW p >= single-hypothesis bootstrap p")
  check(all(rw[dv == "tf", p_rw] < 0.05), "(d) TF (true effect) significant after RW")
  check(all(rw[dv == "ue", p_rw] > 0.05), "(d) UE (null) not significant after RW")
  # (f) 04 TABLE 4B renders the family with RW p, labelled provisional
  env4 <- new.env(); env4$OUT_DIR <- r$env$OUT_DIR
  env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir, showWarnings = FALSE)
  env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
  if (exists("prep_04_env")) prep_04_env(env4)
  res4 <- tryCatch({ eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 4B: PROVISIONAL PRIMARY FAMILY", "^# TABLE 5: CF IV-POISSON", env4); "ok" },
                   error = function(e) conditionMessage(e))
  tl <- if (file.exists(file.path(env4$tab_dir, "tab_primary_family_rw.tex"))) readLines(file.path(env4$tab_dir, "tab_primary_family_rw.tex")) else character(0)
  check(res4 == "ok" && any(grepl("Provisional", tl)) && any(grepl(sprintf("%.4f", rw$p_rw[1]), tl, fixed = TRUE)) &&
          any(grepl("B = 199", tl, fixed = TRUE)),
        sprintf("(f) 04 writes tab_primary_family_rw.tex with RW p and B (got '%s')", res4))
  check(any(grepl("ignores quarter-level", tl)) && any(grepl("4 distinct nulls", tl)) && any(grepl("municipality only", tl)),
        "(f) Table 4B note: muni-clustered RW ignores quarter dependence; 8 hypotheses = 4 distinct nulls")
  # RT-01 (user 2026-12-12): headline = two-way clustered p with Holm over the 8
  m_rf <- r$env$all_models[["rf_count_tf"]]
  p_tw_hand <- unname(pvalue(m_rf, cluster = ~code_muni + yq)[1])
  check(all(c("se_twoway", "p_twoway", "p_holm_twoway") %in% names(rw)) &&
          isTRUE(abs(rw[estimator == "rf" & form == "count" & dv == "tf", p_twoway] - p_tw_hand) < 1e-10) &&
          isTRUE(all(abs(rw$p_holm_twoway - p.adjust(rw$p_twoway, "holm")) < 1e-12)),
        "(RT-01) csv: two-way p matches fixest two-way pvalue; Holm column = p.adjust(p_twoway, 'holm')")
  check(any(grepl("Holm", tl)) && any(grepl(sprintf("%.4f", rw$p_holm_twoway[1]), tl, fixed = TRUE)) &&
          any(grepl("Two-way clustered (headline)", tl, fixed = TRUE)),
        "(RT-01) Table 4B shows two-way headline with Holm p")
  r2 <- run_c2(199L)
  check(identical(fread(file.path(r2$env$OUT_DIR, "rw_primary_family.csv"))$p_rw, rw$p_rw), "(e) seed 123: identical p on rerun")
}
# ---------------------------------------------------------------------------
# Round 3 (red-team N1): bootstrap t* must be studentised like the observed t,
# with municipality-only clustering. With two-way (copy id + yq) clustering in
# the draws, duplicated municipality copies inflate the yq variance component
# and sd(t*) is ~0.74 on an iid null (under-dispersed -> anti-conservative RW).
# ---------------------------------------------------------------------------
set.seed(123)
dn <- CJ(code_muni = 1:200, t = 1:24); dn[, yq := paste0("Q", t)]
dn[, state_code := 10L + (code_muni - 1L) %/% 50L]
dn[, vpd_max_q := rnorm(.N)]
dn[, total_fire_area_km2 := 1 + 0.8 * vpd_max_q + rnorm(.N)]
dn[, escaped_area_km2 := 0.4 * total_fire_area_km2]
dn[, tf_count := rpois(.N, 1)]; dn[, ue_count := rpois(.N, 1)]   # iid null outcomes
dn[, tf_binary := as.integer(rnorm(.N) > 0)]; dn[, ue_binary := as.integer(rnorm(.N) > 0)]
run_c2_on <- function(dd, nrw, file = f01) {
  env <- new.env()
  env$merged_esc <- copy(dd); env$all_models <- list()
  env$count_dvs <- c("tf_count", "ue_count"); env$binary_dvs <- c("tf_binary", "ue_binary")
  env$OUT_DIR <- new_base("c120n"); env$N_RW <- nrw; env$DATA_MD5 <- "test"
  prep_01_env(env)
  out <- capture.output(eval_block(file, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION", env),
                        eval_block(file, "^# PART C3: ROMANO-WOLF", "^# PART D1B: CF IV-POISSON, POISSON", env))
  list(env = env, out = out)
}
rn <- tryCatch(run_c2_on(dn, 199L), error = function(e) { cat("  error:", conditionMessage(e), "\n"); NULL })
check(!is.null(rn), "(g) PART C2 runs on the iid null")
if (!is.null(rn)) {
  drn <- readRDS(file.path(rn$env$OUT_DIR, "rw_primary_family_draws.rds"))
  sds <- apply(drn$t_star[stats::complete.cases(drn$t_star), , drop = FALSE], 2, sd)
  cat(sprintf("    sd(t*) by hypothesis: %s\n", paste(sprintf("%.3f", sds), collapse = " ")))
  check(all(sds > 0.85 & sds < 1.15), "(g) iid null: every column sd(t*) in (0.85, 1.15)")
  rwn <- fread(file.path(rn$env$OUT_DIR, "rw_primary_family.csv"))
  # Independent municipality-cluster SE for RF tf_count: FWL residuals from lm
  # with muni and yq dummies, CR1 sandwich by hand (G/(G-1) * (n-1)/(n-K)).
  xr <- resid(lm(vpd_max_q ~ factor(code_muni) + factor(yq), dn))
  yr <- resid(lm(tf_count ~ factor(code_muni) + factor(yq), dn))
  bh <- sum(xr * yr) / sum(xr^2); eh <- yr - bh * xr
  sg <- tapply(xr * eh, dn$code_muni, sum); G <- length(sg); n <- nrow(dn)
  se_hand <- sqrt(sum(sg^2) / sum(xr^2)^2 * G / (G - 1) * (n - 1) / (n - 1 - 23))
  se_csv <- rwn[estimator == "rf" & form == "count" & dv == "tf", se]
  check(abs(se_csv / se_hand - 1) < 0.01, sprintf("(g) observed SE is municipality-clustered (csv %.5f, hand CR1 %.5f)", se_csv, se_hand))
  top <- which.max(abs(rwn$t))
  check(rwn$p_rw[top] >= rwn$p_unadj[top], "(g) p_rw >= p_unadj (muni-clustered) for the top-ranked hypothesis")
}
# The sd(t*) check must fire when the draws are studentised two-way (old code);
# since the C-120 follow-up it is non-fatal: recorded in the status file, no stop
lines01 <- readLines(f01)
if (!any(grepl("cluster = ~boot_id,", lines01, fixed = TRUE))) {
  check(FALSE, "(h) 01 bootstrap uses cluster = ~boot_id (muni only)")
} else {
  f01_bad <- file.path(new_base("c120bad"), "01_bad.R")
  writeLines(gsub("cluster = ~boot_id,", "cluster = ~boot_id + yq,", lines01, fixed = TRUE), f01_bad)
  rb <- tryCatch(run_c2_on(dn, 199L, f01_bad), error = function(e) conditionMessage(e))
  sb <- if (is.list(rb)) fread(file.path(rb$env$OUT_DIR, "rw_primary_family_status.csv"))$status[1] else rb
  check(is.list(rb) && grepl("^failed: .*sd\\(t\\*\\)", sb) && any(grepl("WARNING", rb$out)),
        sprintf("(h) two-way studentised draws: no stop, status records the sd(t*) failure (got '%s')", substr(sb, 1, 120)))
}
# N6: PART D (headline CF bootstrap) sets its own seed, so its draws do not
# depend on the RNG state left by PART C2 (i.e. on N_RW)
run_d <- function(pre_seed) {
  env <- new.env()
  env$merged_esc <- copy(d); env$all_models <- list()
  env$count_dvs <- c("tf_count", "ue_count"); env$binary_dvs <- c("tf_binary", "ue_binary")
  env$OUT_DIR <- new_base("c120d"); env$N_BOOT <- 5L; env$DATA_MD5 <- "test"
  prep_01_env(env)
  set.seed(pre_seed)
  capture.output(eval_block(f01, "^# PART D: CONTROL FUNCTION", "^# PART E: HORSE RACE", env))
  readRDS(file.path(env$OUT_DIR, "cf_bootstrap_results.rds"))
}
bd1 <- tryCatch(run_d(1), error = function(e) { cat("  error:", conditionMessage(e), "\n"); NULL })
bd2 <- tryCatch(run_d(2), error = function(e) { cat("  error:", conditionMessage(e), "\n"); NULL })
check(!is.null(bd1) && !is.null(bd2) && identical(unclass(bd1$tf)[, "escaped_area_km2"], unclass(bd2$tf)[, "escaped_area_km2"]),
      "(N6) PART D bootstrap draws identical whatever the RNG state before PART D")
finish("test_C120")
