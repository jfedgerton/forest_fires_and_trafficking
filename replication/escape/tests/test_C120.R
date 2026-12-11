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
  out <- capture.output(eval_block(f01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION", env))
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
  r2 <- run_c2(199L)
  check(identical(fread(file.path(r2$env$OUT_DIR, "rw_primary_family.csv"))$p_rw, rw$p_rw), "(e) seed 123: identical p on rerun")
}
finish("test_C120")
