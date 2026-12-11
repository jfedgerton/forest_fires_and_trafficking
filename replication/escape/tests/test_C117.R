# C-117: 02 reads the municipal CAR-coverage file (CAR area / muni area) and
# runs the IV on municipalities with coverage >= {0.25, 0.5, 0.75}; prints
# SKIPPED if the file is absent. Round 2: the IV is the total-fire IV, and the
# reduced form is also run on each restricted sample. Synthetic data, seed 123.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C117\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")

base <- new_base("c117"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
munis <- sort(unique(me$code_muni))
set.seed(123)
cov <- data.table(code_muni = munis, uf = "XX", car_on_disk = TRUE, car_cov_share = round(runif(length(munis)), 3), n_cells = 100L)
cov[1:5, `:=`(car_cov_share = NA_real_, car_on_disk = FALSE)]          # no CAR on disk
cov <- cov[code_muni != munis[10]]                                        # missing from file
cov <- rbind(cov, data.table(code_muni = 9999999L, uf = "XX", car_on_disk = TRUE, car_cov_share = 0.9, n_cells = 1L))
cov[code_muni == munis[20], car_cov_share := 0.5]                         # exactly at a threshold

run_4b <- function(diag_dir) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$robust_models <- list(); env$DIAG_DIR <- diag_dir
  res <- tryCatch({ out <- capture.output(eval_block(f02, "^# CHECK 4B: RESTRICT", "^# CHECK 5: STATE-QUARTER", env)); "ok" },
                  error = function(e) conditionMessage(e))
  list(env = env, res = res, out = if (exists("out")) out else character(0))
}

x <- run_4b(new_base("c117_none"))
check(x$res == "ok" && any(grepl("SKIPPED", x$out)) && length(x$env$robust_models) == 0,
      "(1) coverage file absent -> SKIPPED, run continues, no models")

dd <- new_base("c117_diag"); fwrite(cov, file.path(dd, "car_coverage_by_muni.csv"))
x <- run_4b(dd)
check(x$res == "ok", sprintf("(2) runs with coverage file (%s)", x$res))
for (th in c(25L, 50L, 75L)) {
  keep_hand <- c()
  for (m in munis) {
    v <- cov[code_muni == m, car_cov_share]
    if (length(v) == 1 && !is.na(v) && v >= th / 100) keep_hand <- c(keep_hand, m)
  }
  mod <- x$env$robust_models[[sprintf("car_cov%d_ivtot_count_tf", th)]]
  mod_rf <- x$env$robust_models[[sprintf("car_cov%d_rf_count_tf", th)]]
  check(!is.null(mod_rf) && nobs(mod_rf) == me[code_muni %in% keep_hand, .N],
        sprintf("(3) threshold %d%%: RF run on the same restricted sample", th))
  check(!is.null(mod) && nobs(mod) == me[code_muni %in% keep_hand, .N],
        sprintf("(3) threshold %d%%: N = rows of %d hand-selected munis (NA / missing excluded)", th, length(keep_hand)))
  if (th == 50L) {
    check(munis[20] %in% keep_hand, "(3b) coverage exactly 0.50 kept at the 50% threshold")
    sub <- me[code_muni %in% keep_hand]
    rf <- coef(lm(tf_count ~ vpd_max_q + factor(code_muni) + factor(yq), sub))["vpd_max_q"]
    fs <- coef(lm(total_fire_area_km2 ~ vpd_max_q + factor(code_muni) + factor(yq), sub))["vpd_max_q"]
    check(!is.null(mod) && isTRUE(all.equal(unname(coef(mod)["fit_total_fire_area_km2"]), unname(rf / fs), tolerance = 1e-6)),
          "(3c) 50% total-fire IV coefficient = RF / FS(total) from lm with dummies on the hand subset")
    check(!is.null(mod_rf) && isTRUE(all.equal(unname(coef(mod_rf)["vpd_max_q"]), unname(rf), tolerance = 1e-6)),
          "(3d) 50% RF coefficient = lm RF with dummies on the hand subset")
  }
}
check(any(grepl("Sample munis found in coverage file: 89 / 90", x$out, fixed = TRUE)) &&
        any(grepl("NA coverage (no CAR on disk): 5", x$out, fixed = TRUE)), "(4) match rate and NA count reported")

bad <- rbind(cov, cov[6]); d2 <- new_base("c117_dup"); fwrite(bad, file.path(d2, "car_coverage_by_muni.csv"))
check(grepl("duplicate", run_4b(d2)$res), "(5a) duplicate municipality codes -> stop()")
bad <- copy(cov); bad[6, car_cov_share := 1.2]; d3 <- new_base("c117_rng"); fwrite(bad, file.path(d3, "car_coverage_by_muni.csv"))
check(grepl("outside \\[0, 1\\]", run_4b(d3)$res), "(5b) share > 1 -> stop()")

env4 <- new.env(); env4$OUT_DIR <- new_base("c117out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- x$env$robust_models
if (exists("prep_04_env")) prep_04_env(env4)
eval_block(f04, "^# TABLE 9B:", "^# TABLE 10:", env4)
check(file.exists(file.path(env4$tab_dir, "tab_car_covered.tex")), "(6) 04 writes the CAR-coverage table")
tl <- if (file.exists(file.path(env4$tab_dir, "tab_car_covered.tex"))) readLines(file.path(env4$tab_dir, "tab_car_covered.tex")) else character(0)
check(any(grepl("total fire area", tl, ignore.case = TRUE)) && any(grepl("Reduced form", tl, ignore.case = TRUE)) &&
        !any(grepl("escaped area instrumented", tl, ignore.case = TRUE)),
      "(6b) table notes: total-fire IV and reduced form")
finish("test_C117")
