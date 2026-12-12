# =============================================================================
# 01_analysis.R â Main Escape Mechanism Models
# =============================================================================
# Expects: merged_esc, count_dvs, log1p_dvs, binary_dvs, N_BOOT, OUT_DIR
# from master.R
# =============================================================================

cat("\n\n============================================\n")
cat("01_ANALYSIS: MAIN ESCAPE MECHANISM MODELS\n")
cat("============================================\n\n")

# Clear this stage's own outputs and stamps before running (round 3; checkpoints kept)
clear_stage_outputs("01_analysis.R", c(
  "rw_primary_family.csv",
  "rw_primary_family_draws.rds",
  "rw_primary_family_status.csv",
  "cf_bootstrap_results.rds",
  "hr_wald_tests.csv",
  "descriptive_stats.csv",
  "all_models.rds",
  "cf_ppmlfs_results.rds",
  "cf_ppmlfs_failures.csv",
  "cf_bootstrap_state_failed_draws.rds",
  "cf_bootstrap_state_results.rds"))
# end clear stage outputs

# Storage for all model objects (used by 04_tables.R)
all_models <- list()

# =============================================================================
# PART A: NAIVE OLS/PPML  (outcome ~ escaped_area_km2 | code_muni + yq)
# =============================================================================
cat("--- PART A: NAIVE OLS/PPML ---\n")

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_l <- log1p_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  cat(sprintf("\n  Outcome family: %s\n", toupper(label)))

  # With singleton removal (fixef.rm = "perfect_fit", set explicitly in master.R)
  all_models[[paste0("naive_ols_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    OLS count error:", e$message, "\n"); NULL })

  all_models[[paste0("naive_ols_log1p_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_l, "~ escaped_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    OLS log1p error:", e$message, "\n"); NULL })

  all_models[[paste0("naive_ppml_", label)]] <- tryCatch(
    fepois(as.formula(paste(dv_c, "~ escaped_area_km2 | code_muni + yq")),
           data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("    PPML error:", e$message, "\n"); NULL })

  all_models[[paste0("naive_ols_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    OLS binary error:", e$message, "\n"); NULL })

  # Without singleton removal
  all_models[[paste0("naive_ols_count_nosing_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    OLS count nosing error:", e$message, "\n"); NULL })

  all_models[[paste0("naive_ppml_nosing_", label)]] <- tryCatch(
    fepois(as.formula(paste(dv_c, "~ escaped_area_km2 | code_muni + yq")),
           data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    PPML nosing error:", e$message, "\n"); NULL })

  all_models[[paste0("naive_ols_binary_nosing_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    OLS binary nosing error:", e$message, "\n"); NULL })
}

# Print naive results
naive_mods <- all_models[grep("^naive_.*_tf$", names(all_models))]
naive_mods <- naive_mods[!sapply(naive_mods, is.null)]
if (length(naive_mods) > 0) {
  cat("\n--- Naive estimates (TF outcomes, singleton removal) ---\n")
  print(etable(naive_mods, se.below = TRUE))
}

# =============================================================================
# PART B: FIRST STAGE  (vpd_max_q -> fire types, OLS)
# =============================================================================
cat("\n--- PART B: FIRST STAGE ---\n")

all_models[["fs_escaped"]] <- tryCatch(
  feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
  error = function(e) { cat("  FS escaped error:", e$message, "\n"); NULL })

all_models[["fs_contained"]] <- tryCatch(
  feols(contained_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
  error = function(e) { cat("  FS contained error:", e$message, "\n"); NULL })

all_models[["fs_total"]] <- tryCatch(
  feols(total_fire_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
  error = function(e) { cat("  FS total error:", e$message, "\n"); NULL })

# Without singleton removal
all_models[["fs_escaped_nosing"]] <- tryCatch(
  feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
  error = function(e) { cat("  FS escaped nosing error:", e$message, "\n"); NULL })

all_models[["fs_contained_nosing"]] <- tryCatch(
  feols(contained_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
  error = function(e) { cat("  FS contained nosing error:", e$message, "\n"); NULL })

all_models[["fs_total_nosing"]] <- tryCatch(
  feols(total_fire_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
  error = function(e) { cat("  FS total nosing error:", e$message, "\n"); NULL })

fs_mods <- list(all_models[["fs_escaped"]], all_models[["fs_contained"]], all_models[["fs_total"]])
fs_mods <- fs_mods[!sapply(fs_mods, is.null)]
if (length(fs_mods) > 0) {
  cat("\n--- First stage summary ---\n")
  print(etable(fs_mods,
               headers = c("Escaped Area", "Contained Area", "Total Area"),
               se.below = TRUE))
}

# =============================================================================
# PART C: 2SLS IV  (escaped_area_km2 instrumented by vpd_max_q)
# =============================================================================
cat("\n--- PART C: 2SLS IV ---\n")

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_l <- log1p_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  cat(sprintf("\n  IV outcome family: %s\n", toupper(label)))

  all_models[[paste0("iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    IV count error:", e$message, "\n"); NULL })

  all_models[[paste0("iv_log1p_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_l, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    IV log1p error:", e$message, "\n"); NULL })

  all_models[[paste0("iv_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    IV binary error:", e$message, "\n"); NULL })

  # Without singleton removal
  all_models[[paste0("iv_count_nosing_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    IV count nosing error:", e$message, "\n"); NULL })

  all_models[[paste0("iv_binary_nosing_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    IV binary nosing error:", e$message, "\n"); NULL })
}

# Print IV results
iv_mods_tf <- all_models[grep("^iv_.*_tf$", names(all_models))]
iv_mods_tf <- iv_mods_tf[!sapply(iv_mods_tf, is.null)]
if (length(iv_mods_tf) > 0) {
  cat("\n--- 2SLS IV (TF outcomes) ---\n")
  print(etable(iv_mods_tf, se.below = TRUE))
}

# =============================================================================
# PART C2: PROVISIONAL PRIMARY FAMILY (C-120): REDUCED FORM AND TOTAL-FIRE IV
# =============================================================================
# Family (8 hypotheses): reduced form (outcome ~ vpd_max_q) and total-fire IV
# (total_fire_area_km2 instrumented by vpd_max_q), for TF and UE, count and
# binary outcomes. PROVISIONAL: to be revisited after diagnostic D3.
# Only the 8 models are estimated here (saved in all_models). The Romano-Wolf
# adjustment runs in PART C3, after all_models.rds is saved, and is not fatal.
cat("\n--- PART C2: PROVISIONAL PRIMARY FAMILY (RF + total-fire IV): models (Romano-Wolf in PART C3) ---\n")

for (i in seq_along(count_dvs)) {
  label <- sub("_count", "", count_dvs[i])
  for (form in c("count", "binary")) {
    dv <- if (form == "count") count_dvs[i] else binary_dvs[i]
    all_models[[paste0("rf_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ vpd_max_q | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("    RF error:", e$message, "\n"); NULL })
    all_models[[paste0("iv_total_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("    IV total error:", e$message, "\n"); NULL })
  }
}

# =============================================================================
# PART D: CONTROL FUNCTION IV-POISSON (Wooldridge 2015)
# =============================================================================
cat("\n--- PART D: CF IV-POISSON (N_BOOT =", N_BOOT, ") ---\n")
# Own seed (round 3, N6): headline CF CIs do not depend on N_RW / PART C2 draws
set.seed(123)

boot_results <- list()

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  label <- sub("_count", "", dv_c)

  cat(sprintf("\n  CF-Poisson: %s (%d bootstraps)\n", toupper(label), N_BOOT))

  # Bootstrap coefficient storage. The Poisson (PPML) first-stage variant runs
  # in PART D1B, after all_models.rds is saved, on the same draws (round 3).
  bmat <- matrix(NA_real_, nrow = N_BOOT, ncol = 2,
                 dimnames = list(NULL, c("escaped_area_km2", "resid_fs")))

  munis <- unique(merged_esc$code_muni)
  boot_fail_msgs <- character(0)
  # Only the columns the CF fits use are copied into each draw (N9)
  cf_cols <- c("code_muni", "yq", "vpd_max_q", "escaped_area_km2", dv_c)
  cf_base <- merged_esc[, ..cf_cols]

  for (b in seq_len(N_BOOT)) {
    boot_munis <- sample(munis, replace = TRUE)
    # Proper cluster bootstrap: duplicate rows for multiply-drawn munis
    boot_key <- data.table(code_muni = boot_munis, boot_id = seq_along(boot_munis))
    boot_dt <- cf_base[boot_key, on = "code_muni", allow.cartesian = TRUE]
    tryCatch({
      fs_b <- feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
                    data = boot_dt, fixef.rm = "singletons")
      # na.rm = FALSE pads rows dropped by feols (singletons) with NA
      res_b <- residuals(fs_b, na.rm = FALSE)
      stopifnot(length(res_b) == nrow(boot_dt))
      boot_dt[, resid_fs := res_b]

      cf_b <- fepois(as.formula(paste(dv_c, "~ escaped_area_km2 + resid_fs | code_muni + yq")),
                     data = boot_dt, cluster = ~code_muni + yq)
      if (!isTRUE(cf_b$convStatus)) stop("second-stage fepois did not converge")

      bmat[b, "escaped_area_km2"] <- coef(cf_b)["escaped_area_km2"]
      bmat[b, "resid_fs"]         <- coef(cf_b)["resid_fs"]
    }, error = function(e) {
      boot_fail_msgs <<- c(boot_fail_msgs, conditionMessage(e))
    })

    if (b %% 25 == 0) gc()
    if (b %% 100 == 0) cat(sprintf("    iteration %d\n", b))
  }

  # Valid-draw accounting (C-003): saved with the results, logged, enforced
  n_valid <- sum(!is.na(bmat[, "escaped_area_km2"]))
  attr(bmat, "n_valid") <- as.integer(n_valid)
  attr(bmat, "n_boot")  <- as.integer(N_BOOT)
  attr(bmat, "fail_messages") <- boot_fail_msgs
  boot_results[[label]] <- bmat
  cat(sprintf("  Valid bootstrap iterations: %d / %d\n", n_valid, N_BOOT))
  if (length(boot_fail_msgs) > 0) {
    cat(sprintf("  Bootstrap failures: %d. Bootstrap failure messages (count):\n", length(boot_fail_msgs)))
    print(table(boot_fail_msgs))
  }
  if (n_valid < 0.95 * N_BOOT) {
    stop(sprintf("CF bootstrap (%s): only %d / %d valid bootstrap draws (< 95%%)",
                 label, n_valid, N_BOOT))
  }

  # Full-sample point estimate
  fs_full <- feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
                   data = merged_esc, fixef.rm = "singletons")
  res_full <- residuals(fs_full, na.rm = FALSE)
  stopifnot(length(res_full) == nrow(merged_esc))
  merged_esc[, resid_fs_full := res_full]

  cf_full <- tryCatch(
    fepois(as.formula(paste(dv_c, "~ escaped_area_km2 + resid_fs_full | code_muni + yq")),
           data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  CF full error:", e$message, "\n"); NULL })

  if (!is.null(cf_full)) {
    pe_esc <- coef(cf_full)["escaped_area_km2"]
    pe_res <- coef(cf_full)["resid_fs_full"]
    boot_se_esc <- sd(bmat[, "escaped_area_km2"], na.rm = TRUE)
    boot_se_res <- sd(bmat[, "resid_fs"], na.rm = TRUE)

    # Percentile bootstrap CIs throughout (no normal-theory p-values) (C-113)
    ci_esc <- quantile(bmat[, "escaped_area_km2"], c(0.025, 0.975), na.rm = TRUE)
    ci_res <- quantile(bmat[, "resid_fs"], c(0.025, 0.975), na.rm = TRUE)
    cat(sprintf("  escaped_area_km2: coef=%.6e, boot_SE=%.6e, 95%% percentile CI [%.6e, %.6e]\n",
                pe_esc, boot_se_esc, ci_esc[1], ci_esc[2]))
    cat(sprintf("  resid_fs (endogeneity test, assumes a valid instrument): coef=%.6e, boot_SE=%.6e, 95%% percentile CI [%.6e, %.6e]\n",
                pe_res, boot_se_res, ci_res[1], ci_res[2]))

    all_models[[paste0("cf_poisson_", label)]] <- cf_full
  }

  merged_esc[, resid_fs_full := NULL]
}

# Save bootstrap results
saveRDS(boot_results, file.path(OUT_DIR, "cf_bootstrap_results.rds"))
stamp_output(file.path(OUT_DIR, "cf_bootstrap_results.rds"))

# =============================================================================
# PART E: HORSE RACE (escaped + contained + uncovered simultaneously)
# ASSOCIATIONAL ONLY: uninstrumented OLS/PPML, not a causal comparison (C-110)
# =============================================================================
cat("\n--- PART E: HORSE RACE (associational, uninstrumented) ---\n")

hr_fml_rhs <- "~ escaped_area_km2 + contained_area_km2 + uncovered_area_km2 | code_muni + yq"

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  cat(sprintf("\n  Horse race: %s\n", toupper(label)))

  all_models[[paste0("hr_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, hr_fml_rhs)),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    OLS count error:", e$message, "\n"); NULL })

  all_models[[paste0("hr_ppml_", label)]] <- tryCatch(
    fepois(as.formula(paste(dv_c, hr_fml_rhs)),
           data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("    PPML error:", e$message, "\n"); NULL })

  all_models[[paste0("hr_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, hr_fml_rhs)),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("    OLS binary error:", e$message, "\n"); NULL })

  # Without singleton removal
  all_models[[paste0("hr_count_nosing_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, hr_fml_rhs)),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    OLS count nosing error:", e$message, "\n"); NULL })

  all_models[[paste0("hr_ppml_nosing_", label)]] <- tryCatch(
    fepois(as.formula(paste(dv_c, hr_fml_rhs)),
           data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "none"),
    error = function(e) { cat("    PPML nosing error:", e$message, "\n"); NULL })
}

# Wald test H0: beta_escaped = beta_contained, from each model's clustered vcov.
# t reference (fixest's t df) for OLS, normal for PPML, as in fixest's own p-values.
hr_wald <- data.table(model = character(), diff_esc_minus_con = numeric(),
                      se_diff = numeric(), stat = numeric(), p_value = numeric(), n_obs = integer())
for (nm in grep("^hr_", names(all_models), value = TRUE)) {
  m <- all_models[[nm]]
  if (is.null(m)) next
  b <- coef(m); V <- vcov(m)
  d <- unname(b["escaped_area_km2"] - b["contained_area_km2"])
  se_d <- sqrt(V["escaped_area_km2", "escaped_area_km2"] + V["contained_area_km2", "contained_area_km2"] -
                 2 * V["escaped_area_km2", "contained_area_km2"])
  stat <- d / se_d
  p <- if ("t value" %in% colnames(coeftable(m))) 2 * pt(-abs(stat), df = degrees_freedom(m, "t")) else 2 * pnorm(-abs(stat))
  hr_wald <- rbind(hr_wald, data.table(model = nm, diff_esc_minus_con = d, se_diff = se_d,
                                       stat = stat, p_value = p, n_obs = nobs(m)))
}
cat("\n--- Horse race Wald tests, H0: beta_escaped = beta_contained (associational) ---\n")
print(hr_wald)
fwrite(hr_wald, file.path(OUT_DIR, "hr_wald_tests.csv"))
stamp_output(file.path(OUT_DIR, "hr_wald_tests.csv"))

# Print horse race
hr_mods_tf <- all_models[grep("^hr_.*_tf$", names(all_models))]
hr_mods_tf <- hr_mods_tf[!sapply(hr_mods_tf, is.null)]
if (length(hr_mods_tf) > 0) {
  cat("\n--- Horse race (TF outcomes; associational, uninstrumented) ---\n")
  print(etable(hr_mods_tf, se.below = TRUE))
}

# =============================================================================
# PART F: DESCRIPTIVE STATISTICS
# =============================================================================
cat("\n--- PART F: DESCRIPTIVE STATISTICS ---\n")

cat(sprintf("Total muni-quarters: %d\n", nrow(merged_esc)))
cat(sprintf("With any fire: %d (%.1f%%)\n",
            sum(merged_esc$total_fire_area_km2 > 0),
            100*mean(merged_esc$total_fire_area_km2 > 0)))
cat(sprintf("With escaped fire: %d (%.1f%%)\n",
            sum(merged_esc$escaped_area_km2 > 0),
            100*mean(merged_esc$escaped_area_km2 > 0)))

# Summary stats for key variables
desc_vars <- c("tf_count", "ue_count", "tf_binary", "ue_binary",
               "escaped_area_km2", "contained_area_km2", "total_fire_area_km2",
               "vpd_max_q", "max_properties_crossed")
desc_dt <- merged_esc[, lapply(.SD, function(x) {
  c(mean = mean(x, na.rm=TRUE), sd = sd(x, na.rm=TRUE),
    min = min(x, na.rm=TRUE), max = max(x, na.rm=TRUE),
    p25 = quantile(x, .25, na.rm=TRUE), p75 = quantile(x, .75, na.rm=TRUE),
    zeros_pct = 100*mean(x == 0, na.rm=TRUE))
}), .SDcols = desc_vars]
desc_dt[, stat := c("mean", "sd", "min", "max", "p25", "p75", "zeros_pct")]
setcolorder(desc_dt, "stat")
cat("\nDescriptive statistics:\n")
print(desc_dt, digits = 4)

# Save descriptives
fwrite(desc_dt, file.path(OUT_DIR, "descriptive_stats.csv"))
stamp_output(file.path(OUT_DIR, "descriptive_stats.csv"))

# Save all model objects, stamped with the input-data fingerprint (C-014)
attr(all_models, "data_md5") <- DATA_MD5
saveRDS(all_models, file.path(OUT_DIR, "all_models.rds"))
stamp_output(file.path(OUT_DIR, "all_models.rds"))
cat("\nAll models saved to output/all_models.rds\n")

# =============================================================================
# PART C3: ROMANO-WOLF ADJUSTMENT, PROVISIONAL PRIMARY FAMILY (C-120)
# =============================================================================
# Runs after all_models.rds is saved (follow-up to red-team round 3), like D1B
# and D2, and is not fatal: a missing family model, < 95% valid draws, a column
# sd(t*) outside [0.85, 1.15] or p_rw < p_unadj (muni-clustered) for the
# top-ranked hypothesis are written to rw_primary_family_status.csv (status
# "failed: <reason>", one row per check with its value), logged with a WARNING,
# and rw_primary_family.csv gets p_rw = NA; 04 Table 4B then shows unadjusted
# p with "RW not available (see log)". The draws file is kept.
# Romano-Wolf step-down adjusted p-values from a municipality-cluster pairs
# bootstrap (N_RW draws, seed 123): each draw resamples municipalities with
# replacement (each copy its own FE and cluster id), refits the family and
# stores t* = (b* - b_hat) / se*. Studentisation (round 3, red-team N1): the
# observed t and every t* use municipality-only clustering (observed ~code_muni,
# draws ~boot_id). Two-way (copy id + year-quarter) SEs in the draws let the
# duplicated copies inflate the year-quarter component, so t* was
# under-dispersed (sd ~0.6-0.8 on an iid null). RW therefore ignores
# quarter-level dependence.
# p_k = (1 + #{max over remaining hypotheses of |t*| >= |t_(k)|}) / (1 + B_valid),
# made monotone in the order of |t|.
# Expected cost on Roar: 2 multi-outcome fits per draw on ~290k rows, about
# 3-6 s per draw single-threaded, so N_RW = 1000 takes about 1-1.7 h.
cat("\n--- PART C3: PROVISIONAL PRIMARY FAMILY (RF + total-fire IV), Romano-Wolf (N_RW =", N_RW, ") ---\n")
rw_checks <- data.table(check = character(), model = character(), value = numeric(), bound = character(), ok = logical())
rw_fail_reasons <- character(0)

fam_dvs <- c(count_dvs, binary_dvs)
# Bootstrap formulas: FE and cluster on the bootstrap copy id
fam_fml_rf_b <- as.formula(paste0("c(", paste(fam_dvs, collapse = ", "), ") ~ vpd_max_q | boot_id + yq"))
fam_fml_iv_b <- as.formula(paste0("c(", paste(fam_dvs, collapse = ", "),
                                  ") ~ 1 | boot_id + yq | total_fire_area_km2 ~ vpd_max_q"))
# Family in a fixed order: estimator x (form, outcome)
fam_key <- data.table(estimator = rep(c("rf", "iv_total"), each = 2L * length(count_dvs)),
                      form = rep(rep(c("count", "binary"), each = length(count_dvs)), 2L),
                      dv = rep(sub("_count", "", count_dvs), 4L))
fam_key[, model := paste0(estimator, "_", form, "_", dv)]
fam_key[, lhs := ifelse(form == "count", paste0(dv, "_count"), paste0(dv, "_binary"))]
fam_missing <- fam_key$model[sapply(fam_key$model, function(nm) is.null(all_models[[nm]]))]
rw_checks <- rbind(rw_checks, data.table(check = "family models estimated",
                                         model = if (length(fam_missing) > 0) paste(fam_missing, collapse = ", ") else "all",
                                         value = as.numeric(nrow(fam_key) - length(fam_missing)),
                                         bound = sprintf("%d of %d", nrow(fam_key), nrow(fam_key)), ok = length(fam_missing) == 0))
if (length(fam_missing) > 0) {
  rw_fail_reasons <- c(rw_fail_reasons, sprintf("primary family model(s) not estimated: %s", paste(fam_missing, collapse = ", ")))
} else {
  fam_coef <- sapply(fam_key$model, function(nm) unname(coef(all_models[[nm]])[1]))
  # Municipality-only clustering for the RW studentisation (round 3); the models
  # in all_models keep their two-way clustered vcov for the other tables
  fam_se   <- sapply(fam_key$model, function(nm) unname(se(all_models[[nm]], cluster = ~code_muni)[1]))
  fam_p    <- sapply(fam_key$model, function(nm) unname(pvalue(all_models[[nm]], cluster = ~code_muni)[1]))
  fam_t    <- fam_coef / fam_se
  # Headline inference (RT-01, user 2026-12-12): two-way clustered (municipality
  # + year-quarter, the vcov the family models were fitted with) p-values with a
  # Holm adjustment over the 8 hypotheses. The muni-only RW p above/below stays
  # as an appendix column. Holm over 8 is conservative: the 8 are 4 distinct nulls.
  fam_se_tw <- sapply(fam_key$model, function(nm) unname(se(all_models[[nm]], cluster = ~code_muni + yq)[1]))
  fam_p_tw  <- sapply(fam_key$model, function(nm) unname(pvalue(all_models[[nm]], cluster = ~code_muni + yq)[1]))
  stopifnot("two-way p missing for a family model" = all(is.finite(fam_p_tw)),
            "two-way SE missing for a family model" = all(is.finite(fam_se_tw) & fam_se_tw > 0))
  fam_p_holm_tw <- stats::p.adjust(fam_p_tw, method = "holm")
  stopifnot("Holm p below unadjusted two-way p" = all(fam_p_holm_tw >= fam_p_tw - 1e-12))

  rw_cols <- unique(c("code_muni", "yq", "vpd_max_q", "total_fire_area_km2", fam_dvs))
  rw_base <- merged_esc[, ..rw_cols]
  rw_munis <- unique(rw_base$code_muni)
  t_star <- matrix(NA_real_, nrow = N_RW, ncol = nrow(fam_key), dimnames = list(NULL, fam_key$model))
  rw_fail_msgs <- character(0)
  set.seed(123)
  # Checkpoint (N9): resume after the last saved block of CKPT_EVERY draws
  rw_cfg <- list(code = code_md5_of("01_analysis.R"), B = as.integer(N_RW), seed = 123L, models = fam_key$model, n = nrow(rw_base))
  rw_b_done <- 0L
  rw_ck <- ckpt_load("rw_primary_family", rw_cfg)
  if (!is.null(rw_ck)) {
    t_star <- rw_ck$t_star; rw_fail_msgs <- rw_ck$rw_fail_msgs; rw_b_done <- rw_ck$b_done
  }
  for (b in seq_len(N_RW)) {
    if (b <= rw_b_done) next
    tryCatch({
      boot_key <- data.table(code_muni = sample(rw_munis, replace = TRUE))
      boot_key[, boot_id := .I]
      boot_dt <- rw_base[boot_key, on = "code_muni", allow.cartesian = TRUE]
      ct_rf <- coeftable(feols(fam_fml_rf_b, data = boot_dt, cluster = ~boot_id, fixef.rm = "singletons"))
      ct_iv <- coeftable(feols(fam_fml_iv_b, data = boot_dt, cluster = ~boot_id, fixef.rm = "singletons"))
      if (nrow(ct_rf) != length(fam_dvs) || nrow(ct_iv) != length(fam_dvs)) stop("family fit returned too few outcomes")
      for (k in seq_len(nrow(fam_key))) {
        ct <- if (fam_key$estimator[k] == "rf") ct_rf else ct_iv
        row <- which(as.character(ct$lhs) == fam_key$lhs[k])
        t_star[b, k] <- (ct[["Estimate"]][row] - fam_coef[k]) / ct[["Std. Error"]][row]
      }
    }, error = function(e) {
      rw_fail_msgs <<- c(rw_fail_msgs, conditionMessage(e))
    })
    if (b %% 250 == 0) cat(sprintf("    RW draw %d / %d\n", b, N_RW))
    if (b %% CKPT_EVERY == 0 || b == N_RW) {
      ckpt_save("rw_primary_family", rw_cfg, list(t_star = t_star, rw_fail_msgs = rw_fail_msgs, b_done = b),
                sprintf("draw %d / %d", b, N_RW))
    }
  }
  rw_valid <- stats::complete.cases(t_star)
  n_rw_valid <- sum(rw_valid)
  cat(sprintf("  Valid RW bootstrap draws: %d / %d\n", n_rw_valid, N_RW))
  if (length(rw_fail_msgs) > 0) print(table(rw_fail_msgs))
  rw_checks <- rbind(rw_checks, data.table(check = "valid draws", model = "all", value = as.numeric(n_rw_valid),
                                           bound = sprintf(">= %.1f (95%% of %d)", 0.95 * N_RW, N_RW), ok = n_rw_valid >= 0.95 * N_RW))
  if (n_rw_valid < 0.95 * N_RW) {
    rw_fail_reasons <- c(rw_fail_reasons, sprintf("only %d / %d valid draws (< 95%%)", n_rw_valid, N_RW))
  }
  saveRDS(list(t_star = t_star, t_obs = setNames(fam_t, fam_key$model), fail_messages = rw_fail_msgs,
               B = as.integer(N_RW), seed = 123L),
          file.path(OUT_DIR, "rw_primary_family_draws.rds"))
  stamp_output(file.path(OUT_DIR, "rw_primary_family_draws.rds"))

  p_rw <- rep(NA_real_, nrow(fam_key))
  sd_tstar <- rep(NA_real_, nrow(fam_key))
  if (n_rw_valid >= 0.95 * N_RW) {
    # Step-down
    abs_t <- abs(fam_t)
    ord <- order(abs_t, decreasing = TRUE)
    abs_tstar <- abs(t_star[rw_valid, , drop = FALSE])
    p_prev <- 0
    for (k in seq_along(ord)) {
      rem <- ord[k:length(ord)]
      max_t <- apply(abs_tstar[, rem, drop = FALSE], 1, max)
      p_k <- (1 + sum(max_t >= abs_t[ord[k]])) / (1 + n_rw_valid)
      p_prev <- max(p_prev, p_k)
      p_rw[ord[k]] <- p_prev
    }
    # Calibration checks (round 3): t* must be studentised like the observed t
    sd_tstar <- apply(t_star[rw_valid, , drop = FALSE], 2, sd)
    cat("  Column sd(t*) (should be close to 1):\n"); print(round(sd_tstar, 3))
    sd_bad <- is.na(sd_tstar) | sd_tstar < 0.85 | sd_tstar > 1.15
    rw_checks <- rbind(rw_checks, data.table(check = "sd(t*)", model = fam_key$model, value = unname(sd_tstar),
                                             bound = "[0.85, 1.15]", ok = !sd_bad))
    if (any(sd_bad)) {
      rw_fail_reasons <- c(rw_fail_reasons, sprintf("column sd(t*) outside [0.85, 1.15] for %s (%s)",
                                                    paste(fam_key$model[sd_bad], collapse = ", "),
                                                    paste(sprintf("%.3f", sd_tstar[sd_bad]), collapse = ", ")))
    }
    top_ok <- p_rw[ord[1]] >= fam_p[ord[1]]
    rw_checks <- rbind(rw_checks, data.table(check = "p_rw >= p_unadj (top-ranked)", model = fam_key$model[ord[1]],
                                             value = p_rw[ord[1]], bound = sprintf(">= %.6g", fam_p[ord[1]]), ok = top_ok))
    if (!top_ok) {
      rw_fail_reasons <- c(rw_fail_reasons, sprintf("p_rw (%.4f) below the unadjusted muni-clustered p (%.4f) for the top-ranked hypothesis %s",
                                                    p_rw[ord[1]], fam_p[ord[1]], fam_key$model[ord[1]]))
    }
  }
  rw_tab <- data.table(family = "provisional primary family (revisit after D3)",
                       estimator = fam_key$estimator, form = fam_key$form, dv = fam_key$dv,
                       coef = fam_coef, se_twoway = fam_se_tw, p_twoway = fam_p_tw, p_holm_twoway = fam_p_holm_tw,
                       se = fam_se, t = fam_t, p_unadj = fam_p, p_rw = p_rw,
                       n_obs = sapply(fam_key$model, function(nm) nobs(all_models[[nm]])),
                       B = as.integer(N_RW), n_valid = as.integer(n_rw_valid), seed = 123L,
                       cluster = "code_muni", sd_tstar = unname(sd_tstar))
  cat("  PROVISIONAL primary family (RF + total-fire IV; revisit after D3), Romano-Wolf adjusted p-values:\n")
  print(rw_tab)
  # Not calibrated -> p_rw not reported (values above are in the log only)
  if (length(rw_fail_reasons) > 0) rw_tab[, p_rw := NA_real_]
  fwrite(rw_tab, file.path(OUT_DIR, "rw_primary_family.csv"))
  stamp_output(file.path(OUT_DIR, "rw_primary_family.csv"))
  rm(rw_base, t_star)
}
rw_status <- if (length(rw_fail_reasons) == 0) "ok" else paste0("failed: ", paste(rw_fail_reasons, collapse = "; "))
rw_checks[, status := rw_status]
setcolorder(rw_checks, "status")
fwrite(rw_checks, file.path(OUT_DIR, "rw_primary_family_status.csv"))
stamp_output(file.path(OUT_DIR, "rw_primary_family_status.csv"))
if (rw_status != "ok") {
  cat("\n  ******************************************************************\n")
  cat("  WARNING: Romano-Wolf adjustment NOT available for the primary family\n")
  cat(sprintf("  %s\n", rw_status))
  cat("  Offending checks (rw_primary_family_status.csv):\n")
  print(rw_checks[ok == FALSE])
  cat("  Table 4B will show unadjusted (muni-clustered) p only.\n")
  cat("  ******************************************************************\n\n")
} else {
  cat("  Romano-Wolf status: ok (rw_primary_family_status.csv)\n")
}

# =============================================================================
# PART D1B: CF IV-POISSON, POISSON (PPML) FIRST-STAGE VARIANT (C-113, round 3)
# =============================================================================
# PPML first stage of escaped area on VPD + FE; its generalized residual
# y - exp(xb) enters the Poisson second stage. Bootstrapped on the SAME
# municipality draws as PART D (set.seed(123), same sample() sequence). Runs
# after all_models.rds and the headline CF results are saved, like D2, and is
# not fatal: failed draws, a failed full-sample fit or < 95% valid draws are
# recorded in cf_ppmlfs_failures.csv, logged, and the variant is marked not
# available (04 prints "not available (see log)"). The PPML first stage drops
# municipalities with zero escaped area in every quarter, so the variant is
# estimated on ever-escaped municipalities only.
cat("\n--- PART D1B: CF IV-POISSON, POISSON FIRST-STAGE VARIANT (N_BOOT =", N_BOOT, ") ---\n")
set.seed(123)
ppmlfs_results <- list()
ppmlfs_failures <- data.table(dv = character(), stage = character(), draw = integer(), error = character())
for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  label <- sub("_count", "", dv_c)
  bmat_p <- matrix(NA_real_, nrow = N_BOOT, ncol = 2, dimnames = list(NULL, c("escaped_area_km2", "resid_ppmlfs")))
  munis <- unique(merged_esc$code_muni)
  cf_cols <- c("code_muni", "yq", "vpd_max_q", "escaped_area_km2", dv_c)
  cf_base <- merged_esc[, ..cf_cols]
  for (b in seq_len(N_BOOT)) {
    boot_munis <- sample(munis, replace = TRUE)
    boot_key <- data.table(code_muni = boot_munis, boot_id = seq_along(boot_munis))
    boot_dt <- cf_base[boot_key, on = "code_muni", allow.cartesian = TRUE]
    tryCatch({
      fsp_b <- fepois(escaped_area_km2 ~ vpd_max_q | code_muni + yq, data = boot_dt)
      if (!isTRUE(fsp_b$convStatus)) stop("PPML first stage did not converge")
      gres_b <- residuals(fsp_b, type = "response", na.rm = FALSE)
      stopifnot(length(gres_b) == nrow(boot_dt))
      boot_dt[, resid_ppmlfs := gres_b]
      cfp_b <- fepois(as.formula(paste(dv_c, "~ escaped_area_km2 + resid_ppmlfs | code_muni + yq")),
                      data = boot_dt)
      if (!isTRUE(cfp_b$convStatus)) stop("second-stage fepois (PPML first stage) did not converge")
      bmat_p[b, "escaped_area_km2"] <- coef(cfp_b)["escaped_area_km2"]
      bmat_p[b, "resid_ppmlfs"]     <- coef(cfp_b)["resid_ppmlfs"]
    }, error = function(e) {
      ppmlfs_failures <<- rbind(ppmlfs_failures, data.table(dv = label, stage = "bootstrap draw", draw = b,
                                                            error = conditionMessage(e)))
    })
    if (b %% 25 == 0) gc()
    if (b %% 100 == 0) cat(sprintf("    PPML first-stage variant iteration %d\n", b))
  }
  n_valid_p <- sum(!is.na(bmat_p[, "escaped_area_km2"]))
  status <- "ok"
  cat(sprintf("  %s: valid bootstrap iterations, Poisson first-stage variant: %d / %d\n", toupper(label), n_valid_p, N_BOOT))
  if (n_valid_p < 0.95 * N_BOOT) {
    status <- sprintf("only %d / %d valid bootstrap draws (< 95%%)", n_valid_p, N_BOOT)
    ppmlfs_failures <- rbind(ppmlfs_failures, data.table(dv = label, stage = "valid draws", draw = NA_integer_, error = status))
  }
  # Full-sample fit (rows of munis dropped by the PPML first stage get NA residuals and drop)
  pe <- NULL
  tryCatch({
    fsp_full <- fepois(escaped_area_km2 ~ vpd_max_q | code_muni + yq, data = merged_esc)
    if (!isTRUE(fsp_full$convStatus)) stop("full-sample PPML first stage did not converge")
    gres_full <- residuals(fsp_full, type = "response", na.rm = FALSE)
    stopifnot(length(gres_full) == nrow(merged_esc))
    fit_dt <- merged_esc[, ..cf_cols]
    fit_dt[, resid_ppmlfs_full := gres_full]
    cfp_full <- fepois(as.formula(paste(dv_c, "~ escaped_area_km2 + resid_ppmlfs_full | code_muni + yq")),
                       data = fit_dt)
    if (!isTRUE(cfp_full$convStatus)) stop("full-sample second-stage fepois (PPML first stage) did not converge")
    used <- obs(cfp_full)
    pe <- list(coef = coef(cfp_full), nobs = nobs(cfp_full), n_munis = uniqueN(fit_dt$code_muni[used]))
  }, error = function(e) {
    ppmlfs_failures <<- rbind(ppmlfs_failures, data.table(dv = label, stage = "full sample", draw = NA_integer_,
                                                          error = conditionMessage(e)))
  })
  if (is.null(pe)) status <- if (status == "ok") "full-sample fit failed" else paste0(status, "; full-sample fit failed")
  ppmlfs_results[[label]] <- list(bmat = bmat_p, n_valid = as.integer(n_valid_p), n_boot = as.integer(N_BOOT),
                                  status = status, coef = pe$coef, nobs = pe$nobs, n_munis = pe$n_munis)
  if (status == "ok") {
    ci_p <- quantile(bmat_p[, "escaped_area_km2"], c(0.025, 0.975), na.rm = TRUE)
    cat(sprintf("  Poisson first-stage variant: escaped_area_km2 coef=%.6e, 95%% percentile CI [%.6e, %.6e], N = %d (%d ever-escaped munis)\n",
                pe$coef["escaped_area_km2"], ci_p[1], ci_p[2], pe$nobs, pe$n_munis))
  } else {
    cat(sprintf("  WARNING: Poisson first-stage variant (%s) not available: %s (see cf_ppmlfs_failures.csv)\n", label, status))
  }
}
if (nrow(ppmlfs_failures) > 0) {
  cat(sprintf("  Poisson first-stage variant failures: %d. Messages (count):\n", nrow(ppmlfs_failures)))
  print(table(paste(ppmlfs_failures$dv, ppmlfs_failures$stage, ppmlfs_failures$error, sep = " | ")))
}
saveRDS(ppmlfs_results, file.path(OUT_DIR, "cf_ppmlfs_results.rds"))
stamp_output(file.path(OUT_DIR, "cf_ppmlfs_results.rds"))
fwrite(ppmlfs_failures, file.path(OUT_DIR, "cf_ppmlfs_failures.csv"))
stamp_output(file.path(OUT_DIR, "cf_ppmlfs_failures.csv"))

# =============================================================================
# PART D2: CF IV-POISSON, STATE-BLOCK BOOTSTRAP (robustness; C-113)
# =============================================================================
# Same CF procedure as PART D (headline: municipality bootstrap), resampling
# whole states with replacement. Percentile CIs. Runs LAST, after
# all_models.rds and the headline CF results are saved, so a stop() here
# cannot abort the headline run (C-113, round 2). Seed 123 set at the start.
# States drawn in failed draws are saved and logged. Expected cost on Roar: one
# feols + one fepois per draw on ~290k rows, about 2-4 s per draw single-
# threaded, so N_BOOT_STATE = 2000 x 2 outcomes takes about 2-4.5 h.
cat("\n--- PART D2: CF IV-POISSON, STATE-BLOCK BOOTSTRAP (N_BOOT_STATE =", N_BOOT_STATE, ") ---\n")
set.seed(123)
d2_failed_draws <- data.table(dv = character(), draw = integer(), states = character(), error = character())

boot_results_state <- list()
boot_states <- sort(unique(merged_esc$state_code))
cat(sprintf("  States resampled: %d\n", length(boot_states)))

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  label <- sub("_count", "", dv_c)

  bmat_s <- matrix(NA_real_, nrow = N_BOOT_STATE, ncol = 2,
                   dimnames = list(NULL, c("escaped_area_km2", "resid_fs")))
  boot_fail_msgs_s <- character(0)
  # Only the columns the CF fits use are copied into each draw (N9)
  d2_cols <- c("state_code", "code_muni", "yq", "vpd_max_q", "escaped_area_km2", dv_c)
  d2_base <- merged_esc[, ..d2_cols]
  # Checkpoint (N9): resume after the last saved block of CKPT_EVERY draws
  d2_cfg <- list(code = code_md5_of("01_analysis.R"), B = as.integer(N_BOOT_STATE), seed = 123L, dv = dv_c, states = boot_states, n = nrow(d2_base))
  d2_b_done <- 0L
  d2_ck <- ckpt_load(paste0("d2_state_bootstrap_", label), d2_cfg)
  if (!is.null(d2_ck)) {
    bmat_s <- d2_ck$bmat_s; boot_fail_msgs_s <- d2_ck$boot_fail_msgs_s
    d2_failed_draws <- d2_ck$d2_failed_draws; d2_b_done <- d2_ck$b_done
  }

  for (b in seq_len(N_BOOT_STATE)) {
    if (b <= d2_b_done) next
    draw_states <- sample(boot_states, replace = TRUE)
    tryCatch({
      boot_key <- data.table(state_code = draw_states, boot_id = seq_along(draw_states))
      boot_dt <- d2_base[boot_key, on = "state_code", allow.cartesian = TRUE]

      fs_b <- feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq, data = boot_dt, fixef.rm = "singletons")
      res_b <- residuals(fs_b, na.rm = FALSE)
      stopifnot(length(res_b) == nrow(boot_dt))
      boot_dt[, resid_fs := res_b]

      cf_b <- fepois(as.formula(paste(dv_c, "~ escaped_area_km2 + resid_fs | code_muni + yq")),
                     data = boot_dt)
      if (!isTRUE(cf_b$convStatus)) stop("second-stage fepois did not converge")

      bmat_s[b, "escaped_area_km2"] <- coef(cf_b)["escaped_area_km2"]
      bmat_s[b, "resid_fs"]         <- coef(cf_b)["resid_fs"]
    }, error = function(e) {
      boot_fail_msgs_s <<- c(boot_fail_msgs_s, conditionMessage(e))
      d2_failed_draws <<- rbind(d2_failed_draws, data.table(
        dv = label, draw = b, states = paste(sort(draw_states), collapse = ","), error = conditionMessage(e)))
    })
    if (b %% 25 == 0) gc()
    if (b %% 250 == 0) cat(sprintf("    state-block iteration %d\n", b))
    if (b %% CKPT_EVERY == 0 || b == N_BOOT_STATE) {
      ckpt_save(paste0("d2_state_bootstrap_", label), d2_cfg,
                list(bmat_s = bmat_s, boot_fail_msgs_s = boot_fail_msgs_s, d2_failed_draws = d2_failed_draws, b_done = b),
                sprintf("%s draw %d / %d", label, b, N_BOOT_STATE))
    }
  }

  n_valid_s <- sum(!is.na(bmat_s[, "escaped_area_km2"]))
  attr(bmat_s, "n_valid") <- as.integer(n_valid_s)
  attr(bmat_s, "n_boot")  <- as.integer(N_BOOT_STATE)
  attr(bmat_s, "fail_messages") <- boot_fail_msgs_s
  boot_results_state[[label]] <- bmat_s
  cat(sprintf("  %s: valid state-block draws: %d / %d\n", toupper(label), n_valid_s, N_BOOT_STATE))
  if (length(boot_fail_msgs_s) > 0) {
    cat(sprintf("  State-block bootstrap failures: %d. Messages (count):\n", length(boot_fail_msgs_s)))
    print(table(boot_fail_msgs_s))
    fd <- d2_failed_draws[dv == label]
    st_count <- table(unlist(strsplit(fd$states, ",")))
    cat("  States present in failed state-block draws (number of failed draws containing each state):\n")
    print(sort(sapply(names(st_count), function(x) sum(grepl(paste0("(^|,)", x, "(,|$)"), fd$states))), decreasing = TRUE))
  }
  saveRDS(d2_failed_draws, file.path(OUT_DIR, "cf_bootstrap_state_failed_draws.rds"))
  stamp_output(file.path(OUT_DIR, "cf_bootstrap_state_failed_draws.rds"))
  if (n_valid_s < 0.95 * N_BOOT_STATE) {
    stop(sprintf("CF state-block bootstrap (%s): only %d / %d valid draws (< 95%%)",
                 label, n_valid_s, N_BOOT_STATE))
  }
  ci_esc_s <- quantile(bmat_s[, "escaped_area_km2"], c(0.025, 0.975), na.rm = TRUE)
  ci_res_s <- quantile(bmat_s[, "resid_fs"], c(0.025, 0.975), na.rm = TRUE)
  cat(sprintf("  escaped_area_km2 95%% percentile CI (state block): [%.6e, %.6e]\n", ci_esc_s[1], ci_esc_s[2]))
  cat(sprintf("  resid_fs 95%% percentile CI (state block): [%.6e, %.6e]\n", ci_res_s[1], ci_res_s[2]))
}

saveRDS(boot_results_state, file.path(OUT_DIR, "cf_bootstrap_state_results.rds"))
stamp_output(file.path(OUT_DIR, "cf_bootstrap_state_results.rds"))

cat("\n=== 01_analysis.R complete ===\n")
