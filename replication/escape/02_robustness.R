# =============================================================================
# 02_robustness.R — Robustness Checks for Escape Mechanism
# =============================================================================
# Expects: merged_esc, count_dvs, log1p_dvs, binary_dvs, OUT_DIR, all_models
# from master.R and 01_analysis.R
# =============================================================================

cat("\n\n============================================\n")
cat("02_ROBUSTNESS: ESCAPE MECHANISM CHECKS\n")
cat("============================================\n\n")

# Clear this stage's own outputs and stamps before running (round 3; checkpoints kept)
clear_stage_outputs("02_robustness.R", c(
  "placebo_timing.csv",
  "placebo_permutation_draws.rds",
  "placebo_permutation.csv",
  "ar_confidence_sets.rds",
  "leave_one_out_state.csv",
  "leave_one_out_state_failures.csv",
  "robust_models.rds"))
# end clear stage outputs

# Load models from 01 if not in environment
if (!exists("all_models")) {
  check_stamp(file.path(OUT_DIR, "all_models.rds"))
  all_models <- readRDS(file.path(OUT_DIR, "all_models.rds"))
  # Provenance: must have been built from the current input data (C-014)
  if (!identical(attr(all_models, "data_md5"), DATA_MD5)) {
    stop(sprintf("all_models.rds provenance mismatch: built from '%s', current data '%s'. Rerun 01_analysis.R",
                 if (is.null(attr(all_models, "data_md5"))) "none (unstamped)" else attr(all_models, "data_md5"), DATA_MD5))
  }
}

robust_models <- list()

# =============================================================================
# CHECK 2: ALTERNATIVE ESCAPE MEASURES
# =============================================================================
cat("--- CHECK 2: ALTERNATIVE ESCAPE MEASURES ---\n")
cat("  (a) Continuous max_properties_crossed as treatment\n")
cat("  (b) log(1 + escaped area km2) [column escaped_intensive; includes zeros, NOT an intensive margin]\n")
cat("  (c) escaped area as a share of municipal area (needs muni_geometry.csv)\n\n")

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # (a) Continuous: max_properties_crossed
  robust_models[[paste0("alt_maxprop_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ max_properties_crossed | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("alt_maxprop_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ max_properties_crossed | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with max_properties_crossed
  robust_models[[paste0("alt_maxprop_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | max_properties_crossed ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })

  # (b) log(1 + escaped area km2). The column is named escaped_intensive upstream,
  # but it includes all zeros, so it is not an intensive margin (C-121).
  robust_models[[paste0("alt_log1p_escaped_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_intensive | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("alt_log1p_escaped_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_intensive | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })
}

# (c) Escaped area as a share of municipal area (C-121). Needs muni_geometry.csv
# (diagnostics/01_geometry.py on Roar: code_muni, area_km2 equal-area).
geo_file <- file.path(DIAG_DIR, "muni_geometry.csv")
if (!file.exists(geo_file)) {
  cat(sprintf("  (c) SKIPPED: %s not found (produced by diagnostics/01_geometry.py on Roar). Share-of-area models not run.\n", geo_file))
} else {
  muni_geo <- fread(geo_file)
  if (!all(c("code_muni", "area_km2") %in% names(muni_geo))) stop(sprintf("%s lacks code_muni / area_km2 columns", geo_file))
  muni_geo <- muni_geo[, .(code_muni = as.integer(code_muni), muni_area_km2 = as.numeric(area_km2))]
  if (anyNA(muni_geo$code_muni)) stop("muni_geometry.csv has NA municipality codes")
  if (anyDuplicated(muni_geo$code_muni)) stop("muni_geometry.csv has duplicate municipality codes")
  if (any(is.na(muni_geo$muni_area_km2) | muni_geo$muni_area_km2 <= 0)) stop("muni_geometry.csv: area_km2 missing or <= 0")
  sample_munis <- unique(merged_esc$code_muni)
  cat(sprintf("  (c) Sample munis found in geometry file: %d / %d (%.2f%%); unmatched munis drop from (c)\n",
              sum(sample_munis %in% muni_geo$code_muni), length(sample_munis),
              100 * mean(sample_munis %in% muni_geo$code_muni)))
  merged_esc[, escaped_share_area := NA_real_]
  merged_esc[muni_geo, escaped_share_area := escaped_area_km2 / i.muni_area_km2, on = "code_muni"]
  if (any(merged_esc$escaped_share_area > 1, na.rm = TRUE)) {
    cat(sprintf("  WARNING: %d rows with escaped area > municipal area\n", sum(merged_esc$escaped_share_area > 1, na.rm = TRUE)))
  }

  for (i in seq_along(count_dvs)) {
    dv_c <- count_dvs[i]
    dv_b <- binary_dvs[i]
    label <- sub("_count", "", dv_c)

    robust_models[[paste0("alt_share_count_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_c, "~ escaped_share_area | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })

    robust_models[[paste0("alt_share_binary_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_b, "~ escaped_share_area | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })

    robust_models[[paste0("alt_share_iv_count_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | escaped_share_area ~ vpd_max_q")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  IV error:", e$message, "\n"); NULL })
  }
  merged_esc[, escaped_share_area := NULL]
  rm(muni_geo)
}

cat("  Alternative measures done.\n")

# =============================================================================
# CHECK 3: CONTAINED-FIRE IV (rescaling check, NOT a placebo) (C-102)
# =============================================================================
# With one instrument, the contained-fire IV equals the reduced form divided by
# the contained-fire first stage (RF / pi_contained). It is significant whenever
# the reduced form is, so it cannot fail and is not a placebo. Reported only as
# a rescaling of the same reduced form. Placebos are in CHECK 3B.
cat("\n--- CHECK 3: CONTAINED-FIRE IV (rescaling of the same reduced form; NOT a placebo) ---\n")
cat("  IV: contained_area_km2 instrumented by vpd_max_q (= RF / pi_contained)\n\n")

# First stage for contained
robust_models[["contained_check_fs"]] <- tryCatch(
  feols(contained_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
  error = function(e) { cat("  FS error:", e$message, "\n"); NULL })

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # Naive OLS with contained only
  robust_models[[paste0("contained_check_naive_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ contained_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with contained instrumented by VPD
  robust_models[[paste0("contained_check_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | contained_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })

  robust_models[[paste0("contained_check_iv_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | contained_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  IV binary error:", e$message, "\n"); NULL })
}

cat("  Contained-fire rescaling check done (not a placebo).\n")

# =============================================================================
# CHECK 3B: PLACEBOS (C-102): P-a lead, P-b lagged-outcome timing;
#           P-c state-year permutation (an inference check, not a placebo)
# =============================================================================
cat("\n--- CHECK 3B: PLACEBOS (P-a lead VPD, P-b lagged outcome) AND P-c INFERENCE CHECK (state-year permutation) ---\n")

# Consecutive quarter index; (code_muni, year, quarter) is unique (asserted in master.R)
merged_esc[, t_index := year * 4L + quarter]

# P-a: VPD at t+1 of the same municipality (NA if t+1 is not in the sample)
merged_esc[, vpd_lead1 := NA_real_]
lead_src <- merged_esc[, .(code_muni, t_index = t_index - 1L, src_vpd = vpd_max_q)]
merged_esc[lead_src, vpd_lead1 := i.src_vpd, on = .(code_muni, t_index)]
rm(lead_src)
cat(sprintf("  P-a: rows with VPD lead available: %d / %d\n",
            sum(!is.na(merged_esc$vpd_lead1)), nrow(merged_esc)))

# P-b: outcome at t-1 of the same municipality (NA if t-1 is not in the sample),
# with VPD at t-1 as a control (round 2)
merged_esc[, vpd_lag1 := NA_real_]
lagv_src <- merged_esc[, .(code_muni, t_index = t_index + 1L, src_vpd = vpd_max_q)]
merged_esc[lagv_src, vpd_lag1 := i.src_vpd, on = .(code_muni, t_index)]
rm(lagv_src)
placebo_lag_dvs <- c(count_dvs, binary_dvs)
for (v in placebo_lag_dvs) {
  lag_col <- paste0(v, "_lag1")
  merged_esc[, (lag_col) := NA_real_]
  lag_src <- merged_esc[, .(code_muni, t_index = t_index + 1L, src_y = as.numeric(get(v)))]
  merged_esc[lag_src, (lag_col) := i.src_y, on = .(code_muni, t_index)]
}
rm(lag_src)

placebo_timing <- data.table(placebo = character(), dv = character(), form = character(),
                             coef_vpd_t = numeric(), p_vpd_t = numeric(),
                             coef_placebo = numeric(), p_placebo = numeric(),
                             n_obs = integer(), flag = character())

for (i in seq_along(count_dvs)) {
  label <- sub("_count", "", count_dvs[i])
  for (form in c("count", "binary")) {
    dv <- if (form == "count") count_dvs[i] else binary_dvs[i]

    # P-a: outcome_t ~ vpd_t + vpd_{t+1}. Fails if the lead is significant
    # with >= 50% of the contemporaneous magnitude (robustness plan R2).
    nm_a <- paste0("placebo_lead_", form, "_", label)
    robust_models[[nm_a]] <- tryCatch(
      feols(as.formula(paste(dv, "~ vpd_max_q + vpd_lead1 | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  P-a error:", e$message, "\n"); NULL })
    m <- robust_models[[nm_a]]
    if (!is.null(m)) {
      b0 <- coef(m)["vpd_max_q"]; b1 <- coef(m)["vpd_lead1"]
      p0 <- pvalue(m)["vpd_max_q"]; p1 <- pvalue(m)["vpd_lead1"]
      flag <- if (p1 < 0.05 && abs(b1) >= 0.5 * abs(b0)) "FAIL" else "pass"
      placebo_timing <- rbind(placebo_timing, data.table(
        placebo = "P-a lead VPD(t+1)", dv = label, form = form,
        coef_vpd_t = b0, p_vpd_t = p0, coef_placebo = b1, p_placebo = p1,
        n_obs = nobs(m), flag = flag))
    }

    # P-b: outcome_{t-1} ~ vpd_t + vpd_{t-1}. VPD at t cannot cause rescues at
    # t-1; the VPD(t-1) control removes the path through serially correlated VPD.
    nm_b <- paste0("placebo_lagdv_", form, "_", label)
    robust_models[[nm_b]] <- tryCatch(
      feols(as.formula(paste0(dv, "_lag1 ~ vpd_max_q + vpd_lag1 | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  P-b error:", e$message, "\n"); NULL })
    m <- robust_models[[nm_b]]
    if (!is.null(m)) {
      b1 <- coef(m)["vpd_max_q"]; p1 <- pvalue(m)["vpd_max_q"]
      flag <- if (p1 < 0.05) "FAIL" else "pass"
      placebo_timing <- rbind(placebo_timing, data.table(
        placebo = "P-b outcome(t-1) on VPD(t), VPD(t-1) control", dv = label, form = form,
        coef_vpd_t = NA_real_, p_vpd_t = NA_real_, coef_placebo = b1, p_placebo = p1,
        n_obs = nobs(m), flag = flag))
    }
  }
}
cat("  Timing placebos (P-a: FAIL if lead p < .05 and |lead| >= 50% of |VPD_t|; P-b: FAIL if p < .05):\n")
print(placebo_timing)
n_timing_expected <- 2L * 2L * length(count_dvs)
if (nrow(placebo_timing) < n_timing_expected) {
  cat(sprintf("  WARNING: only %d of %d timing-placebo fits succeeded (see errors above)\n",
              nrow(placebo_timing), n_timing_expected))
}
fwrite(placebo_timing, file.path(OUT_DIR, "placebo_timing.csv"))
stamp_output(file.path(OUT_DIR, "placebo_timing.csv"))

# P-c: INFERENCE CHECK (state-year permutation), not a placebo (round 2).
# Residualise VPD on municipality + year-quarter FE. Draw ONE permutation of
# the sample years per draw and apply it to every state and municipality: the
# 4-quarter block of residualised VPD from source year pi(y) is assigned to
# year y. Rows whose source (municipality, year, quarter) is not in the sample
# get NA and drop; nobs is logged per draw. Statistic: two-way clustered t of
# the reduced form (outcome on permuted residualised VPD); no IV statistic.
# p = (1 + #{|t*| >= |t_obs|}) / (1 + B).
# Expected cost on Roar: 1 multi-outcome fit per draw on ~290k rows, about
# 1-2 s per draw single-threaded, so B = 2000 takes about 0.5-1.2 h.
cat("  P-c: inference check (state-year permutation; one common year permutation for all states), RF t only\n")
perm_dvs <- c(count_dvs, binary_dvs)
perm_fml_rf <- as.formula(paste0("c(", paste(perm_dvs, collapse = ", "), ") ~ vpd_perm | code_muni + yq"))

merged_esc[, vpd_resid := as.numeric(demean(merged_esc$vpd_max_q, merged_esc[, .(code_muni, yq)]))]
perm_lookup <- merged_esc[, .(code_muni, src_year = year, quarter, src_vpd = vpd_resid)]

# Observed statistics (unpermuted residualised VPD; equals the VPD reduced form by FWL)
merged_esc[, vpd_perm := vpd_resid]
obs_rf <- coeftable(feols(perm_fml_rf, data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"))
stopifnot(nrow(obs_rf) == length(perm_dvs))
t_obs_rf <- setNames(obs_rf[["t value"]], obs_rf$lhs)[perm_dvs]

perm_years <- sort(unique(merged_esc$year))
cat(sprintf("  P-c: B = %d, years permuted: %d (%d-%d)\n", N_PERM, length(perm_years), min(perm_years), max(perm_years)))
if (length(perm_years) < 2) stop("P-c: fewer than 2 sample years; year permutation impossible")

perm_t_rf <- matrix(NA_real_, nrow = N_PERM, ncol = length(perm_dvs), dimnames = list(NULL, perm_dvs))
perm_nobs <- rep(NA_integer_, N_PERM)
perm_fail_msgs <- character(0)

set.seed(123)
# Checkpoint (N9): resume after the last saved block of CKPT_EVERY draws
pc_cfg <- list(code = code_md5_of("02_robustness.R"), B = as.integer(N_PERM), seed = 123L, dvs = perm_dvs, years = perm_years, n = nrow(merged_esc))
pc_b_done <- 0L
pc_ck <- ckpt_load("pc_permutation", pc_cfg)
if (!is.null(pc_ck)) {
  perm_t_rf <- pc_ck$perm_t_rf; perm_nobs <- pc_ck$perm_nobs; perm_fail_msgs <- pc_ck$perm_fail_msgs
  pc_b_done <- pc_ck$b_done
}
for (b in seq_len(N_PERM)) {
  if (b <= pc_b_done) next
  # One year permutation, common to all states
  perm_map <- data.table(year = perm_years, src_year = sample(perm_years))
  merged_esc[, src_year := NA_integer_]
  merged_esc[perm_map, src_year := i.src_year, on = .(year)]
  merged_esc[, vpd_perm := NA_real_]
  merged_esc[perm_lookup, vpd_perm := i.src_vpd, on = .(code_muni, src_year, quarter)]

  tryCatch({
    fit_rf <- feols(perm_fml_rf, data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons")
    ct_rf <- coeftable(fit_rf)
    perm_t_rf[b, ] <- setNames(ct_rf[["t value"]], ct_rf$lhs)[perm_dvs]
    perm_nobs[b] <- as.integer(nobs(fit_rf[[1]]))
  }, error = function(e) {
    perm_fail_msgs <<- c(perm_fail_msgs, conditionMessage(e))
  })
  if (b %% 250 == 0) cat(sprintf("    permutation %d / %d\n", b, N_PERM))
  if (b %% CKPT_EVERY == 0 || b == N_PERM) {
    ckpt_save("pc_permutation", pc_cfg,
              list(perm_t_rf = perm_t_rf, perm_nobs = perm_nobs, perm_fail_msgs = perm_fail_msgs, b_done = b),
              sprintf("draw %d / %d", b, N_PERM))
  }
}
merged_esc[, c("src_year", "vpd_perm") := NULL]
cat(sprintf("  P-c nobs per draw: min %s, median %s, max %s (sample rows %d)\n",
            min(perm_nobs, na.rm = TRUE), stats::median(perm_nobs, na.rm = TRUE), max(perm_nobs, na.rm = TRUE), nrow(merged_esc)))

perm_summary <- data.table(dv = character(), statistic = character(), t_obs = numeric(),
                           n_valid = integer(), n_perm = integer(), p_perm = numeric())
for (v in perm_dvs) {
  tt <- perm_t_rf[, v]
  t0 <- t_obs_rf[[v]]
  ok <- !is.na(tt)
  perm_summary <- rbind(perm_summary, data.table(
    dv = v, statistic = "rf", t_obs = t0, n_valid = sum(ok), n_perm = N_PERM,
    p_perm = (1 + sum(abs(tt[ok]) >= abs(t0))) / (1 + sum(ok))))
}
cat("  P-c inference check (state-year permutation) p-values (two-sided, studentised RF):\n")
print(perm_summary)
if (length(perm_fail_msgs) > 0) {
  cat(sprintf("  Permutation fit failures: %d\n", length(perm_fail_msgs)))
  print(table(perm_fail_msgs))
}
saveRDS(list(t_rf = perm_t_rf, t_obs_rf = t_obs_rf, nobs = perm_nobs,
             fail_messages = perm_fail_msgs, seed = 123L),
        file.path(OUT_DIR, "placebo_permutation_draws.rds"))
stamp_output(file.path(OUT_DIR, "placebo_permutation_draws.rds"))
fwrite(perm_summary, file.path(OUT_DIR, "placebo_permutation.csv"))
stamp_output(file.path(OUT_DIR, "placebo_permutation.csv"))
if (min(perm_summary$n_valid) < 0.95 * N_PERM) {
  stop(sprintf("P-c permutation: only %d / %d valid draws (< 95%%)", min(perm_summary$n_valid), N_PERM))
}
merged_esc[, c("t_index", "vpd_lead1", "vpd_lag1", "vpd_resid", paste0(placebo_lag_dvs, "_lag1")) := NULL]
rm(perm_lookup)
cat("  Placebos done.\n")

# =============================================================================
# CHECK 4: EXCLUDING HIGH-UNCOVERED MUNICIPALITIES
# =============================================================================
cat("\n--- CHECK 4: EXCLUDING HIGH-UNCOVERED MUNICIPALITIES ---\n")

# Compute municipality-level uncovered share of fire area (across all quarters):
# ratio of sums, sum(uncovered) / sum(total), so large-fire quarters weigh more (C-012)
muni_uncovered <- merged_esc[total_fire_area_km2 > 0,
                              .(uncov_share = sum(uncovered_area_km2) / sum(total_fire_area_km2)),
                              by = code_muni]

# Thresholds: drop munis where >50% and >25% of fire area is uncovered
for (thresh in c(0.50, 0.25)) {
  keep_munis <- muni_uncovered[uncov_share <= thresh, code_muni]
  # Also keep munis with no fire (they have no uncovered problem)
  no_fire_munis <- merged_esc[!code_muni %in% muni_uncovered$code_muni, unique(code_muni)]
  keep_munis <- c(keep_munis, no_fire_munis)
  sub_dt <- merged_esc[code_muni %in% keep_munis]
  pct_label <- sprintf("%d", as.integer(thresh * 100))

  cat(sprintf("  Threshold %s%%: keeping %d / %d munis (%d rows)\n",
              pct_label, uniqueN(sub_dt$code_muni),
              uniqueN(merged_esc$code_muni), nrow(sub_dt)))

  for (i in seq_along(count_dvs)) {
    dv_c <- count_dvs[i]
    dv_b <- binary_dvs[i]
    label <- sub("_count", "", dv_c)

    robust_models[[paste0("excl_uncov", pct_label, "_iv_count_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
            data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })

    robust_models[[paste0("excl_uncov", pct_label, "_iv_binary_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
            data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })
  }
}
rm(muni_uncovered, sub_dt)
cat("  Uncovered exclusion done.\n")

# =============================================================================
# CHECK 4B: RESTRICT TO CAR-COVERED MUNICIPALITIES (pre-determined coverage) (C-117)
# =============================================================================
# Coverage = share of municipal area under any CAR polygon (CAR area / muni
# area), fixed in time and not built from realised fire, from
# car_coverage_by_muni.csv (diagnostics/02_car_coverage.py on Roar). Keeps
# municipalities with car_cov_share >= threshold; NA coverage (no CAR on disk
# for the state) or a municipality missing from the file is not covered and is
# excluded. Reduced form and total-fire IV on each restricted sample (round 2).
cat("\n--- CHECK 4B: CAR-COVERED MUNICIPALITIES (coverage threshold grid) ---\n")
cov_file <- file.path(DIAG_DIR, "car_coverage_by_muni.csv")
if (!file.exists(cov_file)) {
  cat(sprintf("  SKIPPED: %s not found (produced by diagnostics/02_car_coverage.py on Roar). CAR-coverage check not run.\n", cov_file))
} else {
  car_cov <- fread(cov_file)
  if (!all(c("code_muni", "car_cov_share") %in% names(car_cov))) {
    stop(sprintf("%s lacks code_muni / car_cov_share columns", cov_file))
  }
  car_cov <- car_cov[, .(code_muni = as.integer(code_muni), car_cov_share = as.numeric(car_cov_share))]
  if (anyNA(car_cov$code_muni)) stop("car_coverage_by_muni.csv has NA municipality codes")
  if (anyDuplicated(car_cov$code_muni)) stop("car_coverage_by_muni.csv has duplicate municipality codes")
  if (any(car_cov$car_cov_share < 0 | car_cov$car_cov_share > 1, na.rm = TRUE)) {
    stop("car_coverage_by_muni.csv: car_cov_share outside [0, 1]")
  }
  sample_munis <- unique(merged_esc$code_muni)
  cat(sprintf("  Sample munis found in coverage file: %d / %d (%.2f%%)\n",
              sum(sample_munis %in% car_cov$code_muni), length(sample_munis),
              100 * mean(sample_munis %in% car_cov$code_muni)))
  cat(sprintf("  Sample munis with NA coverage (no CAR on disk): %d\n",
              sum(sample_munis %in% car_cov[is.na(car_cov_share), code_muni])))

  for (thresh in c(0.25, 0.50, 0.75)) {
    keep_munis <- car_cov[!is.na(car_cov_share) & car_cov_share >= thresh, code_muni]
    sub_dt <- merged_esc[code_muni %in% keep_munis]
    pct_label <- sprintf("%d", as.integer(round(thresh * 100)))
    cat(sprintf("  Coverage >= %s%%: keeping %d / %d munis (%d rows)\n",
                pct_label, uniqueN(sub_dt$code_muni), length(sample_munis), nrow(sub_dt)))
    if (nrow(sub_dt) == 0) {
      cat(sprintf("  WARNING: no municipalities with coverage >= %s%%; models not run\n", pct_label))
      next
    }
    for (i in seq_along(count_dvs)) {
      dv_c <- count_dvs[i]
      dv_b <- binary_dvs[i]
      label <- sub("_count", "", dv_c)

      for (form in c("count", "binary")) {
        dv <- if (form == "count") dv_c else dv_b
        robust_models[[paste0("car_cov", pct_label, "_rf_", form, "_", label)]] <- tryCatch(
          feols(as.formula(paste(dv, "~ vpd_max_q | code_muni + yq")),
                data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
          error = function(e) { cat("  RF error:", e$message, "\n"); NULL })

        robust_models[[paste0("car_cov", pct_label, "_ivtot_", form, "_", label)]] <- tryCatch(
          feols(as.formula(paste(dv, "~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q")),
                data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
          error = function(e) { cat("  IV error:", e$message, "\n"); NULL })
      }
    }
  }
  rm(car_cov, sub_dt)
  cat("  CAR-coverage check done.\n")
}

# =============================================================================
# CHECK 5: STATE-QUARTER LEAVE-ONE-OUT CONTROL (not a spatial lag) (C-116)
# =============================================================================
# Mean escaped area of the OTHER municipalities in the same state and quarter,
# entered as an (uninstrumented) control. Not a spatial lag: it ignores
# contiguity and is close to a state x quarter shock. Contiguity is in CHECK 5B.
cat("\n--- CHECK 5: STATE-QUARTER LEAVE-ONE-OUT CONTROL (mean of other munis in state-quarter; not spatial) ---\n")

# Compute state-quarter average escaped fire EXCLUDING the focal municipality
merged_esc[, stateq_loo_escaped := {
  state_sum <- sum(escaped_area_km2)
  state_n <- .N
  # if/else (not ifelse): the test is scalar, so ifelse would return only the
  # first municipality's value, recycled across the group (G-001)
  if (state_n > 1) (state_sum - escaped_area_km2) / (state_n - 1) else 0
}, by = .(state_code, yq)]

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # Include the state-quarter leave-one-out mean as an additional control
  robust_models[[paste0("stateq_loo_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_area_km2 + stateq_loo_escaped | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("stateq_loo_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_area_km2 + stateq_loo_escaped | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with the state-quarter leave-one-out control
  robust_models[[paste0("stateq_loo_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ stateq_loo_escaped | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })
}

cat("  State-quarter leave-one-out control done (a state-quarter control, not a spatial lag).\n")

# =============================================================================
# CHECK 5B: CONTIGUITY NEIGHBOUR VPD (SLX reduced form) (C-116)
# =============================================================================
# Reduced form with own VPD and the mean VPD of queen-contiguous neighbours in
# the same quarter (row-standardised over neighbours present in the sample).
# Municipalities with no neighbour in the sample get NA and drop from these
# models. Needs muni_adjacency.csv from the Roar diagnostics job
# (diagnostics/01_geometry.py: code_muni_a, code_muni_b, each pair once, a < b).
cat("\n--- CHECK 5B: CONTIGUITY NEIGHBOUR VPD (SLX) ---\n")
adj_file <- file.path(DIAG_DIR, "muni_adjacency.csv")
if (!file.exists(adj_file)) {
  cat(sprintf("  SKIPPED: %s not found (produced by diagnostics/01_geometry.py on Roar). SLX models not run.\n", adj_file))
} else {
  adj <- fread(adj_file)
  if (!all(c("code_muni_a", "code_muni_b") %in% names(adj))) {
    stop(sprintf("%s lacks code_muni_a / code_muni_b columns", adj_file))
  }
  adj[, code_muni_a := as.integer(code_muni_a)]
  adj[, code_muni_b := as.integer(code_muni_b)]
  if (anyNA(adj$code_muni_a) || anyNA(adj$code_muni_b)) stop("muni_adjacency.csv has NA municipality codes")
  if (any(adj$code_muni_a >= adj$code_muni_b)) stop("muni_adjacency.csv: expected each pair once with code_muni_a < code_muni_b")
  if (anyDuplicated(adj, by = c("code_muni_a", "code_muni_b"))) stop("muni_adjacency.csv has duplicate pairs")

  sample_munis <- unique(merged_esc$code_muni)
  adj_munis <- unique(c(adj$code_muni_a, adj$code_muni_b))
  cat(sprintf("  Adjacency file: %d pairs, %d munis\n", nrow(adj), length(adj_munis)))
  cat(sprintf("  Sample munis found in adjacency file: %d / %d (%.2f%%)\n",
              sum(sample_munis %in% adj_munis), length(sample_munis),
              100 * mean(sample_munis %in% adj_munis)))

  # Both directions: (focal, neighbour)
  edges <- rbind(adj[, .(code_muni = code_muni_a, nbr = code_muni_b)],
                 adj[, .(code_muni = code_muni_b, nbr = code_muni_a)])
  edges <- edges[code_muni %in% sample_munis & nbr %in% sample_munis]
  nbr_vpd <- merge(edges, merged_esc[, .(nbr = code_muni, yq, vpd_nbr = vpd_max_q)],
                   by = "nbr", allow.cartesian = TRUE)
  nbr_vpd <- nbr_vpd[, .(nbr_vpd_max_q = mean(vpd_nbr), n_nbr = .N), by = .(code_muni, yq)]
  merged_esc[, nbr_vpd_max_q := NA_real_]
  merged_esc[nbr_vpd, nbr_vpd_max_q := i.nbr_vpd_max_q, on = .(code_muni, yq)]
  n_iso <- length(setdiff(sample_munis, unique(edges$code_muni)))
  cat(sprintf("  Munis with no neighbour in the sample (dropped from SLX): %d\n", n_iso))
  cat(sprintf("  Rows with neighbour VPD: %d / %d\n", sum(!is.na(merged_esc$nbr_vpd_max_q)), nrow(merged_esc)))

  for (i in seq_along(count_dvs)) {
    label <- sub("_count", "", count_dvs[i])
    for (form in c("count", "binary")) {
      dv <- if (form == "count") count_dvs[i] else binary_dvs[i]
      robust_models[[paste0("slx_rf_", form, "_", label)]] <- tryCatch(
        feols(as.formula(paste(dv, "~ vpd_max_q + nbr_vpd_max_q | code_muni + yq")),
              data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) { cat("  SLX error:", e$message, "\n"); NULL })
    }
  }
  slx_print <- robust_models[grep("^slx_rf_", names(robust_models))]
  slx_print <- slx_print[!sapply(slx_print, is.null)]
  if (length(slx_print) > 0) print(etable(slx_print, se.below = TRUE))
  if (length(slx_print) < 2L * length(count_dvs)) {
    cat(sprintf("  WARNING: %d of %d SLX models failed\n", 2L * length(count_dvs) - length(slx_print), 2L * length(count_dvs)))
  }
  merged_esc[, nbr_vpd_max_q := NULL]
  rm(adj, edges, nbr_vpd)
  cat("  SLX done.\n")
}

# =============================================================================
# CHECK 6: SEASONALITY (quarter-specific effects)
# =============================================================================
cat("\n--- CHECK 6: SEASONALITY ---\n")

# Create quarter indicators
merged_esc[, q1 := as.integer(quarter == 1)]
merged_esc[, q2 := as.integer(quarter == 2)]
merged_esc[, q3 := as.integer(quarter == 3)]
merged_esc[, q4 := as.integer(quarter == 4)]

# Interactions: escaped_area_km2 * quarter
merged_esc[, esc_q1 := escaped_area_km2 * q1]
merged_esc[, esc_q2 := escaped_area_km2 * q2]
merged_esc[, esc_q3 := escaped_area_km2 * q3]
merged_esc[, esc_q4 := escaped_area_km2 * q4]

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  robust_models[[paste0("season_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ esc_q1 + esc_q2 + esc_q3 + esc_q4 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("season_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ esc_q1 + esc_q2 + esc_q3 + esc_q4 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })
}

cat("  Seasonality done.\n")

# Clean up interaction columns
merged_esc[, c("q1","q2","q3","q4","esc_q1","esc_q2","esc_q3","esc_q4") := NULL]

# =============================================================================
# CHECK 9: STATE x YEAR-QUARTER FE (appendix / diagnostic only, not headline) (C-103)
# =============================================================================
# Reduced form and total-fire IV with municipality + state^year-quarter FE,
# against the baseline municipality + year-quarter FE. Absorbs state-level
# seasonality in VPD. Appendix check only.
cat("\n--- CHECK 9: STATE x YEAR-QUARTER FE (appendix only) ---\n")

for (i in seq_along(count_dvs)) {
  label <- sub("_count", "", count_dvs[i])
  for (form in c("count", "binary")) {
    dv <- if (form == "count") count_dvs[i] else binary_dvs[i]

    # Baseline reduced form (municipality + year-quarter FE)
    robust_models[[paste0("ufyq_rf_base_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ vpd_max_q | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  RF base error:", e$message, "\n"); NULL })

    # Reduced form, municipality + state^year-quarter FE
    robust_models[[paste0("ufyq_rf_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ vpd_max_q | code_muni + state_code^yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  RF uf^yq error:", e$message, "\n"); NULL })

    # Total-fire IV (total_fire_area_km2 instrumented by VPD), municipality +
    # state^year-quarter FE; the baseline is iv_total_<form>_<label> in all_models (01)
    robust_models[[paste0("ufyq_ivtot_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ 1 | code_muni + state_code^yq | total_fire_area_km2 ~ vpd_max_q")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  IV uf^yq error:", e$message, "\n"); NULL })
  }
}
ufyq_print <- robust_models[grep("^ufyq_", names(robust_models))]
ufyq_print <- ufyq_print[!sapply(ufyq_print, is.null)]
if (length(ufyq_print) > 0) {
  cat("  State x year-quarter FE (appendix):\n")
  print(etable(ufyq_print, se.below = TRUE))
}
if (length(ufyq_print) < 3L * 2L * length(count_dvs)) {
  cat(sprintf("  WARNING: %d of %d uf^yq models failed (see errors above)\n",
              3L * 2L * length(count_dvs) - length(ufyq_print), 3L * 2L * length(count_dvs)))
}
cat("  uf^yq FE check done.\n")

# =============================================================================
# CHECK 10: START-YEAR SENSITIVITY (2014 / 2016 / 2019) (C-107)
# =============================================================================
# The CAR snapshot is from 2026; later start years reduce the gap between the
# fire and the property boundaries used to classify it. Same RF and total-fire
# IV as the baseline (start year = first sample year), re-estimated on year >= start.
cat("\n--- CHECK 10: START-YEAR SENSITIVITY (2014 / 2016 / 2019) ---\n")

for (start_yr in c(2014L, 2016L, 2019L)) {
  sub_dt <- merged_esc[year >= start_yr]
  cat(sprintf("  Start %d: %d rows, %d munis, years %d-%d\n", start_yr, nrow(sub_dt),
              uniqueN(sub_dt$code_muni), min(sub_dt$year), max(sub_dt$year)))
  if (nrow(sub_dt) == 0) stop(sprintf("Start-year sensitivity: no rows with year >= %d", start_yr))

  for (i in seq_along(count_dvs)) {
    label <- sub("_count", "", count_dvs[i])
    for (form in c("count", "binary")) {
      dv <- if (form == "count") count_dvs[i] else binary_dvs[i]

      robust_models[[paste0("start", start_yr, "_rf_", form, "_", label)]] <- tryCatch(
        feols(as.formula(paste(dv, "~ vpd_max_q | code_muni + yq")),
              data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) { cat("  RF error:", e$message, "\n"); NULL })

      robust_models[[paste0("start", start_yr, "_ivtot_", form, "_", label)]] <- tryCatch(
        feols(as.formula(paste(dv, "~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q")),
              data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) { cat("  IV error:", e$message, "\n"); NULL })
    }
  }
}
rm(sub_dt)
start_print <- robust_models[grep("^start[0-9]{4}_(rf|ivtot)_count_", names(robust_models))]
start_print <- start_print[!sapply(start_print, is.null)]
if (length(start_print) > 0) {
  cat("  Start-year sensitivity (count outcomes):\n")
  print(etable(start_print, se.below = TRUE))
}
n_start_expected <- 3L * 2L * 2L * length(count_dvs)
n_start_ok <- sum(!sapply(robust_models[grep("^start[0-9]{4}_", names(robust_models))], is.null))
if (n_start_ok < n_start_expected) {
  cat(sprintf("  WARNING: %d of %d start-year models failed (see errors above)\n",
              n_start_expected - n_start_ok, n_start_expected))
}
cat("  Start-year sensitivity done.\n")

# =============================================================================
# CHECK 11: LAGGED EXPOSURE (lag 1 and lag 2 quarters), TF and UE (C-109)
# =============================================================================
# Outcome at t on exposure at t-k (k = 1, 2), one model per lag: reduced form
# on VPD(t-k) and total-fire IV with total fire area(t-k) instrumented by
# VPD(t-k). Plus a joint reduced form with VPD(t), VPD(t-1), VPD(t-2) (rows
# with both lags). Lags are taken within municipality from quarter t-k; NA
# (row dropped) when t-k is not in the sample.
cat("\n--- CHECK 11: LAGGED EXPOSURE (lag 1, lag 2) ---\n")

merged_esc[, t_index := year * 4L + quarter]
for (k in 1:2) {
  for (v in c("vpd_max_q", "total_fire_area_km2")) {
    lag_col <- paste0(v, "_lag", k)
    merged_esc[, (lag_col) := NA_real_]
    lag_src <- merged_esc[, .(code_muni, t_index = t_index + k, src_x = as.numeric(get(v)))]
    merged_esc[lag_src, (lag_col) := i.src_x, on = .(code_muni, t_index)]
  }
  cat(sprintf("  Lag %d: rows with lagged exposure: %d / %d\n", k,
              sum(!is.na(merged_esc[[paste0("vpd_max_q_lag", k)]])), nrow(merged_esc)))
}
rm(lag_src)

for (k in 1:2) {
  vpd_k <- paste0("vpd_max_q_lag", k)
  tot_k <- paste0("total_fire_area_km2_lag", k)
  for (i in seq_along(count_dvs)) {
    label <- sub("_count", "", count_dvs[i])
    for (form in c("count", "binary")) {
      dv <- if (form == "count") count_dvs[i] else binary_dvs[i]

      robust_models[[paste0("lag", k, "_rf_", form, "_", label)]] <- tryCatch(
        feols(as.formula(paste(dv, "~", vpd_k, "| code_muni + yq")),
              data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) { cat("  RF lag error:", e$message, "\n"); NULL })

      robust_models[[paste0("lag", k, "_ivtot_", form, "_", label)]] <- tryCatch(
        feols(as.formula(paste(dv, "~ 1 | code_muni + yq |", tot_k, "~", vpd_k)),
              data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) { cat("  IV lag error:", e$message, "\n"); NULL })
    }
  }
}
# Joint reduced form: VPD(t), VPD(t-1), VPD(t-2)
for (i in seq_along(count_dvs)) {
  label <- sub("_count", "", count_dvs[i])
  for (form in c("count", "binary")) {
    dv <- if (form == "count") count_dvs[i] else binary_dvs[i]
    robust_models[[paste0("lagj_rf_", form, "_", label)]] <- tryCatch(
      feols(as.formula(paste(dv, "~ vpd_max_q + vpd_max_q_lag1 + vpd_max_q_lag2 | code_muni + yq")),
            data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) { cat("  joint RF lag error:", e$message, "\n"); NULL })
  }
}
merged_esc[, c("t_index", "vpd_max_q_lag1", "vpd_max_q_lag2",
               "total_fire_area_km2_lag1", "total_fire_area_km2_lag2") := NULL]
lag_print <- robust_models[grep("^lag([12]_(rf|ivtot)|j_rf)_count_", names(robust_models))]
lag_print <- lag_print[!sapply(lag_print, is.null)]
if (length(lag_print) > 0) {
  cat("  Lagged exposure (count outcomes, TF and UE):\n")
  print(etable(lag_print, se.below = TRUE))
}
n_lag_expected <- 2L * 2L * 2L * length(count_dvs) + 2L * length(count_dvs)
n_lag_ok <- sum(!sapply(robust_models[grep("^lag([12]|j)_", names(robust_models))], is.null))
if (n_lag_ok < n_lag_expected) {
  cat(sprintf("  WARNING: %d of %d lagged-exposure models failed (see errors above)\n",
              n_lag_expected - n_lag_ok, n_lag_expected))
}
cat("  Lagged exposure done.\n")

# =============================================================================
# CHECK 7: ANDERSON-RUBIN CONFIDENCE SETS
# =============================================================================
cat("\n--- CHECK 7: ANDERSON-RUBIN CONFIDENCE SETS ---\n")

ar_results <- list()

# Grid: beta_hat +/- 20|beta_hat| with 801 points (same spacing as the former
# +/- 5|beta_hat|, 200 points). The set shape is flagged (C-004):
#   unbounded  - AR p-value as |beta0| -> Inf (equal to the first-stage test of
#                vpd_max_q, same FE and clustering) exceeds .05. Then BOTH tails
#                beyond the grid are accepted, so the bounds are (-Inf, Inf) and
#                the set is the real line minus the excluded (rejected) gap. The
#                gap is reported as the hull of rejected grid points; "gap extends
#                beyond grid" when a grid edge is rejected (the true gap end lies
#                outside the grid). Off-grid tails count as components.
#   truncated  - accepted at a grid edge although the first stage rejects
#   disjoint   - the accepted set has more than one component
#   empty      - no accepted grid point (bounded case)
# The full grid and p-values are saved with each set.
# Grid edges (round 3): an NA p-value (failed fit) at an edge is not treated as
# rejected; the nearest non-NA grid point stands in for the edge (logged).
ar_set_summary <- function(grid, pvals, p_limit) {
  acc <- !is.na(pvals) & pvals > 0.05
  rej <- !is.na(pvals) & pvals <= 0.05
  n_on <- sum(rle(acc)$values)
  unbounded <- !is.na(p_limit) && p_limit > 0.05
  ok_idx <- which(!is.na(pvals))
  if (length(ok_idx) == 0) {
    cat("    AR grid: every p-value is NA (all grid fits failed); set shape not determined\n")
    return(list(ci_low = NA_real_, ci_high = NA_real_, n_components = NA_integer_, gap_low = NA_real_, gap_high = NA_real_,
                gap_beyond_grid_low = NA, gap_beyond_grid_high = NA, n_gap_pieces = 0L,
                shape = "not determined: all grid fits failed (NA)"))
  }
  i_lo <- min(ok_idx); i_hi <- max(ok_idx)
  if (i_lo > 1L) cat(sprintf("    AR grid: %d NA p-value(s) at the lower edge; nearest non-NA point %.6g (index %d) used as the edge\n",
                             i_lo - 1L, grid[i_lo], i_lo))
  if (i_hi < length(pvals)) cat(sprintf("    AR grid: %d NA p-value(s) at the upper edge; nearest non-NA point %.6g (index %d) used as the edge\n",
                                        length(pvals) - i_hi, grid[i_hi], i_hi))
  acc_lo <- acc[i_lo]; acc_hi <- acc[i_hi]
  out <- list(ci_low = NA_real_, ci_high = NA_real_, n_components = n_on,
              gap_low = NA_real_, gap_high = NA_real_,
              gap_beyond_grid_low = NA, gap_beyond_grid_high = NA, n_gap_pieces = 0L)
  shape <- character(0)
  if (unbounded) {
    out$ci_low <- -Inf
    out$ci_high <- Inf
    # Off-grid tails: separate components when the adjacent grid edge is not accepted
    out$n_components <- n_on + as.integer(!acc_lo) + as.integer(!acc_hi)
    shape <- c(shape, "unbounded")
    if (out$n_components > 1) shape <- c(shape, sprintf("disjoint (%d components)", out$n_components))
    if (any(rej)) {
      out$gap_low  <- min(grid[rej])
      out$gap_high <- max(grid[rej])
      out$gap_beyond_grid_low  <- !acc_lo
      out$gap_beyond_grid_high <- !acc_hi
      out$n_gap_pieces <- sum(rle(rej)$values)
      shape <- c(shape, sprintf("excluded gap [%.6g, %.6g]", out$gap_low, out$gap_high))
      if (out$n_gap_pieces > 1) shape <- c(shape, sprintf("gap has %d pieces on grid (hull shown)", out$n_gap_pieces))
      side <- if (out$gap_beyond_grid_low && out$gap_beyond_grid_high) "both sides"
              else if (out$gap_beyond_grid_low) "below" else if (out$gap_beyond_grid_high) "above" else ""
      if (side != "") shape <- c(shape, sprintf("gap extends beyond grid (%s)", side))
    } else {
      shape <- c(shape, "no rejected grid point (entire line on grid)")
    }
  } else {
    if (!any(acc)) {
      shape <- c(shape, "empty on grid")
    } else {
      out$ci_low  <- min(grid[acc])
      out$ci_high <- max(grid[acc])
      if (acc_lo || acc_hi) shape <- c(shape, "truncated at grid edge")
    }
    if (n_on > 1) shape <- c(shape, sprintf("disjoint (%d components)", n_on))
  }
  if (length(shape) == 0) shape <- "bounded"
  out$shape <- paste(shape, collapse = "; ")
  out
}
fs_ar_limit <- tryCatch(
  feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
  error = function(e) { cat("  AR limit (first stage) error:", e$message, "\n"); NULL })
p_limit <- if (is.null(fs_ar_limit)) NA_real_ else unname(pvalue(fs_ar_limit)["vpd_max_q"])
cat(sprintf("  AR p-value limit as |beta0| -> Inf (first-stage test): %.4f\n", p_limit))

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # Reduced-form and first-stage coefficients for AR test
  # AR statistic: test H0: beta = beta0 by running reduced form
  # outcome - beta0 * endogenous ~ instrument | FE
  # Then F-test on instrument = AR statistic

  iv_mod <- all_models[[paste0("iv_count_", label)]]
  if (!is.null(iv_mod)) {
    beta_hat <- coef(iv_mod)["fit_escaped_area_km2"]

    # Grid search for AR confidence set
    grid <- seq(beta_hat - 20*abs(beta_hat), beta_hat + 20*abs(beta_hat), length.out = 801)
    if (abs(beta_hat) < 1e-8) grid <- seq(-0.04, 0.04, length.out = 801)

    ar_pvals <- numeric(length(grid))
    for (g in seq_along(grid)) {
      merged_esc[, ar_y := get(dv_c) - grid[g] * escaped_area_km2]
      ar_mod <- tryCatch(
        feols(ar_y ~ vpd_max_q | code_muni + yq,
              data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) NULL)
      if (!is.null(ar_mod)) {
        ar_pvals[g] <- pvalue(ar_mod)["vpd_max_q"]
      } else {
        ar_pvals[g] <- NA
      }
    }
    merged_esc[, ar_y := NULL]

    # AR 95% set: grid values where p > 0.05, with shape flags
    sm <- ar_set_summary(grid, ar_pvals, p_limit)
    cat(sprintf("  %s count AR 95%% set: [%.6f, %.6f], shape: %s (point est: %.6f; %d NA grid fits)\n",
                toupper(label), sm$ci_low, sm$ci_high, sm$shape, beta_hat, sum(is.na(ar_pvals))))
    ar_results[[paste0("ar_count_", label)]] <- c(
      list(point = beta_hat, p_limit = p_limit, n_na = sum(is.na(ar_pvals)), grid = grid, pvals = ar_pvals), sm)
  }

  iv_mod_b <- all_models[[paste0("iv_binary_", label)]]
  if (!is.null(iv_mod_b)) {
    beta_hat_b <- coef(iv_mod_b)["fit_escaped_area_km2"]
    grid_b <- seq(beta_hat_b - 20*abs(beta_hat_b), beta_hat_b + 20*abs(beta_hat_b), length.out = 801)
    if (abs(beta_hat_b) < 1e-8) grid_b <- seq(-0.004, 0.004, length.out = 801)

    ar_pvals_b <- numeric(length(grid_b))
    for (g in seq_along(grid_b)) {
      merged_esc[, ar_y := get(dv_b) - grid_b[g] * escaped_area_km2]
      ar_mod <- tryCatch(
        feols(ar_y ~ vpd_max_q | code_muni + yq,
              data = merged_esc, cluster = ~code_muni + yq, fixef.rm = "singletons"),
        error = function(e) NULL)
      if (!is.null(ar_mod)) {
        ar_pvals_b[g] <- pvalue(ar_mod)["vpd_max_q"]
      } else {
        ar_pvals_b[g] <- NA
      }
    }
    merged_esc[, ar_y := NULL]

    sm_b <- ar_set_summary(grid_b, ar_pvals_b, p_limit)
    cat(sprintf("  %s binary AR 95%% set: [%.6f, %.6f], shape: %s (point est: %.6f; %d NA grid fits)\n",
                toupper(label), sm_b$ci_low, sm_b$ci_high, sm_b$shape, beta_hat_b, sum(is.na(ar_pvals_b))))
    ar_results[[paste0("ar_binary_", label)]] <- c(
      list(point = beta_hat_b, p_limit = p_limit, n_na = sum(is.na(ar_pvals_b)), grid = grid_b, pvals = ar_pvals_b), sm_b)
  }
}

saveRDS(ar_results, file.path(OUT_DIR, "ar_confidence_sets.rds"))
stamp_output(file.path(OUT_DIR, "ar_confidence_sets.rds"))
cat("  Anderson-Rubin done.\n")

# =============================================================================
# CHECK 8: LEAVE-ONE-OUT BY STATE (influence check, not a test of identification)
# =============================================================================
cat("\n--- CHECK 8: LEAVE-ONE-STATE-OUT (influence check, not a test of identification) ---\n")

states <- sort(unique(merged_esc$state_code))
loo_results <- data.table(
  state_dropped = integer(),
  dv = character(),
  spec = character(),
  coef_escaped = numeric(),
  se_escaped = numeric(),
  pval_escaped = numeric(),
  n_obs = integer()
)
# Failed LOO fits are recorded, not dropped silently (C-003)
loo_failures <- data.table(state_dropped = integer(), dv = character(),
                           spec = character(), error = character())

for (st in states) {
  sub_dt <- merged_esc[state_code != st]

  for (i in seq_along(count_dvs)) {
    dv_c <- count_dvs[i]
    dv_b <- binary_dvs[i]
    label <- sub("_count", "", dv_c)

    # IV count
    mod_c <- tryCatch(
      feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
            data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) {
        loo_failures <<- rbind(loo_failures, data.table(
          state_dropped = st, dv = label, spec = "iv_count", error = conditionMessage(e)))
        NULL
      })

    if (!is.null(mod_c)) {
      loo_results <- rbind(loo_results, data.table(
        state_dropped = st, dv = label, spec = "iv_count",
        coef_escaped = coef(mod_c)["fit_escaped_area_km2"],
        se_escaped = se(mod_c)["fit_escaped_area_km2"],
        pval_escaped = pvalue(mod_c)["fit_escaped_area_km2"],
        n_obs = nobs(mod_c)))
    }

    # IV binary
    mod_b <- tryCatch(
      feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
            data = sub_dt, cluster = ~code_muni + yq, fixef.rm = "singletons"),
      error = function(e) {
        loo_failures <<- rbind(loo_failures, data.table(
          state_dropped = st, dv = label, spec = "iv_binary", error = conditionMessage(e)))
        NULL
      })

    if (!is.null(mod_b)) {
      loo_results <- rbind(loo_results, data.table(
        state_dropped = st, dv = label, spec = "iv_binary",
        coef_escaped = coef(mod_b)["fit_escaped_area_km2"],
        se_escaped = se(mod_b)["fit_escaped_area_km2"],
        pval_escaped = pvalue(mod_b)["fit_escaped_area_km2"],
        n_obs = nobs(mod_b)))
    }
  }
}

fwrite(loo_results, file.path(OUT_DIR, "leave_one_out_state.csv"))
stamp_output(file.path(OUT_DIR, "leave_one_out_state.csv"))
fwrite(loo_failures, file.path(OUT_DIR, "leave_one_out_state_failures.csv"))
stamp_output(file.path(OUT_DIR, "leave_one_out_state_failures.csv"))
if (nrow(loo_failures) > 0) {
  cat(sprintf("  WARNING: %d LOO fits failed:\n", nrow(loo_failures)))
  print(loo_failures)
}

# Summary (TF and UE). Leave-one-state-out is an influence check: it shows
# whether one state drives the estimate; it does not test identification (C-125).
for (lab in c("tf", "ue")) {
  cat(sprintf("\n  LOO summary (IV count, %s):\n", toupper(lab)))
  loo_c <- loo_results[dv == lab & spec == "iv_count"]
  cat(sprintf("    Full-sample coef: %.6f\n",
              coef(all_models[[paste0("iv_count_", lab)]])["fit_escaped_area_km2"]))
  cat(sprintf("    States fitted: %d / %d\n", nrow(loo_c), length(states)))
  if (nrow(loo_c) > 0) {
    cat(sprintf("    LOO range: [%.6f, %.6f]\n", min(loo_c$coef_escaped), max(loo_c$coef_escaped)))
  } else {
    cat("    LOO range: no successful fits\n")
  }
  if (nrow(loo_c) == length(states)) {
    cat(sprintf("    All significant at .05: %s\n", all(loo_c$pval_escaped < 0.05)))
  } else {
    cat(sprintf("    All significant at .05: not evaluated (%d of %d state fits missing)\n",
                length(states) - nrow(loo_c), length(states)))
  }
  cat(sprintf("    States where p > .05: %s\n",
              paste(loo_c[pval_escaped >= 0.05, state_dropped], collapse = ", ")))
  if (nrow(loo_c[pval_escaped >= 0.05]) == 0) cat("      (none)\n")

  cat(sprintf("\n  LOO summary (IV binary, %s):\n", toupper(lab)))
  loo_b <- loo_results[dv == lab & spec == "iv_binary"]
  cat(sprintf("    States fitted: %d / %d\n", nrow(loo_b), length(states)))
  if (nrow(loo_b) > 0) {
    cat(sprintf("    LOO range: [%.6f, %.6f]\n", min(loo_b$coef_escaped), max(loo_b$coef_escaped)))
  } else {
    cat("    LOO range: no successful fits\n")
  }
  cat(sprintf("    States where p > .05: %s\n",
              paste(loo_b[pval_escaped >= 0.05, state_dropped], collapse = ", ")))
  if (nrow(loo_b[pval_escaped >= 0.05]) == 0) cat("      (none)\n")
}

# Save robust models, stamped with the input-data fingerprint (C-014)
attr(robust_models, "data_md5") <- DATA_MD5
saveRDS(robust_models, file.path(OUT_DIR, "robust_models.rds"))
stamp_output(file.path(OUT_DIR, "robust_models.rds"))

cat("\n=== 02_robustness.R complete ===\n")
