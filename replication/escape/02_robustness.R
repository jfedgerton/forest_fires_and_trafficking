# =============================================================================
# 02_robustness.R — Robustness Checks for Escape Mechanism
# =============================================================================
# Expects: merged_esc, count_dvs, log1p_dvs, binary_dvs, OUT_DIR, all_models
# from master.R and 01_analysis.R
# =============================================================================

cat("\n\n============================================\n")
cat("02_ROBUSTNESS: ESCAPE MECHANISM CHECKS\n")
cat("============================================\n\n")

# Load models from 01 if not in environment
if (!exists("all_models")) {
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
cat("  (b) escaped_intensive (intensive margin)\n\n")

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # (a) Continuous: max_properties_crossed
  robust_models[[paste0("alt_maxprop_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ max_properties_crossed | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("alt_maxprop_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ max_properties_crossed | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with max_properties_crossed
  robust_models[[paste0("alt_maxprop_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | max_properties_crossed ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })

  # (b) Intensive margin: escaped_intensive
  robust_models[[paste0("alt_intensive_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_intensive | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("alt_intensive_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_intensive | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })
}

cat("  Alternative measures done.\n")

# =============================================================================
# CHECK 3: PLACEBO WITH CONTAINED FIRE
# =============================================================================
cat("\n--- CHECK 3: PLACEBO WITH CONTAINED FIRE ---\n")
cat("  IV: contained_area_km2 instrumented by vpd_max_q\n\n")

# First stage for contained
robust_models[["placebo_fs_contained"]] <- tryCatch(
  feols(contained_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq),
  error = function(e) { cat("  FS error:", e$message, "\n"); NULL })

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # Naive OLS with contained only
  robust_models[[paste0("placebo_naive_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ contained_area_km2 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with contained instrumented by VPD
  robust_models[[paste0("placebo_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ 1 | code_muni + yq | contained_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })

  robust_models[[paste0("placebo_iv_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | contained_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  IV binary error:", e$message, "\n"); NULL })
}

cat("  Contained placebo done.\n")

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
            data = sub_dt, cluster = ~code_muni + yq),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })

    robust_models[[paste0("excl_uncov", pct_label, "_iv_binary_", label)]] <- tryCatch(
      feols(as.formula(paste(dv_b, "~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
            data = sub_dt, cluster = ~code_muni + yq),
      error = function(e) { cat("  error:", e$message, "\n"); NULL })
  }
}
rm(muni_uncovered, sub_dt)
cat("  Uncovered exclusion done.\n")

# =============================================================================
# CHECK 5: SPATIAL LAGS (state-level proxy)
# =============================================================================
cat("\n--- CHECK 5: SPATIAL LAGS (state-level mean of other munis) ---\n")

# Compute state-quarter average escaped fire EXCLUDING the focal municipality
merged_esc[, spatial_lag_escaped := {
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

  # Include spatial lag as additional control
  robust_models[[paste0("spatial_lag_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ escaped_area_km2 + spatial_lag_escaped | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("spatial_lag_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ escaped_area_km2 + spatial_lag_escaped | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  # IV with spatial lag control
  robust_models[[paste0("spatial_lag_iv_count_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_c, "~ spatial_lag_escaped | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  IV error:", e$message, "\n"); NULL })
}

cat("  Spatial lags done.\n")
cat("  NOTE: These use state-level leave-one-out means as a proxy.\n")
cat("  Full queen-contiguity weights from IBGE shapefiles are a future refinement.\n")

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
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })

  robust_models[[paste0("season_binary_", label)]] <- tryCatch(
    feols(as.formula(paste(dv_b, "~ esc_q1 + esc_q2 + esc_q3 + esc_q4 | code_muni + yq")),
          data = merged_esc, cluster = ~code_muni + yq),
    error = function(e) { cat("  error:", e$message, "\n"); NULL })
}

cat("  Seasonality done.\n")

# Clean up interaction columns
merged_esc[, c("q1","q2","q3","q4","esc_q1","esc_q2","esc_q3","esc_q4") := NULL]

# =============================================================================
# CHECK 7: ANDERSON-RUBIN CONFIDENCE SETS
# =============================================================================
cat("\n--- CHECK 7: ANDERSON-RUBIN CONFIDENCE SETS ---\n")

ar_results <- list()

# Grid: beta_hat +/- 20|beta_hat| with 801 points (same spacing as the former
# +/- 5|beta_hat|, 200 points). The set shape is flagged (C-004):
#   unbounded  - AR p-value as |beta0| -> Inf (equal to the first-stage test of
#                vpd_max_q, same FE and clustering) exceeds .05
#   truncated  - accepted at a grid edge although the first stage rejects
#   disjoint   - accepted grid points form more than one run
#   empty      - no accepted grid point
# The full grid and p-values are saved with each set.
fs_ar_limit <- tryCatch(
  feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq,
        data = merged_esc, cluster = ~code_muni + yq),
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
              data = merged_esc, cluster = ~code_muni + yq),
        error = function(e) NULL)
      if (!is.null(ar_mod)) {
        ar_pvals[g] <- pvalue(ar_mod)["vpd_max_q"]
      } else {
        ar_pvals[g] <- NA
      }
    }
    merged_esc[, ar_y := NULL]

    # AR 95% set: grid values where p > 0.05, with shape flags
    acc <- !is.na(ar_pvals) & ar_pvals > 0.05
    n_comp <- sum(rle(acc)$values)
    unbounded <- !is.na(p_limit) && p_limit > 0.05
    shape <- character(0)
    if (!any(acc)) shape <- c(shape, "empty on grid")
    if (unbounded) shape <- c(shape, "unbounded")
    if (!unbounded && (acc[1] || acc[length(acc)])) shape <- c(shape, "truncated at grid edge")
    if (n_comp > 1) shape <- c(shape, sprintf("disjoint (%d components)", n_comp))
    if (length(shape) == 0) shape <- "bounded"
    shape <- paste(shape, collapse = "; ")
    ci_low  <- if (!any(acc)) NA_real_ else if (unbounded && acc[1]) -Inf else min(grid[acc])
    ci_high <- if (!any(acc)) NA_real_ else if (unbounded && acc[length(acc)]) Inf else max(grid[acc])
    cat(sprintf("  %s count AR 95%% set: [%.6f, %.6f], shape: %s (point est: %.6f; %d NA grid fits)\n",
                toupper(label), ci_low, ci_high, shape, beta_hat, sum(is.na(ar_pvals))))
    ar_results[[paste0("ar_count_", label)]] <- list(
      point = beta_hat, ci_low = ci_low, ci_high = ci_high, shape = shape,
      n_components = n_comp, p_limit = p_limit, n_na = sum(is.na(ar_pvals)),
      grid = grid, pvals = ar_pvals)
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
              data = merged_esc, cluster = ~code_muni + yq),
        error = function(e) NULL)
      if (!is.null(ar_mod)) {
        ar_pvals_b[g] <- pvalue(ar_mod)["vpd_max_q"]
      } else {
        ar_pvals_b[g] <- NA
      }
    }
    merged_esc[, ar_y := NULL]

    acc_b <- !is.na(ar_pvals_b) & ar_pvals_b > 0.05
    n_comp_b <- sum(rle(acc_b)$values)
    unbounded_b <- !is.na(p_limit) && p_limit > 0.05
    shape_b <- character(0)
    if (!any(acc_b)) shape_b <- c(shape_b, "empty on grid")
    if (unbounded_b) shape_b <- c(shape_b, "unbounded")
    if (!unbounded_b && (acc_b[1] || acc_b[length(acc_b)])) shape_b <- c(shape_b, "truncated at grid edge")
    if (n_comp_b > 1) shape_b <- c(shape_b, sprintf("disjoint (%d components)", n_comp_b))
    if (length(shape_b) == 0) shape_b <- "bounded"
    shape_b <- paste(shape_b, collapse = "; ")
    ci_low_b  <- if (!any(acc_b)) NA_real_ else if (unbounded_b && acc_b[1]) -Inf else min(grid_b[acc_b])
    ci_high_b <- if (!any(acc_b)) NA_real_ else if (unbounded_b && acc_b[length(acc_b)]) Inf else max(grid_b[acc_b])
    cat(sprintf("  %s binary AR 95%% set: [%.6f, %.6f], shape: %s (point est: %.6f; %d NA grid fits)\n",
                toupper(label), ci_low_b, ci_high_b, shape_b, beta_hat_b, sum(is.na(ar_pvals_b))))
    ar_results[[paste0("ar_binary_", label)]] <- list(
      point = beta_hat_b, ci_low = ci_low_b, ci_high = ci_high_b, shape = shape_b,
      n_components = n_comp_b, p_limit = p_limit, n_na = sum(is.na(ar_pvals_b)),
      grid = grid_b, pvals = ar_pvals_b)
  }
}

saveRDS(ar_results, file.path(OUT_DIR, "ar_confidence_sets.rds"))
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
            data = sub_dt, cluster = ~code_muni + yq),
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
            data = sub_dt, cluster = ~code_muni + yq),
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
fwrite(loo_failures, file.path(OUT_DIR, "leave_one_out_state_failures.csv"))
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

cat("\n=== 02_robustness.R complete ===\n")
