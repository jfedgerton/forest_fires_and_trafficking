# =============================================================================
# 03_stress_test.R â Measurement Perturbation via stressTestR
# =============================================================================
# Expects: merged_esc, count_dvs, binary_dvs, OUT_DIR, STRESS_REP from master.R
# Perturbs BOTH treatment (escaped_area_km2) AND outcome variables separately
# =============================================================================

cat("\n\n============================================\n")
cat("03_STRESS_TEST: MEASUREMENT PERTURBATION\n")
cat("============================================\n\n")

# stressTestR must be pre-installed at the pinned commit (no run-time install, C-009):
#   remotes::install_github("jfedgerton/stressTestR@7bb34201ea1943232522b845cf2edcd41417a7f7")
STRESSTESTR_SHA <- "7bb34201ea1943232522b845cf2edcd41417a7f7"
if (!requireNamespace("stressTestR", quietly = TRUE)) {
  stop(sprintf("stressTestR is not installed. Install it before running: remotes::install_github(\"jfedgerton/stressTestR@%s\") (commit 7bb3420)",
               STRESSTESTR_SHA))
}
st_version <- packageVersion("stressTestR")
st_sha <- packageDescription("stressTestR")$RemoteSha
if (is.null(st_sha) || is.na(st_sha)) st_sha <- ""
cat(sprintf("stressTestR version %s, RemoteSha '%s'\n", st_version, st_sha))
# 0.1.0 is the version at 7bb3420; for 0.1.0 require that exact commit
if (st_version < "0.1.0" || (st_version == "0.1.0" && st_sha != STRESSTESTR_SHA)) {
  stop(sprintf("stressTestR %s (RemoteSha '%s') is not the pinned commit 7bb3420 or later. Reinstall: remotes::install_github(\"jfedgerton/stressTestR@%s\")",
               st_version, st_sha, STRESSTESTR_SHA))
}
library(stressTestR)

# Error SD grid
error_grid <- c(0, 0.25, 0.5, 1, 2)

stress_results <- list()

# =============================================================================
# PART A: PERTURB TREATMENT (escaped_area_km2)
# =============================================================================
cat("--- PART A: PERTURB TREATMENT (escaped_area_km2) ---\n")

# Custom estimator: OLS count with two-way FE
ols_count_estimator <- function(dv) {
  force(dv)
  function(d) {
    mod <- tryCatch(
      fixest::feols(as.formula(paste(dv, "~ escaped_area_km2 | code_muni + yq")),
                    data = d, cluster = ~code_muni + yq),
      error = function(e) NULL)
    if (is.null(mod)) {
      return(data.frame(estimate = NA_real_, std.error = NA_real_, p.value = NA_real_))
    }
    data.frame(
      estimate  = coef(mod)["escaped_area_km2"],
      std.error = se(mod)["escaped_area_km2"],
      p.value   = pvalue(mod)["escaped_area_km2"]
    )
  }
}

# Custom estimator: PPML count with two-way FE
ppml_count_estimator <- function(dv) {
  force(dv)
  function(d) {
    mod <- tryCatch(
      fixest::fepois(as.formula(paste(dv, "~ escaped_area_km2 | code_muni + yq")),
                     data = d, cluster = ~code_muni + yq),
      error = function(e) NULL)
    if (is.null(mod)) {
      return(data.frame(estimate = NA_real_, std.error = NA_real_, p.value = NA_real_))
    }
    data.frame(
      estimate  = coef(mod)["escaped_area_km2"],
      std.error = se(mod)["escaped_area_km2"],
      p.value   = pvalue(mod)["escaped_area_km2"]
    )
  }
}

# Custom estimator: OLS binary with two-way FE
ols_binary_estimator <- function(dv) {
  force(dv)
  function(d) {
    mod <- tryCatch(
      fixest::feols(as.formula(paste(dv, "~ escaped_area_km2 | code_muni + yq")),
                    data = d, cluster = ~code_muni + yq),
      error = function(e) NULL)
    if (is.null(mod)) {
      return(data.frame(estimate = NA_real_, std.error = NA_real_, p.value = NA_real_))
    }
    data.frame(
      estimate  = coef(mod)["escaped_area_km2"],
      std.error = se(mod)["escaped_area_km2"],
      p.value   = pvalue(mod)["escaped_area_km2"]
    )
  }
}

# Perturbation function for treatment
perturb_treatment <- function(d, p) {
  measurement_error(d, "escaped_area_km2", sd = p$error_sd)
}

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  cat(sprintf("  Treatment perturbation: %s (OLS count)\n", label))
  stress_results[[paste0("treat_ols_count_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ols_count_estimator(dv_c),
      perturb = perturb_treatment,
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in escaped_area_km2;",
                          "DV:", dv_c, "(OLS count)")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })

  cat(sprintf("  Treatment perturbation: %s (PPML)\n", label))
  stress_results[[paste0("treat_ppml_count_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ppml_count_estimator(dv_c),
      perturb = perturb_treatment,
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in escaped_area_km2;",
                          "DV:", dv_c, "(PPML)")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })

  cat(sprintf("  Treatment perturbation: %s (OLS binary)\n", label))
  stress_results[[paste0("treat_ols_binary_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ols_binary_estimator(dv_b),
      perturb = perturb_treatment,
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in escaped_area_km2;",
                          "DV:", dv_b, "(OLS binary)")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })
}

cat("  Treatment perturbation done.\n\n")

# =============================================================================
# PART B: PERTURB OUTCOMES
# =============================================================================
cat("--- PART B: PERTURB OUTCOMES ---\n")

for (i in seq_along(count_dvs)) {
  dv_c <- count_dvs[i]
  dv_b <- binary_dvs[i]
  label <- sub("_count", "", dv_c)

  # Perturbation function for this specific outcome (count)
  perturb_outcome_count <- function(dv_name) {
    force(dv_name)
    function(d, p) {
      d_out <- measurement_error(d, dv_name, sd = p$error_sd)
      # Floor at 0 for count data
      d_out[[dv_name]] <- pmax(d_out[[dv_name]], 0)
      d_out
    }
  }

  # Perturbation function for this specific outcome (binary)
  perturb_outcome_binary <- function(dv_name) {
    force(dv_name)
    function(d, p) {
      d_out <- measurement_error(d, dv_name, sd = p$error_sd)
      # Clamp to [0,1] for binary
      d_out[[dv_name]] <- pmin(pmax(d_out[[dv_name]], 0), 1)
      d_out
    }
  }

  cat(sprintf("  Outcome perturbation: %s (OLS count)\n", dv_c))
  stress_results[[paste0("outcome_ols_count_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ols_count_estimator(dv_c),
      perturb = perturb_outcome_count(dv_c),
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in", dv_c,
                          "(floored at 0); OLS count")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })

  cat(sprintf("  Outcome perturbation: %s (PPML)\n", dv_c))
  stress_results[[paste0("outcome_ppml_count_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ppml_count_estimator(dv_c),
      perturb = perturb_outcome_count(dv_c),
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in", dv_c,
                          "(floored at 0); PPML")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })

  cat(sprintf("  Outcome perturbation: %s (OLS binary)\n", dv_b))
  stress_results[[paste0("outcome_ols_binary_", label)]] <- tryCatch(
    stress_test(
      data = merged_esc,
      grid = parameter_grid(error_sd = error_grid),
      estimator = ols_binary_estimator(dv_b),
      perturb = perturb_outcome_binary(dv_b),
      replications = STRESS_REP,
      seed = 123,
      workers = 1,
      assumptions = paste("Additive measurement error in", dv_b,
                          "(clamped [0,1]); OLS binary")
    ),
    error = function(e) { cat("    error:", e$message, "\n"); NULL })
}

cat("  Outcome perturbation done.\n\n")

# =============================================================================
# SUMMARIES AND TIPPING POINTS
# =============================================================================
cat("--- TIPPING POINTS ---\n")

tp_results <- list()

for (nm in names(stress_results)) {
  s <- stress_results[[nm]]
  if (is.null(s)) next

  tp <- tryCatch(
    tipping_points(s, "error_sd", criterion = "significance", probability = 0.5),
    error = function(e) {
      cat(sprintf("  tipping_points error for %s: %s\n", nm, conditionMessage(e)))
      NULL
    })

  if (!is.null(tp)) {
    tp_results[[nm]] <- tp
    # stressTestR returns one row with tipping_value = NA when no grid value
    # meets the criterion (G-007)
    cat(sprintf("  %-40s tipping SD = %s\n", nm,
                if (nrow(tp) > 0 && !is.na(tp$tipping_value[1])) sprintf("%.3f", tp$tipping_value[1])
                else sprintf("not found in [0, %s]", max(error_grid))))
  }
}

# Every non-NULL stress result must have a tipping-point result (C-003)
n_stress_ok <- sum(!sapply(stress_results, is.null))
if (length(tp_results) < n_stress_ok) {
  stop(sprintf("tipping_points failed for %d of %d stress results (see log above)",
               n_stress_ok - length(tp_results), n_stress_ok))
}

# Save everything
saveRDS(stress_results, file.path(OUT_DIR, "stress_test_results.rds"))
saveRDS(tp_results, file.path(OUT_DIR, "stress_tipping_points.rds"))

# Summary table
tp_summary <- data.table(
  model = character(),
  perturbation = character(),
  tipping_sd = numeric(),
  grid_max = numeric()
)

for (nm in names(tp_results)) {
  tp <- tp_results[[nm]]
  perturbation <- ifelse(grepl("^treat_", nm), "treatment", "outcome")
  # Inf = no tipping point within the tested grid [0, grid_max]
  tipping_val <- if (nrow(tp) > 0 && !is.na(tp$tipping_value[1])) tp$tipping_value[1] else Inf
  tp_summary <- rbind(tp_summary, data.table(
    model = nm, perturbation = perturbation, tipping_sd = tipping_val,
    grid_max = max(error_grid)))
}

fwrite(tp_summary, file.path(OUT_DIR, "stress_tipping_summary.csv"))
cat("\nTipping-point summary saved.\n")

cat("\n=== 03_stress_test.R complete ===\n")
