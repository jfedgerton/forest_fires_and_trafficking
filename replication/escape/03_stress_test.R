# =============================================================================
# 03_stress_test.R â Measurement Perturbation via stressTestR
# =============================================================================
# Expects: merged_esc, count_dvs, binary_dvs, OUT_DIR, STRESS_REP from master.R
# Parts A-B (stressTestR): treatment and outcome noise on the naive models.
# Parts C-D (hand-coded): S1 and R6 on the reduced form and total-fire IV.
# =============================================================================

cat("\n\n============================================\n")
cat("03_STRESS_TEST: MEASUREMENT PERTURBATION\n")
cat("============================================\n\n")

# Clear this stage's own outputs and stamps before running (round 3; checkpoints kept)
clear_stage_outputs("03_stress_test.R", c(
  "stress_test_results.rds",
  "stress_test_failures.rds",
  "stress_tipping_points.rds",
  "stress_tipping_summary.csv",
  "stress_s1_draws.rds",
  "stress_s1_summary.csv",
  "stress_s1_tipping.csv",
  "stress_r6_draws.rds",
  "stress_r6_summary.csv",
  "stress_r6_tipping.csv",
  "stress_r6_p1_problem.rds"))
# end clear stage outputs

# stressTestR must be pre-installed at the pinned commit (no run-time install, C-009);
# any other commit stops unless ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1:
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
# Require the pinned commit whatever the version number (round 2). Override only
# with ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1, logged loudly.
if (st_sha != STRESSTESTR_SHA) {
  if (identical(Sys.getenv("ESCAPE_ALLOW_STRESSTESTR_UNPINNED"), "1")) {
    cat(strrep("!", 78), "\n", sep = "")
    cat(sprintf("WARNING: UNPINNED stressTestR %s (RemoteSha '%s') used because ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1.\n",
                st_version, st_sha))
    cat(sprintf("WARNING: results are NOT reproducible against the pinned commit %s.\n", STRESSTESTR_SHA))
    cat(strrep("!", 78), "\n", sep = "")
    warning("UNPINNED stressTestR in use (ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1)")
  } else {
    stop(sprintf("stressTestR %s (RemoteSha '%s') is not the pinned commit 7bb3420. Reinstall: remotes::install_github(\"jfedgerton/stressTestR@%s\") or set ESCAPE_ALLOW_STRESSTESTR_UNPINNED=1 to override",
                 st_version, st_sha, STRESSTESTR_SHA))
  }
}
library(stressTestR)

# Error SD grid
error_grid <- c(0, 0.25, 0.5, 1, 2)

stress_results <- list()
# Failed stress_test() calls (C-003, round 2): assigning NULL would drop the
# element silently, so each failure is recorded by name and stops the run at
# the guard after the tipping points.
stress_failed <- character(0)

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
                    data = d, cluster = ~code_muni + yq, fixef.rm = "singletons"),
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
                    data = d, cluster = ~code_muni + yq, fixef.rm = "singletons"),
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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("treat_ols_count_", label)]] <<- conditionMessage(e); NULL })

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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("treat_ppml_count_", label)]] <<- conditionMessage(e); NULL })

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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("treat_ols_binary_", label)]] <<- conditionMessage(e); NULL })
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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("outcome_ols_count_", label)]] <<- conditionMessage(e); NULL })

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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("outcome_ppml_count_", label)]] <<- conditionMessage(e); NULL })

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
    error = function(e) { cat("    error:", e$message, "\n"); stress_failed[[paste0("outcome_ols_binary_", label)]] <<- conditionMessage(e); NULL })
}

cat("  Outcome perturbation done.\n\n")

# =============================================================================
# SUMMARIES AND TIPPING POINTS
# =============================================================================
cat("--- TIPPING POINTS ---\n")

tp_results <- list()

# Successful fits per grid point (G-007, round 2). stressTestR returns NA from
# tipping_points() both when no grid value meets the criterion and when fits
# failed, so count non-NA p.value per grid point in s$results first (assumes
# s$results has columns error_sd and p.value; stops if not). Any grid point
# with 0 successful fits stops the run (results saved first); dropped fits
# (requested STRESS_REP minus successful) are logged per grid point.
saveRDS(stress_results, file.path(OUT_DIR, "stress_test_results.rds"))
stamp_output(file.path(OUT_DIR, "stress_test_results.rds"))
zero_fit <- character(0)
for (nm in names(stress_results)) {
  s <- stress_results[[nm]]
  if (is.null(s)) next
  res_s <- s$results
  if (is.null(res_s) || !all(c("error_sd", "p.value") %in% names(res_s))) {
    stop(sprintf("stress result '%s': s$results is missing or lacks error_sd / p.value; cannot count successful fits per grid point (G-007)", nm))
  }
  for (g in error_grid) {
    at_g <- abs(res_s$error_sd - g) < 1e-12
    n_ok <- sum(at_g & !is.na(res_s$p.value))
    cat(sprintf("  %-40s error_sd = %g: %d / %d fits ok (%d dropped)\n", nm, g, n_ok, STRESS_REP, STRESS_REP - n_ok))
    if (n_ok == 0) zero_fit <- c(zero_fit, sprintf("%s at error_sd = %g", nm, g))
  }
}
if (length(zero_fit) > 0) {
  stop(sprintf("stress test: no successful fits at %d grid point(s): %s. A tipping value of NA there would be indistinguishable from 'not found' (G-007)",
               length(zero_fit), paste(zero_fit, collapse = "; ")))
}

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

# Every non-NULL stress result must have a tipping-point result, and no
# stress_test() call may have failed (C-003)
n_stress_ok <- sum(!sapply(stress_results, is.null))
if (length(tp_results) < n_stress_ok) {
  stop(sprintf("tipping_points failed for %d of %d stress results (see log above)",
               n_stress_ok - length(tp_results), n_stress_ok))
}
if (length(stress_failed) > 0) {
  saveRDS(stress_failed, file.path(OUT_DIR, "stress_test_failures.rds"))
  stamp_output(file.path(OUT_DIR, "stress_test_failures.rds"))
  stop(sprintf("stress_test() failed for %d call(s): %s",
               length(stress_failed), paste(sprintf("%s (%s)", names(stress_failed), stress_failed), collapse = "; ")))
}

# Save everything
saveRDS(stress_results, file.path(OUT_DIR, "stress_test_results.rds"))
stamp_output(file.path(OUT_DIR, "stress_test_results.rds"))
saveRDS(tp_results, file.path(OUT_DIR, "stress_tipping_points.rds"))
stamp_output(file.path(OUT_DIR, "stress_tipping_points.rds"))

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
stamp_output(file.path(OUT_DIR, "stress_tipping_summary.csv"))
cat("\nTipping-point summary saved.\n")

# =============================================================================
# PART C: S1 - NOISE IN VPD (WITHIN-MUNICIPALITY SD UNITS) AND FALSE-NEGATIVE
#         OUTCOME ERROR, PERTURBING THE REDUCED FORM AND THE TOTAL-FIRE IV
#         (C-118; robustness plan S1, round-2 redesign)
# =============================================================================
# Hand-coded replication loops (no stressTestR internals needed). Perturbations,
# one variable at a time, each replication on a fresh copy of the data:
#   vpd_noise  : vpd_max_q + N(0, (k * sd_w)^2), sd_w = SD of (VPD - municipality
#                mean of VPD), k in S1_K_GRID -> RF and total-fire IV, all outcomes
#   count_thin : each count outcome binomially thinned, count ~ Bin(count, 1 - r)
#                (false negatives only), r in S1_FN_GRID -> RF and total-fire IV
#   binary_fn  : each positive binary outcome set to 0 with probability r
#                (false negatives only), r in S1_FN_GRID -> RF and total-fire IV
# No treatment perturbation (dropped in round 2). Grid value 0 is the
# unperturbed baseline (fitted once).
# Per grid point: mean estimate / baseline, share of replications with
# p >= .05 (significance lost), with the sign opposite to the baseline, and
# with |beta| < 50% of |baseline beta|. Tipping value = first grid value where a
# share reaches 0.5, else "not found in [0, max grid]". Stops if < 95% of fits
# succeed at any grid point. Baselines that are already not significant are
# flagged (their "not significant" tipping value is vacuous).
# Expected cost on Roar: (5 + 4 + 4) x S1_REP x 2 multi-outcome fits on ~290k
# rows at 1-2 s each, about 4-7 h single-threaded with S1_REP = 500.
cat("\n--- PART C: S1 VPD NOISE (within-muni SD units) AND FALSE-NEGATIVE OUTCOME ERROR (RF and total-fire IV) ---\n")

S1_K_GRID  <- c(0, 0.1, 0.25, 0.5, 1, 2)
S1_FN_GRID <- c(0, 0.05, 0.1, 0.2, 0.3)

st_fml_rf <- function(dvs) as.formula(paste0("c(", paste(dvs, collapse = ", "), ") ~ vpd_max_q | code_muni + yq"))
st_fml_iv <- function(dvs) as.formula(paste0("c(", paste(dvs, collapse = ", "),
                                             ") ~ 1 | code_muni + yq | total_fire_area_km2 ~ vpd_max_q"))
# One multi-outcome fit -> data.table(dv, estimate, std_error, p_value); NULL on error
st_fit <- function(fml, d) {
  ct <- tryCatch(coeftable(feols(fml, data = d, cluster = ~code_muni + yq, fixef.rm = "singletons")), error = function(e) NULL)
  if (is.null(ct)) return(NULL)
  data.table(dv = as.character(ct$lhs), estimate = ct[["Estimate"]],
             std_error = ct[["Std. Error"]], p_value = ct[[grep("^Pr", names(ct))]])
}

s1_cols <- unique(c("code_muni", "yq", "vpd_max_q", "total_fire_area_km2", count_dvs, binary_dvs))
s1_dt <- copy(merged_esc[, ..s1_cols])
for (v in count_dvs) {
  if (any(s1_dt[[v]] < 0) || any(s1_dt[[v]] != round(s1_dt[[v]]))) stop(sprintf("S1: %s is not a non-negative integer count; binomial thinning undefined", v))
  s1_dt[, (v) := as.integer(get(v))]
}
for (v in binary_dvs) {
  if (!all(s1_dt[[v]] %in% c(0, 1))) stop(sprintf("S1: %s is not 0/1", v))
  s1_dt[, (v) := as.integer(get(v))]
}
sd_within <- c(vpd_max_q = sd(s1_dt$vpd_max_q - ave(s1_dt$vpd_max_q, s1_dt$code_muni)))
cat("  Within-municipality SD of VPD:\n"); print(round(sd_within, 6))
# Round 3 (red-team N4): the RF and IV absorb muni AND year-quarter FE, so the
# identifying VPD variation is the muni + yq residual, smaller than sd_within.
# Classical noise of SD k * sd_within attenuates the RF by
# lambda(k) = s_r^2 / (s_r^2 + (k sd_w)^2), s_r = residual SD (IV: no attenuation
# in expectation, only a weaker first stage).
sd_resid_fe <- sd(fixest::demean(s1_dt$vpd_max_q, s1_dt[, .(code_muni, yq)]))
cat(sprintf("  SD of VPD net of municipality and year-quarter FE: %.6f; ratio to within-muni SD: %.4f\n",
            sd_resid_fe, sd_resid_fe / sd_within[["vpd_max_q"]]))
s1_lambda <- function(k) sd_resid_fe^2 / (sd_resid_fe^2 + (k * sd_within[["vpd_max_q"]])^2)
cat("  Implied RF attenuation lambda(k) by noise grid value k:\n")
print(data.table(k = S1_K_GRID, lambda_rf = round(s1_lambda(S1_K_GRID), 4)))

s1_specs <- list(
  list(pert = "vpd_noise",  grid = S1_K_GRID,  dvs = c(count_dvs, binary_dvs), est = c("rf", "iv_total")),
  list(pert = "count_thin", grid = S1_FN_GRID, dvs = count_dvs,                est = c("rf", "iv_total")),
  list(pert = "binary_fn",  grid = S1_FN_GRID, dvs = binary_dvs,               est = c("rf", "iv_total")))

s1_draws <- data.table(perturbation = character(), grid_value = numeric(), rep = integer(),
                       estimator = character(), dv = character(), estimate = numeric(),
                       std_error = numeric(), p_value = numeric())
s1_fail <- data.table(perturbation = character(), grid_value = numeric(), rep = integer(), estimator = character())

set.seed(123)
# Checkpoint (N9): one save per completed grid point; resume skips completed ones
s1_cfg <- list(code = code_md5_of("03_stress_test.R"), rep = as.integer(S1_REP), seed = 123L, k = S1_K_GRID, r = S1_FN_GRID, n = nrow(s1_dt))
s1_done <- character(0)
s1_ck <- ckpt_load("stress_s1", s1_cfg)
if (!is.null(s1_ck)) { s1_draws <- s1_ck$s1_draws; s1_fail <- s1_ck$s1_fail; s1_done <- s1_ck$done }
for (sp in s1_specs) {
  for (g in sp$grid) {
    if (paste(sp$pert, g) %in% s1_done) next
    n_rep <- if (g == 0) 1L else S1_REP
    for (rp in seq_len(n_rep)) {
      d <- copy(s1_dt)
      if (g > 0) {
        if (sp$pert == "vpd_noise") {
          d[, vpd_max_q := vpd_max_q + rnorm(.N, 0, g * sd_within[["vpd_max_q"]])]
        } else if (sp$pert == "count_thin") {
          for (v in count_dvs) set(d, j = v, value = rbinom(nrow(d), size = d[[v]], prob = 1 - g))
        } else {
          for (v in binary_dvs) {
            del <- d[[v]] == 1L & runif(nrow(d)) < g
            set(d, j = v, value = ifelse(del, 0L, d[[v]]))
          }
        }
      }
      for (est in sp$est) {
        fml <- if (est == "rf") st_fml_rf(sp$dvs) else st_fml_iv(sp$dvs)
        res <- st_fit(fml, d)
        if (is.null(res) || nrow(res) != length(sp$dvs)) {
          s1_fail <- rbind(s1_fail, data.table(perturbation = sp$pert, grid_value = g, rep = rp, estimator = est))
          next
        }
        s1_draws <- rbind(s1_draws, data.table(perturbation = sp$pert, grid_value = g, rep = rp,
                                               estimator = est, res))
      }
    }
    cat(sprintf("    %s grid %.3f done\n", sp$pert, g))
    s1_done <- c(s1_done, paste(sp$pert, g))
    ckpt_save("stress_s1", s1_cfg, list(s1_draws = s1_draws, s1_fail = s1_fail, done = s1_done),
              sprintf("%s grid %g", sp$pert, g))
  }
}
rm(s1_dt)
saveRDS(list(draws = s1_draws, failures = s1_fail, sd_within = sd_within, sd_resid_fe = sd_resid_fe, seed = 123L),
        file.path(OUT_DIR, "stress_s1_draws.rds"))
stamp_output(file.path(OUT_DIR, "stress_s1_draws.rds"))

# Summaries against each (perturbation, estimator, dv) baseline (grid value 0)
s1_summary <- data.table(perturbation = character(), estimator = character(), dv = character(),
                         grid_value = numeric(), n_valid = integer(), n_rep = integer(),
                         baseline_estimate = numeric(), baseline_p = numeric(), baseline_sig = logical(),
                         mean_estimate = numeric(), mean_over_baseline = numeric(),
                         median_estimate = numeric(), median_over_baseline = numeric(), lambda_rf = numeric(),
                         share_not_sig = numeric(), share_sign_flip = numeric(), share_below_half = numeric())
for (sp in s1_specs) {
  for (est in sp$est) {
    for (v in sp$dvs) {
      base_row <- s1_draws[perturbation == sp$pert & estimator == est & dv == v & grid_value == 0]
      if (nrow(base_row) != 1) stop(sprintf("S1: baseline fit missing for %s / %s / %s", sp$pert, est, v))
      b0 <- base_row$estimate
      for (g in sp$grid) {
        dr <- s1_draws[perturbation == sp$pert & estimator == est & dv == v & grid_value == g]
        n_rep <- if (g == 0) 1L else S1_REP
        if (nrow(dr) < 0.95 * n_rep) {
          stop(sprintf("S1: only %d / %d valid fits for %s / %s / %s at grid %.3f (< 95%%)",
                       nrow(dr), n_rep, sp$pert, est, v, g))
        }
        s1_summary <- rbind(s1_summary, data.table(
          perturbation = sp$pert, estimator = est, dv = v, grid_value = g,
          n_valid = nrow(dr), n_rep = n_rep, baseline_estimate = b0, baseline_p = base_row$p_value,
          baseline_sig = base_row$p_value < 0.05,
          mean_estimate = mean(dr$estimate), mean_over_baseline = mean(dr$estimate) / b0,
          median_estimate = median(dr$estimate), median_over_baseline = median(dr$estimate) / b0,
          lambda_rf = if (sp$pert == "vpd_noise" && est == "rf") s1_lambda(g) else NA_real_,
          share_not_sig = mean(dr$p_value >= 0.05),
          share_sign_flip = mean(sign(dr$estimate) != sign(b0)),
          share_below_half = mean(abs(dr$estimate) < 0.5 * abs(b0))))
      }
    }
  }
}
s1_tipping <- data.table(perturbation = character(), estimator = character(), dv = character(),
                         criterion = character(), tipping = character(), baseline_p = numeric(),
                         baseline_sig = logical())
for (key in unique(paste(s1_summary$perturbation, s1_summary$estimator, s1_summary$dv, sep = "|"))) {
  parts <- strsplit(key, "|", fixed = TRUE)[[1]]
  ss <- s1_summary[perturbation == parts[1] & estimator == parts[2] & dv == parts[3]][order(grid_value)]
  for (crit in c("share_not_sig", "share_sign_flip", "share_below_half")) {
    hit <- ss[get(crit) >= 0.5 & grid_value > 0, grid_value]
    s1_tipping <- rbind(s1_tipping, data.table(
      perturbation = parts[1], estimator = parts[2], dv = parts[3], criterion = crit,
      tipping = if (length(hit) > 0) sprintf("%g", min(hit)) else sprintf("not found in [0, %g]", max(ss$grid_value)),
      baseline_p = ss$baseline_p[1], baseline_sig = ss$baseline_sig[1]))
  }
}
cat("  S1 summary (mean / baseline [RF], median / baseline [IV], RF attenuation lambda, share not significant):\n")
print(s1_summary[grid_value > 0, .(perturbation, estimator, dv, grid_value, mean_over_baseline, median_over_baseline,
                                   lambda_rf, share_not_sig, baseline_sig)])
cat("  S1 tipping values (first grid value where >= 50% of replications meet the criterion):\n")
print(s1_tipping)
if (any(!s1_tipping$baseline_sig)) {
  cat("  NOTE: some baselines are not significant at .05; their 'not significant' tipping values are vacuous.\n")
}
fwrite(s1_summary, file.path(OUT_DIR, "stress_s1_summary.csv"))
stamp_output(file.path(OUT_DIR, "stress_s1_summary.csv"))
fwrite(s1_tipping, file.path(OUT_DIR, "stress_s1_tipping.csv"))
stamp_output(file.path(OUT_DIR, "stress_s1_tipping.csv"))

# =============================================================================
# PART D: R6 - SYSTEMATIC MEASUREMENT-ERROR INJECTION (C-118; robustness plan R6)
# =============================================================================
# Processes (round-2 decisions):
#   P2 fire-induced detection: for TF and UE separately, each positive
#      muni-quarter is deleted (count and binary set to 0) with probability
#      delta * F, F = 0 when total_fire_area_km2 == 0, otherwise the empirical
#      CDF of total_fire_area_km2 over the rows with fire > 0.
#   P4 raid start-date misdating: for TF and UE separately, each positive
#      muni-quarter is moved to quarter t-1 or t+1 (equal odds) of the same
#      municipality with probability delta; if that quarter is not in the
#      sample the event stays. Counts add at the destination; binary = count > 0.
#   P1 escape misclassification, forward move only: escaped scars are
#      reclassified as contained by binomial thinning of the escaped-scar count,
#      k ~ Bin(n_escaped_scars, delta * w), w = (1 - car_cov_share) *
#      (1 + 1[year < 2014]) / 2 in [0, 1]; escaped area moves to contained in
#      proportion k / n_escaped_scars (equal area per scar). Total fire area is
#      unchanged, so the RF and total-fire IV are invariant: only the
#      horse-race Wald statistic is computed. Coverage from
#      car_coverage_by_muni.csv (DIAG_DIR); NA or missing coverage is treated
#      as not covered (car_cov_share = 0, as in CHECK 4B). SKIPPED if the file
#      is absent. Runs last; if it cannot run, the reason is saved and the
#      script stops at the end, after P2 and P4 are saved.
#   P3 (enforcement-capacity under-reporting) is DROPPED: no municipality
#      centroids or office locations in the panel (robustness plan R6).
# Statistics per replication: RF and total-fire IV (count, binary; TF, UE) and
# the horse-race Wald p (beta_esc = beta_con; OLS with uncovered area).
# Criteria (plan R6): CI covers 0 (p >= .05), sign flip, |beta| < 50% of
# baseline, each in >= 50% of replications; Wald: significance status differs
# from baseline in >= 50%. Stops if > 5% of fits fail at a grid point.
# Expected cost on Roar: (5 + 4) stochastic grid points x R6_REP = 200 x 3
# multi-outcome fits, plus 7 x 200 x 1 fits for P1, on ~290k rows, about
# 2-4 h single-threaded.
cat("\n--- PART D: R6 SYSTEMATIC INJECTION (P2 fire-induced detection, P4 date misdating, P1 escape misclassification) ---\n")
cat("  P3 DROPPED: no municipality centroids / office locations to define enforcement distance.\n")

r6_fams <- sub("_count", "", count_dvs)
r6_dvs <- c(count_dvs, binary_dvs)
r6_cols <- unique(c("code_muni", "year", "quarter", "yq", "vpd_max_q", "total_fire_area_km2",
                    "escaped_area_km2", "contained_area_km2", "uncovered_area_km2", "n_escaped_scars", r6_dvs))
r6_dt <- copy(merged_esc[, ..r6_cols])
for (fam in r6_fams) {
  cnt <- paste0(fam, "_count"); bin <- paste0(fam, "_binary")
  if (!all(r6_dt[[bin]] == as.integer(r6_dt[[cnt]] > 0))) {
    stop(sprintf("R6: %s is not equal to (%s > 0); event-level perturbation would be ill-defined", bin, cnt))
  }
  r6_dt[, (cnt) := as.numeric(get(cnt))]
}
r6_dt[, t_index := year * 4L + quarter]
r6_key <- paste(r6_dt$code_muni, r6_dt$t_index)
# P2 detection weight: 0 without fire, ECDF over fire > 0 rows otherwise
r6_fire_q <- rep(0, nrow(r6_dt))
fire_pos <- r6_dt$total_fire_area_km2 > 0
if (any(fire_pos)) r6_fire_q[fire_pos] <- ecdf(r6_dt$total_fire_area_km2[fire_pos])(r6_dt$total_fire_area_km2[fire_pos])
r6_fml_hr <- as.formula(paste0("c(", paste(r6_dvs, collapse = ", "),
                               ") ~ escaped_area_km2 + contained_area_km2 + uncovered_area_km2 | code_muni + yq"))

# P1 inputs
p1_problem <- NULL
r6_w <- NULL
cov_file_r6 <- file.path(DIAG_DIR, "car_coverage_by_muni.csv")
if (!file.exists(cov_file_r6)) {
  cat(sprintf("  P1 SKIPPED: %s not found (produced by diagnostics/02_car_coverage.py on Roar).\n", cov_file_r6))
} else {
  cov_r6 <- fread(cov_file_r6)
  if (!all(c("code_muni", "car_cov_share") %in% names(cov_r6))) stop(sprintf("%s lacks code_muni / car_cov_share columns", cov_file_r6))
  cov_r6 <- cov_r6[, .(code_muni = as.integer(code_muni), car_cov_share = as.numeric(car_cov_share))]
  if (anyDuplicated(cov_r6$code_muni)) stop("car_coverage_by_muni.csv has duplicate municipality codes")
  if (any(cov_r6$car_cov_share < 0 | cov_r6$car_cov_share > 1, na.rm = TRUE)) stop("car_coverage_by_muni.csv: car_cov_share outside [0, 1]")
  cov_vec <- cov_r6$car_cov_share[match(r6_dt$code_muni, cov_r6$code_muni)]
  cat(sprintf("  P1: rows with NA or missing coverage (treated as not covered): %d / %d\n", sum(is.na(cov_vec)), nrow(r6_dt)))
  cov_vec[is.na(cov_vec)] <- 0
  r6_w <- (1 - cov_vec) * (1 + as.numeric(r6_dt$year < 2014)) / 2
  n_bad_scars <- sum(r6_dt$escaped_area_km2 > 0 & r6_dt$n_escaped_scars < 1)
  if (n_bad_scars > 0) {
    p1_problem <- sprintf("P1 not run: %d rows with escaped area > 0 but n_escaped_scars < 1 (scar-level thinning undefined)", n_bad_scars)
    cat(sprintf("  %s\n", p1_problem))
    r6_w <- NULL
  }
  rm(cov_r6, cov_vec)
}

r6_specs <- list(list(proc = "P2", grid = c(0, 0.05, 0.1, 0.2, 0.3, 0.5), bound = "D4/R4 (pending)", stats = c("rf", "iv_total", "hr_wald")),
                 list(proc = "P4", grid = c(0, 0.1, 0.2, 0.3, 0.5),       bound = "0.2",             stats = c("rf", "iv_total", "hr_wald")))
if (!is.null(r6_w)) {
  r6_specs[[3]] <- list(proc = "P1", grid = c(0, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1), bound = "D7 share (pending)",
                        stats = c("hr_wald"))
}

r6_draws <- data.table(process = character(), delta = numeric(), rep = integer(), statistic = character(),
                       dv = character(), estimate = numeric(), std_error = numeric(), p_value = numeric())
r6_fail <- data.table(process = character(), delta = numeric(), rep = integer(), statistic = character())

set.seed(123)
# Checkpoint (N9): one save per completed grid point; resume skips completed ones
r6_cfg <- list(code = code_md5_of("03_stress_test.R"), rep = as.integer(R6_REP), seed = 123L, procs = sapply(r6_specs, function(x) x$proc),
               grids = lapply(r6_specs, function(x) x$grid), n = nrow(r6_dt))
r6_done <- character(0)
r6_ck <- ckpt_load("stress_r6", r6_cfg)
if (!is.null(r6_ck)) { r6_draws <- r6_ck$r6_draws; r6_fail <- r6_ck$r6_fail; r6_done <- r6_ck$done }
for (sp in r6_specs) {
  for (delta in sp$grid) {
    if (paste(sp$proc, delta) %in% r6_done) next
    n_rep <- if (delta == 0) 1L else R6_REP
    for (rp in seq_len(n_rep)) {
      d <- copy(r6_dt)
      if (delta > 0 && sp$proc == "P1") {
        k_move <- rbinom(nrow(d), size = as.integer(d$n_escaped_scars), prob = delta * r6_w)
        moved <- ifelse(d$n_escaped_scars > 0, d$escaped_area_km2 * k_move / pmax(d$n_escaped_scars, 1), 0)
        set(d, j = "escaped_area_km2", value = d$escaped_area_km2 - moved)
        set(d, j = "contained_area_km2", value = d$contained_area_km2 + moved)
      } else if (delta > 0) {
        for (fam in r6_fams) {
          cnt <- paste0(fam, "_count"); bin <- paste0(fam, "_binary")
          newc <- d[[cnt]]
          pos <- which(newc > 0)
          if (sp$proc == "P2") {
            del <- pos[runif(length(pos)) < delta * r6_fire_q[pos]]
            newc[del] <- 0
          } else {
            mv <- pos[runif(length(pos)) < delta]
            step <- sample(c(-1L, 1L), length(mv), replace = TRUE)
            tgt <- match(paste(d$code_muni[mv], d$t_index[mv] + step), r6_key)
            ok <- !is.na(tgt)
            moved <- newc[mv[ok]]
            newc[mv[ok]] <- 0
            add <- tapply(moved, tgt[ok], sum)
            idx <- as.integer(names(add))
            newc[idx] <- newc[idx] + as.numeric(add)
          }
          set(d, j = cnt, value = newc)
          set(d, j = bin, value = as.integer(newc > 0))
        }
      }
      for (stat in sp$stats) {
        if (stat == "hr_wald") {
          m <- tryCatch(feols(r6_fml_hr, data = d, cluster = ~code_muni + yq, fixef.rm = "singletons"), error = function(e) NULL)
          res <- NULL
          if (!is.null(m)) {
            res <- data.table(dv = character(), estimate = numeric(), std_error = numeric(), p_value = numeric())
            for (k in seq_along(r6_dvs)) {
              mk <- m[[k]]
              b <- coef(mk); V <- vcov(mk)
              if (!all(c("escaped_area_km2", "contained_area_km2") %in% names(b))) { res <- NULL; break }
              dd <- unname(b["escaped_area_km2"] - b["contained_area_km2"])
              se_d <- sqrt(V["escaped_area_km2", "escaped_area_km2"] + V["contained_area_km2", "contained_area_km2"] -
                             2 * V["escaped_area_km2", "contained_area_km2"])
              res <- rbind(res, data.table(dv = r6_dvs[k], estimate = dd, std_error = se_d,
                                           p_value = 2 * pt(-abs(dd / se_d), df = degrees_freedom(mk, "t"))))
            }
          }
        } else {
          res <- st_fit(if (stat == "rf") st_fml_rf(r6_dvs) else st_fml_iv(r6_dvs), d)
        }
        if (is.null(res) || nrow(res) != length(r6_dvs)) {
          r6_fail <- rbind(r6_fail, data.table(process = sp$proc, delta = delta, rep = rp, statistic = stat))
          next
        }
        r6_draws <- rbind(r6_draws, data.table(process = sp$proc, delta = delta, rep = rp, statistic = stat, res))
      }
    }
    cat(sprintf("    %s delta %.2f done\n", sp$proc, delta))
    r6_done <- c(r6_done, paste(sp$proc, delta))
    ckpt_save("stress_r6", r6_cfg, list(r6_draws = r6_draws, r6_fail = r6_fail, done = r6_done),
              sprintf("%s delta %g", sp$proc, delta))
  }
}
rm(r6_dt)
saveRDS(list(draws = r6_draws, failures = r6_fail, seed = 123L), file.path(OUT_DIR, "stress_r6_draws.rds"))
stamp_output(file.path(OUT_DIR, "stress_r6_draws.rds"))

r6_summary <- data.table(process = character(), statistic = character(), dv = character(), delta = numeric(),
                         n_valid = integer(), n_rep = integer(), baseline_estimate = numeric(), baseline_p = numeric(),
                         baseline_sig = logical(), mean_estimate = numeric(), mean_over_baseline = numeric(),
                         share_ci_covers_0 = numeric(), share_sign_flip = numeric(),
                         share_below_half = numeric(), share_sig_status_change = numeric())
for (sp in r6_specs) {
  for (stat in sp$stats) {
    for (v in r6_dvs) {
      base_row <- r6_draws[process == sp$proc & statistic == stat & dv == v & delta == 0]
      if (nrow(base_row) != 1) stop(sprintf("R6: baseline fit missing for %s / %s / %s", sp$proc, stat, v))
      for (dl in sp$grid) {
        dr <- r6_draws[process == sp$proc & statistic == stat & dv == v & delta == dl]
        n_rep <- if (dl == 0) 1L else R6_REP
        if (nrow(dr) < 0.95 * n_rep) {
          stop(sprintf("R6: only %d / %d valid fits for %s / %s / %s at delta %.2f (more than 5%% failed)",
                       nrow(dr), n_rep, sp$proc, stat, v, dl))
        }
        r6_summary <- rbind(r6_summary, data.table(
          process = sp$proc, statistic = stat, dv = v, delta = dl, n_valid = nrow(dr), n_rep = n_rep,
          baseline_estimate = base_row$estimate, baseline_p = base_row$p_value, baseline_sig = base_row$p_value < 0.05,
          mean_estimate = mean(dr$estimate), mean_over_baseline = mean(dr$estimate) / base_row$estimate,
          share_ci_covers_0 = mean(dr$p_value >= 0.05),
          share_sign_flip = mean(sign(dr$estimate) != sign(base_row$estimate)),
          share_below_half = mean(abs(dr$estimate) < 0.5 * abs(base_row$estimate)),
          share_sig_status_change = mean((dr$p_value < 0.05) != (base_row$p_value < 0.05))))
      }
    }
  }
}
r6_tipping <- data.table(process = character(), statistic = character(), dv = character(), criterion = character(),
                         tipping_delta = character(), plausibility_bound = character(), baseline_p = numeric(),
                         baseline_sig = logical())
for (sp in r6_specs) {
  for (stat in sp$stats) {
    crits <- if (stat == "hr_wald") c("share_sig_status_change") else c("share_ci_covers_0", "share_sign_flip", "share_below_half")
    for (v in r6_dvs) {
      ss <- r6_summary[process == sp$proc & statistic == stat & dv == v][order(delta)]
      for (crit in crits) {
        hit <- ss[get(crit) >= 0.5 & delta > 0, delta]
        r6_tipping <- rbind(r6_tipping, data.table(
          process = sp$proc, statistic = stat, dv = v, criterion = crit,
          tipping_delta = if (length(hit) > 0) sprintf("%g", min(hit)) else sprintf("not found in [0, %g]", max(sp$grid)),
          plausibility_bound = sp$bound, baseline_p = ss$baseline_p[1], baseline_sig = ss$baseline_sig[1]))
      }
    }
  }
}
cat("  R6 summary (mean estimate / baseline and share CI covers 0, by delta):\n")
print(r6_summary[delta > 0, .(process, statistic, dv, delta, mean_over_baseline, share_ci_covers_0, baseline_sig)])
cat("  R6 tipping deltas (observed grid crossings; >= 50% of replications):\n")
print(r6_tipping)
if (any(!r6_tipping$baseline_sig)) {
  cat("  NOTE: some R6 baselines are not significant at .05; their 'CI covers 0' tipping values are vacuous.\n")
}
fwrite(r6_summary, file.path(OUT_DIR, "stress_r6_summary.csv"))
stamp_output(file.path(OUT_DIR, "stress_r6_summary.csv"))
fwrite(r6_tipping, file.path(OUT_DIR, "stress_r6_tipping.csv"))
stamp_output(file.path(OUT_DIR, "stress_r6_tipping.csv"))
if (!is.null(p1_problem)) {
  saveRDS(p1_problem, file.path(OUT_DIR, "stress_r6_p1_problem.rds"))
  stamp_output(file.path(OUT_DIR, "stress_r6_p1_problem.rds"))
  stop(sprintf("R6: %s (P2 and P4 results saved)", p1_problem))
}
cat("  R6 done.\n")

cat("\n=== 03_stress_test.R complete ===\n")
