# =============================================================================
# 04_tables.R — LaTeX Table Generation
# =============================================================================
# Expects: OUT_DIR, all_models, robust_models, ar_results, cf_boot_results
# from 01_analysis.R and 02_robustness.R
# =============================================================================

cat("\n\n============================================\n")
cat("04_TABLES: LaTeX OUTPUT\n")
cat("============================================\n\n")

library(fixest)

# Load saved objects if not in environment
# Provenance: reloaded model files must come from the current input data (C-014)
if (!exists("all_models")) {
  check_stamp(file.path(OUT_DIR, "all_models.rds"))
  all_models <- readRDS(file.path(OUT_DIR, "all_models.rds"))
  if (!identical(attr(all_models, "data_md5"), DATA_MD5)) {
    stop(sprintf("all_models.rds provenance mismatch: built from '%s', current data '%s'. Rerun 01_analysis.R",
                 if (is.null(attr(all_models, "data_md5"))) "none (unstamped)" else attr(all_models, "data_md5"), DATA_MD5))
  }
}
if (!exists("robust_models")) {
  rp <- file.path(OUT_DIR, "robust_models.rds")
  if (file.exists(rp)) {
    check_stamp(rp)
    robust_models <- readRDS(rp)
    if (!identical(attr(robust_models, "data_md5"), DATA_MD5)) {
      stop(sprintf("robust_models.rds provenance mismatch: built from '%s', current data '%s'. Rerun 02_robustness.R",
                   if (is.null(attr(robust_models, "data_md5"))) "none (unstamped)" else attr(robust_models, "data_md5"), DATA_MD5))
    }
  } else {
    robust_models <- list()
  }
}

# Create tables subdirectory
tab_dir <- file.path(OUT_DIR, "tables")
dir.create(tab_dir, showWarnings = FALSE, recursive = TRUE)

# Helper to write etable output to .tex file
write_tex <- function(et, filename) {
  filepath <- file.path(tab_dir, filename)
  writeLines(et, filepath)
  cat(sprintf("  Wrote: %s\n", filename))
}

# =============================================================================
# TABLE 1: DESCRIPTIVE STATISTICS
# =============================================================================
cat("--- TABLE 1: DESCRIPTIVE STATISTICS ---\n")

# Descriptive stats are saved as CSV by 01_analysis.R
desc_file <- file.path(OUT_DIR, "descriptive_stats.csv")
if (file.exists(desc_file)) {
  check_stamp(desc_file)
  desc_raw <- fread(desc_file)
  # Transpose: rows = stats (mean, sd, min, max), cols = variables
  desc_vars <- setdiff(names(desc_raw), "stat")
  desc <- data.table(
    variable = desc_vars,
    mean = as.numeric(desc_raw[stat == "mean", ..desc_vars]),
    sd   = as.numeric(desc_raw[stat == "sd",   ..desc_vars]),
    min  = as.numeric(desc_raw[stat == "min",  ..desc_vars]),
    max  = as.numeric(desc_raw[stat == "max",  ..desc_vars]),
    N    = nrow(merged_esc)
  )
}
if (exists("desc") && !is.null(desc)) {
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\caption{Descriptive Statistics}",
    "\\label{tab:descriptives}",
    paste0("\\begin{tabular}{l", paste(rep("c", 5), collapse = ""), "}"),
    "\\toprule",
    "Variable & Mean & SD & Min & Max & N \\\\",
    "\\midrule"
  )
  for (r in seq_len(nrow(desc))) {
    tex_lines <- c(tex_lines, sprintf(
      "%s & %.3f & %.3f & %.3f & %.3f & %s \\\\",
      gsub("_", "\\\\_", desc$variable[r]),
      desc$mean[r], desc$sd[r], desc$min[r], desc$max[r],
      format(desc$N[r], big.mark = ",")))
  }
  tex_lines <- c(tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\end{table}")
  write_tex(tex_lines, "tab_descriptives.tex")
} else {
  cat("  Descriptives not found in all_models; skipping.\n")
}

# =============================================================================
# TABLE 2: NAIVE OLS/PPML (with & without singleton removal)
# =============================================================================
cat("\n--- TABLE 2: NAIVE OLS & PPML ---\n")

# Panel A: OLS Count
naive_ols_names <- c("naive_ols_count_tf", "naive_ols_count_nosing_tf",
                     "naive_ols_log1p_tf",
                     "naive_ols_count_ue", "naive_ols_count_nosing_ue",
                     "naive_ols_log1p_ue")
naive_ols_mods <- all_models[naive_ols_names]
naive_ols_mods <- naive_ols_mods[!sapply(naive_ols_mods, is.null)]

if (length(naive_ols_mods) > 0) {
  et <- etable(naive_ols_mods, tex = TRUE,
               title = "Naive OLS: Escaped Fire Area and Rescue Operations",
               label = "tab:naive_ols",
               headers = list("TF" = 3, "UE" = 3),
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + wr2,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_naive_ols.tex")
}

# Panel B: PPML
naive_ppml_names <- c("naive_ppml_tf", "naive_ppml_nosing_tf",
                      "naive_ppml_ue", "naive_ppml_nosing_ue")
naive_ppml_mods <- all_models[naive_ppml_names]
naive_ppml_mods <- naive_ppml_mods[!sapply(naive_ppml_mods, is.null)]

if (length(naive_ppml_mods) > 0) {
  et <- etable(naive_ppml_mods, tex = TRUE,
               title = "Naive PPML: Escaped Fire Area and Rescue Operations",
               label = "tab:naive_ppml",
               style.tex = style.tex("aer"),
               fitstat = ~ n + sq.cor,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_naive_ppml.tex")
}

# Panel C: OLS Binary
naive_binary_names <- c("naive_ols_binary_tf", "naive_ols_binary_nosing_tf",
                        "naive_ols_binary_ue", "naive_ols_binary_nosing_ue")
naive_bin_mods <- all_models[naive_binary_names]
naive_bin_mods <- naive_bin_mods[!sapply(naive_bin_mods, is.null)]

if (length(naive_bin_mods) > 0) {
  et <- etable(naive_bin_mods, tex = TRUE,
               title = "Naive OLS (Binary): Escaped Fire and Rescue Operations",
               label = "tab:naive_binary",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + wr2,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_naive_binary.tex")
}

# =============================================================================
# TABLE 3: FIRST STAGE
# =============================================================================
cat("\n--- TABLE 3: FIRST STAGE ---\n")

fs_names <- c("fs_escaped", "fs_escaped_nosing", "fs_contained", "fs_contained_nosing", "fs_total", "fs_total_nosing")
fs_mods <- all_models[fs_names]
fs_mods <- fs_mods[!sapply(fs_mods, is.null)]

if (length(fs_mods) > 0) {
  et <- etable(fs_mods, tex = TRUE,
               title = "First Stage: VPD and Fire Area",
               label = "tab:first_stage",
               notes = paste("Standard errors (in parentheses) two-way clustered by municipality and year-quarter.",
                             "Even-numbered columns keep singletons (fixef.rm = \"none\"); identical when there are none."),
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + wr2 + ivwald1,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_first_stage.tex")
}

# =============================================================================
# TABLE 4: 2SLS IV RESULTS
# =============================================================================
cat("\n--- TABLE 4: 2SLS IV ---\n")

iv_names <- c("iv_count_tf", "iv_count_nosing_tf",
              "iv_binary_tf", "iv_binary_nosing_tf",
              "iv_count_ue", "iv_count_nosing_ue",
              "iv_binary_ue", "iv_binary_nosing_ue")
iv_mods <- all_models[iv_names]
iv_mods <- iv_mods[!sapply(iv_mods, is.null)]

if (length(iv_mods) > 0) {
  et <- etable(iv_mods, tex = TRUE,
               title = "2SLS IV: Effect of Escaped Fire on Rescue Operations",
               label = "tab:iv",
               notes = paste("Standard errors (in parentheses) two-way clustered by municipality and year-quarter.",
                             "Even-numbered columns keep singletons (fixef.rm = \"none\"); identical when there are none."),
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + ivwald1,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_iv.tex")
}

# =============================================================================
# TABLE 4B: PROVISIONAL PRIMARY FAMILY, ROMANO-WOLF (C-120)
# =============================================================================
cat("\n--- TABLE 4B: PROVISIONAL PRIMARY FAMILY (RF + total-fire IV), Romano-Wolf ---\n")

# RW is non-fatal in 01 (PART C3): if its status is not ok or the files are
# absent, print unadjusted (muni-clustered) p with "RW not available (see log)"
rw_file <- file.path(OUT_DIR, "rw_primary_family.csv")
rw_status_file <- file.path(OUT_DIR, "rw_primary_family_status.csv")
rw_status <- "rw_primary_family_status.csv not found"
if (file.exists(rw_status_file)) {
  check_stamp(rw_status_file)
  rw_status <- fread(rw_status_file)$status[1]
}
rw_ok <- identical(rw_status, "ok") && file.exists(rw_file)
if (file.exists(rw_file)) {
  check_stamp(rw_file)
  rw_tab <- fread(rw_file)
} else {
  # Fall back to the family models saved in all_models (muni-clustered SE / p)
  rw_tab <- data.table(estimator = character(), form = character(), dv = character(), coef = numeric(),
                       se_twoway = numeric(), p_twoway = numeric(),
                       se = numeric(), p_unadj = numeric(), p_rw = numeric(), n_obs = integer(), B = integer(), n_valid = integer())
  fam_dv <- sub("^rf_count_", "", grep("^rf_count_", names(all_models), value = TRUE))
  for (est in c("rf", "iv_total")) {
    for (form in c("count", "binary")) {
      for (dv in fam_dv) {
        m <- all_models[[paste0(est, "_", form, "_", dv)]]
        if (is.null(m)) next
        # Needs merged_esc (master.R loads it before any stage); NA if unavailable
        se_m <- tryCatch(unname(se(m, cluster = ~code_muni)[1]), error = function(e) { cat("  4B fallback SE error:", conditionMessage(e), "\n"); NA_real_ })
        p_m <- tryCatch(unname(pvalue(m, cluster = ~code_muni)[1]), error = function(e) NA_real_)
        se_tw <- tryCatch(unname(se(m, cluster = ~code_muni + yq)[1]), error = function(e) NA_real_)
        p_tw <- tryCatch(unname(pvalue(m, cluster = ~code_muni + yq)[1]), error = function(e) NA_real_)
        rw_tab <- rbind(rw_tab, data.table(estimator = est, form = form, dv = dv, coef = unname(coef(m)[1]),
                                           se_twoway = se_tw, p_twoway = p_tw,
                                           se = se_m, p_unadj = p_m,
                                           p_rw = NA_real_, n_obs = nobs(m), B = NA_integer_, n_valid = NA_integer_))
      }
    }
  }
  rw_tab[, p_holm_twoway := stats::p.adjust(p_twoway, method = "holm")]
}
# Headline (RT-01): two-way p with Holm over the family; must be present
if (!all(c("se_twoway", "p_twoway", "p_holm_twoway") %in% names(rw_tab))) {
  stop("rw_primary_family.csv lacks the two-way columns (se_twoway, p_twoway, p_holm_twoway): rerun 01_analysis.R")
}
if (!rw_ok) {
  rw_tab[, p_rw := NA_real_]
  cat(sprintf("  WARNING: Romano-Wolf p not available (%s); Table 4B shows the two-way headline (p, Holm p) without the RW comparison column\n", rw_status))
}
tex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\begin{threeparttable}",
  "\\caption{Provisional Primary Family: Reduced Form and Total-Fire IV, Two-Way Clustered and Multiplicity-Adjusted $p$-values}",
  "\\label{tab:primary_family_rw}",
  "\\begin{tabular}{lllcccccc}",
  "\\toprule",
  " & & & & \\multicolumn{3}{c}{Two-way clustered (headline)} & \\multicolumn{1}{c}{Municipality} & \\\\",
  "\\cmidrule(lr){5-7}\\cmidrule(lr){8-8}",
  "Estimator & Outcome & Form & Coef. & SE & $p$ & Holm $p$ & Romano--Wolf $p$ & N \\\\",
  "\\midrule")
for (r in seq_len(nrow(rw_tab))) {
  tex_lines <- c(tex_lines, sprintf("%s & %s & %s & %.4f & %.4f & %.4f & %.4f & %s & %s \\\\",
    if (rw_tab$estimator[r] == "rf") "Reduced form (VPD)" else "IV (total fire area)",
    toupper(rw_tab$dv[r]), rw_tab$form[r], rw_tab$coef[r], rw_tab$se_twoway[r], rw_tab$p_twoway[r],
    rw_tab$p_holm_twoway[r],
    if (is.na(rw_tab$p_rw[r])) "--" else sprintf("%.4f", rw_tab$p_rw[r]),
    format(rw_tab$n_obs[r], big.mark = ",")))
}
tex_lines <- c(tex_lines,
  "\\bottomrule",
  "\\end{tabular}",
  "\\begin{tablenotes}[flushleft]",
  "\\small",
  "\\item \\textit{Notes:} Provisional primary family (8 hypotheses), to be revisited after diagnostic D3.",
  "Headline: SEs and $p$ two-way clustered by municipality and year-quarter; Holm $p$ adjusts these over the 8 hypotheses.",
  if (rw_ok) sprintf("Romano--Wolf step-down $p$ (comparison): municipality-cluster pairs bootstrap-$t$, B = %d (%d valid), seed 123, studentised with SEs clustered by municipality only.",
                    rw_tab$B[1], rw_tab$n_valid[1]) else
    "Romano--Wolf $p$ (comparison): RW not available (see log).",
  "Romano--Wolf inference is municipality-clustered and ignores quarter-level (cross-sectional) dependence, so it is not the headline.",
  "With one instrument, the total-fire IV coefficient is the reduced form divided by the first stage, so its null",
  "equals the reduced-form null: the 8 hypotheses are 4 distinct nulls.",
  "Municipality and year-quarter fixed effects.",
  "\\end{tablenotes}",
  "\\end{threeparttable}",
  "\\end{table}")
write_tex(tex_lines, "tab_primary_family_rw.tex")

# =============================================================================
# TABLE 5: CF IV-POISSON (manual from bootstrap)
# =============================================================================
cat("\n--- TABLE 5: CF IV-POISSON ---\n")

cf_file <- file.path(OUT_DIR, "cf_bootstrap_results.rds")
cf_state_file <- file.path(OUT_DIR, "cf_bootstrap_state_results.rds")
if (file.exists(cf_file)) {
  check_stamp(cf_file)
  cf_boot <- readRDS(cf_file)
  # State-block bootstrap (robustness, C-113); required alongside the headline
  if (!file.exists(cf_state_file)) stop("cf_bootstrap_state_results.rds not found; rerun 01_analysis.R")
  check_stamp(cf_state_file)
  cf_boot_state <- readRDS(cf_state_file)

  # Valid (not requested) replications, saved by 01_analysis.R (C-003)
  for (nm in c("tf", "ue")) {
    for (bl in list(list(b = cf_boot, f = "cf_bootstrap_results.rds"),
                    list(b = cf_boot_state, f = "cf_bootstrap_state_results.rds"))) {
      bm <- bl$b[[nm]]
      if (is.null(bm) || is.null(attr(bm, "n_valid"))) {
        stop(sprintf("%s has no n_valid for '%s'; rerun 01_analysis.R", bl$f, nm))
      }
    }
  }

  # Percentile CIs throughout (C-113); point estimates from the full-sample CF fit
  fmt_ci <- function(bm, coef_name) {
    q <- quantile(bm[, coef_name], c(0.025, 0.975), na.rm = TRUE)
    sprintf("[%.4f, %.4f]", q[1], q[2])
  }
  # The headline full-sample CF fits must exist: no fallback cell (C-003, round 2)
  for (nm in c("tf", "ue")) {
    if (is.null(all_models[[paste0("cf_poisson_", nm)]])) {
      stop(sprintf("all_models has no cf_poisson_%s (full-sample CF fit failed); rerun 01_analysis.R", nm))
    }
  }
  pt_cell <- function(nm, coef_full) {
    m <- all_models[[paste0("cf_poisson_", nm)]]
    sprintf("%.4f", coef(m)[coef_full])
  }
  # Poisson first-stage variant (PART D1B, round 3): not fatal; a missing file or
  # an outcome whose status is not "ok" prints "not available (see log)"
  ppmlfs_file <- file.path(OUT_DIR, "cf_ppmlfs_results.rds")
  ppmlfs <- list()
  if (file.exists(ppmlfs_file)) {
    check_stamp(ppmlfs_file)
    ppmlfs <- readRDS(ppmlfs_file)
  } else {
    cat("  cf_ppmlfs_results.rds not found: Poisson first-stage variant reported as not available (see 01 log)\n")
  }
  na_cell <- "not available (see log)"
  p_ok <- function(nm) !is.null(ppmlfs[[nm]]) && identical(ppmlfs[[nm]]$status, "ok")
  for (nm in c("tf", "ue")) {
    if (!p_ok(nm)) cat(sprintf("  Poisson first-stage variant (%s) not available: %s\n", nm,
                               if (is.null(ppmlfs[[nm]])) "no results" else ppmlfs[[nm]]$status))
  }
  p_pt <- function(nm, coef_full) if (p_ok(nm)) sprintf("%.4f", ppmlfs[[nm]]$coef[coef_full]) else na_cell
  p_ci <- function(nm, coef_name) if (p_ok(nm)) fmt_ci(ppmlfs[[nm]]$bmat, coef_name) else na_cell
  p_valid <- function(nm) if (p_ok(nm)) sprintf("%d / %d", ppmlfs[[nm]]$n_valid, ppmlfs[[nm]]$n_boot) else na_cell
  p_n <- function(nm) if (p_ok(nm)) format(ppmlfs[[nm]]$nobs, big.mark = ",") else na_cell

  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begin{threeparttable}",
    "\\caption{Control Function IV-Poisson: Effect of Escaped Fire on Rescue Operations}",
    "\\label{tab:cf_poisson}",
    "\\begin{tabular}{lcc}",
    "\\toprule",
    " & TF & UE \\\\",
    "\\midrule",
    sprintf("Escaped area & %s & %s \\\\", pt_cell("tf", "escaped_area_km2"), pt_cell("ue", "escaped_area_km2")),
    sprintf("\\quad 95\\%% CI, municipality bootstrap (headline) & %s & %s \\\\",
            fmt_ci(cf_boot$tf, "escaped_area_km2"), fmt_ci(cf_boot$ue, "escaped_area_km2")),
    sprintf("\\quad 95\\%% CI, state-block bootstrap & %s & %s \\\\",
            fmt_ci(cf_boot_state$tf, "escaped_area_km2"), fmt_ci(cf_boot_state$ue, "escaped_area_km2")),
    sprintf("First-stage residual & %s & %s \\\\", pt_cell("tf", "resid_fs_full"), pt_cell("ue", "resid_fs_full")),
    sprintf("\\quad 95\\%% CI, municipality bootstrap & %s & %s \\\\",
            fmt_ci(cf_boot$tf, "resid_fs"), fmt_ci(cf_boot$ue, "resid_fs")),
    sprintf("\\quad 95\\%% CI, state-block bootstrap & %s & %s \\\\",
            fmt_ci(cf_boot_state$tf, "resid_fs"), fmt_ci(cf_boot_state$ue, "resid_fs")),
    sprintf("N (OLS first stage, headline) & %s & %s \\\\",
            format(nobs(all_models$cf_poisson_tf), big.mark = ","), format(nobs(all_models$cf_poisson_ue), big.mark = ",")),
    "\\midrule",
    "\\multicolumn{3}{l}{\\textit{Variant: Poisson first stage (generalized residual $y - e^{x\\hat b}$)}} \\\\",
    sprintf("Escaped area & %s & %s \\\\", p_pt("tf", "escaped_area_km2"), p_pt("ue", "escaped_area_km2")),
    sprintf("\\quad 95\\%% CI, municipality bootstrap & %s & %s \\\\",
            p_ci("tf", "escaped_area_km2"), p_ci("ue", "escaped_area_km2")),
    sprintf("First-stage generalized residual & %s & %s \\\\", p_pt("tf", "resid_ppmlfs_full"), p_pt("ue", "resid_ppmlfs_full")),
    sprintf("\\quad 95\\%% CI, municipality bootstrap & %s & %s \\\\",
            p_ci("tf", "resid_ppmlfs"), p_ci("ue", "resid_ppmlfs")),
    sprintf("Valid bootstrap replications (Poisson first stage) & %s & %s \\\\", p_valid("tf"), p_valid("ue")),
    sprintf("N (Poisson first stage; ever-escaped municipalities) & %s & %s \\\\", p_n("tf"), p_n("ue")),
    "\\midrule",
    sprintf("Valid bootstrap replications (municipality) & %d / %d & %d / %d \\\\",
            attr(cf_boot$tf, "n_valid"), attr(cf_boot$tf, "n_boot"),
            attr(cf_boot$ue, "n_valid"), attr(cf_boot$ue, "n_boot")),
    sprintf("Valid bootstrap replications (state block) & %d / %d & %d / %d \\\\",
            attr(cf_boot_state$tf, "n_valid"), attr(cf_boot_state$tf, "n_boot"),
            attr(cf_boot_state$ue, "n_valid"), attr(cf_boot_state$ue, "n_boot")),
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    "\\item \\textit{Notes:} Control function approach (Wooldridge, 2015).",
    "OLS first stage, Poisson second stage with first-stage residuals.",
    "Percentile bootstrap CIs. Headline: municipality-cluster resampling;",
    "robustness: resampling whole states. The residual coefficient tests endogeneity",
    "only if the instrument is valid. State-block CIs rest on few clusters (about 27 states),",
    "so percentile intervals can be unreliable (undercoverage); read them as a robustness check.",
    "Variant: Poisson (PPML) first stage of escaped area on VPD with the same fixed effects, its",
    "generalized residual in the second stage, bootstrapped on the same municipality draws. The PPML first stage",
    "drops municipalities with zero escaped area in every quarter, so the variant is estimated on ever-escaped",
    "municipalities only and its N differs from the headline N.",
    "Municipality and year-quarter fixed effects included.",
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}")
  write_tex(tex_lines, "tab_cf_poisson.tex")
} else {
  cat("  cf_bootstrap_results.rds not found; skipping.\n")
}

# =============================================================================
# TABLE 6: HORSE RACE
# =============================================================================
cat("\n--- TABLE 6: HORSE RACE ---\n")

hr_names <- c("hr_count_tf", "hr_count_nosing_tf",
              "hr_ppml_tf", "hr_ppml_nosing_tf",
              "hr_binary_tf",
              "hr_count_ue", "hr_count_nosing_ue",
              "hr_ppml_ue", "hr_ppml_nosing_ue",
              "hr_binary_ue")
hr_mods <- all_models[hr_names]
hr_mods <- hr_mods[!sapply(hr_mods, is.null)]

if (length(hr_mods) > 0) {
  # Wald p-values (H0: beta_escaped = beta_contained) from 01_analysis.R (C-110)
  wald_file <- file.path(OUT_DIR, "hr_wald_tests.csv")
  if (!file.exists(wald_file)) stop("hr_wald_tests.csv not found; rerun 01_analysis.R")
  check_stamp(wald_file)
  hr_wald_tab <- fread(wald_file)
  wald_p <- character(0)
  for (nm in names(hr_mods)) {
    pw <- hr_wald_tab[model == nm, p_value]
    if (length(pw) != 1) stop(sprintf("hr_wald_tests.csv has no single row for %s; rerun 01_analysis.R", nm))
    wald_p <- c(wald_p, sprintf("%.4f", pw))
  }
  et <- etable(hr_mods, tex = TRUE,
               title = "Horse Race (Associational): Escaped, Contained and Uncovered Fire Area",
               label = "tab:horse_race",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               extralines = list("Wald $p$: $\\beta_{esc} = \\beta_{con}$" = wald_p),
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"),
               notes = paste("Associational: uninstrumented OLS/PPML, not causal estimates.",
                             "Wald test of equal escaped and contained coefficients uses each model's",
                             "two-way clustered covariance."))
  write_tex(et, "tab_horse_race.tex")
}

# =============================================================================
# TABLE 7: ROBUSTNESS — ALTERNATIVE MEASURES
# =============================================================================
cat("\n--- TABLE 7: ALTERNATIVE ESCAPE MEASURES ---\n")

alt_names <- grep("^alt_", names(robust_models), value = TRUE)
alt_mods <- robust_models[alt_names]
alt_mods <- alt_mods[!sapply(alt_mods, is.null)]

if (length(alt_mods) > 0) {
  et <- etable(alt_mods, tex = TRUE,
               title = "Robustness: Alternative Escape Measures",
               label = "tab:alt_measures",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               # escaped_intensive is log(1 + escaped area) including zeros, not an intensive margin (C-121)
               dict = c(escaped_intensive = "log(1 + escaped area, km2)",
                        escaped_share_area = "Escaped area / municipal area"),
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_alt_measures.tex")
}

# =============================================================================
# TABLE 8: CONTAINED-FIRE IV (rescaling check, NOT a placebo) (C-102)
# =============================================================================
cat("\n--- TABLE 8: CONTAINED-FIRE IV (rescaling check, not a placebo) ---\n")

contained_names <- grep("^contained_check_", names(robust_models), value = TRUE)
contained_mods <- robust_models[contained_names]
contained_mods <- contained_mods[!sapply(contained_mods, is.null)]

if (length(contained_mods) > 0) {
  et <- etable(contained_mods, tex = TRUE,
               title = "Contained-Fire IV: A Rescaling of the Same Reduced Form (Not a Placebo)",
               label = "tab:contained_check",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + ivwald1,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"),
               notes = paste("With a single instrument the contained-fire IV equals the reduced form",
                             "divided by the contained-fire first stage. It is significant whenever the",
                             "reduced form is, so it is not a placebo test."))
  write_tex(et, "tab_contained_check.tex")
}

# =============================================================================
# TABLE 8B: PLACEBOS (C-102): P-a lead, P-b lagged outcome; P-c inference check
# =============================================================================
cat("\n--- TABLE 8B: PLACEBOS ---\n")

timing_names <- grep("^placebo_(lead|lagdv)_", names(robust_models), value = TRUE)
timing_mods <- robust_models[timing_names]
timing_mods <- timing_mods[!sapply(timing_mods, is.null)]

if (length(timing_mods) > 0) {
  et <- etable(timing_mods, tex = TRUE,
               title = "Timing Placebos: Lead VPD (P-a) and Lagged Outcome (P-b)",
               label = "tab:placebo_timing",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"),
               notes = paste("P-a: outcome at t on VPD at t and t+1; fails if the lead is significant with",
                             "at least half the contemporaneous magnitude. P-b: outcome at t-1 on VPD at t,",
                             "controlling for VPD at t-1; fails if VPD at t is significant. Reduced forms (no IV)."))
  write_tex(et, "tab_placebo_timing.tex")
}

perm_file <- file.path(OUT_DIR, "placebo_permutation.csv")
if (file.exists(perm_file)) {
  check_stamp(perm_file)
  perm <- fread(perm_file)
  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begin{threeparttable}",
    "\\caption{Inference Check (State-Year Permutation of VPD): Reduced Form}",
    "\\label{tab:placebo_permutation}",
    "\\begin{tabular}{llccc}",
    "\\toprule",
    "Outcome & Statistic & Observed $t$ & Valid draws & Permutation $p$ \\\\",
    "\\midrule")
  for (r in seq_len(nrow(perm))) {
    tex_lines <- c(tex_lines, sprintf("%s & %s & %.3f & %d / %d & %.4f \\\\",
      gsub("_", "\\\\_", perm$dv[r]),
      if (perm$statistic[r] == "rf") "Reduced form" else stop("placebo_permutation.csv: unexpected statistic; rerun 02_robustness.R"),
      perm$t_obs[r], perm$n_valid[r], perm$n_perm[r], perm$p_perm[r]))
  }
  tex_lines <- c(tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    "\\item \\textit{Notes:} An inference check, not a placebo. Each draw permutes the years of",
    "residualised VPD (municipality and year-quarter FE removed) as 4-quarter blocks, with the",
    "same permutation for all states and municipalities. Statistic: two-way clustered $t$ of the reduced form.",
    "$p = (1 + \\#\\{|t^*| \\geq |t|\\})/(1 + B)$. Seed 123.",
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}")
  write_tex(tex_lines, "tab_placebo_permutation.tex")
} else {
  cat("  placebo_permutation.csv not found; skipping.\n")
}

# =============================================================================
# TABLE 9: ROBUSTNESS — EXCLUDE UNCOVERED
# =============================================================================
cat("\n--- TABLE 9: EXCLUDING HIGH-UNCOVERED MUNICIPALITIES ---\n")

excl_names <- grep("^excl_uncov", names(robust_models), value = TRUE)
excl_mods <- robust_models[excl_names]
excl_mods <- excl_mods[!sapply(excl_mods, is.null)]

if (length(excl_mods) > 0) {
  et <- etable(excl_mods, tex = TRUE,
               title = "Robustness: Excluding High-Uncovered Municipalities",
               label = "tab:excl_uncovered",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + ivwald1,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_excl_uncovered.tex")
}

# =============================================================================
# TABLE 9B: ROBUSTNESS — CAR-COVERED MUNICIPALITIES (C-117)
# =============================================================================
cat("\n--- TABLE 9B: CAR-COVERED MUNICIPALITIES ---\n")

carcov_names <- grep("^car_cov[0-9]+_", names(robust_models), value = TRUE)
carcov_mods <- robust_models[carcov_names]
carcov_mods <- carcov_mods[!sapply(carcov_mods, is.null)]

if (length(carcov_mods) > 0) {
  et <- etable(carcov_mods, tex = TRUE,
               title = "Robustness: Municipalities with CAR Coverage Above a Threshold",
               label = "tab:car_covered",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2 + ivwald1,
               notes = paste("Sample restricted to municipalities whose share of area under CAR polygons",
                             "(2026 snapshot; not based on fire) is at least 25%, 50% or 75%.",
                             "Reduced form (VPD) and IV (total fire area instrumented by VPD) on each",
                             "restricted sample. Municipality and year-quarter FE."))
  write_tex(et, "tab_car_covered.tex")
} else {
  cat("  No CAR-coverage models (car_coverage_by_muni.csv absent or fits failed); table skipped.\n")
}

# =============================================================================
# TABLE 10: ROBUSTNESS — STATE-QUARTER LEAVE-ONE-OUT CONTROL; CONTIGUITY SLX (C-116)
# =============================================================================
cat("\n--- TABLE 10: STATE-QUARTER LEAVE-ONE-OUT CONTROL ---\n")

stateq_names <- grep("^stateq_loo_", names(robust_models), value = TRUE)
stateq_mods <- robust_models[stateq_names]
stateq_mods <- stateq_mods[!sapply(stateq_mods, is.null)]

if (length(stateq_mods) > 0) {
  et <- etable(stateq_mods, tex = TRUE,
               title = "Robustness: State-Quarter Leave-One-Out Control (Not a Spatial Lag)",
               label = "tab:stateq_loo",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"),
               notes = paste("Control: mean escaped area of the other municipalities in the same state",
                             "and quarter (uninstrumented). It ignores contiguity; see the SLX table."))
  write_tex(et, "tab_stateq_loo.tex")
}

slx_names <- grep("^slx_rf_", names(robust_models), value = TRUE)
slx_mods <- robust_models[slx_names]
slx_mods <- slx_mods[!sapply(slx_mods, is.null)]
if (length(slx_mods) > 0) {
  et <- etable(slx_mods, tex = TRUE,
               title = "Robustness: Contiguity Neighbour VPD (SLX Reduced Form)",
               label = "tab:slx",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               notes = paste("Own VPD and the mean VPD of queen-contiguous neighbours in the same quarter.",
                             "Municipalities with no neighbour in the sample are dropped.",
                             "Municipality and year-quarter FE; two-way clustering."))
  write_tex(et, "tab_slx.tex")
} else {
  cat("  No SLX models (muni_adjacency.csv absent or fits failed); SLX table skipped.\n")
}

# =============================================================================
# TABLE 11: ROBUSTNESS — SEASONALITY
# =============================================================================
cat("\n--- TABLE 11: SEASONALITY ---\n")

season_names <- grep("^season_", names(robust_models), value = TRUE)
season_mods <- robust_models[season_names]
season_mods <- season_mods[!sapply(season_mods, is.null)]

if (length(season_mods) > 0) {
  et <- etable(season_mods, tex = TRUE,
               title = "Robustness: Quarter-Specific Effects of Escaped Fire",
               label = "tab:seasonality",
               style.tex = style.tex("aer"),
               fitstat = ~ n + r2,
               fixef.group = list("Municipality FE" = "code_muni",
                                  "Year-Quarter FE" = "yq"))
  write_tex(et, "tab_seasonality.tex")
}

# =============================================================================
# TABLE 11B: APPENDIX — STATE x YEAR-QUARTER FE (C-103)
# =============================================================================
cat("\n--- TABLE 11B: APPENDIX STATE x YEAR-QUARTER FE ---\n")

for (lab in c("tf", "ue")) {
  ufyq_names <- c(paste0("ufyq_rf_base_count_", lab), paste0("ufyq_rf_count_", lab),
                  paste0("ufyq_rf_base_binary_", lab), paste0("ufyq_rf_binary_", lab))
  ufyq_mods <- robust_models[ufyq_names]
  # Baseline total-fire IV from 01 next to the uf^yq total-fire IV
  ufyq_mods[[paste0("iv_total_count_", lab)]]    <- all_models[[paste0("iv_total_count_", lab)]]
  ufyq_mods[[paste0("ufyq_ivtot_count_", lab)]]  <- robust_models[[paste0("ufyq_ivtot_count_", lab)]]
  ufyq_mods[[paste0("iv_total_binary_", lab)]]   <- all_models[[paste0("iv_total_binary_", lab)]]
  ufyq_mods[[paste0("ufyq_ivtot_binary_", lab)]] <- robust_models[[paste0("ufyq_ivtot_binary_", lab)]]
  ufyq_mods <- ufyq_mods[!sapply(ufyq_mods, is.null)]
  if (length(ufyq_mods) > 0) {
    et <- etable(ufyq_mods, tex = TRUE,
                 title = sprintf("Appendix: State $\\times$ Year-Quarter Fixed Effects (%s)", toupper(lab)),
                 label = sprintf("tab:app_ufyq_%s", lab),
                 style.tex = style.tex("aer"),
                 fitstat = ~ n + r2,
                 notes = paste("Appendix diagnostic, not a headline specification. Pairs of columns:",
                               "baseline municipality + year-quarter FE, then municipality + state",
                               "$\\times$ year-quarter FE. Reduced form (VPD) and IV (total fire area",
                               "instrumented by VPD). Two-way clustering on municipality and year-quarter."))
    write_tex(et, sprintf("tab_app_ufyq_%s.tex", lab))
  }
}

# =============================================================================
# TABLE 11C: START-YEAR SENSITIVITY (C-107)
# =============================================================================
cat("\n--- TABLE 11C: START-YEAR SENSITIVITY ---\n")

for (lab in c("tf", "ue")) {
  for (est in c("rf", "ivtot")) {
    sy_mods <- list()
    # Baseline (full sample): RF from 02 CHECK 9, total-fire IV from 01
    for (form in c("count", "binary")) {
      sy_mods[[paste0("base_", form)]] <- if (est == "rf") robust_models[[paste0("ufyq_rf_base_", form, "_", lab)]] else all_models[[paste0("iv_total_", form, "_", lab)]]
      for (start_yr in c(2014L, 2016L, 2019L)) {
        sy_mods[[paste0("start", start_yr, "_", form)]] <- robust_models[[paste0("start", start_yr, "_", est, "_", form, "_", lab)]]
      }
    }
    sy_mods <- sy_mods[!sapply(sy_mods, is.null)]
    if (length(sy_mods) > 0) {
      et <- etable(sy_mods, tex = TRUE,
                   title = sprintf("Start-Year Sensitivity: %s, %s", toupper(lab),
                                   if (est == "rf") "Reduced Form" else "IV (Total Fire Area)"),
                   label = sprintf("tab:start_year_%s_%s", est, lab),
                   style.tex = style.tex("aer"),
                   fitstat = ~ n + r2,
                   notes = paste("Columns: full sample (baseline), then samples starting in 2014, 2016 and 2019;",
                                 "count outcome first, then binary. Municipality and year-quarter FE;",
                                 "two-way clustering on municipality and year-quarter."))
      write_tex(et, sprintf("tab_start_year_%s_%s.tex", est, lab))
    }
  }
}

# =============================================================================
# TABLE 11D: LAGGED EXPOSURE (C-109)
# =============================================================================
cat("\n--- TABLE 11D: LAGGED EXPOSURE ---\n")

for (lab in c("tf", "ue")) {
  lag_mods <- list()
  for (est in c("rf", "ivtot")) {
    for (form in c("count", "binary")) {
      for (k in 1:2) {
        lag_mods[[paste0("lag", k, "_", est, "_", form)]] <- robust_models[[paste0("lag", k, "_", est, "_", form, "_", lab)]]
      }
    }
  }
  for (form in c("count", "binary")) {
    lag_mods[[paste0("lagj_rf_", form)]] <- robust_models[[paste0("lagj_rf_", form, "_", lab)]]
  }
  lag_mods <- lag_mods[!sapply(lag_mods, is.null)]
  if (length(lag_mods) > 0) {
    et <- etable(lag_mods, tex = TRUE,
                 title = sprintf("Lagged Exposure (1 and 2 Quarters): %s", toupper(lab)),
                 label = sprintf("tab:lagged_exposure_%s", lab),
                 style.tex = style.tex("aer"),
                 fitstat = ~ n + r2 + ivwald1,
                 notes = paste("Outcome at quarter t on exposure at t-1 or t-2 (one lag per column).",
                               "Reduced form on lagged VPD; IV: lagged total fire area instrumented by lagged VPD",
                               "(first-stage Wald F, two-way clustered, reported for the IV columns).",
                               "Last two columns: joint reduced form with VPD at t, t-1 and t-2 (rows where both",
                               "lags exist; count, then binary). Municipality and year-quarter FE; two-way clustering.",
                               "VPD is persistent across quarters, so each separate-lag column also picks up VPD at",
                               "the other quarters; read the separate-lag columns together with the joint reduced form."))
    write_tex(et, sprintf("tab_lagged_exposure_%s.tex", lab))
  }
}

# =============================================================================
# TABLE 12: ANDERSON-RUBIN CONFIDENCE SETS
# =============================================================================
cat("\n--- TABLE 12: ANDERSON-RUBIN CONFIDENCE SETS ---\n")

ar_file <- file.path(OUT_DIR, "ar_confidence_sets.rds")
if (file.exists(ar_file)) {
  check_stamp(ar_file)
  ar_results <- readRDS(ar_file)

  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begin{threeparttable}",
    "\\caption{Anderson--Rubin Confidence Sets}",
    "\\label{tab:ar_ci}",
    "\\begin{tabular}{lcccl}",
    "\\toprule",
    "Specification & 2SLS Point Est. & AR 95\\% CI Low & AR 95\\% CI High & Set shape \\\\",
    "\\midrule"
  )

  for (nm in names(ar_results)) {
    ar <- ar_results[[nm]]
    label_clean <- gsub("_", " ", nm)
    label_clean <- tools::toTitleCase(label_clean)
    if (is.null(ar$shape)) stop("ar_confidence_sets.rds lacks set-shape flags; rerun 02_robustness.R")
    lo_str <- if (is.na(ar$ci_low)) "--" else if (is.infinite(ar$ci_low)) "$-\\infty$" else sprintf("%.6f", ar$ci_low)
    hi_str <- if (is.na(ar$ci_high)) "--" else if (is.infinite(ar$ci_high)) "$\\infty$" else sprintf("%.6f", ar$ci_high)
    tex_lines <- c(tex_lines, sprintf(
      "%s & %.6f & %s & %s & %s \\\\",
      label_clean, ar$point, lo_str, hi_str, ar$shape))
  }

  tex_lines <- c(tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    "\\item \\textit{Notes:} Anderson--Rubin confidence sets invert the AR test",
    "over a grid of 801 values spanning the 2SLS point estimate $\\pm 20|\\hat\\beta|$.",
    "Low/High are the outermost accepted grid values. Unbounded sets (first-stage test does not",
    "reject at 5\\%, the AR limit as $|\\beta_0| \\to \\infty$) accept both tails and show $\\pm\\infty$;",
    "the set is the real line minus the excluded gap listed under Set shape (hull of rejected grid",
    "values; ``extends beyond grid'' when the gap end lies outside the grid). Components count",
    "off-grid tails. Disjoint sets: accepted values form several intervals.",
    "Robust to weak instruments. Municipality and year-quarter fixed effects included.",
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}")
  write_tex(tex_lines, "tab_ar_ci.tex")
} else {
  cat("  AR results file not found; skipping.\n")
}

# =============================================================================
# TABLE 13: LEAVE-ONE-OUT SUMMARY
# =============================================================================
cat("\n--- TABLE 13: LEAVE-ONE-OUT BY STATE ---\n")

loo_file <- file.path(OUT_DIR, "leave_one_out_state.csv")
if (file.exists(loo_file)) {
  check_stamp(loo_file)
  loo <- fread(loo_file)

  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begin{threeparttable}",
    "\\caption{Leave-One-State-Out Influence Check: IV Results}",
    "\\label{tab:loo_state}",
    "\\begin{tabular}{lcccc}",
    "\\toprule",
    " & \\multicolumn{2}{c}{IV Count} & \\multicolumn{2}{c}{IV Binary} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "State Dropped & Coef. & $p$-value & Coef. & $p$-value \\\\",
    "\\midrule"
  )

  states <- sort(unique(loo$state_dropped))
  panel_titles <- c(tf = "Panel A: TF", ue = "Panel B: UE")
  for (lab in c("tf", "ue")) {
    tex_lines <- c(tex_lines, sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", panel_titles[[lab]]))
    for (st in states) {
      row_c <- loo[state_dropped == st & dv == lab & spec == "iv_count"]
      row_b <- loo[state_dropped == st & dv == lab & spec == "iv_binary"]
      if (nrow(row_c) > 0 & nrow(row_b) > 0) {
        tex_lines <- c(tex_lines, sprintf(
          "%d & %.4f & %.3f & %.4f & %.3f \\\\",
          st, row_c$coef_escaped, row_c$pval_escaped,
          row_b$coef_escaped, row_b$pval_escaped))
      }
    }
  }

  tex_lines <- c(tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    "\\item \\textit{Notes:} Each row drops one state (first 2 digits of municipality code).",
    "An influence check: shows whether a single state drives the estimate; not a test of identification.",
    "Dependent variables: TF (Panel A) and UE (Panel B), count / binary.",
    "Two-way clustering on municipality and year-quarter.",
    "Municipality and year-quarter fixed effects included.",
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}")
  write_tex(tex_lines, "tab_loo_state.tex")
} else {
  cat("  LOO file not found; skipping.\n")
}

# =============================================================================
# TABLE 14: STRESS TEST TIPPING POINTS
# =============================================================================
cat("\n--- TABLE 14: STRESS TEST TIPPING POINTS ---\n")

tp_file <- file.path(OUT_DIR, "stress_tipping_summary.csv")
if (file.exists(tp_file)) {
  check_stamp(tp_file)
  tp <- fread(tp_file)

  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begin{threeparttable}",
    "\\caption{Measurement Perturbation Tipping Points (stressTestR)}",
    "\\label{tab:stress_tipping}",
    "\\begin{tabular}{llc}",
    "\\toprule",
    "Model & Perturbation & Tipping SD \\\\",
    "\\midrule"
  )

  for (r in seq_len(nrow(tp))) {
    model_clean <- gsub("_", " ", tp$model[r])
    if (is.na(tp$tipping_sd[r]) || !("grid_max" %in% names(tp))) {
      stop("stress_tipping_summary.csv has NA tipping_sd or no grid_max; rerun 03_stress_test.R")
    }
    tipping_str <- if (is.infinite(tp$tipping_sd[r])) sprintf("not found in [0, %s]", tp$grid_max[r]) else sprintf("%.3f", tp$tipping_sd[r])
    tex_lines <- c(tex_lines, sprintf(
      "%s & %s & %s \\\\",
      model_clean, tp$perturbation[r], tipping_str))
  }

  tex_lines <- c(tex_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\begin{tablenotes}[flushleft]",
    "\\small",
    "\\item \\textit{Notes:} Tipping SD is the measurement error standard deviation",
    "at which $\\geq$50\\% of replications lose statistical significance.",
    sprintf("Based on %d replications per grid point.", STRESS_REP),
    "\\end{tablenotes}",
    "\\end{threeparttable}",
    "\\end{table}")
  write_tex(tex_lines, "tab_stress_tipping.tex")
} else {
  cat("  Tipping-point summary not found; skipping.\n")
}

# =============================================================================
# TABLE 15: S1 VPD NOISE AND FALSE-NEGATIVE OUTCOME ERROR (RF, TOTAL-FIRE IV) (C-118)
# TABLE 16: R6 SYSTEMATIC INJECTION (P1, P2, P4; P3 dropped) (C-118)
# =============================================================================
cat("\n--- TABLES 15-16: S1 AND R6 ---\n")

crit_label <- c(share_not_sig = "not significant", share_ci_covers_0 = "CI covers 0",
                share_sign_flip = "sign flip", share_below_half = "$|\\beta| < 0.5|\\beta_0|$",
                share_sig_status_change = "significance status changes")
ns_flag <- function(sig) if (isTRUE(sig)) "" else " (baseline n.s.)"
s1_file <- file.path(OUT_DIR, "stress_s1_tipping.csv")
s1s_file <- file.path(OUT_DIR, "stress_s1_summary.csv")
if (file.exists(s1_file)) {
  check_stamp(s1_file)
  s1t <- fread(s1_file)
  if (!("baseline_sig" %in% names(s1t))) stop("stress_s1_tipping.csv lacks baseline_sig; rerun 03_stress_test.R")
  tex_lines <- c("\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
                 "\\caption{S1: VPD Noise and False-Negative Outcome Error (Reduced Form and Total-Fire IV): Tipping Values}",
                 "\\label{tab:stress_s1}", "\\begin{tabular}{lllll}", "\\toprule",
                 "Perturbation & Estimator & Outcome & Criterion & Tipping value \\\\", "\\midrule")
  for (r in seq_len(nrow(s1t))) {
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s%s & %s & %s \\\\",
      gsub("_", " ", s1t$perturbation[r]), gsub("_", " ", s1t$estimator[r]), gsub("_", "\\\\_", s1t$dv[r]),
      ns_flag(s1t$baseline_sig[r]), crit_label[[s1t$criterion[r]]], s1t$tipping[r]))
  }
  tex_lines <- c(tex_lines, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\small",
    "\\item \\textit{Notes:} vpd noise: VPD plus normal noise with SD $k$ times the within-municipality SD of VPD.",
    "count thin: each count binomially thinned at rate $r$; binary fn: each positive set to 0 with probability $r$",
    "(false negatives only). Tipping value: first grid value at which at least",
    sprintf("50\\%% of %d replications meet the criterion; otherwise not found on the grid.", S1_REP),
    "(baseline n.s.): baseline not significant at 5\\%, so the `not significant' criterion is vacuous.",
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  write_tex(tex_lines, "tab_stress_s1.tex")
  if (!file.exists(s1s_file)) stop("stress_s1_summary.csv not found; rerun 03_stress_test.R")
  check_stamp(s1s_file)
  s1s <- fread(s1s_file)[grid_value > 0]
  tex_lines <- c("\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
                 "\\caption{S1: Estimate Relative to Baseline and Share Not Significant}",
                 "\\label{tab:stress_s1_summary}", "\\begin{tabular}{lllcccc}", "\\toprule",
                 "Perturbation & Estimator & Outcome & Grid value & Estimate / baseline & Share not significant & RF attenuation $\\lambda$ \\\\", "\\midrule")
  for (r in seq_len(nrow(s1s))) {
    # RF: mean / baseline; IV: median / baseline (IV draws are heavy-tailed; mean kept in the CSV)
    ratio_r <- if (s1s$estimator[r] == "iv_total") s1s$median_over_baseline[r] else s1s$mean_over_baseline[r]
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s%s & %g & %.3f & %.3f & %s \\\\",
      gsub("_", " ", s1s$perturbation[r]), gsub("_", " ", s1s$estimator[r]), gsub("_", "\\\\_", s1s$dv[r]),
      ns_flag(s1s$baseline_sig[r]), s1s$grid_value[r], ratio_r, s1s$share_not_sig[r],
      if (is.na(s1s$lambda_rf[r])) "" else sprintf("%.3f", s1s$lambda_rf[r])))
  }
  tex_lines <- c(tex_lines, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\small",
    sprintf("\\item \\textit{Notes:} Perturbed estimate divided by the baseline estimate over %d replications: mean for the", S1_REP),
    "reduced form, median for the total-fire IV (heavy-tailed; the mean is in stress\\_s1\\_summary.csv);",
    "and share of replications with $p \\geq .05$. (baseline n.s.): baseline already not significant at 5\\%.",
    "$\\lambda = s_r^2 / (s_r^2 + (k s_w)^2)$: expected RF attenuation from VPD noise, $s_r$ the SD of VPD net of",
    "municipality and year-quarter FE, $s_w$ the within-municipality SD (noise is scaled by $s_w$, so the noise is",
    "larger relative to the identifying variation than $k$ suggests). The IV is not attenuated in expectation.",
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  write_tex(tex_lines, "tab_stress_s1_summary.tex")
} else {
  cat("  stress_s1_tipping.csv not found; skipping.\n")
}

r6_file <- file.path(OUT_DIR, "stress_r6_tipping.csv")
r6s_file <- file.path(OUT_DIR, "stress_r6_summary.csv")
r6_note <- c("P2: positive rescue quarters deleted with probability $\\delta F$, $F = 0$ without fire and the",
             "empirical CDF of total fire area over fire-positive quarters otherwise (fire-induced detection).",
             "P4: rescue quarters shifted by one quarter with probability $\\delta$ (date misdating).",
             "P1: escaped scars reclassified as contained by binomial thinning with probability $\\delta w$,",
             "$w = (1 - \\text{CAR coverage})(1 + 1[\\text{year} < 2014])/2$; total fire is unchanged, so only the",
             "horse-race Wald test is perturbed (not run if the coverage file is absent).",
             "P3 (enforcement-capacity under-reporting) dropped: no municipality centroids.")
if (file.exists(r6_file)) {
  check_stamp(r6_file)
  r6t <- fread(r6_file)
  if (!("baseline_sig" %in% names(r6t))) stop("stress_r6_tipping.csv lacks baseline_sig; rerun 03_stress_test.R")
  tex_lines <- c("\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
                 "\\caption{R6: Systematic Measurement-Error Injection: Tipping Values}",
                 "\\label{tab:stress_r6}", "\\begin{tabular}{llllll}", "\\toprule",
                 "Process & Statistic & Outcome & Criterion & Tipping $\\delta$ & Plausible bound \\\\", "\\midrule")
  for (r in seq_len(nrow(r6t))) {
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s%s & %s & %s & %s \\\\",
      r6t$process[r], gsub("_", " ", r6t$statistic[r]), gsub("_", "\\\\_", r6t$dv[r]), ns_flag(r6t$baseline_sig[r]),
      crit_label[[r6t$criterion[r]]], r6t$tipping_delta[r], r6t$plausibility_bound[r]))
  }
  tex_lines <- c(tex_lines, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\small",
    paste("\\item \\textit{Notes:}", r6_note[1]), r6_note[-1],
    sprintf("Tipping $\\delta$: first grid value at which at least 50\\%% of %d replications meet the criterion.", R6_REP),
    "(baseline n.s.): baseline not significant at 5\\%.",
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  write_tex(tex_lines, "tab_stress_r6.tex")
  if (!file.exists(r6s_file)) stop("stress_r6_summary.csv not found; rerun 03_stress_test.R")
  check_stamp(r6s_file)
  r6s <- fread(r6s_file)[delta > 0]
  tex_lines <- c("\\begin{table}[htbp]", "\\centering", "\\begin{threeparttable}",
                 "\\caption{R6: Mean Estimate Relative to Baseline and Significance Shares}",
                 "\\label{tab:stress_r6_summary}", "\\begin{tabular}{lllcccc}", "\\toprule",
                 "Process & Statistic & Outcome & $\\delta$ & Mean / baseline & Share CI covers 0 & Share sig.\\ status changes \\\\",
                 "\\midrule")
  for (r in seq_len(nrow(r6s))) {
    tex_lines <- c(tex_lines, sprintf("%s & %s & %s%s & %g & %.3f & %.3f & %.3f \\\\",
      r6s$process[r], gsub("_", " ", r6s$statistic[r]), gsub("_", "\\\\_", r6s$dv[r]), ns_flag(r6s$baseline_sig[r]),
      r6s$delta[r], r6s$mean_over_baseline[r], r6s$share_ci_covers_0[r], r6s$share_sig_status_change[r]))
  }
  tex_lines <- c(tex_lines, "\\bottomrule", "\\end{tabular}", "\\begin{tablenotes}[flushleft]", "\\small",
    paste("\\item \\textit{Notes:}", r6_note[1]), r6_note[-1],
    sprintf("Mean over %d replications divided by the baseline; hr wald: escaped minus contained coefficient.", R6_REP),
    "(baseline n.s.): baseline not significant at 5\\%.",
    "\\end{tablenotes}", "\\end{threeparttable}", "\\end{table}")
  write_tex(tex_lines, "tab_stress_r6_summary.tex")
} else {
  cat("  stress_r6_tipping.csv not found; skipping.\n")
}

cat("\n=== 04_tables.R complete ===\n")
cat(sprintf("Tables written to: %s\n", tab_dir))
