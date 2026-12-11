# C-004: AR confidence sets must not be reported as bounded [min, max] of a
# finite grid. Requirements: wider grid; unbounded / grid-edge / disjoint /
# empty sets flagged; full (grid, p) saved.
# Evaluates CHECK 7 of 02_robustness.R on hand-built data.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C004\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")

make_ar_data <- function(pi_fs, seed = 123) {
  set.seed(seed)
  d <- CJ(code_muni = 1:90, t = 1:52)
  d[, yq := paste0("Q", t)]
  d[, vpd_max_q := rnorm(.N)]
  d[, escaped_area_km2 := pi_fs * vpd_max_q + rnorm(.N)]
  if (pi_fs >= 0.5) {
    d[, tf_count := 0.5 * escaped_area_km2 + rnorm(.N)]   # valid strong IV
  } else {
    d[, tf_count := 0.5 * vpd_max_q + rnorm(.N)]          # weak FS, strong RF
  }
  d[, ue_count := tf_count + rnorm(.N)]
  d[, tf_binary := as.integer(tf_count > 0)]
  d[, ue_binary := as.integer(ue_count > 0)]
  d
}
run_ar <- function(d) {
  env <- new.env()
  env$merged_esc <- copy(d)
  env$count_dvs <- c("tf_count", "ue_count"); env$binary_dvs <- c("tf_binary", "ue_binary")
  env$OUT_DIR <- new_base("c004"); prep_01_env(env)
  am <- list()
  for (lab in c("tf", "ue")) {
    am[[paste0("iv_count_", lab)]] <- feols(as.formula(paste0(lab, "_count ~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
                                            data = d, cluster = ~code_muni + yq)
    am[[paste0("iv_binary_", lab)]] <- feols(as.formula(paste0(lab, "_binary ~ 1 | code_muni + yq | escaped_area_km2 ~ vpd_max_q")),
                                             data = d, cluster = ~code_muni + yq)
  }
  env$all_models <- am
  out <- capture.output(eval_block(f02, "^# CHECK 7: ANDERSON-RUBIN", "^# CHECK 8:", env))
  list(ar = env$ar_results, out = out, out_dir = env$OUT_DIR)
}

# (a) Strong valid instrument: bounded, interior, grid saved
r <- run_ar(make_ar_data(1.0))
a <- r$ar$ar_count_tf
check(!is.null(a$shape) && a$shape == "bounded", sprintf("(a) strong IV: shape 'bounded' (got '%s')", if (is.null(a$shape)) "NULL" else a$shape))
check(!is.null(a$grid) && length(a$grid) == length(a$pvals) && length(a$grid) >= 801,
      "(a) full grid and p-values saved (>= 801 points)")
check(!is.null(a$grid) && a$ci_low > min(a$grid) && a$ci_high < max(a$grid), "(a) CI strictly inside the grid")
check(!is.null(a$grid) && (max(a$grid) - min(a$grid)) >= 40 * abs(a$point) * 0.999,
      "(a) grid half-width >= 20 |beta_hat| (wider than the old 5 |beta_hat|)")
check(all(c("ar_count_tf", "ar_binary_tf", "ar_count_ue", "ar_binary_ue") %in% names(r$ar)),
      "(a) all four AR sets stored")

# (b) Weak first stage, strong reduced form: two rays (disjoint, unbounded)
d <- make_ar_data(0.002)
r <- run_ar(d)
a <- r$ar$ar_count_tf
check(!is.null(a$shape) && grepl("unbounded", a$shape), sprintf("(b) shape flags unbounded (got '%s')", if (is.null(a$shape)) "NULL" else a$shape))
check(!is.null(a$shape) && grepl("disjoint", a$shape) && isTRUE(a$n_components == 2),
      "(b) shape flags disjoint, 2 components")
check(isTRUE(a$ci_low == -Inf) && isTRUE(a$ci_high == Inf), "(b) reported limits are -Inf / Inf, not grid endpoints")
# Independent: the hull contains 0, but beta0 = 0 (the reduced form) is rejected by
# a plain lm() dummy-variable test, so the accepted set cannot be one interval.
dd <- as.data.frame(d); dd$fm <- factor(dd$code_muni); dd$fq <- factor(dd$yq)
p0 <- summary(lm(tf_count ~ vpd_max_q + fm + fq, data = dd))$coefficients["vpd_max_q", 4]
check(p0 < 1e-10, sprintf("(b) independent lm test rejects beta0 = 0 (p = %.2e) -> set is non-convex", p0))
check(any(grepl("unbounded", r$out)), "(b) log reports unbounded")


# (d) Round 2: unbounded set whose grid is accepted at ONE edge only (critic's
#     repro: first-stage p ~ 0.06). Truth: (-Inf, r1] U [r2, Inf); the old code
#     reported [r2, Inf). Both bounds must be infinite, both tails counted as
#     components, and the excluded gap reported (extending beyond the grid on
#     the rejected side).
set.seed(123)
dd4 <- CJ(code_muni = 1:90, t = 1:52); dd4[, yq := paste0("Q", t)]
dd4[, vpd_max_q := rnorm(.N)]; dd4[, e := rnorm(.N)]
dd4[, tf_count := 0.5 * vpd_max_q + rnorm(.N)]
fs_p <- function(c0) {
  dd4[, x := c0 * vpd_max_q + e]
  pvalue(feols(x ~ vpd_max_q | code_muni + yq, data = dd4, cluster = ~code_muni + yq))[[1]]
}
c0 <- uniroot(function(c0) fs_p(c0) - 0.06, c(0, 0.01))$root
dd4[, escaped_area_km2 := c0 * vpd_max_q + e]
dd4[, ue_count := tf_count + rnorm(.N)]
dd4[, tf_binary := as.integer(tf_count > 0)]; dd4[, ue_binary := as.integer(ue_count > 0)]
dd4[, c("e", "x") := NULL]
r <- run_ar(dd4)
a <- r$ar$ar_count_tf
# Independent of the AR-set code: AR p-values at the grid edges and far outside
# the grid, refitted directly (the set logic, not the fit, is under test).
ar_p <- function(b0) {
  dd4[, y0 := tf_count - b0 * escaped_area_km2]
  pvalue(feols(y0 ~ vpd_max_q | code_muni + yq, data = dd4, cluster = ~code_muni + yq))[[1]]
}
pe_lo <- ar_p(min(a$grid)); pe_hi <- ar_p(max(a$grid))
p_far_lo <- ar_p(min(a$grid) * 1e4); p_far_hi <- ar_p(max(a$grid) * 1e4)
check(abs(a$p_limit - 0.06) < 0.002, sprintf("(d) first-stage p ~ 0.06 (got %.4f)", a$p_limit))
check((pe_lo < 0.05) != (pe_hi < 0.05), sprintf("(d) setup: exactly one grid edge accepted (p_lo %.3f, p_hi %.3f)", pe_lo, pe_hi))
check(p_far_lo > 0.05 && p_far_hi > 0.05, sprintf("(d) setup: both far tails accepted (p %.3f, %.3f)", p_far_lo, p_far_hi))
check(isTRUE(a$ci_low == -Inf) && isTRUE(a$ci_high == Inf),
      sprintf("(d) both bounds infinite (got [%s, %s])", format(a$ci_low), format(a$ci_high)))
check(isTRUE(a$n_components == 2), sprintf("(d) 2 components counting the off-grid tail (got %s)", format(a$n_components)))
check(!is.null(a$gap_low) && !is.null(a$gap_high) && is.finite(a$gap_high) && a$gap_low < a$gap_high &&
        isTRUE(a$gap_beyond_grid_low != a$gap_beyond_grid_high),
      "(d) excluded gap reported, extending beyond the grid on exactly one side")
check(!is.null(a$shape) && grepl("gap extends beyond grid", a$shape),
      sprintf("(d) shape says the gap extends beyond the grid (got '%s')", if (is.null(a$shape)) "NULL" else a$shape))
# The gap must contain beta0 = 0 (rejected) and must not contain the 2SLS estimate (accepted)
check(!is.null(a$gap_low) && ar_p(0) < 0.05 && (a$gap_beyond_grid_low || a$gap_low <= 0) && a$gap_high >= 0 &&
        !(a$point >= a$gap_low && a$point <= a$gap_high),
      "(d) gap contains the rejected beta0 = 0 and excludes the accepted 2SLS estimate")

# (c) 04 renders infinite limits and the shape (TABLE 12 block)
env4 <- new.env()
env4$OUT_DIR <- r$out_dir
env4$tab_dir <- file.path(r$out_dir, "tables"); dir.create(env4$tab_dir, showWarnings = FALSE)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
prep_04_env(env4)
try(eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 12: ANDERSON-RUBIN", "^# TABLE 13:", env4))
tf4 <- file.path(env4$tab_dir, "tab_ar_ci.tex")
tl <- if (file.exists(tf4)) readLines(tf4) else character(0)
check(any(grepl("$-\\infty$", tl, fixed = TRUE)) && any(grepl("disjoint", tl, fixed = TRUE)),
      "(c) AR table prints -infinity and the disjoint flag")
# Round 3 (code-reviewer N3): an NA p-value at a grid edge must not count as
# rejected for the beyond-grid flags, tail components or truncation; the nearest
# non-NA edge is used and logged.
ef <- new.env()
eval_block(f02, "^ar_set_summary <- function", "^fs_ar_limit <- tryCatch", ef)
g9 <- seq(-4, 4, length.out = 9)
# Unbounded (p_limit > .05): accepted - rejected gap - accepted, NA at both edges
pu <- c(NA, NA, 0.3, 0.3, 0.01, 0.01, 0.3, 0.3, NA)
lu <- capture.output(su <- ef$ar_set_summary(g9, pu, 0.5))
check(su$n_components == 2L && identical(su$gap_beyond_grid_low, FALSE) && identical(su$gap_beyond_grid_high, FALSE) &&
        !grepl("beyond grid", su$shape), sprintf("(n1) NA edges with accepted neighbours: 2 components, gap within grid (got %d; %s)", su$n_components, su$shape))
check(any(grepl("NA", lu) & grepl("edge", lu)), "(n1) NA grid edges logged")
# Unbounded, NA edge next to a rejected point: still beyond grid on that side
pr <- c(NA, 0.01, 0.01, 0.3, 0.3, 0.3, 0.3, 0.3, 0.3)
invisible(capture.output(sr <- ef$ar_set_summary(g9, pr, 0.5)))
check(identical(sr$gap_beyond_grid_low, TRUE) && identical(sr$gap_beyond_grid_high, FALSE) && sr$n_components == 2L,
      "(n2) nearest non-NA edge rejected -> gap beyond grid (below), lower tail a separate component")
# Bounded (p_limit <= .05): NA edge next to an accepted point -> truncated
pb <- c(NA, 0.3, 0.3, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01)
invisible(capture.output(sb <- ef$ar_set_summary(g9, pb, 0.01)))
check(grepl("truncated at grid edge", sb$shape), "(n3) bounded set: NA edge next to accepted point -> truncated at grid edge")
invisible(capture.output(sn <- ef$ar_set_summary(g9, rep(NA_real_, 9), 0.5)))
check(grepl("not determined", sn$shape) && is.na(sn$gap_beyond_grid_low), "(n4) all-NA grid: shape not determined, flags NA")
finish("test_C004")
