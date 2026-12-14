# =============================================================================
# 06_separation_followups.R
# Follow-ups to 05_separation_escape_vs_fire.R after the 2026-12-12 red-team
# (scratch report redteam_separation.md). Checks whether the A/B pattern
# ("trafficking tracks non-escaped, not escaped, fire") survives:
#   F1  Distrito Federal fix: DF (53) is one municipality, so a VPD x DF
#       instrument is identified within a single muni cluster and its two-way
#       SE collapses. Merge DF into Goias (52) for all state-level instruments.
#   F2  A leave-one-region-out (5 runs, VPD x remaining 4 regions).
#   F3  A overidentification: Wooldridge-style robust score test (two-way
#       clustered) of the 3 overidentifying restrictions in A-region5.
#   F4  Legal Amazon split (states 11-17, 21, 51 vs the rest): single-
#       instrument FS/RF/IV and A with VPD x state instruments within each.
#   F5  B-lite variants: + VPD x region controls; drop municipalities whose
#       propensity was filled from the state; + VPD x baseline total fire.
#       Plus single-instrument IVs on the 2014+ sample for comparison.
#   F6  Three-way split: escaped, contained, uncovered as separate regressors
#       (A-region5 IV with 5 instruments; OLS) and uncovered share by region.
#   F7  Joint Anderson-Rubin confidence set for (beta_esc, beta_non) in
#       A-region5, TF outcomes, grid search, two-way clustered Wald.
# Same sample, FE, clustering as 05. Seed 123.
# =============================================================================
set.seed(123)
suppressMessages({ library(data.table); library(fixest) })

if (nzchar(Sys.getenv("SEP_DATA"))) {
  d <- fread(Sys.getenv("SEP_DATA"))
  out_dir <- Sys.getenv("SEP_OUT", tempdir())
  cat("SYNTHETIC MODE:", nrow(d), "rows\n")
} else {
  Sys.setenv(DIAG_SECTIONS = "NONE")
  source(file.path(Sys.getenv("ESCAPE_BASE"), "replication/escape/diagnostics/00_diagnostics.R"))
  stopifnot(nrow(merged_esc) == 284070)
  d <- copy(merged_esc)
  out_dir <- Sys.getenv("SEP_OUT", DIAG_OUT)
}
setFixest_estimation(fixef.rm = "singletons")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
setFixest_nthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "2")))
cat("R", R.version.string, "| fixest", as.character(packageVersion("fixest")), "\n")

d[, nonesc_area_km2 := total_fire_area_km2 - escaped_area_km2]
d[nonesc_area_km2 < 0, nonesc_area_km2 := 0]
d[, region5 := state_code %/% 10]
d[, state_m := fifelse(state_code == 53, 52L, as.integer(state_code))]     # F1: DF -> GO
d[, yq := as.character(yq)]
cat(sprintf("munis per merged state: min %d\n", min(d[, uniqueN(code_muni), by = state_m]$V1)))
stopifnot(min(d[, uniqueN(code_muni), by = state_m]$V1) >= 2)

OUTCOMES <- c("tf_count", "tf_binary", "ue_count", "ue_binary")
FE <- "code_muni + yq"
CL <- ~ code_muni + yq
res <- data.table()
add <- function(check, variant, outcome, model, m, extra = list()) {
  ct <- coeftable(m)
  for (tm in rownames(ct)) {
    row <- data.table(check = check, variant = variant, outcome = outcome, model = model,
                      term = tm, est = ct[tm, 1], se = ct[tm, 2], p = ct[tm, 4], n = nobs(m))
    for (nm in names(extra)) row[, (nm) := extra[[nm]]]
    res <<- rbind(res, row, fill = TRUE)
  }
}
diff_test <- function(m, a, b) {
  V <- vcov(m); bb <- coef(m)
  est <- bb[a] - bb[b]; se <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  df <- fixest::degrees_freedom(m, "t")
  list(diff_esc_minus_non = unname(est), diff_se = unname(se), diff_p = unname(2 * pt(-abs(est / se), df)))
}
sw_F <- function(data, xj, xo, zrhs) {
  aux <- feols(as.formula(paste(xj, "~ 1 |", FE, "|", xo, "~", zrhs)), data, cluster = CL)
  dl <- coef(aux)[[1]]
  data[, sw_tmp := get(xj) - dl * get(xo)]
  m <- feols(as.formula(paste("sw_tmp ~", zrhs, "|", FE)), data, cluster = CL)
  data[, sw_tmp := NULL]
  L <- length(coef(m))
  unname(wald(m, print = FALSE)$stat * L / (L - 1))
}
two_endo <- function(check, variant, data, zrhs) {
  swe <- sw_F(data, "escaped_area_km2", "nonesc_area_km2", zrhs)
  swn <- sw_F(data, "nonesc_area_km2", "escaped_area_km2", zrhs)
  for (y in OUTCOMES) {
    iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~", zrhs)), data, cluster = CL)
    add(check, variant, y, "IV", iv,
        extra = c(diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2"), list(SW_esc = swe, SW_non = swn)))
  }
}

# ---- F1: A with 27 states, DF merged into GO ------------------------------------
cat("\n===== F1: A by state (DF merged into GO) =====\n")
d[, reg := state_m]
two_endo("F1_A_state_DFmerged", "state_m", d, "i(reg, vpd_max_q)")

# ---- F2: A leave-one-region-out ----------------------------------------------
cat("\n===== F2: A leave-one-region-out =====\n")
for (r in 1:5) {
  dr <- d[region5 != r]
  dr[, reg := region5]
  two_endo("F2_A_drop_region", paste0("drop_region_", r), dr, "i(reg, vpd_max_q)")
}

# ---- F3: robust overidentification test, A-region5 --------------------------------
# Wooldridge (1995)-style: partial out FE from everything; regress each of the
# L - p overidentifying instruments on the fitted endogenous regressors; test the
# 2SLS residual against those residualised instruments with a two-way clustered Wald.
cat("\n===== F3: robust overid test, A-region5 =====\n")
d[, reg := region5]
for (r in 1:5) d[, (paste0("z", r)) := vpd_max_q * (region5 == r)]
zs <- paste0("z", 1:5)
for (y in OUTCOMES) {
  iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~", paste(zs, collapse = " + "))),
              d, cluster = CL)
  u <- resid(iv)
  stopifnot(length(u) == nrow(d))
  dm <- as.data.table(demean(as.matrix(d[, c(zs, "escaped_area_km2", "nonesc_area_km2"), with = FALSE]),
                             f = d[, .(code_muni, yq)]))
  fs1 <- lm(as.formula(paste("escaped_area_km2 ~ 0 +", paste(zs, collapse = "+"))), dm)
  fs2 <- lm(as.formula(paste("nonesc_area_km2 ~ 0 +", paste(zs, collapse = "+"))), dm)
  dm[, xh1 := fitted(fs1)]; dm[, xh2 := fitted(fs2)]
  q <- zs[3:5]                                       # any L - p = 3 instruments
  for (qq in q) dm[, (paste0("r_", qq)) := resid(lm(as.formula(paste(qq, "~ 0 + xh1 + xh2")), dm))]
  dm[, u := u]; dm[, code_muni := d$code_muni]; dm[, yq := d$yq]
  ot <- feols(as.formula(paste("u ~ 0 +", paste0("r_", q, collapse = " + "))), dm, cluster = CL)
  w <- wald(ot, print = FALSE)
  res <- rbind(res, data.table(check = "F3_overid_A_region5", variant = "robust_score", outcome = y,
    model = "overid", term = "chi2/df", est = w$stat, se = NA_real_, p = w$p, n = nobs(ot)), fill = TRUE)
  cat(sprintf("%s: overid F = %.3f, p = %.4f\n", y, w$stat, w$p))
}
d[, (zs) := NULL]

# ---- F4: Legal Amazon split -------------------------------------------------------
cat("\n===== F4: Legal Amazon split =====\n")
d[, amazon := state_code %in% c(11:17, 21, 51)]
for (am in c(TRUE, FALSE)) {
  da <- d[amazon == am]
  tag <- if (am) "legal_amazon" else "outside_amazon"
  for (x in c("escaped_area_km2", "nonesc_area_km2", "total_fire_area_km2")) {
    add("F4_amazon", tag, x, "FS", feols(as.formula(paste(x, "~ vpd_max_q |", FE)), da, cluster = CL))
  }
  for (y in OUTCOMES) {
    add("F4_amazon", tag, y, "RF", feols(as.formula(paste(y, "~ vpd_max_q |", FE)), da, cluster = CL))
    add("F4_amazon", tag, y, "IV_escaped", feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 ~ vpd_max_q")), da, cluster = CL))
    add("F4_amazon", tag, y, "IV_total", feols(as.formula(paste(y, "~ 1 |", FE, "| total_fire_area_km2 ~ vpd_max_q")), da, cluster = CL))
  }
  da[, reg := state_m]
  two_endo("F4_amazon_A_state", tag, da, "i(reg, vpd_max_q)")
}

# ---- F5: B-lite variants -------------------------------------------------------------
cat("\n===== F5: B-lite variants =====\n")
bm <- d[year <= 2013, .(be = sum(escaped_area_km2), bt = sum(total_fire_area_km2)), by = .(code_muni, state_code)]
bs <- d[year <= 2013, .(sbe = sum(escaped_area_km2), sbt = sum(total_fire_area_km2)), by = state_code]
nat <- d[year <= 2013, sum(escaped_area_km2) / sum(total_fire_area_km2)]
bm <- merge(bm, bs, by = "state_code", all.x = TRUE)
bm[, prop := fifelse(bt > 0, be / bt, fifelse(sbt > 0, sbe / sbt, nat))]
bm[, filled := bt <= 0]
bm[, log_bt := log1p(bt)]
db <- merge(d[year >= 2014], bm[, .(code_muni, prop, filled, log_bt)], by = "code_muni", all.x = TRUE)
stopifnot(!anyNA(db$prop))
db[, prop_z := (prop - mean(prop)) / sd(prop)]
db[, vpd_x_prop := vpd_max_q * prop_z]
db[, lbt_z := (log_bt - mean(log_bt)) / sd(log_bt)]
db[, vpd_x_lbt := vpd_max_q * lbt_z]
db[, reg := region5]
# single-instrument comparison on the same 2014+ sample (red-team #8)
for (y in OUTCOMES) {
  add("F5_B", "2014plus_single_IV", y, "IV_escaped", feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 ~ vpd_max_q")), db, cluster = CL))
  add("F5_B", "2014plus_single_IV", y, "IV_total", feols(as.formula(paste(y, "~ 1 |", FE, "| total_fire_area_km2 ~ vpd_max_q")), db, cluster = CL))
}
b_variants <- list(
  region_controls = list(data = db, ctrl = "i(reg, vpd_max_q, ref = 1)", z = "vpd_x_prop"),
  drop_filled     = list(data = db[filled == FALSE], ctrl = NULL, z = "vpd_max_q + vpd_x_prop"),
  plus_vpd_x_baseline_fire = list(data = db, ctrl = "vpd_x_lbt", z = "vpd_max_q + vpd_x_prop"))
for (bv in names(b_variants)) {
  v <- b_variants[[bv]]
  dv <- copy(v$data)
  if (bv == "drop_filled") { dv[, prop_z := (prop - mean(prop)) / sd(prop)]; dv[, vpd_x_prop := vpd_max_q * prop_z] }
  # with region controls, VPD main effect is in the region interactions (all 5 levels
  # after ref = 1 plus vpd_max_q itself)
  exo <- if (is.null(v$ctrl)) "1" else if (bv == "region_controls") paste("vpd_max_q +", v$ctrl) else v$ctrl
  zr  <- if (bv == "region_controls") "vpd_x_prop" else v$z
  # region_controls is exactly identified with 1 instrument for 2 endogenous? No:
  # VPD main effect moves into controls, leaving only vpd_x_prop -> under-identified
  # for two regressors. So report FS + RF + single-endogenous (escaped) IV there.
  for (x in c("escaped_area_km2", "nonesc_area_km2")) {
    add("F5_B", bv, x, "FS", feols(as.formula(paste(x, "~", exo, "+", zr, "|", FE)), dv, cluster = CL))
  }
  for (y in OUTCOMES) {
    add("F5_B", bv, y, "RF", feols(as.formula(paste(y, "~", exo, "+", zr, "|", FE)), dv, cluster = CL))
    if (bv == "region_controls") {
      iv <- feols(as.formula(paste(y, "~", exo, "|", FE, "| escaped_area_km2 ~", zr)), dv, cluster = CL)
      add("F5_B", bv, y, "IV_escaped_only", iv)
    } else {
      iv <- feols(as.formula(paste(y, "~", exo, "|", FE, "| escaped_area_km2 + nonesc_area_km2 ~", zr)), dv, cluster = CL)
      add("F5_B", bv, y, "IV", iv, extra = diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2"))
    }
  }
  cat(sprintf("F5 %s: N = %d\n", bv, nrow(dv)))
}

# ---- F6: three-way split -----------------------------------------------------------
cat("\n===== F6: escaped / contained / uncovered =====\n")
sh <- d[, .(total = sum(total_fire_area_km2), escaped = sum(escaped_area_km2),
            contained = sum(contained_area_km2), uncovered = sum(uncovered_area_km2)), by = region5]
sh[, `:=`(esc_share = escaped / total, con_share = contained / total, unc_share = uncovered / total)]
print(sh[order(region5)])
fwrite(sh, file.path(out_dir, "separation_fire_shares_by_region.csv"))
d[, reg := region5]
for (y in OUTCOMES) {
  iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + contained_area_km2 + uncovered_area_km2 ~ i(reg, vpd_max_q)")),
              d, cluster = CL)
  fw <- tryCatch(sapply(fitstat(iv, ~ ivwald1), function(s) s$stat), error = function(e) rep(NA_real_, 3))
  add("F6_threeway", "A_region5", y, "IV", iv,
      extra = list(F_esc = fw[1], F_con = fw[2], F_unc = fw[3]))
  add("F6_threeway", "OLS", y, "OLS",
      feols(as.formula(paste(y, "~ escaped_area_km2 + contained_area_km2 + uncovered_area_km2 |", FE)), d, cluster = CL))
}

# ---- F7: joint Anderson-Rubin set, A-region5 -----------------------------------------
cat("\n===== F7: joint AR set (A-region5), TF outcomes =====\n")
for (r in 1:5) d[, (paste0("z", r)) := vpd_max_q * (region5 == r)]
zs <- paste0("z", 1:5)
G <- as.integer(Sys.getenv("AR_GRID", "25"))
ar <- data.table()
for (y in c("tf_count", "tf_binary")) {
  ivm <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~", paste(zs, collapse = " + "))),
               d, cluster = CL)
  b <- coef(ivm); s <- se(ivm)
  ge <- seq(b[1] - 4 * s[1], b[1] + 4 * s[1], length.out = G)
  gn <- seq(b[2] - 4 * s[2], b[2] + 4 * s[2], length.out = G)
  dm <- as.data.table(demean(as.matrix(d[, c(y, "escaped_area_km2", "nonesc_area_km2", zs), with = FALSE]),
                             f = d[, .(code_muni, yq)]))
  setnames(dm, 1, "yy")
  dm[, code_muni := d$code_muni]; dm[, yq := d$yq]
  for (be in ge) for (bn in gn) {
    dm[, ytil := yy - be * escaped_area_km2 - bn * nonesc_area_km2]
    m <- feols(as.formula(paste("ytil ~ 0 +", paste(zs, collapse = " + "))), dm, cluster = CL)
    w <- wald(m, print = FALSE)
    ar <- rbind(ar, data.table(outcome = y, beta_esc = be, beta_non = bn, ar_F = w$stat, ar_p = w$p))
  }
  acc <- ar[outcome == y & ar_p > 0.05]
  cat(sprintf("%s: grid %dx%d; accepted points %d; beta_esc range [%.3g, %.3g]; beta_non range [%.3g, %.3g]; touches grid edge: %s\n",
              y, G, G, nrow(acc),
              if (nrow(acc)) min(acc$beta_esc) else NA, if (nrow(acc)) max(acc$beta_esc) else NA,
              if (nrow(acc)) min(acc$beta_non) else NA, if (nrow(acc)) max(acc$beta_non) else NA,
              if (nrow(acc)) any(acc$beta_esc %in% range(ge) | acc$beta_non %in% range(gn)) else NA))
  # does the set contain points with beta_esc >= beta_non (escape at least as harmful)?
  cat(sprintf("%s: accepted points with beta_esc >= beta_non: %d; with beta_esc >= beta_non >= 0: %d\n", y,
              nrow(acc[beta_esc >= beta_non]), nrow(acc[beta_esc >= beta_non & beta_non >= 0])))
}
fwrite(ar, file.path(out_dir, "separation_ar_grid.csv"))

fwrite(res, file.path(out_dir, "separation_followups.csv"))
options(width = 220)
print(res[, .(check, variant, outcome, model, term, est = signif(est, 4), se = signif(se, 3), p = round(p, 4), n)])
cat("DONE\n")
