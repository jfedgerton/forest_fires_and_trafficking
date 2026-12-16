# =============================================================================
# 11_fire_pct_iv_grid.R: all fire (percent of municipality burned)
# instrumented by VPD, over the same grid as the escaped-fire IV grid
# (07_escape_iv_grid.R). Jared, 2026-12-16, for the meeting slides.
#
# Specified before running:
#   Model     2SLS: y ~ 1 | FE | percent_area_burned ~ z (no controls, as in
#             10_fire_pct_iv.R and the "0 controls" meeting columns). Each cell
#             also reports the first stage, the reduced form (= Anderson-Rubin
#             test with one instrument) and OLS on the same sample.
#   z         vpd_max_q, vpd_mean_q, vpd_excess3_q, one at a time
#   Timing    t, lag1, lag2, lag4 (fire k quarters back instrumented by VPD k
#             quarters back), season (t, Q3-Q4 only), lead4 (placebo: fire and
#             VPD one year later)
#   FE        base = muni + yq; muni_qoy = muni^quarter + yq
#   Window    2002-2021 (meeting tables) and 2012-2024 (escape grids)
#   Outcomes  the 13 OLS outcomes of 07: TF any, ordinal band, >= 7/14/28,
#             count, log(1+count); UE any, band, >= 3/7, count, log(1+count)
#   SEs       two-way clustered by municipality and year-quarter
#   = 2 windows x 2 FE x 3 instruments x 6 timings x 13 outcomes = 936 cells
#
# Lags and leads are built on the full 2002-2024 panel before the window is
# cut, exactly k quarters apart within municipality (so a 2012 lag uses 2011).
#
# Check (must pass, else stop): every timing-t cell with outcome binary, count
# or log1p must reproduce output_escape_grid/fire_pct_iv.csv (10_fire_pct_iv.R)
# to 1e-8, for all windows, FE and instruments (72 cells), with the same N.
#
# Effect sizes: 1 SD of fire as % of the outcome mean, raw SD and within SD
# (residual SD after the spec's FE, on the estimation sample).
#
# Run: Rscript 11_fire_pct_iv_grid.R   (from replication/escape)
# Out: output_escape_grid/fire_pct_iv_grid.csv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
PANEL <- file.path(BASE, "analysis_panel.csv.gz")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
REF_FILE <- file.path(GRID_OUT, "fire_pct_iv.csv")
FIRE <- "percent_area_burned"

cat("=== 11_fire_pct_iv_grid.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")
cat("panel md5:", unname(tools::md5sum(PANEL)), "\n")
stopifnot(file.exists(REF_FILE))

d <- fread(cmd = paste("gzip -dc", shQuote(PANEL)))
stopifnot(nrow(d) == 5570L * 92L)
stopifnot(uniqueN(d[, .(code_muni_7, year, quarter)]) == nrow(d))
vpds <- c("vpd_max_q", "vpd_mean_q", "vpd_excess3_q")
for (v in c(FIRE, vpds, "tf_count", "ue_count")) if (!(v %in% names(d))) stop("missing column ", v)
d[, muni := factor(code_muni_7)]
d[, yq := factor(paste0(year, "Q", quarter))]

# ---- outcomes (same coding as 05/07) ----
THRESHOLDS <- list(tf = c(7L, 14L, 28L), ue = c(3L, 7L))
ORD_CUTS <- list(tf = c(1L, THRESHOLDS$tf), ue = c(1L, THRESHOLDS$ue))
outcomes <- list()
for (o in c("tf", "ue")) {
  cnt <- paste0(o, "_count")
  d[, paste0(o, "_binary") := as.numeric(get(cnt) > 0)]
  d[, paste0(o, "_band") := as.numeric(findInterval(get(cnt), ORD_CUTS[[o]]))]
  for (k in THRESHOLDS[[o]]) d[, paste0(o, "_ge", k) := as.numeric(get(cnt) >= k)]
  d[, paste0(o, "_log1p") := log1p(get(cnt))]
  d[, (cnt) := as.numeric(get(cnt))]
  outcomes[[o]] <- c(paste0(o, "_binary"), paste0(o, "_band"), paste0(o, "_ge", THRESHOLDS[[o]]),
                     cnt, paste0(o, "_log1p"))
}
stopifnot(length(unlist(outcomes)) == 13L)
stopifnot(d[tf_count == 0 & !is.na(tf_count), all(tf_band == 0)],
          d[tf_count >= 28 & !is.na(tf_count), all(tf_band == 4)],
          d[ue_count >= 7 & !is.na(ue_count), all(ue_band == 3)])
outcome_label <- function(y) sub("_band$", "_ordinal", y)

# ---- lags and lead, exactly k quarters apart within municipality ----
setorder(d, code_muni_7, year, quarter)
d[, t_index := year * 4L + quarter]
shift_vars <- c(FIRE, vpds)
for (k in c(1L, 2L, 4L)) {
  d[, gap := t_index - shift(t_index, k), by = code_muni_7]
  for (v in shift_vars) d[, paste0(v, "_lag", k) := shift(get(v), k), by = code_muni_7]
  d[!is.na(gap) & gap != k, (paste0(shift_vars, "_lag", k)) := NA]
}
d[, gap := shift(t_index, 4L, type = "lead") - t_index, by = code_muni_7]
for (v in shift_vars) d[, paste0(v, "_lead4") := shift(get(v), 4L, type = "lead"), by = code_muni_7]
d[!is.na(gap) & gap != 4L, (paste0(shift_vars, "_lead4")) := NA]
d[, gap := NULL]

windows <- list(w2002_2021 = c(2002L, 2021L), w2012_2024 = c(2012L, 2024L))
fe_specs <- c(base = "muni + yq", muni_qoy = "muni^quarter + yq")
timings <- c("t", "lag1", "lag2", "lag4", "season", "lead4")

res <- list()
for (wn in names(windows)) {
  yr <- windows[[wn]]
  dw <- d[year >= yr[1] & year <= yr[2]]
  for (tm in timings) {
    sfx <- if (tm %in% c("t", "season")) "" else paste0("_", tm)
    x <- paste0(FIRE, sfx)
    for (z0 in vpds) {
      z <- paste0(z0, sfx)
      for (o in names(outcomes)) {
        ys <- outcomes[[o]]
        # sample: same rule as 10_fire_pct_iv.R (complete cases of count, fire, VPD)
        dd <- dw[complete.cases(dw[, c(paste0(o, "_count"), x, z), with = FALSE])]
        if (tm == "season") dd <- dd[quarter %in% c(3L, 4L)]
        for (y in ys) if (uniqueN(dd[[y]]) < 2L) stop(sprintf("%s %s %s: outcome %s is constant", wn, tm, z0, y))
        for (fe_name in names(fe_specs)) {
          fe <- fe_specs[[fe_name]]
          lhs <- paste(ys, collapse = ",")
          iv  <- feols(as.formula(sprintf("c(%s) ~ 1 | %s | %s ~ %s", lhs, fe, x, z)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE, warn = FALSE)
          fs  <- feols(as.formula(sprintf("%s ~ %s | %s", x, z, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE, warn = FALSE)
          rf  <- feols(as.formula(sprintf("c(%s) ~ %s | %s", lhs, z, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE, warn = FALSE)
          ols <- feols(as.formula(sprintf("c(%s) ~ %s | %s", lhs, x, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE, warn = FALSE)
          cf <- coeftable(fs)[z, ]
          F_fs <- unname(fitstat(iv[[1]], "ivwald1")[[1]]$stat)
          for (j in seq_along(ys)) {
            y <- ys[j]
            ci <- coeftable(iv[[j]])[paste0("fit_", x), ]
            cr <- coeftable(rf[[j]])[z, ]
            co <- coeftable(ols[[j]])[x, ]
            es <- dd[obs(iv[[j]])]
            sd_x <- sd(es[[x]])
            sd_w <- sd(resid(feols(as.formula(sprintf("%s ~ 1 | %s", x, fe)), data = es, notes = FALSE)))
            my <- mean(es[[y]])
            res[[length(res) + 1]] <- data.table(
              window = wn, timing = tm, instrument = z0, fe = fe_name, dv = toupper(o),
              outcome = outcome_label(y),
              n = nobs(iv[[j]]), n_munis = uniqueN(es$muni), mean_y = my,
              sd_x = sd_x, sd_x_within = sd_w,
              iv_b = ci[1], iv_se = ci[2], iv_p = ci[4],
              iv_ci_lo = ci[1] - 1.96 * ci[2], iv_ci_hi = ci[1] + 1.96 * ci[2],
              fs_b = cf[1], fs_se = cf[2], fs_p = cf[4], fs_F = F_fs,
              rf_b = cr[1], rf_se = cr[2], rf_p = cr[4],
              ols_b = co[1], ols_se = co[2], ols_p = co[4],
              iv_eff_pct = 100 * ci[1] * sd_x / my,
              iv_eff_pct_within = 100 * ci[1] * sd_w / my,
              iv_eff_pct_within_lo = 100 * (ci[1] - 1.96 * ci[2]) * sd_w / my,
              iv_eff_pct_within_hi = 100 * (ci[1] + 1.96 * ci[2]) * sd_w / my,
              ols_eff_pct_within = 100 * co[1] * sd_w / my)
          }
          cat(sprintf("%s %-6s %-13s %s %-8s n=%d F=%7.1f\n", wn, tm, z0, toupper(o), fe_name, nobs(iv[[1]]), F_fs))
        }
      }
    }
  }
}
out <- rbindlist(res)
stopifnot(nrow(out) == length(windows) * length(fe_specs) * length(vpds) * length(timings) * 13L)
stopifnot(!anyNA(out$iv_b), !anyNA(out$fs_F))

# ---- reproduction check against 10_fire_pct_iv.R ----
ref <- fread(REF_FILE)
ref[, outcome := paste0(tolower(dv), "_", transform)]
chk <- merge(ref[, .(window, fe, instrument, outcome, ref_b = iv_b, ref_n = n, ref_F = fs_F)],
             out[timing == "t", .(window, fe, instrument, outcome, iv_b, n, fs_F)],
             by = c("window", "fe", "instrument", "outcome"))
chk[, diff := abs(iv_b - ref_b)]
cat(sprintf("\nReproduction vs fire_pct_iv.csv: %d cells matched (need 72); max |diff| %.3g; N mismatches %d\n",
            nrow(chk), max(chk$diff), chk[n != ref_n, .N]))
if (nrow(chk) != 72L || any(chk$diff > 1e-8 * pmax(1, abs(chk$ref_b))) || any(chk$n != chk$ref_n) ||
    any(abs(chk$fs_F - chk$ref_F) > 1e-6 * pmax(1, chk$ref_F))) {
  print(chk[order(-diff)][1:10])
  stop("does not reproduce 10_fire_pct_iv.R; new cells are not to be trusted")
}
cat("Reproduction check passed.\n")

fwrite(out, file.path(GRID_OUT, "fire_pct_iv_grid.csv"))
cat(sprintf("Wrote fire_pct_iv_grid.csv (%d rows)\n", nrow(out)))

# ---- summaries ----
cat("\nFirst-stage F by window x FE x timing x instrument (TF sample):\n")
print(dcast(unique(out[dv == "TF", .(window, fe, timing, instrument, fs_F = round(fs_F, 1))]),
            window + timing ~ fe + instrument, value.var = "fs_F"))
cat("\nIV cells significant at 5% (pos / neg) by window x FE x timing:\n")
print(dcast(out[, .(s = sprintf("%d/%d of %d", sum(iv_p < .05 & iv_b > 0), sum(iv_p < .05 & iv_b < 0), .N)),
                by = .(window, fe, timing)], window + timing ~ fe, value.var = "s"))
cat("\nHeadline (vpd_max_q), IV effect of 1 within-SD as % of mean [p]:\n")
out[, lab := sprintf("%+.1f [%.3f]", iv_eff_pct_within, iv_p)]
print(dcast(out[instrument == "vpd_max_q"], window + outcome ~ fe + timing, value.var = "lab"))
cat("\nsessionInfo:\n"); print(sessionInfo())
