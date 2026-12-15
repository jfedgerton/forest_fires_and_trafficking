# =============================================================================
# 10_fire_pct_iv.R: does the earlier headline IV (percent of municipality
# burned instrumented by VPD; Sep 2026 meeting tables, tab1_main_iv_meeting)
# survive municipality-specific seasonality? Jared, 2026-12-15, for the
# 2026-12-16 meeting.
#
# Specified before running:
#   Model    2SLS: y ~ 1 | FE | percent_area_burned ~ z   (no controls, as in
#            the "0 controls" columns of the meeting tables), plus the first
#            stage, the reduced form and OLS on the same sample
#   z        vpd_max_q (headline), vpd_mean_q, vpd_excess3_q, one at a time
#   FE       base = muni + yq; muni_qoy = muni^quarter + yq
#   Window   2002-2021 (meeting tables) and 2012-2024 (escape grids)
#   Outcome  TF and UE: binary 1(y > 0), count, log(1 + y)
#   SEs      two-way clustered by municipality and year-quarter
#
# Check (must pass, else stop): 2002-2021 / base / vpd_max_q reproduces the
# meeting table to its 4 printed decimals (TF 0.0006, 0.0164, 0.0017; UE
# 0.0025, 0.0112, 0.0032) and first-stage F 101.0.
#
# Effect sizes: 1 SD of fire, both raw and within (after the spec's FE).
#
# Run: Rscript 10_fire_pct_iv.R   (from replication/escape)
# Out: output_escape_grid/fire_pct_iv.csv
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
})
set.seed(123)

BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
PANEL <- file.path(BASE, "analysis_panel.csv.gz")
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
dir.create(GRID_OUT, recursive = TRUE, showWarnings = FALSE)
FIRE <- "percent_area_burned"

cat("=== 10_fire_pct_iv.R ===\n")
cat("R:", R.version.string, " fixest:", as.character(packageVersion("fixest")),
    " data.table:", as.character(packageVersion("data.table")), "\n")
cat("git HEAD:", system(paste("git -C", BASE, "rev-parse --short HEAD"), intern = TRUE), "\n")
cat("panel md5:", unname(tools::md5sum(PANEL)), "\n")

d <- fread(cmd = paste("gzip -dc", shQuote(PANEL)))
stopifnot(nrow(d) == 5570L * 92L)
stopifnot(uniqueN(d[, .(code_muni_7, year, quarter)]) == nrow(d))
d[, muni := factor(code_muni_7)]
d[, yq := factor(paste0(year, "Q", quarter))]
vpds <- c("vpd_max_q", "vpd_mean_q", "vpd_excess3_q")
dvs <- c(TF = "tf_count", UE = "ue_count")
for (v in c(FIRE, vpds, dvs)) if (!(v %in% names(d))) stop("missing column ", v)

windows <- list(w2002_2021 = c(2002L, 2021L), w2012_2024 = c(2012L, 2024L))
fe_specs <- c(base = "muni + yq", muni_qoy = "muni^quarter + yq")
transforms <- c("binary", "count", "log1p")

res <- list()
for (wn in names(windows)) {
  yr <- windows[[wn]]
  dw <- d[year >= yr[1] & year <= yr[2]]
  for (dvn in names(dvs)) {
    yv <- dvs[[dvn]]
    for (z in vpds) {
      dd <- dw[complete.cases(dw[, c(yv, FIRE, z), with = FALSE])]
      for (tr in transforms) {
        if (tr == "binary") dd[, .y := as.numeric(get(yv) > 0)]
        if (tr == "count")  dd[, .y := as.numeric(get(yv))]
        if (tr == "log1p")  dd[, .y := log1p(get(yv))]
        for (fe_name in names(fe_specs)) {
          fe <- fe_specs[[fe_name]]
          iv  <- feols(as.formula(sprintf(".y ~ 1 | %s | %s ~ %s", fe, FIRE, z)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE)
          fs  <- feols(as.formula(sprintf("%s ~ %s | %s", FIRE, z, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE)
          rf  <- feols(as.formula(sprintf(".y ~ %s | %s", z, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE)
          ols <- feols(as.formula(sprintf(".y ~ %s | %s", FIRE, fe)),
                       data = dd, cluster = ~ muni + yq, notes = FALSE)
          ci <- coeftable(iv)[paste0("fit_", FIRE), ]
          cf <- coeftable(fs)[z, ]; cr <- coeftable(rf)[z, ]; co <- coeftable(ols)[FIRE, ]
          es <- dd[obs(iv)]
          sd_x <- sd(es[[FIRE]])
          sd_w <- sd(resid(feols(as.formula(sprintf("%s ~ 1 | %s", FIRE, fe)), data = es, notes = FALSE)))
          my <- mean(es$.y)
          F_fs <- unname(fitstat(iv, "ivwald1")[[1]]$stat)
          res[[length(res) + 1]] <- data.table(
            window = wn, dv = dvn, transform = tr, instrument = z, fe = fe_name,
            n = nobs(iv), n_munis = uniqueN(es$muni), mean_y = my, sd_x = sd_x, sd_x_within = sd_w,
            iv_b = ci[1], iv_se = ci[2], iv_p = ci[4],
            fs_b = cf[1], fs_se = cf[2], fs_p = cf[4], fs_F = F_fs,
            rf_b = cr[1], rf_se = cr[2], rf_p = cr[4],
            ols_b = co[1], ols_se = co[2], ols_p = co[4],
            iv_eff_pct = 100 * ci[1] * sd_x / my, iv_eff_pct_within = 100 * ci[1] * sd_w / my,
            iv_eff_pct_within_lo = 100 * (ci[1] - 1.96 * ci[2]) * sd_w / my,
            iv_eff_pct_within_hi = 100 * (ci[1] + 1.96 * ci[2]) * sd_w / my,
            ols_eff_pct_within = 100 * co[1] * sd_w / my)
          cat(sprintf("%s %s %-6s %-13s %-8s n=%d F=%6.1f IV %+.5f (p %.4f) OLS %+.5f (p %.4f)\n",
                      wn, dvn, tr, z, fe_name, nobs(iv), F_fs, ci[1], ci[4], co[1], co[4]))
        }
      }
    }
  }
}
out <- rbindlist(res)
stopifnot(nrow(out) == length(windows) * length(dvs) * length(vpds) * length(transforms) * length(fe_specs))
fwrite(out, file.path(GRID_OUT, "fire_pct_iv.csv"))
cat(sprintf("Wrote fire_pct_iv.csv (%d rows)\n", nrow(out)))

# ---- reproduction check against the meeting table (0 controls, 2002-2021) ----
target <- data.table(dv = c("TF", "TF", "TF", "UE", "UE", "UE"),
                     transform = rep(transforms, 2),
                     printed = c(0.0006, 0.0164, 0.0017, 0.0025, 0.0112, 0.0032))
chk <- merge(target, out[window == "w2002_2021" & fe == "base" & instrument == "vpd_max_q",
                         .(dv, transform, iv_b, n, fs_F)], by = c("dv", "transform"))
chk[, rounded := round(iv_b, 4)]
cat("\nReproduction of tab1_main_iv_meeting (0 controls):\n"); print(chk)
if (nrow(chk) != 6 || any(chk$rounded != chk$printed) || any(abs(chk$fs_F - 101.0) > 0.1) || any(chk$n != 445600L))
  stop("does not reproduce the meeting table (see above); new cells are not to be trusted")
cat("Reproduction check passed.\n")

cat("\nHeadline (vpd_max_q), IV effect of 1 within-SD as % of mean, base vs muni_qoy:\n")
print(dcast(out[instrument == "vpd_max_q"], window + dv + transform ~ fe,
            value.var = c("iv_eff_pct_within", "iv_p", "fs_F")))
cat("\nsessionInfo:\n"); print(sessionInfo())
