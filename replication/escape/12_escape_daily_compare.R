# =============================================================================
# 12_escape_daily_compare.R: monthly scars vs daily (space-time) scars, W = 2,
# 4, 8 days (Jared, 2026-12-17; Part 4 of the daily-scar test). Read only.
#
# 1. Headline cells side by side: D2, log form, OLS, timing t and lead4,
#    outcomes tf_binary and tf_log1p, exposures escaped / contained / total
#    (1 SD effect as % of mean, 95% CI, p).
# 2. Correlation of escaped with total fire per municipality-quarter (D2):
#    area and log(1 + area), monthly vs each W.
# 3. Count of significant cells (p < .05, pos / neg) per scar set, escaped
#    exposure, all definitions, forms, outcomes, timings.
#
# Run: Rscript 12_escape_daily_compare.R   (from replication/escape, after the
#      three escape_grid_daily_W*.csv exist)
# Out: output_escape_grid/escape_daily_compare_headline.csv,
#      escape_daily_compare_corr.csv, escape_daily_compare_sig.csv
# =============================================================================
suppressPackageStartupMessages(library(data.table))
set.seed(123)
BASE <- "/storage/work/jfe4/forest_fires_and_trafficking"
GRID_OUT <- file.path(BASE, "replication/escape/output_escape_grid")
ESC <- file.path(BASE, "code/escape_classification/output")
sets <- c(monthly = "", daily_W2 = "_daily_W2", daily_W4 = "_daily_W4", daily_W8 = "_daily_W8")

grids <- list()
for (s in names(sets)) {
  f <- file.path(GRID_OUT, sprintf("escape_grid%s.csv", sets[[s]]))
  stopifnot(file.exists(f))
  g <- fread(f)
  g[, scars := s]
  grids[[s]] <- g
}
G <- rbindlist(grids, fill = TRUE)
stopifnot(G[, uniqueN(scars)] == 4)
# every scar set must have the same cells
cells <- G[, .N, by = scars]
stopifnot(uniqueN(cells$N) == 1)

# 1. headline
h <- G[form == "log" & estimator == "ols" & conditional == FALSE & timing %in% c("t", "lead4") &
         outcome %in% c("tf_binary", "tf_log1p") &
         ((exposure %in% c("escaped", "contained") & definition == "D2_ov1px") | exposure == "total")]
h[, cell := sprintf("%+.1f [%+.1f, %+.1f] p=%.3f", sd_effect_pct, sd_effect_pct_lo, sd_effect_pct_hi, p)]
head_w <- dcast(h, exposure + timing + outcome ~ scars, value.var = "cell")
setcolorder(head_w, c("exposure", "timing", "outcome", names(sets)))
cat("\n1 SD effect, % of mean [95% CI], D2, log form, OLS:\n"); print(head_w)
fwrite(h[, .(scars, exposure, definition, timing, outcome, estimate, se, p, sd_effect_pct,
             sd_effect_pct_lo, sd_effect_pct_hi, n)],
       file.path(GRID_OUT, "escape_daily_compare_headline.csv"))

# 2. escaped - total correlation, D2
corr <- list()
for (s in names(sets)) {
  dir <- if (s == "monthly") "escape_national" else paste0("escape_national", sets[[s]])
  q <- fread(file.path(ESC, dir, "definitions", "escape_quarterly_D2_ov1px.csv"))
  corr[[s]] <- data.table(scars = s, n_muni_quarters_with_fire = q[total_fire_area_km2 > 0, .N],
                          share_area_escaped = q[, sum(escaped_area_km2) / sum(total_fire_area_km2)],
                          cor_area = q[, cor(escaped_area_km2, total_fire_area_km2)],
                          cor_log = q[, cor(log1p(escaped_area_km2), log1p(total_fire_area_km2))],
                          cor_area_fire_quarters = q[total_fire_area_km2 > 0, cor(escaped_area_km2, total_fire_area_km2)])
}
corr <- rbindlist(corr)
cat("\nEscaped vs total fire (D2), municipality-quarters:\n"); print(corr)
fwrite(corr, file.path(GRID_OUT, "escape_daily_compare_corr.csv"))

# 3. significant cells
sig <- G[exposure == "escaped" & status == "ok",
         .(cells = .N, sig_pos = sum(p < .05 & estimate > 0), sig_neg = sum(p < .05 & estimate < 0)),
         by = .(scars, timing)]
sig_w <- dcast(sig, timing ~ scars, value.var = c("sig_pos", "sig_neg"))
cat("\nEscaped-fire cells significant at 5% (pos / neg) by timing:\n"); print(sig_w)
fwrite(sig, file.path(GRID_OUT, "escape_daily_compare_sig.csv"))
cat("\nsessionInfo:\n"); print(sessionInfo())
