# =============================================================================
# 07_car_states_only.R
# Escape tests restricted to the 11 states with CAR polygons on disk
# (RO AC AM RR PA AP TO MA MS MT GO = IBGE 11-17, 21, 50, 51, 52), the only
# sample where "escaped" is measured (2026-12-14 finding: elsewhere escaped ~ 0
# by construction). Same FE, clustering, outcomes as the headline.
#   S1  FS (escaped, non-escaped, contained, uncovered, total), RF, IV (escaped,
#       total) on the CAR-state sample.
#   S2  A: VPD x state instruments (11 states) for escaped + non-escaped; SW F.
#   S3  B-lite: VPD x 2012-13 municipal escape share, 2014+ (municipalities
#       without baseline fire dropped: within CAR states the state fill-in is
#       no longer needed to keep coverage).
#   S4  OLS with escaped / contained / uncovered.
# Seed 123.
# =============================================================================
set.seed(123)
suppressMessages({ library(data.table); library(fixest) })
if (nzchar(Sys.getenv("SEP_DATA"))) {
  d <- fread(Sys.getenv("SEP_DATA")); out_dir <- Sys.getenv("SEP_OUT", tempdir())
  CAR_STATES <- unique(d$state_code)
} else {
  Sys.setenv(DIAG_SECTIONS = "NONE")
  source(file.path(Sys.getenv("ESCAPE_BASE"), "replication/escape/diagnostics/00_diagnostics.R"))
  stopifnot(nrow(merged_esc) == 284070)
  d <- copy(merged_esc); out_dir <- Sys.getenv("SEP_OUT", DIAG_OUT)
  CAR_STATES <- c(11:17, 21, 50, 51, 52)
}
setFixest_estimation(fixef.rm = "singletons")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
d[, nonesc_area_km2 := pmax(total_fire_area_km2 - escaped_area_km2, 0)]
d[, yq := as.character(yq)]
d <- d[state_code %in% CAR_STATES]
cat(sprintf("CAR-state sample: %d rows, %d munis, %d states\n", nrow(d), uniqueN(d$code_muni), uniqueN(d$state_code)))
print(d[, .(esc_share = sum(escaped_area_km2) / sum(total_fire_area_km2)), by = state_code][order(state_code)])

OUTCOMES <- c("tf_count", "tf_binary", "ue_count", "ue_binary")
FE <- "code_muni + yq"; CL <- ~ code_muni + yq
res <- data.table()
add <- function(check, variant, outcome, model, m, extra = list()) {
  ct <- coeftable(m)
  for (tm in rownames(ct)) {
    row <- data.table(check = check, variant = variant, outcome = outcome, model = model, term = tm,
                      est = ct[tm, 1], se = ct[tm, 2], p = ct[tm, 4], n = nobs(m))
    for (nm in names(extra)) row[, (nm) := extra[[nm]]]
    res <<- rbind(res, row, fill = TRUE)
  }
}
diff_test <- function(m, a, b) {
  V <- vcov(m); bb <- coef(m); est <- bb[a] - bb[b]
  se <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b]); df <- fixest::degrees_freedom(m, "t")
  list(diff_esc_minus_non = unname(est), diff_p = unname(2 * pt(-abs(est / se), df)))
}
sw_F <- function(data, xj, xo, zrhs) {
  aux <- feols(as.formula(paste(xj, "~ 1 |", FE, "|", xo, "~", zrhs)), data, cluster = CL)
  data[, sw_tmp := get(xj) - coef(aux)[[1]] * get(xo)]
  m <- feols(as.formula(paste("sw_tmp ~", zrhs, "|", FE)), data, cluster = CL)
  data[, sw_tmp := NULL]; L <- length(coef(m))
  unname(wald(m, print = FALSE)$stat * L / (L - 1))
}

# S1
for (x in c("escaped_area_km2", "nonesc_area_km2", "contained_area_km2", "uncovered_area_km2", "total_fire_area_km2"))
  add("S1", "car_states", x, "FS", feols(as.formula(paste(x, "~ vpd_max_q |", FE)), d, cluster = CL))
for (y in OUTCOMES) {
  add("S1", "car_states", y, "RF", feols(as.formula(paste(y, "~ vpd_max_q |", FE)), d, cluster = CL))
  add("S1", "car_states", y, "IV_escaped", feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 ~ vpd_max_q")), d, cluster = CL))
  add("S1", "car_states", y, "IV_total", feols(as.formula(paste(y, "~ 1 |", FE, "| total_fire_area_km2 ~ vpd_max_q")), d, cluster = CL))
}
# S2
d[, reg := state_code]
swe <- sw_F(d, "escaped_area_km2", "nonesc_area_km2", "i(reg, vpd_max_q)")
swn <- sw_F(d, "nonesc_area_km2", "escaped_area_km2", "i(reg, vpd_max_q)")
cat(sprintf("S2 SW F: escaped %.2f, non-escaped %.2f\n", swe, swn))
for (y in OUTCOMES) {
  iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~ i(reg, vpd_max_q)")), d, cluster = CL)
  add("S2_A_state", "car_states", y, "IV", iv,
      extra = c(diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2"), list(SW_esc = swe, SW_non = swn)))
}
# S3
bm <- d[year <= 2013, .(be = sum(escaped_area_km2), bt = sum(total_fire_area_km2)), by = code_muni][bt > 0]
bm[, prop := be / bt]
db <- merge(d[year >= 2014], bm[, .(code_muni, prop)], by = "code_muni")
db[, prop_z := (prop - mean(prop)) / sd(prop)]; db[, vpd_x_prop := vpd_max_q * prop_z]
cat(sprintf("S3 sample: %d rows, %d munis\n", nrow(db), uniqueN(db$code_muni)))
for (x in c("escaped_area_km2", "nonesc_area_km2"))
  add("S3_B", "car_states_2014plus", x, "FS", feols(as.formula(paste(x, "~ vpd_max_q + vpd_x_prop |", FE)), db, cluster = CL))
s3e <- sw_F(db, "escaped_area_km2", "nonesc_area_km2", "vpd_max_q + vpd_x_prop")
s3n <- sw_F(db, "nonesc_area_km2", "escaped_area_km2", "vpd_max_q + vpd_x_prop")
for (y in OUTCOMES) {
  add("S3_B", "car_states_2014plus", y, "RF", feols(as.formula(paste(y, "~ vpd_max_q + vpd_x_prop |", FE)), db, cluster = CL))
  iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~ vpd_max_q + vpd_x_prop")), db, cluster = CL)
  add("S3_B", "car_states_2014plus", y, "IV", iv,
      extra = c(diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2"), list(SW_esc = s3e, SW_non = s3n)))
}
# S4
for (y in OUTCOMES)
  add("S4_OLS", "car_states", y, "OLS",
      feols(as.formula(paste(y, "~ escaped_area_km2 + contained_area_km2 + uncovered_area_km2 |", FE)), d, cluster = CL))

fwrite(res, file.path(out_dir, "car_states_results.csv"))
options(width = 220)
print(res[, .(check, outcome, model, term, est = signif(est, 4), se = signif(se, 3), p = round(p, 4), n)])
cat("DONE\n")
