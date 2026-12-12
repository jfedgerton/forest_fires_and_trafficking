# =============================================================================
# 05_separation_escape_vs_fire.R
# Approaches log (2026-12-12): can the effect of ESCAPED fire be separated from
# the effect of fire in general? Each approach reports first stage (FS),
# reduced form (RF) and IV where the design allows.
#
#   A  Region-varying first stages. VPD x region dummies as instruments for two
#      endogenous regressors: escaped area and non-escaped area
#      (= total - escaped). Identified only if the escaped/non-escaped first-
#      stage ratio differs across regions. RF side: per-region reduced forms,
#      then a cross-region WLS of RF_r on (pi_esc_r, pi_non_r) ("visual IV").
#      Variants: 5 macro-regions (first IBGE digit), 27 states.
#   B  VPD x baseline escape propensity (B-lite). Propensity = municipality's
#      escaped share of fire area in 2012-2013 (state share if the
#      municipality had no fire then). Estimation sample 2014+. Instruments:
#      VPD and VPD x propensity (standardised). RF: y ~ vpd + vpd:prop.
#   D  Sensitivity/bounds. Assume beta_non = k * beta_esc. Then the escaped
#      effect is identified with one instrument: IV of y on
#      (escaped + k * non-escaped). k = 0 gives the escaped IV, k = 1 the
#      total-fire IV. Under 0 <= beta_non <= beta_esc the escaped effect lies
#      between the two. No separate RF (D only rescales the headline RF).
#   E  Neighbour spillover. OLS: own escaped and non-escaped area plus the
#      queen-contiguity neighbour means of each. RF: y ~ own VPD + neighbour
#      mean VPD. No IV: own and neighbour VPD are nearly collinear.
#
# Sample: headline sample from 00_diagnostics.R (N = 284,070), muni + yq FE,
# two-way clustered SEs (muni, yq), fixef.rm = "singletons". Seed 123.
# Synthetic test: set SEP_DATA (csv) and SEP_ADJ (csv) to bypass the sample build.
# Output: SEP_OUT (default: diagnostics/output) / separation_results.csv
# =============================================================================
set.seed(123)
suppressMessages({ library(data.table); library(fixest) })

if (nzchar(Sys.getenv("SEP_DATA"))) {
  d <- fread(Sys.getenv("SEP_DATA"))
  adj <- fread(Sys.getenv("SEP_ADJ"))
  out_dir <- Sys.getenv("SEP_OUT", tempdir())
  cat("SYNTHETIC MODE:", nrow(d), "rows\n")
} else {
  Sys.setenv(DIAG_SECTIONS = "NONE")
  source(file.path(Sys.getenv("ESCAPE_BASE"), "replication/escape/diagnostics/00_diagnostics.R"))
  stopifnot(nrow(merged_esc) == 284070)
  d <- copy(merged_esc)
  adj <- fread(file.path(DIAG_OUT, "muni_adjacency.csv"))
  out_dir <- Sys.getenv("SEP_OUT", DIAG_OUT)
}
setFixest_estimation(fixef.rm = "singletons")
cat("R", R.version.string, "| fixest", as.character(packageVersion("fixest")),
    "| data.table", as.character(packageVersion("data.table")), "\n")

# ---- variables ----------------------------------------------------------------
d[, nonesc_area_km2 := total_fire_area_km2 - escaped_area_km2]
stopifnot("non-escaped area negative" = min(d$nonesc_area_km2) > -1e-6)
d[nonesc_area_km2 < 0, nonesc_area_km2 := 0]
gap <- max(abs(d$total_fire_area_km2 - d$escaped_area_km2 - d$contained_area_km2 - d$uncovered_area_km2))
cat(sprintf("max |total - escaped - contained - uncovered| = %.3g\n", gap))
d[, region5 := state_code %/% 10]
stopifnot(all(d$region5 %in% 1:5))
d[, yq := as.character(yq)]

OUTCOMES <- c("tf_count", "tf_binary", "ue_count", "ue_binary")
FE <- "code_muni + yq"
CL <- ~ code_muni + yq
res <- data.table()
add <- function(approach, variant, outcome, model, m, keep = NULL, extra = list()) {
  ct <- coeftable(m)
  rn <- rownames(ct)
  if (!is.null(keep)) rn <- rn[grepl(keep, rn)]
  for (tm in rn) {
    row <- data.table(approach = approach, variant = variant, outcome = outcome, model = model,
                      term = tm, est = ct[tm, 1], se = ct[tm, 2], p = ct[tm, 4], n = nobs(m))
    for (nm in names(extra)) row[, (nm) := extra[[nm]]]
    res <<- rbind(res, row, fill = TRUE)
  }
}
# difference of two IV coefficients with its two-way clustered SE
diff_test <- function(m, a, b) {
  V <- vcov(m); bb <- coef(m)
  est <- bb[a] - bb[b]; se <- sqrt(V[a, a] + V[b, b] - 2 * V[a, b])
  df <- fixest::degrees_freedom(m, "t")
  list(diff = unname(est), se = unname(se), p = unname(2 * pt(-abs(est / se), df)))
}
# First-stage strength with two endogenous regressors.
#  F_esc / F_non: per-endogenous first-stage Wald F (fixest ivwald1, two-way clustered).
#  SW_esc / SW_non: Sanderson-Windmeijer conditional F. For endogenous j, take
#  delta from the 2SLS of x_j on the other endogenous x_o (same instruments),
#  then the Wald test of all instruments in x_j - delta * x_o ~ Z | FE, rescaled
#  by L / (L - 1) (SW degrees of freedom L - p + 1 with p = 2). Two-way clustered.
#  (Kleibergen-Paap is not available in fixest for clustered vcov with L > p.)
sw_F <- function(data, xj, xo, zrhs) {
  aux <- feols(as.formula(paste(xj, "~ 1 |", FE, "|", xo, "~", zrhs)), data, cluster = CL)
  dl <- coef(aux)[[1]]
  data[, sw_tmp := get(xj) - dl * get(xo)]
  m <- feols(as.formula(paste("sw_tmp ~", zrhs, "|", FE)), data, cluster = CL)
  data[, sw_tmp := NULL]
  w <- wald(m, print = FALSE)
  L <- length(coef(m))
  unname(w$stat * L / (L - 1))
}
fs_stats <- function(m, data, zrhs) {
  s <- tryCatch(fitstat(m, ~ ivwald1), error = function(e) NULL)
  fv <- if (is.null(s)) c(NA_real_, NA_real_) else sapply(s, function(x) x$stat)
  list(F_esc = unname(fv[grepl("escaped", names(fv))][1]),
       F_non = unname(fv[grepl("nonesc", names(fv))][1]),
       SW_esc = sw_F(data, "escaped_area_km2", "nonesc_area_km2", zrhs),
       SW_non = sw_F(data, "nonesc_area_km2", "escaped_area_km2", zrhs))
}

# =============================================================================
# A: region-varying first stages
# =============================================================================
cat("\n===== A: region-varying first stages =====\n")
for (rv in c("region5", "state_code")) {
  d[, reg := get(rv)]
  fs_e <- feols(as.formula(paste("escaped_area_km2 ~ i(reg, vpd_max_q) |", FE)), d, cluster = CL)
  fs_n <- feols(as.formula(paste("nonesc_area_km2 ~ i(reg, vpd_max_q) |", FE)), d, cluster = CL)
  add("A", rv, "escaped_area_km2", "FS", fs_e)
  add("A", rv, "nonesc_area_km2", "FS", fs_n)
  pe <- coef(fs_e); pn <- coef(fs_n)
  stopifnot(identical(names(pe), names(pn)))
  ratio <- pe / pn
  cat(sprintf("%s: escaped/non-escaped FS ratio across regions: min %.2f median %.2f max %.2f\n",
              rv, min(ratio), median(ratio), max(ratio)))
  # Is the ratio heterogeneous? Test pi_esc_r - c * pi_non_r = 0 jointly is
  # nonlinear; report the spread and the KP rank test from the IV instead.
  for (y in OUTCOMES) {
    rf <- feols(as.formula(paste(y, "~ i(reg, vpd_max_q) |", FE)), d, cluster = CL)
    add("A", rv, y, "RF", rf)
    iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~ i(reg, vpd_max_q)")),
                d, cluster = CL)
    dt <- diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2")
    if (y == OUTCOMES[1]) st <- fs_stats(iv, d, "i(reg, vpd_max_q)")   # FS stats do not depend on y
    add("A", rv, y, "IV", iv, extra = c(list(diff_esc_minus_non = dt$diff, diff_se = dt$se, diff_p = dt$p), st))
    # RF-side cross-region WLS ("visual IV"): RF_r = b_esc * pi_esc_r + b_non * pi_non_r
    rfc <- coef(rf); rfs <- se(rf)
    stopifnot(identical(names(rfc), names(pe)))
    cr <- data.table(rf = rfc, pe = pe, pn = pn, w = 1 / rfs^2)
    wl <- lm(rf ~ 0 + pe + pn, data = cr, weights = w)
    sw <- summary(wl)$coefficients
    for (tm in rownames(sw)) {
      res <- rbind(res, data.table(approach = "A", variant = rv, outcome = y, model = "RF_crossregion_WLS",
        term = tm, est = sw[tm, 1], se = sw[tm, 2], p = sw[tm, 4], n = nrow(cr)), fill = TRUE)
    }
  }
}
d[, reg := NULL]

# =============================================================================
# B-lite: VPD x baseline (2012-2013) escape propensity, estimation 2014+
# =============================================================================
cat("\n===== B-lite: VPD x baseline escape propensity =====\n")
bm <- d[year <= 2013, .(be = sum(escaped_area_km2), bt = sum(total_fire_area_km2)), by = .(code_muni, state_code)]
bs <- d[year <= 2013, .(sbe = sum(escaped_area_km2), sbt = sum(total_fire_area_km2)), by = state_code]
nat <- d[year <= 2013, sum(escaped_area_km2) / sum(total_fire_area_km2)]
bm <- merge(bm, bs, by = "state_code", all.x = TRUE)
bm[, prop := fifelse(bt > 0, be / bt, fifelse(sbt > 0, sbe / sbt, nat))]
bm[, prop_source := fifelse(bt > 0, "muni", fifelse(sbt > 0, "state", "national"))]
print(bm[, .N, by = prop_source])
db <- merge(d[year >= 2014], bm[, .(code_muni, prop)], by = "code_muni", all.x = TRUE)
stopifnot(!anyNA(db$prop))
db[, prop_z := (prop - mean(prop)) / sd(prop)]
db[, vpd_x_prop := vpd_max_q * prop_z]
cat(sprintf("B-lite sample: %d rows; baseline propensity mean %.3f sd %.3f\n", nrow(db), mean(db$prop), sd(db$prop)))
fsb_e <- feols(as.formula(paste("escaped_area_km2 ~ vpd_max_q + vpd_x_prop |", FE)), db, cluster = CL)
fsb_n <- feols(as.formula(paste("nonesc_area_km2 ~ vpd_max_q + vpd_x_prop |", FE)), db, cluster = CL)
add("B", "baseline_prop_2012_13", "escaped_area_km2", "FS", fsb_e)
add("B", "baseline_prop_2012_13", "nonesc_area_km2", "FS", fsb_n)
for (y in OUTCOMES) {
  rf <- feols(as.formula(paste(y, "~ vpd_max_q + vpd_x_prop |", FE)), db, cluster = CL)
  add("B", "baseline_prop_2012_13", y, "RF", rf)
  iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 + nonesc_area_km2 ~ vpd_max_q + vpd_x_prop")),
              db, cluster = CL)
  dt <- diff_test(iv, "fit_escaped_area_km2", "fit_nonesc_area_km2")
  if (y == OUTCOMES[1]) stb <- fs_stats(iv, db, "vpd_max_q + vpd_x_prop")
  add("B", "baseline_prop_2012_13", y, "IV", iv,
      extra = c(list(diff_esc_minus_non = dt$diff, diff_se = dt$se, diff_p = dt$p), stb))
}

# =============================================================================
# D: sensitivity, beta_non = k * beta_esc
# =============================================================================
cat("\n===== D: sensitivity beta_non = k * beta_esc =====\n")
fs_e1 <- feols(as.formula(paste("escaped_area_km2 ~ vpd_max_q |", FE)), d, cluster = CL)
fs_n1 <- feols(as.formula(paste("nonesc_area_km2 ~ vpd_max_q |", FE)), d, cluster = CL)
pi_e <- coef(fs_e1)[["vpd_max_q"]]; pi_n <- coef(fs_n1)[["vpd_max_q"]]
cat(sprintf("pi_esc = %.3f, pi_non = %.3f, escaped share of VPD's fire response = %.3f\n",
            pi_e, pi_n, pi_e / (pi_e + pi_n)))
for (k in c(0, 0.25, 0.5, 1, 2, 4)) {
  d[, fire_k := escaped_area_km2 + k * nonesc_area_km2]
  for (y in OUTCOMES) {
    iv <- feols(as.formula(paste(y, "~ 1 |", FE, "| fire_k ~ vpd_max_q")), d, cluster = CL)
    add("D", paste0("k=", k), y, "IV", iv,
        extra = list(k = k, share_of_RF_via_escape = pi_e / (pi_e + k * pi_n)))
  }
}
d[, fire_k := NULL]
# identities: k = 0 is the escaped IV, k = 1 the total-fire IV
for (y in OUTCOMES) {
  e0 <- res[approach == "D" & variant == "k=0" & outcome == y, est]
  e1 <- res[approach == "D" & variant == "k=1" & outcome == y, est]
  ie <- coef(feols(as.formula(paste(y, "~ 1 |", FE, "| escaped_area_km2 ~ vpd_max_q")), d))[[1]]
  it <- coef(feols(as.formula(paste(y, "~ 1 |", FE, "| total_fire_area_km2 ~ vpd_max_q")), d))[[1]]
  stopifnot(abs(e0 - ie) < 1e-8 * max(1, abs(ie)), abs(e1 - it) < 1e-8 * max(1, abs(it)))
}
cat("D identities (k=0 = escaped IV, k=1 = total IV): OK\n")

# =============================================================================
# E: neighbour spillover
# =============================================================================
cat("\n===== E: neighbour spillover =====\n")
setnames(adj, c("a", "b"))
edges <- unique(rbind(adj, adj[, .(a = b, b = a)]))
nb_src <- d[, .(b = code_muni, yq, esc_b = escaped_area_km2, non_b = nonesc_area_km2, vpd_b = vpd_max_q)]
nb <- merge(edges, nb_src, by = "b", allow.cartesian = TRUE)
nb <- nb[, .(nb_escaped = mean(esc_b), nb_nonesc = mean(non_b), nb_vpd = mean(vpd_b), nb_n = .N), by = .(a, yq)]
setnames(nb, "a", "code_muni")
de <- merge(d, nb, by = c("code_muni", "yq"), all.x = TRUE)
cat(sprintf("E: rows without neighbours in sample: %d\n", sum(is.na(de$nb_vpd))))
de <- de[!is.na(nb_vpd)]
rv <- residuals(feols(as.formula(paste("vpd_max_q ~ 1 |", FE)), de, fixef.rm = "none"))
rn <- residuals(feols(as.formula(paste("nb_vpd ~ 1 |", FE)), de, fixef.rm = "none"))
cor_vn <- cor(rv, rn)
cat(sprintf("E: corr(own VPD, neighbour VPD) after muni + yq FE = %.4f\n", cor_vn))
for (y in OUTCOMES) {
  ols <- feols(as.formula(paste(y, "~ escaped_area_km2 + nonesc_area_km2 + nb_escaped + nb_nonesc |", FE)),
               de, cluster = CL)
  add("E", "queen_neighbours", y, "OLS", ols)
  rf <- feols(as.formula(paste(y, "~ vpd_max_q + nb_vpd |", FE)), de, cluster = CL)
  add("E", "queen_neighbours", y, "RF", rf, extra = list(cor_own_nb_vpd = cor_vn))
}

# ---- write --------------------------------------------------------------------
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(res, file.path(out_dir, "separation_results.csv"))
options(width = 220)
print(res[, .(approach, variant, outcome, model, term, est = signif(est, 4), se = signif(se, 3), p = round(p, 4), n)])
cat("DONE\n")
