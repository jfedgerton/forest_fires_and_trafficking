# Red-team synthetic checks (no project data; Roar data unreachable). Seed 123.
# Purpose: verify algebraic claims about what the escape IV / placebo / nosing
# specifications can and cannot distinguish.
suppressPackageStartupMessages({library(data.table); library(fixest)})
set.seed(123)
cat("fixest", as.character(packageVersion("fixest")), "\n")
N <- 1500; TT <- 52
d <- CJ(code_muni = 1:N, t = 1:TT)
d[, yq := t]
d[, a_m := rnorm(1), by = code_muni]
d[, g_t := rnorm(1), by = t]
d[, vpd := a_m + g_t + rnorm(.N)]
# DGP: VPD moves BOTH fire types. ONLY contained fire affects the outcome.
# Escaped fire has a TRUE EFFECT OF ZERO.
d[, contained := pmax(0, 2.0 * vpd + a_m + rnorm(.N, sd = 3))]
d[, escaped   := pmax(0, 0.5 * vpd + a_m + rnorm(.N, sd = 3) - 2)]
d[, y := 0.05 * contained + 0 * escaped + a_m + g_t + rnorm(.N)]
stopifnot(nrow(d) == N * TT)

cl <- ~code_muni + yq
rf    <- feols(y ~ vpd | code_muni + yq, d, cluster = cl)
iv_e  <- feols(y ~ 1 | code_muni + yq | escaped ~ vpd, d, cluster = cl)
iv_c  <- feols(y ~ 1 | code_muni + yq | contained ~ vpd, d, cluster = cl)
fs_e  <- feols(escaped ~ vpd | code_muni + yq, d, cluster = cl)
fs_c  <- feols(contained ~ vpd | code_muni + yq, d, cluster = cl)

cat("\n== CHECK A: IV on escaped when TRUE escaped effect is 0 ==\n")
cat(sprintf("reduced form  : b=%.4f t=%.2f\n", coef(rf)["vpd"], tstat(rf)["vpd"]))
cat(sprintf("IV escaped    : b=%.4f t=%.2f p=%.4g  (truth = 0)\n",
            coef(iv_e)[1], tstat(iv_e)[1], pvalue(iv_e)[1]))
cat(sprintf("IV contained  : b=%.4f t=%.2f p=%.4g  ('placebo'; truth = 0.05)\n",
            coef(iv_c)[1], tstat(iv_c)[1], pvalue(iv_c)[1]))
cat(sprintf("RF/FS_escaped = %.4f ; RF/FS_contained = %.4f\n",
            coef(rf)["vpd"]/coef(fs_e)["vpd"], coef(rf)["vpd"]/coef(fs_c)["vpd"]))
cat(sprintf("ratio IV_esc/IV_cont = %.3f ; ratio FS_cont/FS_esc = %.3f\n",
            coef(iv_e)[1]/coef(iv_c)[1], coef(fs_c)["vpd"]/coef(fs_e)["vpd"]))
stopifnot(abs(coef(iv_e)[1] - coef(rf)["vpd"]/coef(fs_e)["vpd"]) < 1e-8)
stopifnot(abs(coef(iv_c)[1] - coef(rf)["vpd"]/coef(fs_c)["vpd"]) < 1e-8)

cat("\n== CHECK B: AR test at beta0=0 is the reduced-form test, same for any regressor ==\n")
cat(sprintf("AR p (escaped, beta0=0) = RF p = %.4g\n", pvalue(rf)["vpd"]))

cat("\n== CHECK C: 'nosing' (fixef.rm='none') vs default in a balanced panel ==\n")
m1 <- feols(y ~ escaped | code_muni + yq, d, cluster = cl)
m2 <- feols(y ~ escaped | code_muni + yq, d, cluster = cl, fixef.rm = "none")
cat(sprintf("OLS  default b=%.10f se=%.10f n=%d | none b=%.10f se=%.10f n=%d\n",
            coef(m1), se(m1), nobs(m1), coef(m2), se(m2), nobs(m2)))
d[, cnt := rpois(.N, exp(-6 + 0.02 * contained + 0.8 * a_m))]
p1 <- fepois(cnt ~ escaped | code_muni + yq, d, cluster = cl)
p2 <- tryCatch(fepois(cnt ~ escaped | code_muni + yq, d, cluster = cl, fixef.rm = "none"),
               error = function(e) NULL)
cat(sprintf("PPML default b=%.8f n=%d", coef(p1), nobs(p1)))
if (!is.null(p2)) cat(sprintf(" | none b=%.8f n=%d", coef(p2), nobs(p2)))
cat(sprintf("\nmunis with all-zero count (dropped from PPML identification): %d of %d\n",
            d[, sum(cnt), by = code_muni][V1 == 0, .N], N))

cat("\n== CHECK D: structural zeros (no CAR downloaded for a block of states) ==\n")
# Half the municipalities have escaped/contained forced to 0 (all scars 'uncovered'),
# but their fire still responds to VPD and still affects y.
d[, nocar := code_muni > N/2]
d[, escaped_obs := fifelse(nocar, 0, escaped)]
iv_true <- feols(y ~ 1 | code_muni + yq | escaped ~ vpd, d, cluster = cl)
iv_obs  <- feols(y ~ 1 | code_muni + yq | escaped_obs ~ vpd, d, cluster = cl)
cat(sprintf("IV full-coverage escaped: %.4f ; IV with half structural zeros: %.4f (inflation x%.2f)\n",
            coef(iv_true)[1], coef(iv_obs)[1], coef(iv_obs)[1]/coef(iv_true)[1]))

cat("\n== CHECK E: P(single 463 m MODIS pixel intersects >1 property), square lattice ==\n")
px <- 463.31271653
for (L in c(500, 1000, 2000, 5000, 10000)) {
  p_one <- (1 - px / L)^2
  cat(sprintf("property side %5d m (%6.0f ha): P(pixel touches >1 property) = %.2f\n",
              L, L^2 / 1e4, 1 - p_one))
}
