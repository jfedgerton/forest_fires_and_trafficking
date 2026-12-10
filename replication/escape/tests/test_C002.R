# C-002: first-stage residuals must stay aligned with rows when feols drops
# observations (here: a singleton municipality). Before the fix the assignment
# errors: every bootstrap draw fails silently and 01:213 aborts the run.
# Independent check: CF-Poisson point estimate recomputed with lm() + glm()
# (dummy-variable FE) instead of fixest.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C002\n")

sd <- make_synth()
single <- copy(sd$panel[code_muni_7 == min(code_muni_7) & year == 2014 & quarter == 1])
single[, code_muni_7 := 1100995L]
sd$panel <- rbind(sd$panel, single)
base <- new_base("c002"); write_synth(base, sd)
r <- run_master(base, "analysis", save = c("merged_esc", "all_models"))
check(r$status == 0, "01_analysis completes with a singleton municipality present")
check(sum(grepl("Valid bootstrap iterations: 500 / 500", r$out, fixed = TRUE)) == 2,
      "all 500 bootstrap draws valid for TF and UE")

if (r$status == 0) {
  me <- as.data.frame(r$objs$merged_esc)
  me <- me[me$code_muni != 1100995L, ]            # singleton dropped by FE
  me$fm <- factor(me$code_muni); me$fq <- factor(me$yq)
  fs_lm <- lm(escaped_area_km2 ~ vpd_max_q + fm + fq, data = me)
  me$res <- residuals(fs_lm)
  for (dv in c("tf", "ue")) {
    g <- glm(as.formula(paste0(dv, "_count ~ escaped_area_km2 + res + fm + fq")),
             family = poisson(), data = me, control = glm.control(epsilon = 1e-12, maxit = 100))
    cf <- r$objs$all_models[[paste0("cf_poisson_", dv)]]
    check(!is.null(cf), sprintf("cf_poisson_%s stored", dv))
    if (!is.null(cf)) {
      check(nobs(cf) == nrow(me), sprintf("cf_poisson_%s N = rows excluding singleton (%d)", dv, nrow(me)))
      check(abs(coef(cf)["escaped_area_km2"] - coef(g)["escaped_area_km2"]) < 1e-6,
            sprintf("cf_poisson_%s escaped coef matches lm+glm (%.8f vs %.8f)", dv,
                    coef(cf)["escaped_area_km2"], coef(g)["escaped_area_km2"]))
      check(abs(coef(cf)["resid_fs_full"] - coef(g)["res"]) < 1e-6,
            sprintf("cf_poisson_%s residual coef matches lm+glm", dv))
    }
  }
}
finish("test_C002")
