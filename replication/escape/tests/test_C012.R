# C-012: municipal uncovered share = sum(uncovered) / sum(total fire area)
# (ratio of sums), not the mean of quarterly ratios. Hand-computed expectations.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C012\n")

env <- new.env()
env$merged_esc <- data.table(
  code_muni = c(1L, 1L, 1L, 2L, 2L),
  total_fire_area_km2 = c(1, 99, 0, 10, 30),
  uncovered_area_km2  = c(1, 0, 0, 5, 15))
eval_block(file.path(ESC_DIR, "02_robustness.R"),
           "^muni_uncovered <- merged_esc", "by = code_muni\\]", env)
mu <- env$muni_uncovered[order(code_muni)]
# muni 1: 1/100 = 0.01 (mean of ratios would be 0.50); muni 2: 20/40 = 0.5
check(isTRUE(all.equal(mu$uncov_share, c(0.01, 0.5))),
      sprintf("uncov_share = %s (expected 0.01, 0.5)", paste(mu$uncov_share, collapse = ", ")))
finish("test_C012")
