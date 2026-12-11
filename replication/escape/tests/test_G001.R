# G-001: state-quarter leave-one-out mean must be computed per municipality.
# Hand-computed expectations; evaluates the actual assignment in 02_robustness.R.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_G001\n")

env <- new.env()
env$merged_esc <- data.table(
  state_code = c(11L, 11L, 11L, 12L, 12L, 13L),
  yq         = c("2012Q1", "2012Q1", "2012Q1", "2012Q1", "2012Q1", "2012Q1"),
  escaped_area_km2 = c(10, 20, 30, 4, 8, 7))
eval_block(file.path(ESC_DIR, "02_robustness.R"),
           "^merged_esc\\[, spatial_lag_escaped :=", "^\\}, by = \\.\\(state_code, yq\\)\\]", env)
got <- env$merged_esc$spatial_lag_escaped
# State 11: (20+30)/2, (10+30)/2, (10+20)/2; state 12: 8, 4; state 13 (alone): 0
expected <- c(25, 20, 15, 8, 4, 0)
check(isTRUE(all.equal(got, expected)), sprintf("LOO lag = %s (expected %s)",
      paste(got, collapse = ","), paste(expected, collapse = ",")))
finish("test_G001")
