# C-122: analysis sample restricted to year <= max(escape$year) (no zero-filled
# exposure for years the classifier never ran).
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C122\n")

sd <- make_synth(years = 2010:2025, esc_years = 2012:2024)
base <- new_base("c122"); write_synth(base, sd)
esc_file_max <- max(fread(file.path(base, "code/escape_classification/output/escape/escape_quarterly.csv"))$year)
r <- run_master(base, "none", save = c("merged_esc"))
check(r$status == 0, "runs")
yrs <- r$objs$merged_esc$year
check(max(yrs) == esc_file_max, sprintf("max analysis year = max escape year (%d); got %d", esc_file_max, max(yrs)))
check(!any(yrs > esc_file_max), "no rows after escape coverage")
# Rows within coverage are all kept (only the out-of-coverage years are dropped)
n_expected <- sd$panel[year >= 2012 & year <= esc_file_max, .N]
check(nrow(r$objs$merged_esc) == n_expected,
      sprintf("row count = panel rows in 2012..%d (%d); got %d", esc_file_max, n_expected, nrow(r$objs$merged_esc)))
finish("test_C122")
