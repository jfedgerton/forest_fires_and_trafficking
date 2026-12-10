# C-005: a non-key column present in both panel and escape must stop the run
# (otherwise merge() renames it to .x/.y and the fill loop/models skip it).
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C005\n")

base <- new_base("c005a"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc"))
check(r$status == 0, "no shared columns: runs")
check(!any(grepl("\\.(x|y)$", names(r$objs$merged_esc))), "no .x/.y columns in merged_esc")

sd <- make_synth(); sd$panel[, max_scar_km2 := 1]
base <- new_base("c005b"); write_synth(base, sd)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("max_scar_km2", r$out, fixed = TRUE)) &&
        any(grepl("collision", r$out, ignore.case = TRUE)),
      "panel column shared with escape -> stop() naming the column")
finish("test_C005")
