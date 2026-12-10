# C-008: log sessionInfo(); set fixef.rm explicitly (not version-dependent default);
# keep the nosing (fixef.rm = "none") models.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C008\n")

base <- new_base("c008")
write_synth(base, make_synth())
r <- run_master(base, "none")
check(r$status == 0, "master.R runs")
fx <- paste0("fixest_", as.character(packageVersion("fixest")))
check(any(grepl("other attached packages", r$out, fixed = TRUE)) &&
        any(grepl(fx, r$out, fixed = TRUE)),
      sprintf("sessionInfo() printed (contains '%s')", fx))
check(any(grepl("fixest fixef.rm (set explicitly): perfect_fit", r$out, fixed = TRUE)),
      "explicit fixef.rm = perfect_fit active and logged")

# Nosing models retained in 01 and each uses fixef.rm = "none"
a01 <- readLines(file.path(ESC_DIR, "01_analysis.R"))
assign_lines <- grep('all_models\\[\\[.*nosing', a01)
check(length(assign_lines) == 10, sprintf("10 nosing model assignments retained in 01 (found %d)", length(assign_lines)))
check(sum(grepl('fixef.rm = "none"', a01)) == 10, "10 calls with fixef.rm = \"none\" in 01")
finish("test_C008")
