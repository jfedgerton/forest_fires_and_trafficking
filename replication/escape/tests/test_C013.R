# C-013: master.R must not fall back to the hard-coded Roar paths, and must read
# the .gz panel without zcat. Run from a different working directory.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C013\n")

base <- new_base("c013")
write_synth(base, make_synth())

# 1. Sourced from another directory with ESCAPE_BASE_DIR set
r <- run_master(base, "none", save = c("merged_esc", "script_dir", "BASE_DIR"))
check(r$status == 0, "master.R (sourced) runs against a non-Roar BASE_DIR")
check(identical(r$objs$BASE_DIR, base), "BASE_DIR taken from ESCAPE_BASE_DIR")
check(!is.null(r$objs$script_dir) && identical(normalizePath(r$objs$script_dir), ESC_DIR),
      "script_dir is the directory of the sourced master.R, not the Roar path")
check(!is.null(r$objs$merged_esc) && nrow(r$objs$merged_esc) > 0, "panel read and merged")

# 2. Run via Rscript master.R from another cwd: script_dir from --file=
res <- suppressWarnings(system2("Rscript", c(MASTER, "none"),
                                env = paste0("ESCAPE_BASE_DIR=", base),
                                stdout = TRUE, stderr = TRUE))
st <- attr(res, "status"); if (is.null(st)) st <- 0L
check(st == 0, "Rscript master.R none runs from another cwd")
check(any(grepl(paste0("Script dir: ", ESC_DIR), res, fixed = TRUE)),
      "Rscript run logs local script dir")

# 3. No zcat dependency in master.R
src <- readLines(MASTER)
check(!any(grepl("zcat", src)), "master.R does not call zcat")

finish("test_C013")
