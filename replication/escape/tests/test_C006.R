# C-006: assert merge-key validity, key uniqueness on both inputs, and that the
# left merge preserves the panel row count.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C006\n")

# Clean data: runs, and merged row count equals panel rows in the kept years
sd0 <- make_synth()
base <- new_base("c006a"); write_synth(base, sd0)
r <- run_master(base, "none", save = c("merged", "panel"))
check(r$status == 0, "clean synthetic data: master.R runs")
check(!is.null(r$objs$merged) && nrow(r$objs$merged) == nrow(sd0$panel),
      "merge preserves panel row count (vs row count of the written panel)")

# Duplicated panel key
sd1 <- make_synth(); sd1$panel <- rbind(sd1$panel, sd1$panel[1])
base <- new_base("c006b"); write_synth(base, sd1)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("duplicate", r$out, ignore.case = TRUE)),
      "duplicated panel key -> stop() mentioning duplicates")

# Duplicated escape key
sd2 <- make_synth(); sd2$escape <- rbind(sd2$escape, sd2$escape[1])
base <- new_base("c006c"); write_synth(base, sd2)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("duplicate", r$out, ignore.case = TRUE)),
      "duplicated escape key -> stop() mentioning duplicates")

# Key that fails integer coercion
sd3 <- make_synth(); sd3$panel[, code_muni_7 := as.character(code_muni_7)]
sd3$panel[1, code_muni_7 := "11000x5"]
base <- new_base("c006d"); write_synth(base, sd3)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("NA merge key", r$out, fixed = TRUE)),
      "non-integer key -> stop() on NA merge key")
finish("test_C006")
