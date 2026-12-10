# C-126: master.R must log the md5 of the panel file at load.
# Independent check: digest::digest(file=) (not tools::md5sum, which master uses).
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C126\n")
if (!requireNamespace("digest", quietly = TRUE)) stop("digest package needed for independent md5")

base <- new_base("c126")
write_synth(base, make_synth())
expected <- digest::digest(file = file.path(base, "analysis_panel.csv.gz"), algo = "md5")

r <- run_master(base, "none")
check(r$status == 0, "master.R runs")
check(any(grepl(paste0("Panel md5: ", expected), r$out, fixed = TRUE)),
      sprintf("log contains 'Panel md5: %s'", expected))
finish("test_C126")
