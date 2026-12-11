# C-014: model RDS files carry the hash of the input data they were built from;
# selective runs (robust / tables) stop if it does not match the current data.
# Independent hashes via digest::digest(file=) (master uses tools::md5sum).
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C014\n")
if (!requireNamespace("digest", quietly = TRUE)) stop("digest package needed")

base <- new_base("c014"); write_synth(base, make_synth())
md5_panel  <- digest::digest(file = file.path(base, "analysis_panel.csv.gz"), algo = "md5")
md5_escape <- digest::digest(file = file.path(base, "code/escape_classification/output/escape/escape_quarterly.csv"), algo = "md5")
expected <- paste0("panel:", md5_panel, ";escape:", md5_escape)
out_dir <- file.path(base, "replication/escape/output")

# (1) 01 stamps all_models.rds
r <- run_master(base, "analysis")
check(r$status == 0, "(1) analysis runs")
am_file <- file.path(out_dir, "all_models.rds")
am <- if (file.exists(am_file)) readRDS(am_file) else NULL
check(identical(attr(am, "data_md5"), expected), "(1) all_models.rds carries data_md5 of panel + escape")

# (2) all_models.rds from different data -> robust stage stops
stale <- list(); attr(stale, "data_md5") <- "panel:0;escape:0"
saveRDS(stale, am_file)
r <- run_master(base, "robust")
check(r$status != 0 && any(grepl("provenance", r$out, ignore.case = TRUE)),
      "(2) stale all_models.rds -> 02 stops with provenance error")

# (3) Same for tables stage
r <- run_master(base, "tables")
check(r$status != 0 && any(grepl("provenance", r$out, ignore.case = TRUE)),
      "(3) stale all_models.rds -> 04 stops with provenance error")

# (4) Unstamped file (older pipeline) also stops
unst <- list(); saveRDS(unst, am_file)
r <- run_master(base, "robust")
check(r$status != 0 && any(grepl("provenance", r$out, ignore.case = TRUE)),
      "(4) unstamped all_models.rds -> 02 stops")
finish("test_C014")
