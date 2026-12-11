# C-014: model RDS files carry the hash of the input data they were built from;
# selective runs (robust / tables) stop if it does not match the current data.
# Round 2: every output file 04 reads (and every other 01-03 output) gets a
# sidecar <file>.md5stamp with DATA_MD5, git HEAD and the file's own md5; 04
# stops on a missing or mismatched stamp.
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

# (1b) Sidecar stamps for every 01 output: data md5 (independent digest) and file md5
outs01 <- c("all_models.rds", "cf_bootstrap_results.rds", "cf_bootstrap_state_results.rds", "hr_wald_tests.csv",
            "descriptive_stats.csv", "rw_primary_family.csv", "rw_primary_family_draws.rds", "cf_bootstrap_state_failed_draws.rds")
stamp_ok <- TRUE
for (f in outs01) {
  sp <- file.path(out_dir, paste0(f, ".md5stamp"))
  if (!file.exists(sp)) { stamp_ok <- FALSE; cat("    missing stamp:", f, "\n"); next }
  st <- readLines(sp)
  if (!any(st == paste0("data_md5: ", expected)) ||
      !any(st == paste0("file_md5: ", digest::digest(file = file.path(out_dir, f), algo = "md5"))) ||
      !any(grepl("^git_head: ", st))) { stamp_ok <- FALSE; cat("    bad stamp:", f, "\n") }
}
check(stamp_ok, sprintf("(1b) %d 01 outputs have sidecar stamps with data md5, git head and file md5", length(outs01)))

# (1c) Static: every saveRDS / fwrite to OUT_DIR in 01-03 is stamped, and every
#      OUT_DIR file 04 reads goes through check_stamp()
static_ok <- TRUE
for (fn in c("01_analysis.R", "02_robustness.R", "03_stress_test.R")) {
  src <- paste(readLines(file.path(ESC_DIR, fn)), collapse = "\n")
  written <- unique(regmatches(src, gregexpr('(saveRDS|fwrite)\\([^;]*?file\\.path\\(OUT_DIR, "[^"]+"\\)', src))[[1]])
  for (w in written) {
    f <- sub('.*file\\.path\\(OUT_DIR, "([^"]+)"\\).*', "\\1", w)
    if (!grepl(sprintf('stamp_output\\(file\\.path\\(OUT_DIR, "%s"\\)\\)', gsub(".", "\\.", f, fixed = TRUE)), src)) {
      static_ok <- FALSE; cat("    unstamped write:", fn, f, "\n")
    }
  }
}
src4 <- paste(readLines(file.path(ESC_DIR, "04_tables.R")), collapse = "\n")
read4 <- c("all_models.rds", "robust_models.rds", "descriptive_stats.csv", "rw_primary_family.csv", "cf_bootstrap_results.rds",
           "cf_bootstrap_state_results.rds", "hr_wald_tests.csv", "placebo_permutation.csv", "ar_confidence_sets.rds",
           "leave_one_out_state.csv", "stress_tipping_summary.csv", "stress_s1_tipping.csv", "stress_s1_summary.csv",
           "stress_r6_tipping.csv", "stress_r6_summary.csv")
n_checks <- length(gregexpr("check_stamp\\(", src4)[[1]])
check(static_ok && n_checks >= length(read4), sprintf("(1c) all 01-03 writes stamped; 04 calls check_stamp() %d times (>= %d files read)", n_checks, length(read4)))

# (1d) 04 stops on a missing stamp, a stamp from other data, and a file changed after stamping
env4 <- new.env(); env4$OUT_DIR <- out_dir; env4$DATA_MD5 <- expected
env4$tab_dir <- file.path(out_dir, "tables"); dir.create(env4$tab_dir, showWarnings = FALSE)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$all_models <- readRDS(am_file)
prep_01_env(env4)
t5 <- function() tryCatch({ eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 5: CF IV-POISSON", "^# TABLE 6: HORSE RACE", env4); "ok" },
                          error = function(e) conditionMessage(e))
check(t5() == "ok", "(1d) TABLE 5 runs with valid stamps")
cfs <- file.path(out_dir, "cf_bootstrap_results.rds.md5stamp"); keep <- readLines(cfs)
file.remove(cfs)
check(grepl("no provenance stamp", t5()), "(1d) missing stamp -> 04 stops")
writeLines(sub("^data_md5: .*", "data_md5: panel:0;escape:0", keep), cfs)
check(grepl("provenance mismatch", t5()), "(1d) stamp from other data -> 04 stops")
writeLines(keep, cfs)
cb <- readRDS(file.path(out_dir, "cf_bootstrap_results.rds")); saveRDS(c(cb, list(x = 1)), file.path(out_dir, "cf_bootstrap_results.rds"))
check(grepl("changed after", t5()), "(1d) file modified after stamping -> 04 stops")
saveRDS(cb, file.path(out_dir, "cf_bootstrap_results.rds"))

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
