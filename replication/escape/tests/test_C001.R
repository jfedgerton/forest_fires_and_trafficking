# C-001 (implemented parts): restrict to escape year coverage; fail loudly on
# key-length mismatch and on year-quarters with no escape rows; log match rates
# and failed-tile rows. (Match-rate threshold and n_failed_tiles NA rule are
# not implemented: they need a decision; see fixer report.)
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C001\n")

# (a) Classifier coverage starts after 2012 -> earlier years dropped, not zero-filled
sd <- make_synth(esc_years = 2013:2024)
base <- new_base("c001a"); write_synth(base, sd)
r <- run_master(base, "none", save = c("merged_esc"))
check(r$status == 0, "(a) runs")
check(!is.null(r$objs$merged_esc) && min(r$objs$merged_esc$year) == 2013,
      "(a) min analysis year = min escape year (2013)")

# (b) 6-digit escape codes vs 7-digit panel codes -> stop
sd <- make_synth(); sd$escape[, code_muni := code_muni %/% 10L]
base <- new_base("c001b"); write_synth(base, sd)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("code length", r$out, ignore.case = TRUE)),
      "(b) code-length mismatch -> stop()")

# (c) A year-quarter inside coverage with no escape rows at all -> stop
sd <- make_synth(); sd$escape <- sd$escape[!(year == 2015 & quarter == 2)]
base <- new_base("c001c"); write_synth(base, sd)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("2015Q2", r$out, fixed = TRUE)),
      "(c) year-quarter with no escape rows -> stop() naming it")

# (d) Match rate logged: 2 escape munis absent from the panel
sd <- make_synth()
extra <- sd$escape[code_muni == min(code_muni)][, code_muni := 4300001L]
extra2 <- copy(extra)[, code_muni := 4300002L]
sd$escape <- rbind(sd$escape, extra, extra2)
n_esc <- uniqueN(sd$escape$code_muni); n_match <- length(intersect(unique(sd$escape$code_muni), unique(sd$panel$code_muni_7)))
base <- new_base("c001d"); write_synth(base, sd)
r <- run_master(base, "none")
check(r$status == 0, "(d) runs")
check(any(grepl(sprintf("Escape munis matched in panel: %d / %d", n_match, n_esc), r$out, fixed = TRUE)),
      sprintf("(d) logs escape-muni match rate %d / %d", n_match, n_esc))

# (e) Failed tiles logged loudly
sd <- make_synth(); sd$escape[year == 2016 & quarter == 3, n_failed_tiles := 2L]
n_rows_failed <- sd$escape[n_failed_tiles > 0, .N]
base <- new_base("c001e"); write_synth(base, sd)
r <- run_master(base, "none")
check(any(grepl(sprintf("WARNING: %d escape rows with n_failed_tiles > 0", n_rows_failed), r$out, fixed = TRUE)),
      "(e) failed-tile rows reported with WARNING")
finish("test_C001")
