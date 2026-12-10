#!/usr/bin/env Rscript
# Assertions on 00_diagnostics.R output for the synthetic inputs (make_synthetic.R).
# Usage: Rscript check_synthetic_R.R <base_dir>
suppressPackageStartupMessages(library(data.table))
base <- commandArgs(trailingOnly = TRUE)[1]
o <- file.path(base, "replication/escape/diagnostics/output")
rd <- function(n) fread(file.path(o, paste0(n, ".csv")))
ok <- 0L
chk <- function(cond, msg) { if (!isTRUE(cond)) stop("FAIL: ", msg); cat("PASS:", msg, "\n"); ok <<- ok + 1L }

s <- rd("d2_merge_scalars"); g <- function(k) s[metric == k, value]
chk(g("escape_years_min") == 2012 && g("escape_years_max") == 2023, "escape year range 2012-2023")
chk(g("escape_row_match_rate") == 1, "all escape rows match the panel")
chk(g("n_missing_year_quarters_in_escape") == 1, "one missing year-quarter (2016Q2)")
chk(g("escape_rows_with_failed_tiles") == 30, "30 rows with failed tiles")
chk(g("panel_rows_2012plus_after_escape_max_year") == 100 * 4, "2024 rows flagged (400)")
chk(g("n_dup_keys_panel") == 0 && g("n_name_collisions") == 0, "no dup keys or collisions")
chk(g("state_codes_outside_ibge") == 0, "state codes valid")

d1 <- rd("d1b_coverage_by_state")
chk(d1[uf == "BA", structural_zero_suspect] == TRUE, "BA flagged as structural-zero state")
chk(d1[uf == "PA", structural_zero_suspect] == FALSE, "PA not flagged")

fs <- rd("d3_first_stages")
chk(all(fs$pi > 0), "all first stages positive")
th <- rd("d3_composition_theta")
chk(th$theta > 0 && th$boot_muni_ci_low > 0, "theta > 0 with muni-boot CI above 0")
rf <- rd("d3_reduced_forms_and_iv")
gaps <- unlist(rf[, .SD, .SDcols = patterns("^identity_gap")])
chk(max(abs(gaps)) < 1e-8, "RF = pi * IV identity holds")

d4 <- rd("d4_enforcement")
chk(d4[metric == "identical_vectors", value] == "TRUE", "inspected identical to tf_binary detected")

ar <- rd("d9_state_quarter_ar1")
chk(nrow(ar) == 2, "AR(1) computed for 2 states")
mo <- rd("d9_moran_vpd_resid")
chk(nrow(mo) > 0 && abs(mean(mo$moran_I)) < 0.3, "Moran's I computed, ~0 for iid VPD")
cat(sprintf("\nAll %d R checks passed.\n", ok))
