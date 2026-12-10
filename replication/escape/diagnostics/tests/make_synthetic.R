#!/usr/bin/env Rscript
# Synthetic inputs for 00_diagnostics.R with known answers. Seed 123.
# Usage: Rscript make_synthetic.R <base_dir>
# Known answers:
#   - 2 states: 15 (PA, has CAR) and 29 (BA, no CAR -> escaped = contained = 0)
#   - escape years 2012-2023, panel years 2010-2024 -> 2024 rows zero-filled
#   - year-quarter 2016Q2 has no escape rows (all tiles failed)
#   - 30 escape rows have n_failed_tiles > 0
#   - inspected == tf_binary exactly (the C-108 hypothesis)
#   - VPD raises escaped share: theta > 0 by construction
suppressPackageStartupMessages(library(data.table))
set.seed(123)
args <- commandArgs(trailingOnly = TRUE)
base <- if (length(args)) args[1] else stop("give base dir")
dir.create(file.path(base, "code/escape_classification/output/escape"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(base, "replication/escape/diagnostics/output"), recursive = TRUE, showWarnings = FALSE)

munis <- c(1500000 + 1:60 * 10, 2900000 + 1:40 * 10)   # 7-digit codes
p <- CJ(code_muni_7 = munis, year = 2010:2024, quarter = 1:4)
p[, vpd_max_q := rnorm(.N, 2 + 0.5 * (quarter == 3), 0.5)]
p[, state := code_muni_7 %/% 100000]
# Fire: total rises with VPD; escaped share rises with VPD in PA; BA has no CAR
p[, total := pmax(0, rnorm(.N, 2 * vpd_max_q, 1))]
p[, esc_share := plogis(-1 + 0.8 * (vpd_max_q - 2))]
p[, escaped := fifelse(state == 15, total * esc_share * 0.7, 0)]
p[, contained := fifelse(state == 15, total * (1 - esc_share) * 0.7, 0)]
p[, uncovered := total - escaped - contained]
p[, tf_count := rpois(.N, exp(-4 + 0.4 * vpd_max_q))]
p[, ue_count := rpois(.N, exp(-4 + 0.3 * vpd_max_q))]
p[, `:=`(tf_binary = as.integer(tf_count > 0), ue_binary = as.integer(ue_count > 0),
         tf_log1p = log1p(tf_count), ue_log1p = log1p(ue_count))]
p[, n_operations := tf_binary * (1L + rpois(.N, 0.2))]
p[, inspected := as.integer(n_operations > 0)]

panel <- p[, .(code_muni_7, year, quarter, vpd_max_q, tf_count, ue_count, tf_binary, ue_binary,
               tf_log1p, ue_log1p, n_operations, inspected)]
fwrite(panel, file.path(base, "analysis_panel.csv.gz"))

e <- p[year %between% c(2012, 2023) & total > 0 & !(year == 2016 & quarter == 2),
       .(code_muni = as.numeric(code_muni_7), year, quarter,
         n_total_scars = 1L, n_escaped_scars = as.integer(escaped > 0),
         n_contained_scars = as.integer(contained > 0), n_uncovered_scars = as.integer(uncovered > 0),
         total_fire_area_km2 = total, escaped_area_km2 = escaped, contained_area_km2 = contained,
         uncovered_area_km2 = uncovered, max_scar_km2 = total, max_properties_crossed = 2L,
         n_failed_tiles = 0L)]
e[sample(.N, 30), n_failed_tiles := 1L]
e[, pct_escaped := fifelse(total_fire_area_km2 > 0, escaped_area_km2 / total_fire_area_km2, 0)]
e[, `:=`(escaped_binary = as.integer(escaped_area_km2 > 0), escaped_intensive = log1p(escaped_area_km2),
         contained_binary = as.integer(contained_area_km2 > 0))]
fwrite(e, file.path(base, "code/escape_classification/output/escape/escape_quarterly.csv"))
fwrite(data.table(year = 2016, month = 5, tile = "h13v09", error = "synthetic"),
       file.path(base, "code/escape_classification/output/escape/failed_tiles.csv"))

# Line adjacency within each state (i ~ i+1)
adj <- rbind(data.table(code_muni_a = munis[1:59], code_muni_b = munis[2:60]),
             data.table(code_muni_a = munis[61:99], code_muni_b = munis[62:100]))
fwrite(adj, file.path(base, "replication/escape/diagnostics/output/muni_adjacency.csv"))
cat("synthetic inputs written to", base, "\n")
