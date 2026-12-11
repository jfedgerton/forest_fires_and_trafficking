# C-001: restrict to escape year coverage; fail loudly on key-length mismatch
# and on year-quarters with no escape rows; log match rates and failed-tile
# rows. Round 2 (user decision): stop if escape match rate < 0.99; for each
# quarter with failed tiles drop municipalities in states covered by the failed
# tiles (failed_tiles.csv + TILE_STATE_MAP); stop if n_failed_tiles is absent,
# or failures are flagged and failed_tiles.csv is absent.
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
check(any(grepl(sprintf("Escape munis matched in panel: %d / %d", n_match, n_esc), r$out, fixed = TRUE)),
      sprintf("(d) logs escape-muni match rate %d / %d", n_match, n_esc))
check(n_match / n_esc < 0.99 && r$status != 0 && any(grepl("match rate", r$out, ignore.case = TRUE)),
      sprintf("(d) match rate %.4f < 0.99 -> stop()", n_match / n_esc))
# (d2) One unmatched muni out of 121 (99.2%) -> runs
sd <- make_synth(n_per_state = 40L)
extra <- sd$escape[code_muni == min(code_muni)][, code_muni := 4300001L]
sd$escape <- rbind(sd$escape, extra)
n_esc <- uniqueN(sd$escape$code_muni); n_match <- length(intersect(unique(sd$escape$code_muni), unique(sd$panel$code_muni_7)))
base <- new_base("c001d2"); write_synth(base, sd)
r <- run_master(base, "none")
check(n_match / n_esc >= 0.99 && r$status == 0, sprintf("(d2) match rate %.4f >= 0.99 -> runs", n_match / n_esc))

# (e) Failed tiles flagged but failed_tiles.csv absent -> stop, rows still reported
sd <- make_synth(); sd$escape[year == 2016 & quarter == 3, n_failed_tiles := 1L]
n_rows_failed <- sd$escape[n_failed_tiles > 0, .N]
base <- new_base("c001e"); write_synth(base, sd)
r <- run_master(base, "none")
check(any(grepl(sprintf("WARNING: %d escape rows with n_failed_tiles > 0", n_rows_failed), r$out, fixed = TRUE)),
      "(e) failed-tile rows reported with WARNING")
check(r$status != 0 && any(grepl("failed_tiles.csv", r$out, fixed = TRUE)),
      "(e) failures flagged and failed_tiles.csv absent -> stop() naming the file")

# (f) failed_tiles.csv: tile h10v09 (AM = IBGE 13) failed in Aug 2016 -> all
#     state-13 municipalities dropped in 2016Q3 only; other states/quarters kept
ft_path <- file.path(base, "code/escape_classification/output/escape/failed_tiles.csv")
fwrite(data.table(year = 2016L, month = 8L, tile = "h10v09", error = "mock"), ft_path)
r <- run_master(base, "none", save = c("merged_esc"))
m <- r$objs$merged_esc
check(r$status == 0, "(f) runs with failed_tiles.csv present")
st13 <- function(x) as.integer(substr(as.character(x), 1, 2)) == 13L
check(!is.null(m) && m[year == 2016 & quarter == 3 & st13(code_muni), .N] == 0,
      "(f) no state-13 rows left in 2016Q3")
n_panel_other <- sd$panel[year == 2016 & quarter == 3 & !st13(code_muni_7), .N]
check(!is.null(m) && m[year == 2016 & quarter == 3 & !st13(code_muni), .N] == n_panel_other,
      sprintf("(f) other states' 2016Q3 rows all kept (%d)", n_panel_other))
check(!is.null(m) && m[year == 2016 & quarter == 2 & st13(code_muni), .N] == sd$panel[year == 2016 & quarter == 2 & st13(code_muni_7), .N],
      "(f) state 13 kept in other quarters (2016Q2)")
n_drop <- sd$panel[year == 2016 & quarter == 3 & st13(code_muni_7), .N]
check(any(grepl(sprintf("Failed-tile drop: 2016Q3 .*%d rows dropped", n_drop), r$out)),
      sprintf("(f) log reports %d rows dropped for 2016Q3", n_drop))

# (g) Unknown tile in failed_tiles.csv -> stop
fwrite(data.table(year = 2016L, month = 8L, tile = "h99v99", error = "mock"), ft_path)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("h99v99", r$out, fixed = TRUE)), "(g) tile not in TILE_STATE_MAP -> stop()")

# (h) Flagged quarter missing from failed_tiles.csv -> stop
fwrite(data.table(year = 2017L, month = 2L, tile = "h10v09", error = "mock"), ft_path)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("2016Q3", r$out, fixed = TRUE)), "(h) flagged quarter absent from failed_tiles.csv -> stop()")

# (i) n_failed_tiles column absent -> stop
sd <- make_synth(); sd$escape[, n_failed_tiles := NULL]
base <- new_base("c001i"); write_synth(base, sd)
r <- run_master(base, "none")
check(r$status != 0 && any(grepl("n_failed_tiles", r$out, fixed = TRUE)), "(i) no n_failed_tiles column -> stop()")

# (k) Round 3 (code-reviewer N2): warn loudly when failed_tiles.csv lists
#     year-quarters with no flagged escape rows, or is older than escape_quarterly.csv
sd <- make_synth(); sd$escape[year == 2016 & quarter == 3, n_failed_tiles := 1L]
base <- new_base("c001k"); write_synth(base, sd)
ft_path <- file.path(base, "code/escape_classification/output/escape/failed_tiles.csv")
fwrite(data.table(year = c(2016L, 2017L), month = c(8L, 2L), tile = "h10v09", error = "mock"), ft_path)
r <- run_master(base, "none")
check(r$status == 0 && any(grepl("WARNING: failed_tiles.csv lists year-quarters with no flagged escape rows: 2017Q1", r$out, fixed = TRUE)),
      "(k1) failed_tiles.csv quarter without flagged rows (2017Q1) -> runs with WARNING naming it")
sd <- make_synth(); base <- new_base("c001k2"); write_synth(base, sd)
ft_path <- file.path(base, "code/escape_classification/output/escape/failed_tiles.csv")
fwrite(data.table(year = 2016L, month = 8L, tile = "h10v09", error = "mock"), ft_path)
r <- run_master(base, "none")
check(r$status == 0 && any(grepl("WARNING: failed_tiles.csv lists year-quarters with no flagged escape rows: 2016Q3", r$out, fixed = TRUE)),
      "(k2) no flagged rows at all, failed_tiles.csv present -> runs with WARNING (no spurious stop)")
esc_path <- file.path(base, "code/escape_classification/output/escape/escape_quarterly.csv")
Sys.setFileTime(ft_path, file.mtime(esc_path) - 3600)
r <- run_master(base, "none")
check(r$status == 0 && any(grepl("WARNING: failed_tiles.csv is older than escape_quarterly.csv", r$out, fixed = TRUE)),
      "(k3) failed_tiles.csv older than escape_quarterly.csv -> WARNING")
Sys.setFileTime(ft_path, file.mtime(esc_path) + 3600)
r <- run_master(base, "none")
check(r$status == 0 && !any(grepl("is older than escape_quarterly.csv", r$out, fixed = TRUE)),
      "(k3) newer failed_tiles.csv -> no age warning")

# (j) master.R's TILE_STATE_MAP equals the classifier's (parsed from the .py)
py <- readLines(file.path(ESC_DIR, "../../code/escape_classification/03_classify_fires.py"))
s0 <- grep("^TILE_STATE_MAP = \\{", py); e0 <- grep("^\\}", py); e0 <- e0[e0 > s0][1]
ent <- regmatches(py[s0:e0], regexpr('"h[0-9]{2}v[0-9]{2}": \\[[^]]*\\]', py[s0:e0]))
py_map <- list()
for (x in ent) {
  tl <- sub('^"(h[0-9]{2}v[0-9]{2})".*', "\\1", x)
  py_map[[tl]] <- regmatches(sub("^[^[]*", "", x), gregexpr("[A-Z]{2}", sub("^[^[]*", "", x)))[[1]]
}
envm <- new.env()
eval_block(MASTER, "^TILE_STATE_MAP <- list", "^UF_IBGE <- ", envm)
check(length(py_map) == 18 && identical(py_map[order(names(py_map))], envm$TILE_STATE_MAP[order(names(envm$TILE_STATE_MAP))]),
      sprintf("(j) TILE_STATE_MAP in master.R matches 03_classify_fires.py (%d tiles parsed)", length(py_map)))
finish("test_C001")
