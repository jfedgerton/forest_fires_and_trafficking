# C-121: escaped_intensive is relabelled log(1 + escaped area) (includes zeros,
# not an intensive margin); escaped area as a share of municipal area is added
# (reads muni_geometry.csv, SKIPPED if absent). Synthetic data, seed 123.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C121\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")
src02 <- readLines(f02)

check(!any(grepl("alt_intensive_", src02)) && any(grepl("alt_log1p_escaped_count_", src02)),
      "(1a) model keys renamed alt_log1p_escaped_*")
im <- src02[grepl("intensive margin", src02, ignore.case = TRUE)]
check(length(im) > 0 && all(grepl("NOT an intensive margin|not an intensive margin", im)),
      "(1b) every 'intensive margin' mention in 02 says it is NOT one")

base <- new_base("c121"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me <- copy(r$objs$merged_esc)
munis <- sort(unique(me$code_muni))
set.seed(123)
geo <- data.table(code_muni = munis, uf_code = munis %/% 100000L, area_km2 = round(runif(length(munis), 50, 5000), 2),
                  centroid_lon = -50, centroid_lat = -10, uf = "XX")
geo <- geo[code_muni != munis[7]]                      # one sample muni missing
me <- merge(me, geo[, .(code_muni, a_hand = area_km2)], by = "code_muni", all.x = TRUE)
me[, share_hand := escaped_area_km2 / a_hand]
me[, tf_count := 2000 * fifelse(is.na(share_hand), 0, share_hand) + rnorm(.N, 0, 0.02)]   # planted slope 2000 (shares ~1e-4)

run_2 <- function(diag_dir) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$robust_models <- list(); env$DIAG_DIR <- diag_dir
  captured <- NULL
  env$feols <- function(fml, data, ...) {
    if (is.null(captured) && "escaped_share_area" %in% names(data)) captured <<- copy(data[, .(code_muni, yq, escaped_share_area)])
    fixest::feols(fml, data = data, ...)
  }
  res <- tryCatch({ out <- capture.output(eval_block(f02, "^# CHECK 2: ALTERNATIVE", "Alternative measures done", env)); "ok" },
                  error = function(e) conditionMessage(e))
  list(env = env, res = res, out = if (exists("out")) out else character(0), captured = captured)
}

x <- run_2(new_base("c121_none"))
check(x$res == "ok" && any(grepl("(c) SKIPPED", x$out, fixed = TRUE)) && !any(grepl("^alt_share_", names(x$env$robust_models))) &&
        !is.null(x$env$robust_models$alt_log1p_escaped_count_tf),
      "(2) geometry absent -> SKIPPED; other alternative measures still built")

dd <- new_base("c121_diag"); fwrite(geo, file.path(dd, "muni_geometry.csv"))
x <- run_2(dd)
check(x$res == "ok", sprintf("(3a) runs with geometry file (%s)", x$res))
cap <- merge(x$captured, me[, .(code_muni, yq, share_hand)], by = c("code_muni", "yq"))
check(isTRUE(all.equal(cap$escaped_share_area, cap$share_hand)), "(3b) share = escaped area / muni area; NA for the unmatched muni")
m <- x$env$robust_models$alt_share_count_tf
check(nobs(m) == me[!is.na(share_hand), .N], sprintf("(3c) N excludes the unmatched muni (%d)", me[!is.na(share_hand), .N]))
check(abs(coef(m)["escaped_share_area"] - 2000) < 100, sprintf("(3d) planted slope 2000 on the share recovered (%.1f)", coef(m)["escaped_share_area"]))
sub <- me[!is.na(share_hand)]
rf <- coef(lm(tf_count ~ vpd_max_q + factor(code_muni) + factor(yq), sub))["vpd_max_q"]
fs <- coef(lm(share_hand ~ vpd_max_q + factor(code_muni) + factor(yq), sub))["vpd_max_q"]
check(isTRUE(all.equal(unname(coef(x$env$robust_models$alt_share_iv_count_tf)["fit_escaped_share_area"]), unname(rf / fs), tolerance = 1e-6)),
      "(3e) share IV = RF / FS from lm with dummies")
check(any(grepl("found in geometry file: 89 / 90", x$out, fixed = TRUE)), "(3f) match rate reported")
check(!("escaped_share_area" %in% names(x$env$merged_esc)), "(3g) helper column removed")

bad <- rbind(geo, geo[3]); d2 <- new_base("c121_dup"); fwrite(bad, file.path(d2, "muni_geometry.csv"))
check(grepl("duplicate", run_2(d2)$res), "(4a) duplicate codes -> stop()")
bad <- copy(geo); bad[3, area_km2 := 0]; d3 <- new_base("c121_zero"); fwrite(bad, file.path(d3, "muni_geometry.csv"))
check(grepl("area_km2 missing or <= 0", run_2(d3)$res), "(4b) zero area -> stop()")

env4 <- new.env(); env4$OUT_DIR <- new_base("c121out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- x$env$robust_models
eval_block(f04, "^# TABLE 7:", "^# TABLE 8:", env4)
tl <- readLines(file.path(env4$tab_dir, "tab_alt_measures.tex"))
check(any(grepl("log(1 + escaped area", tl, fixed = TRUE)) && any(grepl("municipal area", tl)) && !any(grepl("escaped\\\\_intensive", tl)),
      "(5) 04 table labels log(1 + escaped area) and the share; raw column name not shown")
finish("test_C121")
