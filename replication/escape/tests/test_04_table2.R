# 04-table2 (new finding, not in findings.md): TABLE 2 and TABLE 3 etable calls
# used fitstat 'r2.within', which fixest 0.14.2 rejects ("fitstat type
# 'r2.within' is not valid"); 'wr2' is the within R2. Tables must be written.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_04_table2\n")
set.seed(123)
d <- data.table(code_muni = rep(1:30, each = 8), yq = rep(paste0("Q", 1:8), 30))
d[, vpd_max_q := rnorm(.N)]; d[, escaped_area_km2 := vpd_max_q + rnorm(.N)]
d[, contained_area_km2 := vpd_max_q + rnorm(.N)]; d[, total_fire_area_km2 := escaped_area_km2 + contained_area_km2]
d[, y := escaped_area_km2 + rnorm(.N)]
am <- list()
for (nm in c("naive_ols_count_tf", "naive_ols_count_nosing_tf", "naive_ols_log1p_tf",
             "naive_ols_count_ue", "naive_ols_count_nosing_ue", "naive_ols_log1p_ue",
             "naive_ols_binary_tf", "naive_ols_binary_nosing_tf", "naive_ols_binary_ue", "naive_ols_binary_nosing_ue")) {
  am[[nm]] <- feols(y ~ escaped_area_km2 | code_muni + yq, data = d)
}
for (v in c("escaped", "contained", "total")) {
  am[[paste0("fs_", v)]] <- feols(as.formula(paste0(v, if (v == "total") "_fire" else "", "_area_km2 ~ vpd_max_q | code_muni + yq")), data = d)
}
env <- new.env()
env$OUT_DIR <- new_base("t04"); env$tab_dir <- file.path(env$OUT_DIR, "tables"); dir.create(env$tab_dir)
env$all_models <- am
env$write_tex <- function(et, filename) writeLines(et, file.path(env$tab_dir, filename))
res <- tryCatch({ eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 2: NAIVE", "^# TABLE 4: 2SLS", env); "ok" },
                error = function(e) conditionMessage(e))
check(res == "ok", sprintf("TABLE 2-3 blocks run (got '%s')", res))
for (f in c("tab_naive_ols.tex", "tab_naive_binary.tex", "tab_first_stage.tex")) {
  tl <- if (file.exists(file.path(env$tab_dir, f))) readLines(file.path(env$tab_dir, f)) else character(0)
  check(any(grepl("Within R", tl, fixed = TRUE)), sprintf("%s written with a within-R2 row", f))
}
finish("test_04_table2")
