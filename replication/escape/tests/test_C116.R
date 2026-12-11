# C-116: the state "spatial lag" is relabelled as a state-quarter leave-one-out
# control; a contiguity-based neighbour-VPD (SLX) reduced form is added. The SLX
# block reads muni_adjacency.csv and prints SKIPPED if it is absent.
# Synthetic data, seed 123.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C116\n")
f02 <- file.path(ESC_DIR, "02_robustness.R")
f04 <- file.path(ESC_DIR, "04_tables.R")
src02 <- readLines(f02); src04 <- readLines(f04)

# (1) Relabel
check(!any(grepl("spatial_lag", c(src02, src04))), "(1a) no 'spatial_lag' variable or model names left in 02/04")
check(any(grepl("^# CHECK 5: STATE-QUARTER LEAVE-ONE-OUT CONTROL \\(not a spatial lag\\)", src02)),
      "(1b) CHECK 5 header: state-quarter leave-one-out control, not a spatial lag")
check(any(grepl("Not a Spatial Lag", src04)), "(1c) 04 table title says not a spatial lag")

base <- new_base("c116"); write_synth(base, make_synth())
r <- run_master(base, "none", save = c("merged_esc", "count_dvs", "binary_dvs"))
check(r$status == 0, "master (load + merge) runs")
me0 <- copy(r$objs$merged_esc)
munis <- sort(unique(me0$code_muni))

# Synthetic queen adjacency: a chain within each state; the last muni of state 13
# is isolated; one pair points to a muni outside the sample
adj <- data.table(code_muni_a = integer(), code_muni_b = integer())
for (st in c(11L, 12L, 13L)) {
  ms <- munis[munis %/% 100000L == st]
  if (st == 13L) ms <- ms[-length(ms)]
  adj <- rbind(adj, data.table(code_muni_a = head(ms, -1), code_muni_b = tail(ms, -1)))
}
iso <- max(munis)
adj <- rbind(adj, data.table(code_muni_a = munis[1], code_muni_b = 9999999L))
setorder(adj, code_muni_a, code_muni_b)

# Hand neighbour mean VPD (loop over municipalities; neighbours inside the sample)
nb_list <- list()
for (m in munis) nb_list[[as.character(m)]] <- intersect(c(adj[code_muni_a == m, code_muni_b], adj[code_muni_b == m, code_muni_a]), munis)
me <- copy(me0)
vpd_w <- dcast(me, yq ~ code_muni, value.var = "vpd_max_q")
me[, nbr_hand := NA_real_]
for (m in munis) {
  nb <- nb_list[[as.character(m)]]
  if (length(nb) == 0) next
  vals <- rowMeans(as.matrix(vpd_w[, as.character(nb), with = FALSE]))
  me[code_muni == m, nbr_hand := vals[match(yq, vpd_w$yq)]]
}
set.seed(123)
me[, tf_count := 0.3 * vpd_max_q + 0.4 * fifelse(is.na(nbr_hand), 0, nbr_hand) + rnorm(.N, 0, 0.5)]

run_5 <- function(me, diag_dir) {
  env <- new.env()
  env$merged_esc <- copy(me)
  env$count_dvs <- r$objs$count_dvs; env$binary_dvs <- r$objs$binary_dvs
  env$robust_models <- list(); env$DIAG_DIR <- diag_dir
  captured <- NULL
  env$feols <- function(fml, data, ...) {
    if (is.null(captured) && "nbr_vpd_max_q" %in% names(data)) captured <<- copy(data[, .(code_muni, yq, nbr_vpd_max_q)])
    fixest::feols(fml, data = data, ...)
  }
  res <- tryCatch({ out <- capture.output(eval_block(f02, "^# CHECK 5: STATE-QUARTER", "^# CHECK 6: SEASONALITY", env)); "ok" },
                  error = function(e) conditionMessage(e))
  list(env = env, res = res, out = if (exists("out")) out else character(0), captured = captured)
}

# (2) Adjacency file absent -> SKIPPED, no SLX models, no error
x <- run_5(me, new_base("c116_nodiag"))
check(x$res == "ok" && any(grepl("SKIPPED", x$out)) && !any(grepl("^slx_", names(x$env$robust_models))),
      "(2) no adjacency file -> SKIPPED message, run continues, no SLX models")
check(!is.null(x$env$robust_models$stateq_loo_count_tf), "(2b) state-quarter LOO control models still built")

# (3) Adjacency present
dd <- new_base("c116_diag"); fwrite(adj, file.path(dd, "muni_adjacency.csv"))
x <- run_5(me, dd)
check(x$res == "ok", sprintf("(3a) SLX block runs (%s)", x$res))
cap <- merge(x$captured, me[, .(code_muni, yq, nbr_hand)], by = c("code_muni", "yq"))
check(isTRUE(all.equal(cap$nbr_vpd_max_q, cap$nbr_hand)), "(3b) neighbour VPD = hand mean over in-sample contiguous neighbours; NA for isolated")
m <- x$env$robust_models$slx_rf_count_tf
check(!is.null(m) && nobs(m) == me[!is.na(nbr_hand), .N],
      sprintf("(3c) SLX N = rows with a neighbour (%d; isolated muni %d dropped)", me[!is.na(nbr_hand), .N], iso))
check(abs(coef(m)["vpd_max_q"] - 0.3) < 0.05 && abs(coef(m)["nbr_vpd_max_q"] - 0.4) < 0.08,
      sprintf("(3d) planted own 0.3 / neighbour 0.4 recovered (%.3f / %.3f)", coef(m)["vpd_max_q"], coef(m)["nbr_vpd_max_q"]))
check(any(grepl("Sample munis found in adjacency file: 89 / 90", x$out, fixed = TRUE)), "(3e) match rate reported")
check(!("nbr_vpd_max_q" %in% names(x$env$merged_esc)), "(3f) helper column removed")

# (4) Malformed adjacency -> stop()
bad <- rbind(adj, adj[1]); dd2 <- new_base("c116_bad"); fwrite(bad, file.path(dd2, "muni_adjacency.csv"))
x2 <- run_5(me, dd2)
check(grepl("duplicate pairs", x2$res), "(4a) duplicate pairs -> stop()")
bad <- copy(adj); bad[1, `:=`(code_muni_a = code_muni_b, code_muni_b = code_muni_a)]
dd3 <- new_base("c116_bad2"); fwrite(bad, file.path(dd3, "muni_adjacency.csv"))
check(grepl("code_muni_a < code_muni_b", run_5(me, dd3)$res), "(4b) a >= b pair -> stop()")

# (5) 04 tables
env4 <- new.env(); env4$OUT_DIR <- new_base("c116out")
env4$tab_dir <- file.path(env4$OUT_DIR, "tables"); dir.create(env4$tab_dir)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$robust_models <- x$env$robust_models
eval_block(f04, "^# TABLE 10:", "^# TABLE 11: ROBUSTNESS", env4)
check(file.exists(file.path(env4$tab_dir, "tab_stateq_loo.tex")) && file.exists(file.path(env4$tab_dir, "tab_slx.tex")),
      "(5) 04 writes state-quarter LOO and SLX tables")
finish("test_C116")
