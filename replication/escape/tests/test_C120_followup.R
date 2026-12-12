# C-120 follow-up (red-team round 3, Major): the Romano-Wolf adjustment for the
# provisional primary family runs AFTER all_models.rds and the headline CF are
# saved (PART C3, next to D1B/D2) and is non-fatal: a calibration failure or
# < 95% valid draws is written to rw_primary_family_status.csv (stamped), logged
# with a WARNING, and 04 Table 4B prints unadjusted (muni-clustered) p with
# "RW not available (see log)". The family models themselves stay in PART C2.
#   (a) injected calibration failure in a full run: 01 completes, all_models.rds
#       and headline CF saved, status file records the failure, 04 renders 4B
#       with "RW not available"; also with the RW files absent
#   (b) normal run: status ok, p_rw and t* identical to the pre-move code
#   (c) PART D (headline CF) draws identical to the pre-move code
# Pre-move code: 01_analysis.R at commit 1ac86a4 (git show; fails loudly if
# unavailable). Synthetic data, seed 123.
args_all <- commandArgs(trailingOnly = FALSE)
test_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args_all, value = TRUE))))
source(file.path(test_dir, "helper_synth.R"))
cat("test_C120_followup\n")
f01 <- file.path(ESC_DIR, "01_analysis.R")
lines01 <- readLines(f01)
c3_start <- "^# PART C3: ROMANO-WOLF"
c3_end   <- "^# PART D1B: CF IV-POISSON, POISSON"
has_c3 <- any(grepl(c3_start, lines01))
check(has_c3, "01 has a PART C3 (Romano-Wolf) block")

# Structure: the RW block starts after saveRDS(all_models) and before D1B; no stop() inside it
i_save <- grep('saveRDS\\(all_models, file.path\\(OUT_DIR, "all_models.rds"\\)\\)', lines01)
i_c3 <- grep(c3_start, lines01)[1]; i_d1b <- grep(c3_end, lines01)[1]
check(length(i_save) == 1 && !is.na(i_c3) && !is.na(i_d1b) && i_save < i_c3 && i_c3 < i_d1b,
      "RW block sits after saveRDS(all_models) and before PART D1B")
# the only stop() allowed is the per-draw one caught by tryCatch (failed draw)
check(!is.na(i_c3) && !is.na(i_d1b) && !any(grepl("\\bstop\\(", lines01[i_c3:i_d1b]) & !grepl("too few outcomes", lines01[i_c3:i_d1b], fixed = TRUE)),
      "RW block contains no stop() outside the per-draw tryCatch")
i_clr <- grep("^# end clear stage outputs", lines01)[1]
check(!is.na(i_clr) && length(i_save) == 1 && !any(grepl("rw_primary_family|t_star", lines01[(i_clr + 1):i_save])),
      "no RW bootstrap or RW output before the all_models.rds save")

# ---------------------------------------------------------------------------
# (a) Full run with an injected calibration failure (sd(t*) doubled)
# ---------------------------------------------------------------------------
cp <- new_base("c120f_code")
for (f in list.files(ESC_DIR, pattern = "\\.R$")) file.copy(file.path(ESC_DIR, f), file.path(cp, f))
sd_line <- "sd_tstar <- apply(t_star[rw_valid, , drop = FALSE], 2, sd)"
inj <- readLines(file.path(cp, "01_analysis.R"))
n_hit <- sum(grepl(sd_line, inj, fixed = TRUE))
check(n_hit == 1, sprintf("injection target line found exactly once in 01 (%d)", n_hit))
writeLines(sub(sd_line, "sd_tstar <- 2 * apply(t_star[rw_valid, , drop = FALSE], 2, sd)", inj, fixed = TRUE),
           file.path(cp, "01_analysis.R"))
# Smaller loops for speed (same code paths)
mst <- readLines(file.path(cp, "master.R"))
for (p in c("^N_BOOT     <- ", "^N_BOOT_STATE <- ", "^N_RW       <- ")) {
  if (sum(grepl(p, mst)) != 1) check(FALSE, sprintf("master.R loop-size line %s found once", p))
}
mst <- sub("^N_BOOT     <- 500", "N_BOOT     <- 60", mst)
mst <- sub("^N_BOOT_STATE <- 2000", "N_BOOT_STATE <- 60", mst)
mst <- sub("^N_RW       <- 1000", "N_RW       <- 200", mst)
writeLines(mst, file.path(cp, "master.R"))
base <- new_base("c120f"); write_synth(base, make_synth())
MASTER_ORIG <- MASTER; MASTER <- file.path(cp, "master.R")
ra <- run_master(base, c("analysis", "tables"))
MASTER <- MASTER_ORIG
od <- file.path(base, "replication/escape/output")
if (ra$status != 0) cat(tail(ra$out, 15), sep = "\n")
check(ra$status == 0, "(a) analysis + tables complete despite the RW calibration failure")
am_file <- file.path(od, "all_models.rds")
check(file.exists(am_file) && file.exists(paste0(am_file, ".md5stamp")), "(a) all_models.rds saved and stamped")
am <- if (file.exists(am_file)) readRDS(am_file) else list()
check(!is.null(am$cf_poisson_tf) && file.exists(file.path(od, "cf_bootstrap_results.rds")),
      "(a) headline CF (cf_poisson_tf, cf_bootstrap_results.rds) saved")
fam <- c(outer(c("rf", "iv_total"), c("count_tf", "binary_tf", "count_ue", "binary_ue"), paste, sep = "_"))
check(all(fam %in% names(am)) && !any(sapply(am[fam], is.null)), "(a) 8 family models saved in all_models")
st_file <- file.path(od, "rw_primary_family_status.csv")
st <- if (file.exists(st_file)) fread(st_file) else NULL
check(!is.null(st) && file.exists(paste0(st_file, ".md5stamp")), "(a) rw_primary_family_status.csv written and stamped")
check(!is.null(st) && grepl("^failed: ", st$status[1]) && grepl("sd(t*)", st$status[1], fixed = TRUE),
      sprintf("(a) status records the sd(t*) failure (%s)", if (is.null(st)) "none" else st$status[1]))
check(!is.null(st) && any(st$check == "sd(t*)" & !st$ok & st$value > 1.15),
      "(a) status file lists the offending sd(t*) values")
check(file.exists(file.path(od, "rw_primary_family_draws.rds")), "(a) RW draws file kept")
check(any(grepl("WARNING.*Romano-Wolf", ra$out)), "(a) loud WARNING in the log")
rwc <- file.path(od, "rw_primary_family.csv")
check(file.exists(rwc) && all(is.na(fread(rwc)$p_rw)), "(a) rw_primary_family.csv: p_rw NA when RW failed")
tex <- file.path(od, "tables", "tab_primary_family_rw.tex")
tl <- if (file.exists(tex)) readLines(tex) else character(0)
rows <- grep("^(Reduced form|IV \\(total)", tl, value = TRUE)
check(any(grepl("RW not available (see log)", tl, fixed = TRUE)) && length(rows) == 8,
      "(a) 04 Table 4B rendered (8 rows) with 'RW not available (see log)'")
# Unadjusted p shown in 4B = muni-clustered p of rf_count_tf, independent hand CR1 (FWL with lm dummies)
me <- NULL
if (!is.null(am$rf_count_tf)) {
  r0 <- run_master(base, "none", save = c("merged_esc"))
  me <- r0$objs$merged_esc
}
if (!is.null(me)) {
  xr <- resid(lm(vpd_max_q ~ factor(code_muni) + factor(yq), me))
  yr <- resid(lm(tf_count ~ factor(code_muni) + factor(yq), me))
  bh <- sum(xr * yr) / sum(xr^2); eh <- yr - bh * xr
  sg <- tapply(xr * eh, me$code_muni, sum); G <- length(sg); n <- nrow(me); K <- 1 + (uniqueN(me$yq) - 1)  # muni FE nested in the cluster: not counted (fixest default)
  se_h <- sqrt(sum(sg^2) / sum(xr^2)^2 * G / (G - 1) * (n - 1) / (n - K))
  p_h <- 2 * pt(-abs(bh / se_h), df = G - 1)
  row_tf <- grep("^Reduced form \\(VPD\\) & TF & count", tl, value = TRUE)
  # RT-01 layout: est & dv & form & coef & se(2way) & p(2way) & Holm p & RW p (muni) & N
  cells <- if (length(row_tf) == 1) trimws(strsplit(sub("\\\\\\\\$", "", row_tf), "&", fixed = TRUE)[[1]]) else character(0)
  p_tex <- suppressWarnings(as.numeric(cells[6]))
  p_tw <- unname(pvalue(feols(tf_count ~ vpd_max_q | code_muni + yq, me, cluster = ~code_muni + yq), cluster = ~code_muni + yq)[1])
  check(length(cells) == 9 && isTRUE(abs(p_tex - p_tw) < 1e-3) && cells[8] == "--",
        sprintf("(a) 4B row RF/TF/count: p %s matches two-way p %.5f; RW column '--' (%s)", cells[6], p_tw, cells[8]))
} else check(FALSE, "(a) merged panel available for the hand p-value")

# (a2) RW files absent: 04 Table 4B falls back to all_models
for (f in c("rw_primary_family.csv", "rw_primary_family_status.csv")) {
  unlink(file.path(od, c(f, paste0(f, ".md5stamp"))))
}
env4 <- new.env(); env4$OUT_DIR <- od
env4$tab_dir <- file.path(od, "tables_a2"); dir.create(env4$tab_dir, showWarnings = FALSE)
env4$write_tex <- function(et, filename) writeLines(et, file.path(env4$tab_dir, filename))
env4$all_models <- am
# The fallback re-clusters the saved models, which fetches merged_esc from the
# global environment (where master.R builds it before any stage)
if (!is.null(me)) assign("merged_esc", me, envir = globalenv())
prep_04_env(env4)
res4 <- tryCatch({ capture.output(eval_block(file.path(ESC_DIR, "04_tables.R"), "^# TABLE 4B: PROVISIONAL PRIMARY FAMILY",
                                            "^# TABLE 5: CF IV-POISSON", env4)); "ok" }, error = function(e) conditionMessage(e))
tl2 <- if (file.exists(file.path(env4$tab_dir, "tab_primary_family_rw.tex"))) readLines(file.path(env4$tab_dir, "tab_primary_family_rw.tex")) else character(0)
row2 <- grep("^Reduced form \\(VPD\\) & TF & count", tl2, value = TRUE)
c2 <- if (length(row2) == 1) trimws(strsplit(sub("\\\\\\\\$", "", row2), "&", fixed = TRUE)[[1]]) else character(0)
check(res4 == "ok" && any(grepl("RW not available (see log)", tl2, fixed = TRUE)) &&
        length(grep("^(Reduced form|IV \\(total)", tl2)) == 8 && length(c2) == 9 &&
        isTRUE(abs(as.numeric(c2[6]) - p_tw) < 1e-3) && c2[8] == "--",
      sprintf("(a2) RW files absent: 04 renders 4B from all_models with 'RW not available' (%s)", res4))

# ---------------------------------------------------------------------------
# (b) + (c) Pre-move code vs current code on the test_C120 synthetic panel
# ---------------------------------------------------------------------------
set.seed(123)
d <- CJ(code_muni = 1:120, t = 1:24); d[, yq := paste0("Q", t)]
d[, state_code := 10L + (code_muni - 1L) %/% 40L]
d[, vpd_max_q := rnorm(.N) + 0.2 * (t %% 4)]
d[, total_fire_area_km2 := pmax(0, 1 + 0.8 * vpd_max_q + rnorm(.N))]
d[, escaped_area_km2 := 0.4 * total_fire_area_km2]
d[, tf_count := rpois(.N, exp(-0.5 + 0.4 * total_fire_area_km2))]
d[, ue_count := rpois(.N, exp(-0.5))]
d[, tf_binary := as.integer(tf_count > 0)]; d[, ue_binary := as.integer(ue_count > 0)]

old01 <- file.path(new_base("c120f_old"), "01_old.R")
git_out <- suppressWarnings(system2("git", c("-C", shQuote(ESC_DIR), "show", "1ac86a4:replication/escape/01_analysis.R"),
                                    stdout = TRUE, stderr = TRUE))
if (!is.null(attr(git_out, "status"))) stop("cannot read pre-move 01_analysis.R from git (commit 1ac86a4)")
writeLines(git_out, old01)

mk_env <- function(tag) {
  env <- new.env()
  env$merged_esc <- copy(d); env$all_models <- list()
  env$count_dvs <- c("tf_count", "ue_count"); env$binary_dvs <- c("tf_binary", "ue_binary")
  env$OUT_DIR <- new_base(tag); env$N_RW <- 199L; env$N_BOOT <- 5L; env$DATA_MD5 <- "test"
  prep_01_env(env); env
}
# Pre-move: PART C2 (models + RW) then PART D, in that order
eo <- mk_env("c120f_o"); set.seed(7)
ro <- tryCatch({ capture.output(eval_block(old01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART E: HORSE RACE", eo)); "ok" },
               error = function(e) conditionMessage(e))
check(ro == "ok", sprintf("pre-move code runs PART C2 + D (%s)", ro))
# Current: PART C2 (models) + PART D, then PART C3 (RW)
en <- mk_env("c120f_n"); set.seed(8)
rn <- tryCatch({
  capture.output(eval_block(f01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART E: HORSE RACE", en))
  capture.output(eval_block(f01, c3_start, c3_end, en)); "ok" }, error = function(e) conditionMessage(e))
check(rn == "ok", sprintf("current code runs PART C2 + D + C3 (%s)", rn))
if (ro == "ok" && rn == "ok") {
  sn <- fread(file.path(en$OUT_DIR, "rw_primary_family_status.csv"))
  check(identical(sn$status[1], "ok") && all(sn$ok), "(b) normal run: RW status ok, all checks pass")
  po <- fread(file.path(eo$OUT_DIR, "rw_primary_family.csv")); pn <- fread(file.path(en$OUT_DIR, "rw_primary_family.csv"))
  check(identical(po$p_rw, pn$p_rw) && identical(po$p_unadj, pn$p_unadj) && identical(po$coef, pn$coef),
        "(b) p_rw, p_unadj and coef identical to the pre-move code (seed 123)")
  check(identical(readRDS(file.path(eo$OUT_DIR, "rw_primary_family_draws.rds"))$t_star,
                  readRDS(file.path(en$OUT_DIR, "rw_primary_family_draws.rds"))$t_star),
        "(b) RW t* draws identical to the pre-move code")
  bo <- readRDS(file.path(eo$OUT_DIR, "cf_bootstrap_results.rds")); bn <- readRDS(file.path(en$OUT_DIR, "cf_bootstrap_results.rds"))
  check(identical(unclass(bo$tf)[, ], unclass(bn$tf)[, ]) && identical(unclass(bo$ue)[, ], unclass(bn$ue)[, ]),
        "(c) PART D (headline CF) bootstrap draws identical to the pre-move code")
  check(identical(coef(eo$all_models$cf_poisson_tf), coef(en$all_models$cf_poisson_tf)),
        "(c) headline CF point estimate identical")
}

# (d) < 95% valid draws is non-fatal too: every bootstrap fit errors
ef <- mk_env("c120f_fail"); set.seed(1)
capture.output(eval_block(f01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION", ef))
ef$N_RW <- 20L
ef$coeftable <- function(...) stop("injected fit failure")
rf_ <- tryCatch({ outf <- capture.output(eval_block(f01, c3_start, c3_end, ef)); "ok" }, error = function(e) conditionMessage(e))
sf <- if (file.exists(file.path(ef$OUT_DIR, "rw_primary_family_status.csv"))) fread(file.path(ef$OUT_DIR, "rw_primary_family_status.csv")) else NULL
check(rf_ == "ok" && !is.null(sf) && grepl("^failed: .*valid draws", sf$status[1]) && any(grepl("WARNING", outf)),
      sprintf("(d) 0 valid draws: no stop, status 'failed: ... valid draws', WARNING (%s)", rf_))
# (e) A missing family model is non-fatal: status failed, no stop
em <- mk_env("c120f_miss"); set.seed(1)
capture.output(eval_block(f01, "^# PART C2: PROVISIONAL PRIMARY FAMILY", "^# PART D: CONTROL FUNCTION", em))
em$all_models$iv_total_binary_ue <- NULL
rm_ <- tryCatch({ capture.output(eval_block(f01, c3_start, c3_end, em)); "ok" }, error = function(e) conditionMessage(e))
sm <- if (file.exists(file.path(em$OUT_DIR, "rw_primary_family_status.csv"))) fread(file.path(em$OUT_DIR, "rw_primary_family_status.csv")) else NULL
check(rm_ == "ok" && !is.null(sm) && grepl("^failed: .*iv_total_binary_ue", sm$status[1]),
      sprintf("(e) missing family model: no stop, status names it (%s)", rm_))
finish("test_C120_followup")
