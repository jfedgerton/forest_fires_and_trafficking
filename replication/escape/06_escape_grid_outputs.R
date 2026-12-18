# =====================================================================
# 06_escape_grid_outputs.R
# Presentation outputs from the escape association grid (05_escape_grid.R):
#   1. Specification curve: every cell's 1 SD effect with 95% CI, sorted,
#      one panel per outcome (TF, UE), for each timing.
#      -> output/figures/escape_grid_spec_curve.pdf (same quarter)
#      -> output/figures/escape_grid_spec_curve_by_timing.pdf (all timings)
#   2. Headline table: D2 (no cancelled, overlap >= 1 px), same quarter,
#      every outcome x form, 1 SD effect with stars and 95% CI.
#      -> output/tables/escape_grid_headline.tex + .csv
# Reads only the grid CSV; runs in seconds anywhere.
#   Rscript replication/escape/06_escape_grid_outputs.R [path/to/escape_grid.csv]
# =====================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
set.seed(123)

args <- commandArgs(trailingOnly = TRUE)
ROOT <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "../.."))
GRID_CSV <- if (length(args) >= 1) args[1] else file.path(ROOT, "replication/escape/output_escape_grid/escape_grid.csv")
# optional 2nd arg: subfolder for the outputs (daily-scar grids), so the
# monthly figures and tables are not overwritten
SUB <- if (length(args) >= 2) args[2] else ""
FIG_DIR <- file.path(ROOT, "output/figures", SUB)
TAB_DIR <- file.path(ROOT, "output/tables", SUB)
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

cat("=== 06_escape_grid_outputs.R ===\n")
cat(R.version.string, " data.table", as.character(packageVersion("data.table")),
    " ggplot2", as.character(packageVersion("ggplot2")), "\n")
cat("Grid:", GRID_CSV, "\n")

g <- fread(GRID_CSV)
stopifnot(nrow(g) == 3325L, all(g$status == "ok"),
          !anyNA(g[, .(estimate, se, p, sd_effect_pct, sd_effect_pct_lo, sd_effect_pct_hi)]))

# ---- labels ---------------------------------------------------------
def_lab <- c(D0_base = "D0 base", D1_noCA = "D1 no cancel", D2_ov1px = "D2 ≥1 px",
             D3_ovhalfpx = "D3 ≥½ px", D6_ov5px = "D6 ≥5 px",
             D4_date = "D4 reg. date", D5_spill = "D5 spill")
form_lab <- c(area = "Area km²", log = "log(1+area)", binary = "Any escaped",
              count = "No. escaped", share = "Share of burned")
timing_lab <- c(t = "Same quarter", lag1 = "1 quarter earlier", lag2 = "2 quarters earlier",
                lag4 = "1 year earlier", season = "Fire season (Q3–Q4)")
out_lab <- c(binary = "Any rescue (0/1)", ordinal = "Rescue band (ordinal)",
             ge3 = "≥3 rescued", ge7 = "≥7 rescued", ge14 = "≥14 rescued",
             ge28 = "≥28 rescued", count = "Count", log1p = "log(1+count)",
             count_ppml = "Count, Poisson", count_pos = "Count | rescue",
             count_pos_ppml = "Count | rescue, Poisson")

g[, outcome_var := toupper(substr(outcome, 1, 2))]
g[, outcome_spec := substring(outcome, 4)]
stopifnot(all(g$outcome_spec %in% names(out_lab)), all(g$definition %in% names(def_lab)),
          all(g$form %in% names(form_lab)), all(g$timing %in% names(timing_lab)))

g[, sig := fifelse(p < 0.05 & estimate > 0, "Positive, p < 0.05",
           fifelse(p < 0.05 & estimate < 0, "Negative, p < 0.05", "Not significant"))]
g[, sig := factor(sig, levels = c("Positive, p < 0.05", "Negative, p < 0.05", "Not significant"))]
g[, timing_f := factor(timing_lab[timing], levels = timing_lab)]

# ---- 1. specification curve -------------------------------------------
# Effects are % of the outcome mean (OLS) or % change in the expected count
# (Poisson) per 1 SD of the escape measure. A few cells (share form, rescue
# subsets) have very wide CIs; the view is cut at +/- YLIM and cut intervals
# are flagged in the caption count.
YLIM <- 60
dark2 <- c("Positive, p < 0.05" = "#1B9E77", "Negative, p < 0.05" = "#D95F02",
           "Not significant" = "#7570B3")
shapes <- c("Positive, p < 0.05" = 17, "Negative, p < 0.05" = 25, "Not significant" = 16)

curve_plot <- function(d, facet_formula, title) {
  d <- copy(d)
  d[, rank := frank(sd_effect_pct, ties.method = "first"), by = c(all.vars(facet_formula))]
  n_cut <- d[sd_effect_pct_lo < -YLIM | sd_effect_pct_hi > YLIM, .N]
  counts <- d[, .(lab = sprintf("%d of %d cells p < 0.05 (+%d / −%d)",
                                sum(p < 0.05), .N, sum(p < 0.05 & estimate > 0),
                                sum(p < 0.05 & estimate < 0))),
              by = c(all.vars(facet_formula))]
  ggplot(d, aes(rank, sd_effect_pct, colour = sig, shape = sig, fill = sig)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey30") +
    geom_linerange(aes(ymin = sd_effect_pct_lo, ymax = sd_effect_pct_hi), linewidth = 0.25, alpha = 0.45) +
    geom_point(size = 0.9) +
    geom_text(data = counts, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
              hjust = -0.03, vjust = 1.4, size = 2.8) +
    facet_wrap(facet_formula, scales = "free_x") +
    scale_colour_manual(values = dark2, name = NULL) +
    scale_fill_manual(values = dark2, name = NULL) +
    scale_shape_manual(values = shapes, name = NULL) +
    coord_cartesian(ylim = c(-YLIM, YLIM)) +
    labs(x = "Specifications, sorted by estimate",
         y = "Effect of 1 SD more escaped fire (%)",
         title = title,
         caption = sprintf(paste0("Each point is one regression: 7 escape definitions × 5 forms × 19 outcome specifications.\n",
                                  "Municipality and year-quarter FE; SEs clustered by municipality and year-quarter; 95%% CIs.\n",
                                  "OLS: %% of outcome mean. Poisson: %% change in expected count. View cut at ±%d%% (%d intervals extend past it)."),
                           YLIM, n_cut)) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom", strip.placement = "outside",
          strip.text = element_text(face = "bold"), panel.grid.minor = element_blank(),
          axis.text.x = element_blank(), plot.caption = element_text(hjust = 0, size = 7.5))
}

p1 <- curve_plot(g[timing == "t"], ~ outcome_var,
                 "Escaped fire and rescues, same quarter: every specification")
ggsave(file.path(FIG_DIR, "escape_grid_spec_curve.pdf"), p1, width = 9, height = 5, device = pdf)

p2 <- curve_plot(g, outcome_var ~ timing_f,
                 "Escaped fire and rescues by timing of fire: every specification")
p2 <- p2 + facet_grid(outcome_var ~ timing_f, scales = "free_x")
ggsave(file.path(FIG_DIR, "escape_grid_spec_curve_by_timing.pdf"), p2, width = 13, height = 6.5, device = pdf)
cat("Wrote figures to", FIG_DIR, "\n")

# ---- 2. headline table: D2, same quarter --------------------------------
star <- function(p) fifelse(p < 0.001, "***", fifelse(p < 0.01, "**", fifelse(p < 0.05, "*", fifelse(p < 0.1, "†", ""))))
h <- g[definition == "D2_ov1px" & timing == "t"]
stopifnot(nrow(h) == 19L * 5L)
h[, cell := sprintf("%+.1f%s", sd_effect_pct, star(p))]
h[, ci := sprintf("[%+.1f, %+.1f]", sd_effect_pct_lo, sd_effect_pct_hi)]
out_order <- c("binary", "ordinal", "ge3", "ge7", "ge14", "ge28", "count", "log1p",
               "count_ppml", "count_pos", "count_pos_ppml")
form_order <- c("area", "log", "binary", "count", "share")
h[, outcome_spec := factor(outcome_spec, levels = out_order)]
h[, form := factor(form, levels = form_order)]
setorder(h, outcome_var, outcome_spec, form)

# CSV: full detail, one row per cell
fwrite(h[, .(outcome = outcome_var, outcome_spec = out_lab[as.character(outcome_spec)], estimator,
             form = form_lab[as.character(form)], estimate, se, p,
             effect_1sd_pct = sd_effect_pct, effect_lo = sd_effect_pct_lo, effect_hi = sd_effect_pct_hi,
             n, n_munis, mean_y, sd_x)],
       file.path(TAB_DIR, "escape_grid_headline.csv"))

# LaTeX: rows outcome specs, columns forms; effect + stars over CI; N per row
w_cell <- dcast(h, outcome_var + outcome_spec ~ form, value.var = "cell")
w_ci   <- dcast(h, outcome_var + outcome_spec ~ form, value.var = "ci")
n_row  <- h[, .(n = max(n)), by = .(outcome_var, outcome_spec)]
tex_esc <- function(s) { s <- gsub("%", "\\\\%", s); s <- gsub("≥", "$\\\\geq$", s)
  s <- gsub("†", "$^\\\\dagger$", s); s <- gsub("(\\*+)", "$^{\\1}$", s); s }
lines <- c("\\begin{table}[!htbp]\\centering\\footnotesize",
           "\\caption{Escaped fire (D2) and rescues, same quarter: effect of a 1 SD increase}",
           "\\label{tab:escape_grid_headline}",
           "\\begin{tabular}{llrrrrrr}", "\\toprule",
           paste0("Outcome & Specification & ", paste(form_lab[form_order], collapse = " & "), " & N \\\\"),
           "\\midrule")
for (ov in c("TF", "UE")) {
  for (os in out_order) {
    rc <- w_cell[outcome_var == ov & outcome_spec == os]
    if (nrow(rc) == 0) next
    ri <- w_ci[outcome_var == ov & outcome_spec == os]
    nn <- n_row[outcome_var == ov & outcome_spec == os, n]
    lines <- c(lines,
      paste0(ov, " & ", tex_esc(out_lab[os]), " & ",
             paste(tex_esc(unlist(rc[, ..form_order])), collapse = " & "), " & ",
             format(nn, big.mark = ","), " \\\\"),
      paste0(" & & ", paste(unlist(ri[, ..form_order]), collapse = " & "), " & \\\\[2pt]"))
  }
  if (ov == "TF") lines <- c(lines, "\\midrule")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}",
  "\\begin{minipage}{0.95\\linewidth}\\vspace{4pt}\\scriptsize",
  paste0("\\textit{Note:} Each cell is a separate regression of the outcome on one form of D2 escaped fire ",
         "(scar crosses $\\geq$2 non-cancelled CAR properties, each overlapped by $\\geq$1 MODIS pixel) in the same ",
         "municipality-quarter, national CAR, 2012--2024 (2020Q3 kept), with municipality and year-quarter fixed effects. ",
         "Entries are the effect of a 1 SD increase in the escape measure: for OLS, \\% of the outcome mean; for Poisson, ",
         "\\% change in the expected count. 95\\% CIs in brackets. SEs clustered by municipality and year-quarter. ",
         "Rescue bands: TF 0/1--6/7--13/14--27/28+, UE 0/1--2/3--6/7+ (cutpoints fixed before estimation). ",
         "N is the largest across forms (the share form uses quarters with fire only); Poisson drops municipalities with no rescues. ",
         "$^\\dagger$ p $<$ 0.1, $^{*}$ p $<$ 0.05, $^{**}$ p $<$ 0.01, $^{***}$ p $<$ 0.001."),
  "\\end{minipage}", "\\end{table}")
writeLines(lines, file.path(TAB_DIR, "escape_grid_headline.tex"))
cat("Wrote", file.path(TAB_DIR, "escape_grid_headline.tex"), "and .csv\n")
