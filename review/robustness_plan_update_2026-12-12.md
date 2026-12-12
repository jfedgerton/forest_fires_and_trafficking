# Robustness plan update, escape pipeline (2026-12-12)

Source. robustness-planner agent, design only, nothing run or edited. Inputs are results_2026-12-11.md (cited "res"), repo/review/robustness_plan.md ("plan"), repo/review/findings.md ("find"), settled_decisions.md ("settled") and replication/escape/*.R. Hypotheses are labelled **H**.

## Executive summary

1. **P1 never ran in the 12-11 run.** R6 has 56 tipping rows (res:58). That is exactly P2 + P4 (2 processes × [2 statistics × 3 criteria × 4 DVs + 1 Wald × 4 DVs] = 56). P1 is skipped silently when `car_coverage_by_muni.csv` is absent (03:605-606). "P1: no tipping reported" (res:60) should read "P1 not run".
2. **TF results are robust and UE results are fragile.** TF count (RF and IV) never crosses any P2 criterion in [0, 0.5], and TF crosses P4 only above the 0.2 bound (0.3 count, 0.5 binary) (res:61-62). UE count loses significance at P2 δ = 0.1 (IV) / 0.2 (RF) and at P4 δ = 0.1, which is below the P4 bound (res:61-62). No process flips a sign for any outcome (res:52, 58-62).
3. **UE fragility is mostly a thin two-way baseline.** UE count two-way p is 0.031 (RF) and 0.041 (IV) (res:56). The muni-only p_unadj values in the RW table (0.0009, 0.0016; res:24, 28) overstate precision relative to the baseline every stress test uses (03:397). The appendix must give the two-way baseline p beside every tipping value.
4. **P2 bound.** Calibrate δ from an inspection series that is not conditioned on rescues (Table 1, A1). D4 decides whether that series exists. If `inspected` sums equal `tf_binary` sums (find:142), there is no in-panel calibration, and P2 is reported as a breakeven value with no plausibility claim. Using the inspections file is R4, which still needs your OK (find:175; plan:38).
5. **P4 bound 0.2 is a placeholder.** The plan gives no derivation for it (plan:93). It maps to a mean absolute date error of about 18 days (δ ≈ E|d|/91). It is defensible for TF only after operation start and end dates are checked. For UE the error is a one-directional claim-filing lag, not symmetric ±1 noise, so 0.2 is not yet defensible there (A2).
6. **Permutation and placebos are coded but their results are not in hand.** P-a, P-b and P-c are implemented (02:177-348; B = 2000, seed 123, master.R:36). None of their outputs appear in res. The appendix cannot be finalised until `placebo_timing.csv` and `placebo_permutation.csv` are read.
7. **Main gap against standing practice.** No injected error mimics enforcement-capacity confounding, because P3 was dropped for lack of centroids (03:567-568; find:198). That is a decided item and stays closed. The "no centroids" premise may no longer hold, since diagnostics/01_geometry.py already builds municipality adjacency (02:508-509). See suggestion U1.
8. **Diagnostic order.** D3, D4, D9, D1, D7, D6, D8 can all run in one `open` job (about 2 h wall, 1-4 cores; plan:142). After that, the only follow-up Roar runs are an R6 rerun with P1 (about 2-4 h, `open`), an optional fine P2 grid, and R4 if you approve it.

## Table 1. Plausibility bounds

| Process | δ as coded | Observed crossings (res:61-62) | Current bound | Proposed rule | Data needed | Status |
|---|---|---|---|---|---|---|
| P2 fire-induced detection | Each positive muni-quarter deleted (count and binary set to 0) with prob δ·F. F = 0 without fire, else the national ECDF rank of total fire area among fire > 0 rows (03:548-551, 595-597, 660-662). So δ is the fire-induced share of observed positives in the top-fire quarters, and the mean deleted share among fire-positive rows is about δ/2 | CI covers 0. RF ue_count 0.2, RF ue_binary 0.2, IV ue_count 0.1, IV ue_binary 0.1, tf_binary 0.5 (RF and IV). Below half. 0.5 for all six. tf_count none in [0, 0.5] | "D4/R4 (pending)" (03:626) | δ̂ = slope through the origin of the fire-induced detection share ŝ_b = 1 − r_0/r_b on F_b across fire-rank bins. r_b is the FE-adjusted inspection rate in bin b. Bound = upper 95% limit from a state-block bootstrap (B = 2000, seed 123). Cross-check ρ = inspection RF semi-elasticity / outcome RF semi-elasticity on VPD (A1) | (a) The D4 log comparing Σinspected and Σtf_binary (06:309-311). (b) `inspections_by_mun_month.dta`, with 7-digit IBGE code, month and count, covering 2012-2024, and including inspections with no rescue. (c) F from 03:595-597 and vpd_max_q (already in the panel). (d) For UE, the rescue municipality of each claim (**H**: not in the panel) | Needs D4. Needs your OK for R4 data |
| P4 raid start-date misdating | Each positive muni-quarter moved to t−1 or t+1 (equal odds) with prob δ. It stays put if the target quarter is not in the sample (03:552-555, 664-672) | CI covers 0. RF/IV tf_count 0.3, ue_count 0.1, tf_binary 0.5, ue_binary 0.2. Below half. ue_count and ue_binary 0.5. Wald ue_count 0.2, ue_binary 0.3 | 0.2 (plan:93; 03:627), no derivation given | TF. δ̂_TF = share of operations whose start and end (or rescue and record) dates fall in different quarters. UE. δ̂_UE = share of claims whose filing quarter differs from the rescue quarter. Bound = δ̂ (binomial CI is negligible at this N). Analytic check δ ≈ E\|d\|/91 for \|d\| < 91 days | TF operation-level records with two dates. UE claim-level records with a filing date and a rescue or termination date (**H**: the SD forced-labour claim carries a rescue date; verify) | Not calibrated. 0.2 is defensible for TF only after δ̂_TF ≤ 0.2 is shown |

Decision rule for both processes. Each crossing is an interval (previous grid value, reported value]. If the bound lies below the interval, the result is robust to that process. If the bound lies inside the interval, refine the grid there before making a claim. If the bound lies above the interval, the result is fragile.

## Table 2. Reading S1 and R6 for the appendix

Baselines are two-way clustered (03:397), with p from res:56. Replications are 500 per S1 grid point and 200 per R6 grid point (master.R:37-38). The run passed the ≥ 95% valid-fit gates (03:499-501, 728-730). Exact failure counts are in `s1_fail` / `r6_fail` and still need extracting.

| Result | Baseline p (2-way) | S1 VPD noise, not-sig crossing in [0, 2] within-SD | P2 crossing in [0, 0.5] (CI / half) | P4 crossing in [0, 0.5] (CI / half) | Verdict |
|---|---|---|---|---|---|
| RF tf_count | 0.0083 | 2 | none / none | 0.3 / none | Robust at P4 bound 0.2. P2 robust over the whole range |
| IV tf_count | 0.0097 | 2 | none / none | 0.3 / none | Same as RF tf_count |
| RF tf_binary | 0.0012 | not found | 0.5 / 0.5 | 0.5 / none | Robust unless the P2 bound is ≥ 0.3 |
| IV tf_binary | 0.0038 | not found | 0.5 / 0.5 | 0.5 / none | Same as RF tf_binary |
| RF ue_count | 0.031 | 1 | 0.2 / 0.5 | 0.1 / 0.5 | Fragile in significance at P4 bound. Magnitude holds to 0.3 |
| IV ue_count | 0.041 | 1 | 0.1 / 0.5 | 0.1 / 0.5 | Most fragile result. Significance fails in (0.05, 0.1] for P2 and P4 |
| RF ue_binary | 0.019 | 2 | 0.2 / 0.5 | 0.2 / 0.5 | Significance fails at the P4 bound |
| IV ue_binary | 0.029 | 2 | 0.1 / 0.5 | 0.2 / 0.5 | Same as RF ue_binary. P2 fails in (0.05, 0.1] |
| Horse race Wald (associational) | not in res | n/a | ue_count status change 0.3 | ue_count 0.2, ue_binary 0.3 | Associational only (find:177). UE equality-test status is fragile at the P4 bound |

Checks in S1 that cannot fail, so they must not be presented as passes:
- **IV below-half under VPD noise.** Classical noise in the instrument does not bias the IV in expectation (03:418-422), so "IV never halves" (res:54) is uninformative.
- **RF below-half at k = 1.** This is the predicted attenuation λ(1) (03:423). Report it next to λ(k). The ratio sd_resid_fe / sd_within is logged but is not in res.
- **count_thin and binary_fn below-half on [0, 0.3].** Random false negatives scale the RF by about (1 − r) ≥ 0.7, so halving cannot occur in expectation. Only the significance criterion can fail. binary_fn results are missing from res:55.
- **S1 sign flip.** A sign flip under classical or random error is not expected at these grids.

## Table 3. Reporting rules for tipping points (appendix text and tables)

| Rule | Implementation |
|---|---|
| Observed grid crossing, given as an interval | "First grid value at which ≥ 50% of 200 replications met the criterion. The crossing lies in (0.05, 0.1]". Never a point value presented as exact |
| Search range on every row | P2 [0, 0.5], P4 [0, 0.5], S1 VPD [0, 2] within-muni SD, S1 false negatives [0, 0.3]. Write "not found in [0, max]" and never Inf or NA. 03:353-354 still writes Inf for the naive Part A/B summary (G-007, res:49) |
| Replication count and failure rate per grid point | Give n_valid / n_rep from the summary CSVs, with the stop thresholds 95% (S1) and 5% failures (R6) |
| Monte Carlo precision of the share | SE of a share near 0.5 is 0.035 (R6, n = 200) and 0.022 (S1, n = 500). Print the share at the crossing and at the grid point before it, so a 0.49 vs 0.51 crossing is visible as noise |
| Baseline p beside each criterion | The "CI covers 0" criterion is close to vacuous when the baseline two-way p is near 0.05 (UE count). Lead with mean_over_baseline (magnitude) and treat CI share as secondary |
| Simulation spreads are not CIs | Quantiles of estimates across replications describe the perturbation distribution, not sampling uncertainty. Label them "replication distribution" |
| Stability is not causality | Wording template. "The estimate survives fire-induced detection affecting up to δ of positives in top-fire quarters, under this deletion model." It does not rule out detection channels outside the model (settled:7, "attention/detection channel remains the binding problem") |
| Naive Part A/B tipping | Leave out of the appendix (settled:5). tipping_sd = 0 for 10 of 12 models is unexplained (res:49) and the models are not interpreted |
| RW p vs stress baselines | The RW table uses muni-only studentisation (find:204). State in the appendix that the stress baselines are two-way and therefore weaker |

## Table 4. Gaps against standing practice (permutation and confounder-mimicking error)

| # | Item | Status in code | Gap | Failure criterion | Priority | Cost |
|---|---|---|---|---|---|---|
| G1 | P-c permutation on the primary family | Implemented as one common year permutation, RF two-way t, B = 2000, seed 123, all count and binary DVs (02:256-348). IV-t dropped by decision (find:199) | Results not in res. Read `placebo_permutation.csv` and check n_valid ≥ 1900 (02:346). With one instrument, the RF null covers the IV null, so this is not a coverage gap | p_perm > 0.05 for any TF primary DV | Must (read only) | Login node, minutes |
| G2 | P-a lead, P-b lagged-outcome placebos | Implemented (02:177-254). FAIL flags are coded | Results not in res. Read `placebo_timing.csv` | Any FAIL flag, especially UE | Must (read only) | Minutes |
| G3 | P1 escape misclassification | Coded, but skipped because the coverage file is absent (03:605-606). Affects only the horse-race Wald (03:561-562) | Run after D1 produces `car_coverage_by_muni.csv`. Bound is the D7 share (03:629) | Wald status change at δ ≤ D7 share | Should (Must only if escape wording survives D3) | `open`, see Table 5 |
| G4 | P2 calibration | Bound pending (03:626) | Table 1, A1 | Crossing at or below the bound | Must | Depends on D4 and R4 |
| G5 | P4 calibration | 0.2 not derived (plan:93) | Table 1, A2 | UE crossing ≤ δ̂_UE | Must | Local once the date fields are available |
| G6 | Enforcement-capacity mimic (P3) | Dropped (find:198) | Your standing practice is the only reason to revisit it. See U1. Not re-proposed | n/a | Decided | n/a |
| G7 | θ (composition) under perturbation | The plan listed θ as an R6/S1 statistic (plan:82, 115). The code perturbs RF, IV and Wald only (03:428-430, 626-627) | Matters only if D3 finds θ ≠ 0 and escape wording stays | θ CI covers 0 at δ ≤ bound | Conditional on D3 | ~1 h `open` |

## Table 5. Roar sequencing before the appendix is final

| Order | Item | Why now | Gates | Compute (plan:20-29, 142) |
|---|---|---|---|---|
| 0 | Extract the uncaptured outputs. These are placebo_timing.csv, placebo_permutation.csv, stress_s1_summary.csv (binary_fn rows, sd_resid_fe line), stress_r6_summary.csv, s1_fail/r6_fail counts, UE IV and Wald baselines | Needed for G1, G2 and Tables 2-3 | Everything | Login node, no allocation |
| 1 | D3 composition θ and four first stages | Decides whether any escape-specific content (horse race, P1, D6-D8) stays in the appendix. Primary family revisit (find:183) | G3, G7, D1/D6/D7/D8 relevance | <10 min |
| 2 | D4 inspected vs tf_binary, inspections file check | Sets the P2 bound (G4). Detection is the open binding problem (settled:7) | R4 request, P2 claim | <5 min |
| 3 | D9 AR(1) and Moran's I | If AR(1) > 0.5 or I > 0.3, Conley/state SEs are required (plan:28). That would weaken every UE baseline that is already at p 0.03-0.04 | All p-values in the appendix | <15 min |
| 4 | D1 CAR states and coverage file | Produces `car_coverage_by_muni.csv` for P1 and CHECK 4B. Needed only for escape content | G3 | <5 min |
| 5 | D7 contained area outside polygon | Sets the P1 bound | G3 | 30-60 min |
| 6 | D6 multi-CAR overlap | Escape label validity. Can wait if D3 removes escape wording | R5 | 30-60 min |
| 7 | D8 cross-month scar chains | Same as D6 | R5 | ~1 h |
| Follow-up | R6 rerun with P1 | Adding P1 changes `r6_cfg$procs` (03:639-640), so the R6 checkpoint is rejected and P2 and P4 rerun too. Checkpoints survive stage clearing (master.R:150-152). Do not edit 03, or the S1 checkpoint (03:439) is invalidated as well, costing a 4-7 h S1 rerun (03:385-386) | Needs D1 | ~2-4 h wall single-threaded (03:574-576). `open`, 8 cores, 6 h walltime request |
| Follow-up | Fine P2 grid | Only if the bound lands inside a crossing interval, e.g. (0.05, 0.1] for IV ue_count | Needs D4/R4 | ~1 h, `open` |
| Follow-up | R4 inspections RF and bootstrap for δ̂ | Only if approved | D4 | ~1 h, `open` (plan:38) |

D1-D9 together fit in one job (1-4 cores, 2 h walltime, `open`; plan:142). Check `get_balance` before submitting. Also pending but not a diagnostic is the exact fixest 0.13.2 vs 0.14.2 estimate comparison (res:3).

## Appendix A. Procedures

**A1. P2 bound from inspections (needs D4 and R4 approval).**
1. From D4, if Σinspected = Σtf_binary (or they differ only by zero-worker rescue rows, find:142), do not use `inspected`, because it is conditioned on the outcome. If the independent file is missing, stop and report P2 as a breakeven value only.
2. Build insp_any_mt (≥ 1 labour inspection in muni-quarter) from the file, restricted to 2012-2024 and to the estimation sample rows.
3. Use the same F as 03:595-597. Bins are F = 0 plus quintiles of F among fire > 0 rows. Fit `feols(insp_any ~ i(F_bin) | code_muni + yq)` and form FE-adjusted rates r_b.
4. Compute ŝ_b = max(0, 1 − r_0/r_b), then δ̂ = Σ F̄_b ŝ_b / Σ F̄_b². State-block bootstrap (27 states, B = 2000, seed 123). Bound = 97.5th percentile.
5. Cross-check. Estimate the inspection RF on vpd_max_q with the primary FE and compute ρ = (β_insp/mean insp) / (β_y/mean y) per outcome. If ρ ≥ 1, inspection volume alone could account for the whole RF. Report this whatever δ̂ is.
6. Caveat for the text. Inspection counts capture the volume channel only. A higher yield per inspection after fire (**H**: visibility after clearing) is not bounded, so the bound is a lower bound on detection.
7. UE caveat. P2 weights UE positives by fire at the worker-origin municipality (03:595-597 applied to every DV). Fire-induced detection happens at the rescue site, so for UE P2 mimics a different process (**H**). Without claim-to-rescue-site linkage, report UE P2 as an uncalibrated sensitivity.

**A2. P4 bound.**
1. TF. From the operation-level records, compute the share of operations whose start and end dates (or rescue and record dates) fall in different calendar quarters. Also report E|d| and the analytic value E|d|/91.
2. UE. Compute the share of claims whose filing quarter differs from the rescue quarter. That error is one-directional, so the symmetric ±1 shift at 03:665 misrepresents it. The lag-1 models (02:696-712) already show the direct consequence.
3. If δ̂_TF ≤ 0.2, keep 0.2 for TF and cite the computation. If δ̂_UE ≥ 0.1, report UE significance as not robust to dating, whatever P4 says about magnitude.

## Unimplemented suggestions (need your approval; none are in the plan above)

- **U1.** Revisit P3 (enforcement-capacity under-reporting). Centroids can probably be derived from the geometry that diagnostics/01_geometry.py already reads (02:508-509). This reopens a decided drop (find:198), so it is yours to call.
- **U2.** Forward-only P4 variant for UE (shift to t+1 with prob δ), calibrated by A2 step 2. This is a new perturbation design.
- **U3.** Systematic (not classical) VPD error, for example error scaled by forest cover or cloud frequency, to mimic reanalysis error that correlates with remoteness. S1 is classical only. Needs a benchmark such as ERA5 vs INMET station VPD. This is a new data source.
- **U4.** Max-|t| (Westfall-Young) permutation p across the 4 DVs, computed from the saved `placebo_permutation_draws.rds` with no new Roar run.
- **U5.** An S1 plausibility bound for VPD noise from the same ERA5-vs-station comparison as U3, so that "tips at k = 1" can be judged against real error.
