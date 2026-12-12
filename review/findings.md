# Consolidated findings: replication/escape (commit 413d80c)

Deep mode: red-team on Fable. Sources: [claude_code_review.md](claude_code_review.md), [gpt_code_review.json](gpt_code_review.json), [claude_red_team.md](claude_red_team.md), [gpt_red_team.json](gpt_red_team.json).
Orchestrator checks: synthetic scripts in the session scratchpad (fe_check.R, checks2.R; seed 123, fixest 0.14.2, data.table 1.18.6.1) plus greps. **Roar data were unreachable (MFA)**, so no check below touches real data. "Code-confirmed" means the mechanism is certain. Whether it bites on the real data stays open until the listed Roar check runs.

Status legend: Agreed / Disputed / Single-source / Not converged / Pending (before debate).
Approved column: user marks Y/N.

## Mechanical rows (M)

| ID | Type | Severity (initial → final) | Issue | Evidence | Found by | Claude position | GPT position | Your check | Status | Approved |
|----|------|----------------------------|-------|----------|----------|-----------------|--------------|------------|--------|----------|
| G-001 | M | Critical → | Spatial lag at 02:147-151 uses `ifelse(state_n > 1, vec, 0)` with a scalar test. It returns only the first element, which is recycled, so every municipality in a state-quarter gets the first municipality's lag. Every `spatial_lag_*` model (02:153-174) is wrong. | 02_robustness.R:150 | GPT (code). Claude red-team C-116 critiqued the design only. | — | KEEP | **Confirmed (synthetic):** state 1 values (10,20,30) give lag 25,25,25; correct is 25,20,15. | Pending | |
| C-001 (=G-004, G-107, C-111) | M | Critical → | Unmatched escape rows are zero-filled (master:64-81) with no match-rate, year-coverage or `n_failed_tiles` check. Key mismatch, years after 2024, and failed months all become "no fire". `pct_escaped` 0/0 is set to 0. | master.R:65-81; 03_classify_fires.py:585-598; 04_aggregate:73-74 | Both | KEEP | KEEP | Code-confirmed: `grep n_failed_tiles replication/escape` returns 0 hits; master has no `stopifnot` on the merge. Incidence needs Roar (match rate by year; range(escape$year)). | Pending | |
| C-002 (=G-002) | M | Critical (conditional) → | `dt[, r := residuals(fs)]` errors when feols drops rows (NA vpd or singletons). Inside the bootstrap the error is swallowed, so all draws are NA. At 01:213 it would stop the pipeline. | 01_analysis.R:195, 213 | Both (Claude Critical-cond, GPT Moderate) | KEEP | KEEP | **Confirmed (synthetic):** 391 residuals vs 393 rows, assignment errors. A completed run implies it did not bite (check the log for "Valid bootstrap iterations: 500 / 500"). | Pending | |
| C-003 (=G-008, C-113c, C-017) | M | Major → | Failed bootstrap, LOO and tipping-point fits vanish silently. sd/quantile use the surviving draws with no threshold. The valid count is not saved, and 04 prints N_BOOT anyway. LOO `all(logical(0))` gives TRUE. | 01:202, 221-237; 02:330-380; 03:237-239 | Both | KEEP | KEEP | Code-confirmed: `error = function(e) {}` at 01:202; LOO only appends successful fits (02:336-357). | Pending | |
| C-004 (=G-003, G-111, C-115) | M | Major → | AR set is a fixed β±5\|β\| grid reported as [min, max] of accepted points. It cannot show unbounded or disjoint sets, and empty and unbounded sets print the same message. | 02:240-299 | Both | KEEP | KEEP | Code-confirmed (lines 240, 259-261, 274, 292-294). | Pending | |
| C-005 | M | Major → | A column in both panel and escape gets .x/.y suffixes, after which the fill loop and models skip it silently (`if (v %in% names)`). | master.R:65-80 | Claude | KEEP | — | Code-confirmed mechanism. Whether the panel shares column names needs Roar (`intersect(names(panel), names(escape))`). | Pending | |
| C-006 (=G-005) | M | Major → | No key-uniqueness, coercion-NA or row-count assertion around the merge. | master.R:57-69 | Both | KEEP | KEEP | Code-confirmed: no assertion present. The escape side is unique by groupby construction. | Pending | |
| C-007 (=C-113f) | M | Major → | fepois drops municipalities whose outcomes are all zero. With rare outcomes, PPML and CF run on a far smaller, raid-selected sample than OLS and IV, so comparisons mix estimator and sample. PPML "nosing" leaves the point estimate unchanged. | all fepois calls | Claude (both agents) | KEEP | — | Confirmed (synthetic, by both Claude agents and fe_check.R: 383 vs 392 rows). Size needs Roar (nobs comparison). | Pending | |
| C-008 (=C-114, G-122) | M | Major → | The "nosing" models duplicate the default ones: OLS point estimates are identical, and in a balanced panel N is identical too. 16 redundant models. fixest version not pinned or logged. | 01:49-63, 94-108, 147-156, 275-284 | Both | KEEP (C-114 also claims the singleton-removal comment is wrong) | KEEP (G-122) | Partly confirmed. Balanced panel: default and none both give N = 240. **C-114's claim that `perfect_fit` does not remove singletons is contradicted:** fe_check.R shows `perfect_fit` drops the singleton in feols (391 vs 392), so the comment at 01:28 is accurate for 0.14.2. | Pending | |
| C-009 | M | Major → | `install_github` runs at run time in 03, unpinned. Nothing catches errors at the master level, so one uncaught error loses 03 and 04. | 03:13-19; master:120-123 | Claude | KEEP | — | Code-confirmed. | Pending | |
| G-007 (=C-010) | M | Moderate → | stressTestR `tipping_points` returns a one-row NA when there is no tipping point, so the `nrow(tp) > 0` test never reaches the "none found"/Inf branch and the summary records NA. API and copy semantics are otherwise unverified. | 03:237-264 | Both (GPT checked the package source on GitHub) | KEEP (C-010 Suspected) | KEEP | Not verified locally (stressTestR not installed). GPT cites R/summary.R L75-92. | Pending | |
| C-011 | M | Moderate → | The NA drop uses binary outcomes only. NAs in counts, log1p or vpd are handled model by model, so N can differ across models. | master.R:84 | Claude | KEEP | — | Code-confirmed. | Pending | |
| C-012 (=G-006, G-116) | M | Minor/Moderate → | The uncovered share is an unweighted mean of quarterly ratios, which does not match the "share of fire area" comment. | 02:105-107 | Both | KEEP | KEEP | Code-confirmed. | Pending | |
| C-013 | M | Minor → | `script_dir` always falls back to the hard-coded Roar path under Rscript. BASE_DIR is hard-coded and `zcat` is used. | master:21, 107-111 | Claude | KEEP | — | Code-confirmed (Rscript has no ofile). | Pending | |
| C-014 | M | Minor → | Selective runs read `all_models.rds` without checking where it came from. | 02:13-15 | Claude | KEEP | — | Code-confirmed. | Pending | |
| C-016 | M | Minor → | `state_code` from the first 2 digits assumes 7-digit IBGE codes. | master:91 | Claude | KEEP | — | Needs Roar (range of state_code). | Pending | |
| C-126 | M | Minor → | `analysis_panel.csv.gz` is not written by any repo script (06 writes analysis_panel_muni_quarter*.csv.gz / final_panel_muni_quarter.csv.gz). Provenance unclear. | master:22 | Claude (red-team) | KEEP | — | Confirmed by grep: no script writes that exact name. | Pending | |

## Design rows (D)

| ID | Type | Severity (initial → final) | Issue | Evidence | Found by | Claude position | GPT position | Your check | Status | Approved |
|----|------|----------------------------|-------|----------|----------|-----------------|--------------|------------|--------|----------|
| C-101 (=G-101) | D | Fatal → | One instrument (vpd_max_q) moves escaped, contained and uncovered fire together. The escaped IV equals RF/π_esc, so escaped looks "bigger" than total or contained by construction, and nothing escape-specific is identified. | 01:79-92, 124-157 | Both (Claude Fatal, GPT Major) | KEEP | KEEP | **Confirmed (synthetic):** IV_esc/IV_con = 0.234293 = π_con/π_esc exactly. | Pending | |
| C-102 (=G-102) | D | Fatal → | The "contained-fire placebo" IV is the same reduced form rescaled and will be significant whenever the main IV is. It is not a placebo. | 02:63-97 | Both | KEEP | KEEP | Confirmed by the same algebra as C-101. | Pending | |
| C-103 (=G-108, C-124) | D | Fatal → | The project has already documented an exclusion-restriction failure for this VPD instrument (MANIFEST; script 26). The escape pipeline reuses it with no diagnostics. Muni + national yq FE leave local seasonality in the instrument, and `uf^yq` has never been run. | MANIFEST.md:106-108; notes/WORKLOG_2026-09-16.md:206 | Both (Claude Fatal, GPT Major) | KEEP | KEEP | Confirmed by grep: MANIFEST:106 names the exclusion-failure memo; WORKLOG:206 says `uf^year-quarter` "has never been run". The memo itself (docs/) is absent from the repo. | Pending | |
| C-104 | D | Fatal → | CAR downloads only the 11 PRIORITY_STATES by default (run_pipeline passes no --states, though its header says "all states"). Scars in other states are all "uncovered", giving escaped = contained = 0 as structural zeros in a national sample. ALL_STATES omits MS. | 02_download_car.py:32-39, 157; run_pipeline.sh:13, 61-63 | Claude | KEEP | — (G-107 covers zero-fill generically) | Code path confirmed: 02_download_car.py:157 uses `target_states = PRIORITY_STATES` when --states is absent; ALL_STATES has 26 entries, MS missing. **Which CAR states exist on Roar is unverified.** | Pending | |
| C-105 (=G-103, G-105, G-115, G-118) | D | Critical → | "Escaped" = monthly 8-connected scar `intersects` at least 2 CAR polygons. min_pixels=1, no overlap threshold, burn dates discarded, no ignition point. The measure tracks scar size and property size, not loss of control. | 03_classify_fires.py:155-177, 292-312, 579 | Both | KEEP | KEEP | Code-confirmed: lines 296 (`intersects`), 312 (`> 1`), 579 (`min_pixels=1`). | Pending | |
| C-106 (=G-103) | D | Critical → | No CAR status or type filter and no dedup. Overlapping self-declared claims count as separate properties, and overlap marks land grabbing, itself linked to forced labour. | 03_classify:292-312; 02_download_car | Both | KEEP | KEEP | Code-confirmed (no filter). | Pending | |
| C-107 (=G-104) | D | Critical → | A single 2026 CAR snapshot classifies 2012-2024 fires. Registration is post-treatment. | 03_classify:22-26 | Both (Claude Critical, GPT Major) | KEEP | KEEP | Code-confirmed: docstring concedes it. | Pending | |
| C-108 (=G-106) | D | Critical → | Outcomes are enforcement outputs (rescues, benefit claims). `n_operations` and inspections exist but are unused, and fire may raise detection. | code/06_build_analysis_panel.py:205, 254 | Both | KEEP | KEEP | Confirmed by grep: `n_operations` in 06; 0 hits in replication/escape. | Pending | |
| C-109 | D | Critical → | No estimand stated. The same treatment is applied to a rescue-site outcome (TF) and a residence outcome (UE), which imply different mechanisms and lags. | master:94-96 | Claude | KEEP | — | Code-confirmed (no estimand text in scope). | Pending | |
| C-110 | D | Critical → | The horse race, the only escaped-vs-contained comparison, is naive OLS/PPML, omits uncovered area and has no equality test. | 01:253-285 | Claude | KEEP | — | Code-confirmed. | Pending | |
| C-112 | D | Major → | The claim that quarterly aggregation mitigates monthly splitting is false: classification happens per monthly scar. This biases long fires toward "contained". | 03_classify:22-24; 04_aggregate:61-72 | Claude (G-105 partly) | KEEP | — | Code-confirmed. | Pending | |
| C-113 (=G-109, G-112, C-015) | D | Major → | CF-Poisson: linear first-stage residual on a zero-inflated exposure; bootstrap resamples munis only while other models cluster two ways; normal p-value mixed with percentile CI; "endogeneity test" presumes a valid instrument. | 01:174-243 | Both | KEEP | KEEP | Code-confirmed. | Pending | |
| C-116 (=G-113) | D | Major → | The "spatial lag" is a state leave-one-out mean: not spatial, endogenous, entered as an uninstrumented control. Interference is not addressed. (Also mechanically broken; see G-001.) | 02:141-178 | Both | KEEP | KEEP | Code-confirmed. | Pending | |
| C-117 | D | Major → | The uncovered-share exclusion selects on realised fire (post-treatment). The 0.5/0.25 thresholds are unjustified. | 02:100-139 | Claude (GPT G-116 lists it as arbitrary) | KEEP | — | Code-confirmed. | Pending | |
| C-118 (=G-110, G-121) | D | Major → | The stress test perturbs naive OLS/PPML only, never IV/CF. Classical noise can only attenuate. Gaussian noise on a rare binary, clamped. The SD grid is not scaled to the variable. The criterion is loss of significance. | 03 throughout | Both | KEEP | KEEP | Code-confirmed (estimators are naive only). SD units unverified. | Pending | |
| C-119 | D | Major → | No permutation test, placebo outcome or lead test anywhere. | 02, 03 | Claude | KEEP | — | Confirmed: `grep -i permut replication/escape` returns 0 hits. | Pending | |
| C-120 (=G-114) | D | Major → | About 200 fits, no primary specification, no correction. Log summaries show TF only. | 01, 02 | Both | KEEP | KEEP | Code-confirmed (grep `_tf$` print filters). | Pending | |
| C-121 (=G-120) | D | Major → | Treatment is raw km² (not share of muni area), so big Amazon munis have high leverage. `escaped_intensive` = log1p including zeros is mislabelled "intensive margin". | 01; 02:48-57; 04_aggregate:92 | Both (GPT Minor) | KEEP | KEEP | Code-confirmed. | Pending | |
| C-122 (=G-117) | D | Major → | The 2012 cutoff is unjustified, with no upper cutoff to match classifier coverage (2024). | master:68 | Both | KEEP | KEEP | Code-confirmed. | Pending | |
| C-123 (=G-119) | D | Major → | Two-way clustering with 52 quarter clusters does not cover joint spatial-serial dependence (ERA5 VPD is spatially smooth). No first-stage strength gate. | all models | Claude (GPT G-119 partly) | KEEP | KEEP (as arbitrary choice) | Code-confirmed. | Pending | |
| C-125 (=G-122) | D | Minor → | Leave-one-state-out is an influence check, not a test of identification. TF summary only. | 02:306-380 | Both | KEEP | KEEP | Code-confirmed. | Pending | |

Arbitrary-decisions inventory: see [claude_red_team.md § Arbitrary decisions inventory](claude_red_team.md) (32 rows) and gpt_red_team.json G-116 to G-122.

---

## Debate round 1 record
Files: [debate_r1_claude_code.md](debate_r1_claude_code.md), [debate_r1_claude_redteam.md](debate_r1_claude_redteam.md), [gpt_debate_r1.json](gpt_debate_r1.json).
GPT ran no synthetic checks (its local R sandbox failed); its evidence is code reading. Claude agents ran synthetic checks.

| ID | Claude R1 | Claude severity | GPT R1 | GPT severity | Orchestrator note |
|----|-----------|-----------------|--------|--------------|-------------------|
| G-001 | ADOPT | Critical (spatial-lag models only) | KEEP | Critical | Agreed |
| C-001 | KEEP | Critical | KEEP | Critical (conditional) | Agreed |
| C-002 | KEEP | Moderate (loud failure) | KEEP | Major (conditional) | Severity crossed |
| C-003 | KEEP | Major | KEEP | Major | Agreed |
| C-004 | KEEP | Major | KEEP | Major | Agreed |
| C-005 | KEEP | Major (conditional) | ADOPT | Moderate (conditional): failures print errors | Severity split |
| C-006 | KEEP | Major | KEEP | Moderate | Severity split |
| C-007 | KEEP | Major | ADOPT | Moderate | Severity split |
| C-008 | KEEP (C-114 sub-claim withdrawn) | Minor | KEEP | Minor | Agreed at Minor; drop rests on new evidence (synthetic test) |
| C-009 | KEEP | Moderate | ADOPT | Moderate | Agreed at Moderate; drop rests on new argument (failure is loud) |
| G-007 | KEEP C-010, not G-007 | Minor | KEEP | Moderate | Claude cannot verify GPT's package-source claim |
| C-011 | KEEP | Moderate | ADOPT | Moderate | Agreed |
| C-012 | KEEP | Minor | KEEP | Moderate | Severity split |
| C-013 | KEEP | Minor | ADOPT | Minor | Agreed |
| C-014 | KEEP | Minor | ADOPT | Minor | Agreed |
| C-016 | KEEP | Minor | **DISPUTE** | n/a: input contract is code_muni_7 | Disputed |
| C-126 | KEEP | Minor | ADOPT | Minor | Agreed |
| C-101 | KEEP | Fatal (escape-specific claim) | KEEP | Major | Severity split |
| C-102 | KEEP | Critical (lowered from Fatal: corollary of C-101) | KEEP | Major | Severity split |
| C-103 | KEEP | Major (lowered; new evidence: script 26:29-35 says "INCONCLUSIVE… not that it refutes") | KEEP | Major | Agreed at Major; orchestrator verified script 26 text |
| C-104 | KEEP | Major conditional (Critical if Roar has fewer than 27 states) | ADOPT | Critical conditional | Severity crossed; orchestrator verified submit_pipeline.sh forwards "$@" |
| C-105 | KEEP | Critical | KEEP | Major | Severity split |
| C-106 | KEEP | Critical | KEEP | Major | Severity split |
| C-107 | KEEP | Critical | KEEP | Major | Severity split |
| C-108 | KEEP | Critical | KEEP | Major | Severity split |
| C-109 | KEEP | Critical | ADOPT | Moderate | Severity split |
| C-110 | KEEP | Critical | ADOPT | Major | Severity split |
| C-112 | KEEP | Major | ADOPT | Major | Agreed |
| C-113 | KEEP | Major | KEEP | Major | Agreed |
| C-116 | KEEP (amended for G-001) | Major | KEEP | Major | Agreed |
| C-117 | KEEP | Major | ADOPT | Major | Agreed |
| C-118 | KEEP | Major | KEEP (rejects "noise only attenuates" wording) | Major | Agreed; wording dispute |
| C-119 | KEEP | Major | **DISPUTE** | n/a: absence isn't a defect, these would be unrequested methods | Disputed |
| C-120 | KEEP | Major | KEEP | Moderate | Severity split |
| C-121 | KEEP (disputes GPT Minor on scale) | Major | KEEP | Minor | Severity split |
| C-122 | KEEP (adds main pipeline truncates at 2021) | Major | KEEP | Moderate | Severity split. **Orchestrator check:** TRUNC_YEAR 2021 in 00_config.R:42 applies to SIDRA GDP covariates, not the panel (YEAR_MAX = 2024), so Claude's added claim is overstated. |
| C-123 | KEEP | Major | KEEP | Moderate | Severity split |
| C-125 | KEEP | Minor | KEEP | Minor | Agreed |

**Orchestrator correction to the R1 C-122 note:** the R1 note above understated TRUNC_YEAR. It is applied to panel rows (`year <= TRUNC_YEAR`) in 08_main_models.R:56 (truncate option) and in scripts 16, 25, 26, 27 and 28. The headline main model still runs to 2024. Net: the instrument diagnostics cover 2002-2021 and never the escape specification (folded into C-103).

## Debate round 2 record
Files: [debate_r2_claude_code.md](debate_r2_claude_code.md), [debate_r2_claude_redteam.md](debate_r2_claude_redteam.md), [gpt_debate_r2.json](gpt_debate_r2.json). GPT round 2 saw Claude's round-1 positions only (the passes ran in parallel).

| ID | Claude R2 | GPT R2 | Severity now (Claude / GPT) | Orchestrator note |
|----|-----------|--------|-----------------------------|-------------------|
| C-002 | KEEP | KEEP | Moderate / Moderate | Agreed. Drop from Critical-cond rests on new argument + synthetic T2 (loud crash at 01:213). |
| C-005 | ADOPT GPT severity | KEEP | Moderate-cond / Moderate-cond | Agreed (T3: most collisions crash; escaped_intensive collision gives a table with columns missing) |
| C-006 | ADOPT GPT severity | KEEP | Moderate / Moderate | Agreed (escape unique, so the merge can't add rows) |
| C-007 | ADOPT GPT severity | KEEP | Moderate / Moderate | Agreed; Major if the paper compares magnitudes across estimators |
| C-012 | ADOPT GPT severity | KEEP | Moderate / Moderate | Agreed (T4: 0.50 vs 0.01) |
| G-007 | ADOPT (verified stressTestR HEAD 7bb3420, R/summary.R L75/L87) | KEEP | Moderate / Minor | Crossed. Claude has source evidence that it reaches the paper table (04:492 prints NA). |
| C-016 | WITHDRAW | DISPUTE | n/a | Ruled out |
| C-101 | KEEP | KEEP | Fatal / Major | Split |
| C-102 | KEEP (wording withdrawn) | KEEP | Major / Major | Agreed. Drop rests on new evidence (simulation: significance agrees 92-99%, not always). |
| C-104 | KEEP | KEEP | Critical-cond / Critical-cond | Agreed. Claude raised: ALL_STATES unreferenced; no documented invocation passes all states. |
| C-105 | KEEP | KEEP | Critical / Major | Split |
| C-106 | KEEP | KEEP | Major (Critical if overlap confirmed) / Major | Converged by Claude concession without new data → **contested severity** (initial Critical) |
| C-107 | KEEP | KEEP | Major (Critical if 2016+ moves) / Major | Converged by concession → **contested severity** (initial Critical) |
| C-108 | KEEP | KEEP | Critical / Major | Split. Orchestrator verified: n_operations = size of rescue rows (06:203-205); `inspected` flag (06:272-273) is unused in any R script. |
| C-109 | KEEP | ADOPT | Major / Moderate | Split; Claude's drop from Critical is a concession → contested |
| C-110 | KEEP | ADOPT | Major / Major | Converged by concession → **contested severity** (initial Critical) |
| C-118 | KEEP (wording withdrawn) | KEEP | Major / Major | Agreed |
| C-119 | KEEP (narrowed) | DISPUTE | Major / n/a | Disputed |
| C-120 | KEEP | KEEP | Moderate / Moderate | Agreed. Drop rests on evidence: 04_tables.R:85-166 reports TF and UE side by side (orchestrator verified). |
| C-121 | KEEP | KEEP | Moderate (label Minor) / Minor | Split. Claude's drop rests on its own simulation (km² scale doesn't move IV sign/significance). |
| C-122 | KEEP (sub-claim withdrawn) | KEEP | Moderate / Moderate | Agreed |
| C-123 | KEEP | KEEP | Moderate (Major if strong regional persistence) / Moderate | Agreed. Drop rests on simulation (5-8% rejection under moderate persistence). |
| C-125 | KEEP | WITHDRAW (own alias G-122) | Minor / n/a | Single-source |
| Others | no change | no change | as R1 | Agreed |

## Debate round 3 record
Files: [debate_r3_claude_redteam.md](debate_r3_claude_redteam.md), [gpt_debate_r3.json](gpt_debate_r3.json). The code-reviewer was not re-run: the only open mechanical row was G-007, where Claude's R2 position was already source-verified.
Changes: G-007 GPT Minor → Moderate (converged). C-121 Claude Moderate → Minor (converged; the escape total-fire first stage is also in km²). C-119 merged into C-102 (Claude proposed, GPT accepted the merge). C-108's lowering condition was corrected (n_operations is the row count of the same rescue records). No other changes. **No row was still moving at the cap, so nothing is NOT CONVERGED.**

Orchestrator check on the C-108 side hypothesis: `inspected = n_operations > 0` (06:272-273) and `n_operations = size(rescue rows)` (06:203-205), while `tf_binary = workers_rescued_tf > 0` (06:263). They differ only for rescue rows with 0 workers, so `inspected` ≈ `tf_binary` is plausible, which would make an "inspection-conditioned subsample" condition on the outcome. **Hypothesis**; settle on Roar by comparing the two sums logged at 06:309-311. (06 is outside the escape scope.)

---

## FINAL STATUS (after 3 rounds)

Severity rule applied: a drop counts only if it rests on new evidence or argument checked by the orchestrator. Drops that rest on one model conceding keep the initial severity, marked **contested severity**.

| ID | Type | Severity (initial → final) | Status | Decision | Approved |
|----|------|----------------------------|--------|----------|----------|
| G-001 | M | Critical → Critical (spatial_lag_* models only) | Agreed | mechanical | Y |
| C-001 | M | Critical → Critical (conditional on incidence) | Agreed | assert match rate; restrict to escape year coverage; quarters with n_failed_tiles>0: drop municipalities in states covered by failed tiles (failed_tiles.csv + TILE_STATE_MAP) for that quarter; stop if escape match rate < 0.99 (user, 2026-12-10) | Y |
| C-002 | M | Critical-cond → Moderate (R1-R2: loud crash at 01:213; synthetic T2) | Agreed | mechanical | Y |
| C-003 | M | Major → Major | Agreed | mechanical | Y |
| C-004 | M | Major → Major | Agreed | mechanical | Y |
| C-005 | M | Major → Moderate-cond (R2: T3, most collisions crash) | Agreed | mechanical | Y |
| C-006 | M | Major → Moderate (R2: escape unique by construction) | Agreed | mechanical | Y |
| C-007 | M | Major → Moderate (R1-R2: expected PPML behaviour; reporting issue) | Agreed | n/a (D or N) | N (user: known by design; OLS binary/count/log1p serve as comparisons; footnote in prose, no code change) |
| C-008 | M | Major → Minor (R1: synthetic, perfect_fit removes singletons) | Agreed | mechanical | Y |
| C-009 | M | Major → Moderate (R1: loud failure; reproducibility remains) | Agreed | mechanical | Y |
| G-007 (=C-010) | M | Moderate → Moderate (verified at stressTestR HEAD) | Agreed | mechanical | Y |
| C-011 | M | Moderate → Moderate | Agreed | common complete-case sample across all models (user, 2026-12-10) | Y |
| C-012 | M | Moderate → Moderate | Agreed | ratio-of-sums uncovered share now (user, 2026-12-10) | Y |
| C-013 | M | Minor → Minor | Agreed | mechanical | Y |
| C-014 | M | Minor → Minor | Agreed | mechanical | Y |
| C-126 | M | Minor → Minor | Agreed | mechanical | Y (user does not know which script produced analysis_panel.csv.gz; provenance open, see Roar check) |
| C-101 | D | Fatal → **Fatal (Claude) / Major (GPT)** | Agreed finding, **severity disputed** | n/a (D or N) | D (user approved diagnostic D3 on Roar: four first stages, RF = π_esc·IV_esc identity, composition test θ; reframe decision after results) |
| C-102 (+C-119) | D | Fatal → Major (R1-R2: corollary of C-101; simulation 92-99% not 100%) | Agreed | relabel contained-fire check (not a placebo); ADD placebos P-a lead test, P-b lagged-outcome timing, P-c state-year block permutation (B=2000, seed 123) (user, 2026-12-10) | Y (relabel the contained-fire check, not a placebo; user also approves developing new placebos, which ones TBD) |
| C-103 | D | Fatal → Major (R1: script 26:29-35 "INCONCLUSIVE"; verified) | Agreed | uf^yq FE robustness column for RF and IV, appendix only (coauthor sceptical) (user, 2026-12-10) | Y (run uf^yq as a check only; coauthor does not think this FE form is useful, so appendix/diagnostic, not headline) |
| C-104 | D | Fatal → Critical-conditional (Roar CAR holdings unverified) | Agreed | n/a (D or N) | D (run D1 on Roar: which CAR states exist; restrict/flag if fewer than 27) |
| C-105 | D | Critical → **Critical (Claude) / Major (GPT)** | Agreed finding, **severity disputed** | n/a (D or N) | D (D7 on Roar: contained area outside polygon, parcel sizes; then R5 classifier sweep) |
| C-106 | D | Critical → Critical, **contested severity** (both now say Major; Claude's drop was a concession, and R3 Claude says it has no evidence for the lower rating) | Agreed | n/a (D or N) | D (D6 on Roar: overlap/duplicate share among escaped scars; dedup + active-only filter if material) |
| C-107 | D | Critical → Critical, **contested severity** (both Major; argument only, no data) | Agreed | start-year sensitivity 2014/2016/2019 (user, 2026-12-10) | Y (start-year sensitivity 2014/2016/2019 robustness column) |
| C-108 | D | Critical → **Critical (Claude) / Major (GPT)** | Agreed finding, **severity disputed** | n/a (D or N) | D (D4 on Roar: inspected vs tf_binary sums; inspections file exists; R4 needs separate OK) |
| C-109 | D | Critical → **Major (Claude) / Moderate (GPT)**; contested (Claude's drop from Critical was argument only) | Agreed finding, severity disputed | estimand in prose; ADD lag 1 and lag 2 exposure models for TF and UE (user, 2026-12-10) | Y (lags only; estimand stays in prose) |
| C-110 | D | Critical → Critical, **contested severity** (both Major; derivative of C-101) | Agreed | add uncovered area + Wald test beta_esc = beta_con; label associational (user, 2026-12-10) | Y |
| C-112 | D | Major → Major | Agreed | n/a (D or N) | D (D8 on Roar: cross-month scar chains; merge across months in classifier if material) |
| C-113 | D | Major → Major | Agreed | keep muni bootstrap as headline; ADD state-block bootstrap as robustness; percentile CIs throughout; ADD Poisson / two-part first stage CF variant (user, 2026-12-10) | Y (percentile CI throughout + state-block bootstrap; new first-stage estimator not included) |
| C-116 | D | Major → Major | Agreed | relabel spatial lag as state-quarter LOO control; ADD contiguity-based neighbour-VPD (SLX) model (user, 2026-12-10) | Y (relabel as state-quarter LOO control after G-001 fix; contiguity lag S4 not included) |
| C-117 | D | Major → Major | Agreed | 02 reads municipal CAR-coverage file (CAR area / muni area) produced by Roar diagnostics job; check skipped with message if absent; threshold grid (user, 2026-12-10) | Y (coverage from CAR area / muni area, threshold grid; ties to C-012) |
| C-118 | D | Major → Major | Agreed | S1 (noise in within-muni SD units; perturb RF + total IV; flips for binaries); ADD R6 systematic injection P1-P4 (P3 dropped if no centroids) (user, 2026-12-10) | Y (S1: noise in within-muni SD units; perturb RF and total IV; R6 systematic injection not included) |
| C-120 | D | Major → Moderate (R2: 04_tables reports TF+UE; verified) | Agreed | name RF + total-fire IV as PROVISIONAL primary family now, with Romano-Wolf adjusted p-values; revisit after D3 (confirmed by user, 2026-12-10) | Y |
| C-121 | D | Major → Minor (R2-R3: simulation; km² used in all first stages) | Agreed | relabel escaped_intensive; ADD treatment as share of municipal area (user, 2026-12-10) | Y (relabel escaped_intensive as log(1+escaped area); S2 not included) |
| C-122 | D | Major → Moderate (R2: 2012 matches classifier; sub-claim withdrawn) | Agreed | mechanical (restrict to year <= max(escape$year)) | Y (restrict to year <= max(escape$year)) |
| C-123 | D | Major → Moderate (R2: simulation 5-8% null rejection) | Agreed | n/a (D or N) | D (D9 on Roar: autocorrelation + Moran's I; Conley/state SEs if needed) |
| C-125 | D | Minor → Minor | Single-source (Claude; GPT withdrew alias G-122) | mechanical (report UE; describe as influence check) | Y (report UE; describe as influence check) |

Ruled out: see [ruled_out.md](ruled_out.md) (C-114 sub-claim, C-016).

## Fix-loop round 2 decisions (user, 2026-12-10)

Binding additions to the Decision column, from round-1 critic results (code-reviewer on batch 1; red-team/Fable on batch 2):
- C-001 remainder: drop municipalities in states covered by failed tiles (failed_tiles.csv + TILE_STATE_MAP) for that quarter; stop if escape match rate < 0.99.
- C-120: confirmed. RF + total-fire IV = provisional primary family, Romano-Wolf adjusted p-values; revisit after D3.
- C-103 / C-107 / C-109 / C-117: robustness columns use RF + total-fire IV (C-117 also gets RF on each restricted sample).
- C-113 extra CF variant: Poisson first stage (PPML of escaped on VPD + FE; generalized residual y - exp(xb)).
- C-118 R6: P1 forward move only (w = (1-cov)(1+1[year<2014]) / 2); P3 dropped. P2: F = 0 when no fire, ECDF over fire>0 rows.
- C-102 P-b: add VPD(t-1) control. P-c: one common year permutation across all states; report RF-t only (drop IV-t); label an inference check.
- C-118 S1: drop treatment noise; add noise to VPD; binaries get false-negative-only deletion; tables show mean estimate / baseline beside significance share.
- C-109: add joint RF with VPD at t, t-1, t-2 (keep separate-lag models).

## Fix-loop round 3 decisions (user, 2026-12-11)
- C-120 RW: muni-only studentisation for observed t and bootstrap t*; assert column sd(t*) in [0.85,1.15] and p_rw >= p_unadj for top hypothesis; table note that RW ignores quarter-level dependence; family of 8 = 4 distinct nulls noted.
- C-113 PPML-FS CF: run after headline save like D2 (failures recorded, not fatal); Table 5 shows N for each CF row; note PPML row is ever-escaped munis only.
- Mechanical (orchestrator): fingerprint includes failed_tiles.csv, diagnostics input files and script md5s; warn on stale failed_tiles.csv; ar_set_summary NA-edge; clear stale outputs+stamps per stage; PART D own set.seed(123); S1 logs muni+yq residual SD of VPD and reports median for IV; lag-IV first-stage F + persistence note.

## Results-stage review, 2026-12-12 (red-team + robustness-planner on the 2026-12-11 run, fix/2026-12-10 @ 067451b, fixest 0.14.2)

Both agents run on Claude only (no GPT call, user's choice). Full reports: `review/red_team_report_2026-12-12.md`, `review/robustness_plan_update_2026-12-12.md`. Tag = NEW, or the existing ID it extends.

| ID | Sev. | Tag | Finding (short) | Evidence | Decision (user, 2026-12-12) |
|---|---|---|---|---|---|
| RT-01 | Critical | NEW (quantifies C-120 round-3 note) | RW headline studentised with muni-only clustering. Two-way p for the same 8 estimates = .0012 to .041; SE ratio 1.24 to 2.61, worst for UE binary. UE marginal under two-way + any multiplicity correction. | 01:468-471; S1 baselines 03:397 | **Switch RW headline to two-way; keep muni-only RW as appendix column.** Supersedes round-3 C-120 studentisation. |
| RT-02 | Major | C-123 | Real-data SE inflation from quarter dependence contradicts the simulation-based drop of C-123 to Moderate. | RT-01 ratios | Re-rate after D9. |
| RT-03 | Major | NEW | TF vs UE asymmetry in S1/R6 is ordered exactly by baseline two-way p; on the magnitude criterion nothing tips within the P4 bound. | 03:736-738 | Report magnitude criteria (mean/baseline, share_below_half) as primary R6 readout. |
| RT-04 | Moderate | NEW | Headline (muni RW) and stress tests (two-way) use different inference. | 01:470; 03:397 | Resolved by RT-01 decision. |
| RT-05 | Critical | NEW (extends C-108/C-109) | UE = seguro-desemprego for rescued workers, so UE positives are the same rescue events re-geocoded to residence. TF/UE agreement is not independent corroboration; P2 models UE detection at the wrong municipality. | Lei 10.608/2002 (art. 2-C, Lei 7.998/1990: benefit paid to workers rescued in MTE inspection actions); UE source field is `rescue_year`; 05_build_outcomes.py | **Checked 2026-12-12: institutional link confirmed.** Treat TF/UE as one event stream in two geographies. Open: share of UE workers with residence = rescue municipality. |
| RT-06 | Major | C-116 | UE SE ratio pattern consistent with one operation creating correlated positives across many origin munis (hypothesis). | RT-01 ratios | Suggestion only (operation/region-quarter clustering). |
| RT-07 | Major | C-108 | P2 (attention) bound has no route: D4 is definitional and cannot give δ; R4 may reuse TF's own source. Only magnitude statement now: effects halve at δ = 0.5. | 03:626; robustness_plan D4/R4 | **R4 approved.** Use inspections that rescued nobody, if recorded, as the independent detection series. |
| RT-08 | Major | C-105 | θ = 20.10 − 28.42·s̄ > 0 iff s̄ < 0.707; scar enlargement alone predicts θ > 0. D3 can kill the escape framing but cannot license it. | First stages | D3 runs; read θ as composition toward multi-property scars only. |
| RT-09 | Fatal (escape claims) | C-101/C-102 | Confirmed on real data: 0.001254 × 28.42/20.10 = 0.0017731 vs logged 0.0017728. Implied contained IV = 19× escaped. | 01:135-175 | Framing decided after D3. No escaped/contained IV shown without the identity. |
| RT-10 | Major | C-110, C-007 | UE horse race uninstrumented (settled #1), 2 of 3 UE tests fail Holm, PPML samples differ (998 vs 2,828 munis), UE count flips at P4 bound. | 01:318-369 | Appendix only, labelled associational. |
| RT-11 | Major | NEW | Placebo (P-a/P-b/P-c), uf^yq, start-year, lags, LOSO, CF estimates not yet read; only "RF ≠ 0" licensed. | 02 checks 9-11 | Pull outputs from Roar. |
| RT-12 | Moderate | G-007, C-118 | `tipping_sd = 0` = naive baseline already not significant (stressTestR summary.R:80). Table vacuous. | 03:58, 77 | Drop Parts A-B stress table or label "baseline not significant". |
| RT-13 | Moderate | C-118 | S1 cannot fail on bias by construction; it is a power/calibration exercise. | 03:413-458 | Present S1 as power appendix. |
| RT-14 | Minor | C-109 | P4 bound 0.2 unsourced; real dating errors are one-sided (UE claim follows rescue). | 03:664-672 | Source or drop; separate bounds per outcome. |
| RT-15 | Minor | NEW | N = 5,570 × 51 exactly; 2012-2024 has 52 quarters. One national quarter missing (likely 2020Q3 via failed-tile rule). | master:327-345 | Report which quarter and why. |
| RT-16 | Minor | NEW | Escaped-IV stars likely R summary codes, not paper convention. | 04 | Set signif codes explicitly (*** .001, ** .01, * .05, † .1). |
| RT-17 | Minor | C-008 | RT-09 identity reproduces the 0.13.2 escaped IV to 4 s.f.; weak evidence 0.14.2 did not move estimates. | — | Full 0.13.2 vs 0.14.2 diff still pending. |
| PL-01 | Major | C-118 | R6 P1 never ran: skipped because `car_coverage_by_muni.csv` absent (03:604-606 prints "P1 SKIPPED"). Earlier "P1 never tips" was wrong. | 03:604-606 | **Run D1, then rerun R6 with P1** (P2/P4 rerun with it). |
| PL-02 | Moderate | NEW | P2 bound proposal: fire-induced share of no-rescue inspections across fire-rank bins, slope through origin, state-block bootstrap upper limit (B = 2000, seed 123). | robustness_plan_update | Approved with R4. |
| PL-03 | Minor | C-102 | P-a/P-b/P-c coded (02:177-348) but outputs not yet reviewed; P3 (enforcement-capacity injection) remains dropped by earlier decision. | 02:177-348 | Read outputs; P3 stays dropped. |

### Decisions, 2026-12-12 (user)
- RW headline switches to two-way clustering; muni-only RW moves to an appendix column (RT-01).
- Approve Roar diagnostics in order D3, D4, D9, D1, D7, D6, D8 (one `open` job), and R4.
- Rerun R6 with P1 after D1.
- Kill-or-move-forward slide for the Wednesday meeting, updated once D3/D4 land.
