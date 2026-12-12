# Code review (mechanical correctness): replication/escape at commit 413d80c

Source: code-reviewer agent, Stage 1 (blind). Saved verbatim by the orchestrator.

**Executive summary**
- I could not run anything on real data: it lives on Roar behind MFA. Every data-dependent claim below is **Suspected**, and each one names the check that would settle it. The **Confirmed** findings come from a synthetic harness run with fixest 0.14.2 and data.table 1.18.6.1, seed 123: `review/test_escape_mechanics.R`.
- The biggest risk is in master.R. It redoes the escape merge itself, without the match-rate and code-length checks that `04_aggregate_to_panel.py` has, and then fills every unmatched row with 0. A failed key match, a year outside escape coverage, or a month where all tiles failed all become "no fire" with no warning.
- **Confirmed:** the control-function residual assignment `dt[, resid := residuals(fs)]` errors whenever feols drops any row (an NA instrument or a singleton). Inside the bootstrap that error is swallowed, so all 500 draws come back NA.
- **Confirmed:** the Anderson-Rubin confidence sets are cut off at the grid edges. An accepted set that reaches the edge is reported as a bounded interval.
- Several things are correct: the cluster bootstrap design (T5 below), re-estimating the first stage in every draw, setting the seed before the first draw, and key uniqueness in escape_quarterly.
- **Verdict: trust after fixes.** The run is not trustworthy until checks C-001 to C-003 are run on Roar.

---

## Findings (most severe first)

### C-001 · Critical · master.R:64-81 · Unmatched escape rows are silently filled with 0 (no match-rate or coverage check)
- **Code:**
  ```r
  merged <- merge(panel, escape, by = c("code_muni","year","quarter"), all.x = TRUE)
  merged_esc <- merged[year >= 2012]
  for (v in escape_vars) { if (v %in% names(merged_esc)) merged_esc[is.na(get(v)), (v) := 0] }
  ```
- **Issue:** Any panel row with no escape match gets every escape variable set to 0. That includes `pct_escaped`, `max_scar_km2` and `max_properties_crossed`. Three different situations end up looking the same as "no fire":
  1. **Key mismatch.** For example, panel `code_muni_7` is not really 7 digits, or escape codes are 6-digit IBGE codes. The Python step guards against this with a "FATAL: Municipality code length mismatch" check and a match-rate warning. master.R repeats the merge and skips both.
  2. **Years outside escape coverage.** `03_classify_fires.py` defaults to `--start_year 2012 --end_year 2024`. Panel rows after 2024, or for any years the classifier did not run, become 0.
  3. **Missing months.** When every tile fails in a month, `03_classify_fires.py` hits `continue` (around line 594) and writes no rows. Those muni-months become 0. Months with only some tiles failed get sums that are too low, and the flag for that (`n_failed_tiles`) is never used in R.
- **Failure scenario:** With a total key mismatch, every escape variable is 0. feols then fails with "not a single explanatory variable is different from 0" (Confirmed, T7), the tryCatch returns NULL, and the analysis continues with missing models. With a partial mismatch or missing months, the treatment carries false zeros: classical-looking measurement error that biases the naive models toward zero and is correlated with time in the IV.
- **Check to settle it:** Run these before the fill loop on Roar.
  - `merged_esc[, .(match = mean(!is.na(n_total_scars))), by = year]`
  - `range(escape$year); range(panel$year)`
  - `escape[, .N, by = .(year, quarter)][order(year, quarter)]` (look for empty quarters)
  - `setdiff(unique(escape$code_muni), unique(panel$code_muni))`
  - `table(nchar(panel$code_muni_7)); table(nchar(escape$code_muni))`
  - Read `failed_tiles.csv`.
- **Fix:** Before filling, create `has_escape_row <- !is.na(n_total_scars)`. Assert that the escape munis matched is at least about 99%. Restrict to `year %between% range(escape$year)`. Set any quarter with `n_failed_tiles > 0` to NA instead of 0.

### C-002 · Critical (conditional) · 01_analysis.R:195 and 213 · `residuals()` length mismatch: every bootstrap draw fails silently, or the pipeline aborts
- **Code:**
  ```r
  boot_dt[, resid_fs := residuals(fs_b)]                 # inside tryCatch(..., error = function(e) {})
  ...
  merged_esc[, resid_fs_full := residuals(fs_full)]      # NOT in tryCatch
  ```
- **Issue:** `residuals.fixest` defaults to `na.rm = TRUE`. It returns residuals only for the rows feols kept, which excludes NA `vpd_max_q` rows and singleton FE rows. Assigning that vector with data.table's `:=` errors when the lengths differ.
- **Evidence (Confirmed, T3/T4):**
  ```
  T3 nrow: 481  length(residuals): 478
     ERROR: Supplied 478 items to be assigned to 481 items of column 'res'.
  T4 bootstrap valid draws: 0 /5; sd: NA
  ```
- **Failure scenario:** If `vpd_max_q` has any NA in the analysis sample, or the first stage drops a singleton (for example, a muni left with one quarter after the NA drop at master.R:84):
  - All 500 × 2 bootstrap fits run and fail without a message.
  - Line 213 then stops the whole pipeline. `all_models.rds` is never saved, because the save is at 01:327, and 02, 03 and 04 never run.
  - A run that finished is therefore indirect evidence that no rows were dropped. Read the log for "Valid bootstrap iterations: 500 / 500".
- **Check to settle it:** `merged_esc[, sum(is.na(vpd_max_q))]`, `nobs(feols(escaped_area_km2 ~ vpd_max_q | code_muni + yq, merged_esc)) == nrow(merged_esc)`, and the "Valid bootstrap iterations" line in the log.
- **Fix:** Use `residuals(fs_b, na.rm = FALSE)`, which pads with NA. Replace `error = function(e) {}` with code that logs `conditionMessage(e)` and counts failures. Stop if fewer than, say, 95% of draws are valid.

### C-003 · Major · 01_analysis.R:186-206, 221-227 · Bootstrap statistics use whichever draws survived; the share that survived is never saved or reported in the table
- **Code:** `}, error = function(e) {})`, then `sd(bmat[, "escaped_area_km2"], na.rm = TRUE)` and `quantile(..., na.rm = TRUE)`.
- **Issue:** Failed draws are dropped with no minimum threshold. Draws are more likely to fail in unusual resamples (for example, non-convergence when few non-zero munis are drawn), so the survivors are not a random subset. That biases the SE and CI. The valid count is only printed with `cat` and is not saved. The out-of-scope 04_tables.R:226 prints `N_BOOT` (500) as "Bootstrap replications" whatever the true count. If `cf_full` fails, `cf_poisson_*` is never stored (01:239), and 04 quietly falls back to the bootstrap median as the point estimate. Convergence of `cf_b` (`cf_b$convStatus`) is never checked.
- **Check to settle it:** `sapply(readRDS(".../cf_bootstrap_results.rds"), function(m) colSums(!is.na(m)))`.
- **Fix:** Save the valid count with the results, require a minimum, and record non-converged draws as NA.

### C-004 · Major · 02_robustness.R:240-268 and 274-299 · AR confidence set is cut off at the grid edges and reported as bounded
- **Code:**
  ```r
  grid <- seq(beta_hat - 5*abs(beta_hat), beta_hat + 5*abs(beta_hat), length.out = 200)
  in_ci <- grid[ar_pvals > 0.05 & !is.na(ar_pvals)]
  ar_ci <- c(min(in_ci), max(in_ci))
  ```
- **Evidence (Confirmed, T9):** When every grid point is accepted, the code reports `[-1, 1]`, which is just the grid bounds. With a weak instrument, the true AR set is wider or unbounded.
- **Further problems:**
  - Taking `[min, max]` hides AR sets that are not one interval (unions of intervals).
  - An empty set and an unbounded set get the same message ("empty or unbounded").
  - For binary outcomes nothing is printed when the set is empty.
  - Grid points where the fit failed (NA) are treated as rejected.
- **Check to settle it:** In the saved AR results, test whether `ci_low == min(grid)` or `ci_high == max(grid)`. Also check whether `ar_pvals[1] > .05` or `ar_pvals[200] > .05`.
- **Fix:** Flag an edge hit as "unbounded at the grid limit" and widen the grid. Save the full `(grid, p)` vector.

### C-005 · Major · master.R:65-67, 77-80 · Columns in both panel and escape get .x/.y suffixes; the fill loop and models then skip them without warning
- **Code:** `merge(panel, escape, by = ..., all.x = TRUE)` and `if (v %in% names(merged_esc))`.
- **Evidence (Confirmed, T6):** `merged names: code_muni year quarter escaped_area_km2.x escaped_area_km2.y`
- **Failure scenario:** Suppose `analysis_panel` already has a column such as `total_fire_area_km2`, `max_scar_km2` or `pct_escaped` (fire variables from the main project). Then that variable is never filled with 0, and every model that uses it errors. The tryCatch returns NULL and the table is missing columns. If the column is `escaped_area_km2`, 01:211 stops the run, so that case at least fails loudly.
- **Check to settle it:** `intersect(setdiff(names(panel), c("code_muni","year","quarter")), names(escape))` should return an empty vector.
- **Fix:** Add `stopifnot(length(that) == 0)`.

### C-006 · Major · master.R:65 · Key uniqueness and row count are never checked around the merge
- **Issue:** escape_quarterly is unique on (code_muni, year, quarter) by construction: the Python step groups by exactly those keys. The panel's uniqueness is never checked. Any duplicate on the left is carried through, and the row count before and after the merge is not compared.
- **Evidence:** I confirmed (T8) that a duplicated key grows the row count: 3 rows become 4.
- **Check to settle it:** `panel[, .N, by = .(code_muni, year, quarter)][N > 1]`, `escape[, .N, by = .(code_muni, year, quarter)][N > 1]`, and `nrow(merged) == nrow(panel)`.
- **Fix:** Add `stopifnot(!anyDuplicated(...))` on both inputs and assert `nrow(merged) == nrow(panel)`.

### C-007 · Major · 01 (all fepois calls) vs feols · PPML runs on a very different sample from OLS and IV; the "nosing" PPML variant gives the same point estimate
- **Evidence (Confirmed, T2):** fepois by default drops FE groups whose outcome is all zero: `fepois nobs default: 408 none: 481`, with identical coefficients (`0.3775436 0.3775436`). The tf and ue counts are rare events, so most municipalities are probably all-zero and get dropped from the PPML models only.
- **Consequences:**
  - Naive PPML, horse-race PPML, the CF-Poisson bootstrap and point estimate, and the stress-test PPML are estimated on the munis with any event.
  - OLS and IV use all munis.
  - Comparing PPML with OLS or IV mixes a change in estimator with a change in sample.
  - `naive_ppml_nosing_*` and `hr_ppml_nosing_*` only change N and the SEs, not the point estimates.
- **Check to settle it:** `nobs(all_models$naive_ppml_tf)` vs `nobs(all_models$naive_ols_count_tf)`, and `merged_esc[, any(tf_count > 0), by = code_muni][, mean(V1)]`.
- **Fix:** Report N for every model. If comparability matters, re-estimate OLS on the PPML sample.

### C-008 · Major · 01:29-63, 95-108, 148-156 · How singletons are removed depends on the fixest version, which is not pinned
- **Evidence (Confirmed on local fixest 0.14.2, T1):**
  ```
  NOTE: 1/0 fixed-effect singleton was removed (1 observation).
  T1 feols nobs default / none: 480 481  coef equal: TRUE
  ```
  So in 0.14.2 the comment "With singleton removal (default)" is accurate. The default `fixef.rm` has changed across fixest releases, and the version on Roar is not recorded. The OLS point estimates are the same either way, so the "nosing" OLS models differ only in N and SE. That makes them a weak robustness check.
- **Check to settle it:** `packageVersion("fixest")` on Roar, and `nobs()` of each default/nosing pair.
- **Fix:** Log `sessionInfo()` at the start of master.R and pass `fixef.rm` explicitly.

### C-009 · Major · master.R:120-123 (with 03:13-19) · An uncaught error in any script stops the master run, so later scripts and tables never run; 03 installs a package at run time
- **Issue:** `source()` runs in sequence and nothing catches errors at the master level.
  - 03 calls `remotes::install_github("jfedgerton/stressTestR")` at run time. If the compute node has no internet or hits a GitHub rate limit, `library(stressTestR)` errors. The stress results and all of 04 are then lost, and the version installed is not fixed.
  - The same applies to C-002 at 01:213.
  - Inside 03, `tipping_points` errors are swallowed (03:237-239). The tipping summary CSV can then be empty with no warning.
- **Check to settle it:** Search the .err logs for "Sourcing 04_tables.R", and check `nrow(fread(".../stress_tipping_summary.csv"))` against `length(stress_results)`.
- **Fix:** Install stressTestR ahead of time at a pinned commit. Stop if `length(tp_results) < length(Filter(Negate(is.null), stress_results))`.

### C-010 · Moderate · 03_stress_test.R:89-91, 160-173 · stressTestR API and copy behaviour are unverified (Suspected)
- **Issue:** stressTestR is not installed locally and has no clone in `~/github`, so I could not check:
  - the `measurement_error(d, var, sd =)`, `parameter_grid`, `stress_test(..., seed, workers, assumptions)` and `tipping_points(s, "error_sd", criterion = "significance", probability = 0.5)` signatures;
  - whether the result has a `tipping_value` column.
- **Failure scenarios:**
  - A signature mismatch is caught by tryCatch, NULL is stored, and the run continues.
  - `merged_esc` is a data.table. If `measurement_error` changes `d` by reference (`set()` or `:=`), every later replication and 04 see perturbed data.
- **Further notes:**
  - The treatment perturbation does not floor at 0, so areas can go negative.
  - The noise SD is in absolute km² (0 to 2), applied the same way to zero-filled rows. This is a design choice; I am only noting it.
- **Check to settle it:** Print `args(stressTestR::measurement_error)` and `args(stressTestR::tipping_points)`. Compare `digest::digest(merged_esc)` before and after 03. Check `sapply(stress_results, is.null)`.

### C-011 · Moderate · master.R:84 · The NA drop only uses the binary outcomes, so samples can differ across models
- **Code:** `merged_esc <- merged_esc[!is.na(tf_binary) & !is.na(ue_binary)]`
- **Issue:** NAs in `tf_count`, `ue_count`, `*_log1p` or `vpd_max_q` are handled by each model's own listwise deletion. Naive OLS (no instrument), IV, AR and descriptives could then sit on different N, though C-002 means an NA in vpd would stop the run at 01:213.
- **Check to settle it:** `merged_esc[, lapply(.SD, function(x) sum(is.na(x))), .SDcols = c(count_dvs, log1p_dvs, "vpd_max_q")]`
- **Fix:** Build one analysis sample with `complete.cases` on every model variable.

### C-012 · Minor · 02_robustness.R:105-107 · The uncovered share is an unweighted mean of quarterly ratios, not a share of fire area
- **Code:** `mean(uncovered_area_km2 / total_fire_area_km2)`
- **Issue:** The comment says ">50% of fire area is uncovered", but a tiny-fire quarter counts as much as a big one. The area-weighted version is `sum(uncovered)/sum(total)`.
- **Check to settle it:** Compare the number of munis kept under each definition.

### C-013 · Minor · master.R:109-111, 21 · `script_dir` always falls back to the hard-coded Roar path under Rscript
- **Evidence (Confirmed, T10):** Under Rscript, `sys.frame(1)$ofile` gives `"ERROR"`, so `script_dir` is always `/storage/work/jfe4/.../replication/escape`. Running master.R from another clone (for example `~/github`) sources the Roar copies of 01-04, which may be stale, or fails `stopifnot`.
- **Also:**
  - `BASE_DIR` is hard-coded.
  - `zcat` is not available on macOS by default (`fread` can read .gz directly).
  - The path is unquoted inside `cmd`.

### C-014 · Minor · 02:13-15 · Run on its own (`master.R robust`), 02 reads `all_models.rds` from disk without checking where it came from
- **Issue:** That file could come from an earlier run on different data. Each selective run also overwrites shared files in `OUT_DIR`.
- **Fix:** Store a hash of the data and the commit inside each RDS and compare on load.

### C-015 · Minor · 01:197-198 · The bootstrap's second stage computes two-way clustered vcov in every draw but never uses it
- **Issue:** The vcov is computed and thrown away, which wastes compute. The bootstrap resamples by municipality only, while every other model clusters two ways (`code_muni + yq`), so the CF inference is not comparable. The 04 table note does say "Municipality" clustering.

### C-016 · Minor · master.R:91 · State code taken from the first two digits relies on 7-digit IBGE codes
- **Issue:** This is correct for 7-digit codes and wrong for anything else. It feeds the leave-one-out by state and the spatial lag.
- **Check to settle it:** `sort(unique(merged_esc$state_code))` should be a subset of the 27 UF codes (11-53).

### C-017 · Minor · 02:366-380 · The LOO summary breaks if every LOO fit failed
- **Issue:** `min()`/`max()` on an empty vector returns Inf with a warning, and `all(logical(0))` returns TRUE, so the log prints "All significant at .05: TRUE".
- **Fix:** Guard with `nrow(loo_tf) > 0`.

---

## Checked and found correct
- **Cluster bootstrap:** resampling municipalities with replacement and duplicating rows by join is valid. Sharing the `code_muni` FE across duplicated munis gives exactly the same coefficients as unique per-draw FEs (Confirmed, T5: `0.4528749 0.4528749`).
- **First stage:** re-estimated in every draw (01:193).
- **Seed:** `set.seed(123)` at master.R:26 comes before the first random draw (01:188). 03 passes `seed = 123` and `workers = 1`. fixest is single-threaded.
- **Key types:** escape_quarterly is unique on its keys by construction (`groupby(["code_muni","year","quarter"])`). geobr's float codes such as `1100015.0` become integers cleanly through `as.integer`.
- **Fill order:** the 0-fill comes after the 2012 filter and before the outcome NA drop. The order itself is fine; the problem is C-001.

---

## Row-count ledger (expected counts only; real counts need Roar)
| Stage | N in | N out | Expected? |
|---|---|---|---|
| fread panel | n/a | logged at master:50 | unknown |
| merge all.x (master:65) | nrow(panel) | must equal nrow(panel) | not asserted (C-006) |
| year >= 2012 (master:68) | nrow(merged) | logged | yes, if no NA years |
| outcome NA drop (master:84) | | logged | unknown |
| fepois default | analysis N | drops all-zero munis | large drop expected (C-007) |
| feols default | analysis N | drops singletons, plus NA vpd in IV | small |

## Merge audit
| Join | Keys | Left unique | Right unique | Relationship | Unmatched left | Unmatched right |
|---|---|---|---|---|---|---|
| master:65 panel × escape | code_muni (from code_muni_7), year, quarter | not checked | yes (groupby) | intended many-to-one / one-to-one | filled with 0, never counted (C-001) | dropped, never counted |
| 01:191 bootstrap join | code_muni | boot_key has duplicates by design | n/a | one-to-many, cartesian allowed (correct) | none | none |

## Model N audit
I could not compute this without data. Run on Roar: `sapply(Filter(Negate(is.null), c(all_models, robust_models)), nobs)` vs `nrow(merged_esc)`. Expect PPML N to be well below OLS N, and nosing N to be at least default N.

## Test harness
`review/test_escape_mechanics.R`: synthetic data, seed 123, runs locally. Tests T1-T10 cover singleton removal (T1), fepois dropping all-zero groups (T2), the residual length bug and the bootstrap swallowing errors (T3/T4), bootstrap FE equivalence (T5), merge suffixes and duplicate-key growth (T6/T8), the all-zero regressor error (T7), AR truncation (T9) and the `ofile` fallback (T10).
