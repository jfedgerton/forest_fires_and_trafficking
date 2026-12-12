# Robustness plan: replication/escape (commit 413d80c)

Source: robustness-planner agent, Stage 4. Saved verbatim by the orchestrator (the agent had no write tool). Design only; nothing has been run.

## Summary: the 3 checks most likely to change the conclusion
1. **R1, composition test (C-101, C-102, C-110).** With one instrument, the escaped IV is just the reduced form divided by the escaped first stage. So the only escape-related thing the data can show is whether VPD changes the *mix* of fire (more escaped area than its usual share). If it does not, the "escape mechanism" wording has to go, whatever else happens.
2. **R2, regional FE and instrument definition (C-103).** The `uf^yq` fixed effects have never been run, and the project has already flagged an exclusion problem with this instrument. If the reduced form disappears under regional seasonality, every IV result falls with it.
3. **R3 and R4, CAR coverage (C-104) and enforcement detection (C-108).** If CAR covers only 11 states, about half the sample has escaped = 0 by construction. If VPD moves inspections, the outcome measures detection, not forced labour.

## Shared definitions (used in every failure criterion)
- **The quantities that can be identified.** The reduced form β_RF (outcome on `vpd_max_q`) and the total-fire IV β_tot = RF/π_tot. Escaped and contained IVs are reported only as rescalings of these.
- **Composition parameter θ.** The first stage of (escaped_area − s̄·total_area) on VPD, with muni + yq FE. Here s̄ is the area-weighted escaped share of total fire in the estimation sample. θ = 0 means VPD scales fire up proportionally, so the escape label carries no information. θ ≠ 0 is necessary for an escape story but not sufficient: the exclusion restriction still pools all fire channels.
- **"Material change"** means any one of: sign flip; the point estimate leaves the baseline 95% CI; |Δβ| > 50% of baseline; or the 95% CI crosses 0 when the baseline excluded it.
- Seed 123 throughout. Every result reports nobs, the number of municipalities, and the number of fits that failed.

## Part 1: cheap Roar diagnostics (run first; they settle the conditional severities)

| # | Diagnostic | Finding | Spec | Weakens claim if | Strengthens claim if | Cost |
|---|---|---|---|---|---|---|
| D1 | Which CAR states are on Roar | C-104 | `ls data/car`; "Cached CAR for" lines in the classify log; share of uncovered fire area by state; share of fire-positive muni-quarters with escaped + contained = 0, by state | Fewer than 27 states, or a state with uncovered share near 1 → structural zeros, C-104 Critical | All 27 present (MS included) and uncovered share does not jump at state borders | <5 min |
| D2 | Merge match and coverage | C-001, C-005, C-006 | `range(escape$year)`; match rate by year; `failed_tiles.csv` / `n_failed_tiles`; `intersect(names(panel), names(escape))` | Match <99% in any year, failed tiles >0, or 2025+ rows zero-filled | 100% match, no failed tiles, no name collisions | <5 min |
| D3 | First stages by fire type and the composition parameter | C-101, C-102 | FS for escaped, contained, uncovered and total (KP F, effective F); check that RF = π_esc·IV_esc holds exactly; θ with clustered CI | θ CI includes 0 → no evidence of an escape-specific shift; any FS with F < 10 | θ > 0 with a CI excluding 0 and all F > 10 (still not an identification of escape-specific effects) | <10 min |
| D4 | `inspected` vs `tf_binary`; does an inspections file exist | C-108 | Compare the two sums (06:309-311); check `inspections_by_mun_month.dta` exists and its year coverage | Sums equal → `inspected` is the outcome, and the inspection-conditioned subsample is invalid | Sums differ by a lot and the independent file exists | <5 min |
| D5 | nobs by model | C-007, C-011 | Table of nobs and N munis for every model in `all_models`; PPML/CF vs OLS/IV | PPML/CF sample <50% of the OLS sample → cross-estimator comparisons are invalid | Samples within 5% | <5 min |
| D6 | CAR overlap among multi-CAR scars | C-106 | For scars labelled escaped: share whose matched polygons overlap each other by more than 50%, or are duplicates; CAR status mix, by state | More than 20% of escaped labels driven by overlap or duplicates → Critical | Less than 5% | 30 to 60 min (GeoPandas) |
| D7 | Contained area outside its single polygon; parcel size | C-105 | Share of contained scar area lying outside the matched polygon; CAR polygon-area distribution by state | More than 25% of contained area outside the polygon → label inverted relative to the construct | Less than 5% | 30 to 60 min |
| D8 | Monthly scar splitting | C-112 | Share of scars touching a scar from the previous month (8-connected) | More than 10% of area in chains that cross months | Less than 2% | ~1 h |
| D9 | Joint spatial and serial dependence | C-123 | Lag-1 autocorrelation of state-quarter means of residualised VPD and of RF residuals; Moran's I of residualised VPD across municipalities | AR(1) > 0.5 or Moran's I > 0.3 → C-123 Major; Conley/state SEs required | Both small | <15 min |
| D10 | Run health | C-002, C-003, C-118 | Valid bootstrap count (log); LOO fits that succeeded; baseline p-value of the naive escaped coefficient | Fewer than 500 valid draws, or a naive baseline that is not significant (the stress-test tipping points are then meaningless) | 500/500 and a significant baseline | <5 min |

## Part 2: robustness section

| # | Check | Threat addressed | Procedure (brief) | Failure criterion | Priority | Cost |
|---|---|---|---|---|---|---|
| R1 | Estimand reframe and composition test | C-101, C-102, C-110 | θ plus β_RF and β_tot for TF and UE; drop "placebo" wording; horse race with uncovered area added, a Wald test of equal coefficients, on the common sample | θ CI includes 0 → remove escape-specific claims | Must | local-scale on Roar, <30 min |
| R2 | Instrument FE and VPD definition, with a lead | C-103 | FE: `uf^yq`, `muni^qoy`, biome^yq; VPD: max, mean, excess3, anomaly from muni-quarter climatology; lead VPD_{t+1} | Material change in β_RF under `uf^yq`, or a significant lead with ≥50% of the contemporaneous magnitude | Must | Roar, ~1 h |
| R3 | Restrict to CAR-covered units | C-104, C-117 | Keep only D1 states, or municipalities with pre-treatment CAR coverage ≥ {0.25, 0.5, 0.75}; recompute s̄, θ, β | θ or β_RF changes materially | Must (conditional on D1) | Roar, <30 min |
| R4 | Enforcement and detection channel | C-108 | Regress independent inspections (D4 file) on VPD with the same FE; refit with rescues per inspection as the outcome | Inspections reduced form p < .05 with the same sign → restrict wording to "recorded rescues" | Must (new data source: needs approval) | Roar, ~1 h |
| R5 | Classifier decision sweep | C-105, C-106, C-112, G-118 | Re-run classification over: overlap ≥{any, 10%, 25%}; min pixels {1, 2, 5}; 4 vs 8 connectivity; CAR dedup/active only; cross-month merge; escape = area onto unregistered land | θ changes sign or significance in ≥ 1/3 of variants | Must | Roar, heavy |
| R6 | Systematic measurement-error injection (stressTestR) | C-105, C-107, C-108, C-118 | 4 confounded processes (appendix); refit RF, total IV, θ and horse race; sweep δ | Tipping δ at or below a plausible bound (appendix) | Must | Roar, ~25 core-h |
| R7 | Sample window and timing | C-107, C-109, C-122 | Start years 2012/2014/2016/2019; split at 2019; lags 0 to 2 for TF and UE | Material change in 2016+, or lag 1 dominates lag 0 for UE | Must | Roar, <1 h |
| R8 | Dependence-robust inference and permutation | C-123, C-113, C-119 | Conley SEs at 100/250/500 km with lag 4; state-cluster wild bootstrap; block permutation, 2,000 draws; analytic AR set | RF p > .05 under Conley 250 km, wild bootstrap or permutation; or AR set unbounded | Must | Roar, ~4 core-h |
| S1 | Repair the classical stressTestR run | C-118, G-007, G-121 | Perturb RF, IV and θ (not only naive models); grid in within-muni SD units; flips for binaries; sign and 50%-magnitude criteria | Tipping at ≤ 0.25 within-SD | Should | Roar, ~10 core-h |
| S2 | Treatment scale and leverage | C-121, C-110 | Share of muni area, log, binary, scar count; drop top 1% of municipalities by area | θ or horse-race sign flips | Should | <30 min |
| S3 | How uncovered fire is handled | C-117, G-116 | Uncovered as a 3rd regressor; pooled with contained; threshold grid 0 to 1 on pre-treatment coverage; ratio of sums | Material change in θ | Should | <30 min |
| S4 | Spatial interference | C-116, G-001 | Replace the state LOO mean with the queen-contiguity lag of neighbours' VPD in the RF (SLX) | Neighbour VPD significant and own β_RF falls >50% | Should | <30 min |
| S5 | Influence | C-125, G-122 | Leave out one state, one biome or one year; drop top 1% by DFBETA; TF and UE | Any single drop gives a material change | Should | ~1 h |
| S6 | CF-Poisson and PPML repair | C-113, C-007 | Poisson or two-part first stage; state block bootstrap, 2,000 draws; percentile CI throughout; PPML on the OLS common sample | CF and IV disagree in sign, or PPML on the common sample changes materially | Should | ~3 core-h |

**Optional (one line each):**
- Specification curve over all arbitrary-inventory dimensions (FE × VPD × window × scale × outcome form).
- Fire-season quarters instead of calendar quarters.
- Main-pipeline control sets.
- Joint vs outcome-specific samples (G-117).
- Bootstrap with 2,000 draws.
- Seed reset per section.
- Placebo outcome (non-rural rescues, if a sector code exists).
- Adaptive AR grid (also fixes C-004).

## Appendix: procedures

**R1.**
- Compute s̄ = Σescaped/Σtotal on the estimation sample.
- θ: `feols(I(escaped - sbar*total) ~ vpd_max_q | code_muni + yq)`. Get the CI by state block bootstrap (B = 2,000, seed 123) so it accounts for s̄ being estimated.
- Report β_RF and β_tot as the headline estimates, and escaped/contained IVs only as β_tot·π_tot/π_k.
- Horse race: escaped + contained + uncovered, naive OLS, Wald test H0: β_esc = β_con. Label it associational.

**R2.**
- Run all FE × VPD combinations for both outcomes and for the RF, total IV and θ.
- Lead: add VPD_{t+1} next to VPD_t in the RF.
- Placebo timing: outcome at t−1 on VPD_t.

**R3.** Coverage share = CAR polygon area / municipal area. It is fixed in time from the snapshot, so it is not realised fire, but C-107 still applies. Recompute every constructed variable inside the restricted sample.

**R5.**
- Re-run `03_classify_fires.py` and then `04_aggregate` per variant. One factor at a time (about 10 variants), plus a "strict" combination: overlap ≥25%, min pixels 5, dedup, cross-month merge.
- The "area onto unregistered land" variant changes the construct. It needs approval.
- Report the escaped share, θ and β_RF for each variant.

**R6. Systematic measurement-error injection (stressTestR).**
- Implement each process as a custom `perturb`. After every perturbation, recompute escaped/contained/total, s̄, binaries and log1p, then refit.
- Statistics: β_RF, β_tot, θ, and the horse-race Wald p.
- 200 replications per grid point.
- Abort and report if more than 5% of fits fail.
- Tipping points are reported only as observed grid crossings, with the search range. Because of G-007, "none found" is reported as "not found in [0, δ_max]" and never as Inf or NA.
- Criteria: CI covers 0 in ≥50% of reps; sign flip in ≥50%; |β| below 50% of baseline.

| Process | Mimics | Mechanism | δ grid | Plausibility bound |
|---|---|---|---|---|
| P1 | Escape misclassification tied to CAR coverage and SICAR vintage (C-105, C-107) | Binomial thinning moves escaped area to contained with prob δ·w_m, where w ∝ (1 − coverage_m) × (1 + 1[year < 2014]); the reverse move for small-parcel municipalities | 0, .05, .1, .2, .3, .5, .75, 1 | D7 share |
| P2 | Fire-induced detection (C-108) | Delete positive TF and UE events with prob δ × fire-area quantile_mt | 0, .05, .1, .2, .3, .5 | D4/R4 |
| P3 | Under-reporting tied to enforcement capacity | Delete positives with prob δ × distance to the regional labour-office / state capital (standardised). Needs muni centroids. Remote municipalities also burn more | 0, .05, .1, .2, .3, .5 | 0.3 |
| P4 | Raid start-date misdating (C-109) | Shift event quarter ±1 with prob δ | 0, .1, .2, .3, .5 | 0.2 |

If centroids are not in the panel, P3 is dropped, and the plan states that explicitly.

**R8. Permutation.**
- Unit of permutation: state × year block of residualised VPD. Within each state, permute which year's 4-quarter VPD block goes with which year, and apply the same permutation to every municipality in the state.
- This keeps spatial correlation, seasonality and within-year serial structure, and breaks the link between timing and outcome.
- B = 2,000, seed 123.
- Statistic: studentised β_RF (two-way clustered t). Secondary: β_tot and θ.
- p = (1 + #{|t*| ≥ |t|}) / (1 + B).
- Fallback if there are too few distinct permutations in small states: pool states by biome.

**R8. Other inference.**
- Conley SEs via `fixest` `vcov_conley`, which needs lat/lon.
- Wild cluster bootstrap at state level (27 clusters), Webb weights, 9,999 draws.
- KP F reported, with an F < 10 gate before any IV estimate.
- AR set by analytic inversion. Report whether it is bounded, disjoint or empty.

**S1.**
- Grid = {0, .1, .25, .5, 1, 2} × the within-municipality SD of each variable.
- Binary outcomes get symmetric flips at rates {0, .01, .02, .05, .1}.
- 500 replications.
- Estimators: RF, total IV and θ, plus the naive models for continuity.

**stressTestR fit.** It fits R6 and S1, both of which use custom perturb and estimator functions. It does not fit R5, because the classifier reruns happen upstream in Python, or R8 (permutation). The package must be pinned to commit 7bb3420 or later, and the G-007 workaround applied.

## Which items fix agreed findings and which are new methods (approval needed)

**Fix agreed findings with standard tools:**
- R1, R2 (FE and VPD definitions; the lead is a timing placebo), R3, R5 (excluding the construct-changing variant), R7 (window part), R8 (Conley, wild bootstrap, AR)
- S1, S2, S3, S5, S6, and D1 to D10

**Suggestions from the debate's unimplemented list (need user approval):**
- R4: reads the new inspections file.
- R6: the systematic injection designs.
- R7: lagged exposure.
- R8: the permutation test.
- R5: escape redefined as fire crossing onto unregistered land.
- S4: neighbours' VPD.
- The placebo outcome.

**Novel, needs approval:**
- A second instrument (for example VPD × pre-period CAR density, or wind direction × neighbour parcel) to just-identify a two-endogenous escaped-vs-contained IV. This is the only route to an escape-specific causal effect, and it brings its own exclusion assumption.
- Partial-identification bounds on β_esc under misclassification rates calibrated from D6/D7.

## Estimated Roar needs

| Job | Cores | Walltime | Partition |
|---|---|---|---|
| D1 to D10 diagnostics | 1 to 4 | 2 h | open |
| R1 to R3, R7, S2 to S5 | 8 | 3 h | open |
| R8 permutation (2,000 × ~3 s × 2 outcomes) plus wild bootstrap | 16 | 2 h | open (checkpoint every 250 draws) |
| R8 Conley (~290k rows, 3 cutoffs) | 4, 32 GB | 3 h | open |
| R6 (4 processes × ~7 δ × 200 reps × 4 statistics) | 32 | 2 h (~25 core-h) | open (checkpoint per grid point) |
| S1 | 16 | 1.5 h | open |
| S6 CF bootstrap | 16 | 1 h | open |
| R5 classifier reruns (~10 variants) | 8 to 16 per variant, array | about the original classify walltime per variant (check the log); likely 8 to 24 h each | basic (long and non-preemptible) |

Before any Roar job: push, then run `git pull --ff-only` in the Roar clone. The compute setting is roar, so jobs go through roar-runner.
