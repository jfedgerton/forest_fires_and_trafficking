# Debate round 1: mechanical rows (Claude code-reviewer)

Saved by the orchestrator from the agent's report. Scratch: /private/tmp/claude-501/s/244668888156/scratchpad/debate_r1.R

| ID | Position | Severity view | Evidence/reason |
|----|----------|---------------|-----------------|
| G-001 | ADOPT | Keep Critical (spatial_lag_* models only; headline unaffected) | Reproduced on synthetic data: (10,20,30) gives 25,25,25 (correct 25,20,15); (5,7) gives 7,7 (correct 7,5). Lag = LOO mean of the lowest code_muni in the group (merge sorts). Constant within state-quarter, so FE don't absorb it. Silent. |
| C-001 | KEEP | Keep Critical | No match/coverage/failed-tile check at master:65-81; n_failed_tiles unused; pct_escaped 0/0 set to 0 (04_aggregate:84-88). |
| C-002 | KEEP | Lower to Moderate | Mechanism confirmed (399 vs 401). Any data that triggers it also crashes 01:213, outside tryCatch, so it fails loudly and cannot silently produce wrong numbers. |
| C-003 | KEEP | Keep Major | all(logical(0))=TRUE; empty handler 01:202; LOO only appends successful fits; 04:228 prints N_BOOT. |
| C-004 | KEEP | Keep Major | Fixed grid 02:240; [min,max] 02:259-261/292; binary branch silent when empty. |
| C-005 | KEEP | Keep Major (conditional) | Synthetic: shared column becomes .x/.y and the fill loop skips it. Roar check needed. |
| C-006 | KEEP | Keep Major | No uniqueness/row-count assertion; risk is on the panel side. |
| C-007 | KEEP | Keep Major | Synthetic: fepois nobs 390 vs 401; identical coefficient 0.15787720. |
| C-008 | KEEP; withdraw the C-114 sub-claim | Lower to Minor | perfect_fit removes singletons in 0.14.2 (feols 400/400/401; fepois 400/400/401). Coefficients equal; SEs differ only in the small-sample adjustment. Version pinning still valid. |
| C-009 | KEEP | Lower to Moderate | Failure is loud (crash), not silent; the real issue is reproducibility (unpinned stressTestR). |
| G-007 (=C-010) | KEEP C-010 as Suspected; do not ADOPT G-007 | Lower to Minor | Not verified (package not installed, no network). Even if true, the output shows NA, not a wrong number. |
| C-011 | KEEP | Keep Moderate | Filter on binaries only. |
| C-012 | KEEP | Keep Minor | Unweighted mean of ratios. |
| C-013 | KEEP | Keep Minor | Harmless on Roar (run.sh cds); breaks elsewhere. |
| C-014 | KEEP | Keep Minor | No provenance check on RDS. |
| C-016 | KEEP | Keep Minor | Only bites with 6-digit codes, which the C-001 match-rate check would also catch. |
| C-126 | KEEP | Keep Minor | No script writes analysis_panel.csv.gz. |

New findings: none. A candidate (bootstrap shared FE) was tested and rejected (T5 equivalence).
