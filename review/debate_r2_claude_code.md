# Debate round 2: mechanical rows (Claude code-reviewer)

Saved by the orchestrator from the agent's report. Scratch: /private/tmp/claude-501/s/244668888156/scratchpad/debate_r2.R. The agent also read stressTestR public source at HEAD (commit 7bb3420, 2026-12-03).

Synthetic results:
- T1: zero-only escaped munis kept by feols (480/480), so zero inflation does not trigger C-002.
- T2: one singleton muni makes 118/300 bootstrap draws fail (P(drawn exactly once) = 0.371); the full-sample assignment errors.
- T3: an `escaped_intensive` collision gives NULL models and a table with a missing column. An `escaped_area_km2` collision crashes at the Part F .SDcols call.
- T4: the C-012 example gives a mean of ratios of 0.50 vs an area share of 0.01.

| ID | Position | Severity view | Reason |
|----|----------|---------------|--------|
| G-001 | KEEP | Critical (spatial_lag_* only) | No change |
| C-001 | KEEP | Critical (conditional) | No change |
| C-002 | KEEP | Moderate (hold) | Accepts GPT's correction: ~37% of draws fail per singleton, not all. Rejects Major: any full-sample trigger crashes 01:211-213 before the RDS saves; resampled muni singletons can't arise because duplicates share the FE. Loud failure. |
| C-003 | KEEP | Major | No change |
| C-004 | KEEP | Major | No change |
| C-005 | ADOPT | Moderate (conditional) | Most collisions crash (01:211, 01:316, 02:105). Only an escaped_intensive collision continues, giving a 04 table with columns missing. |
| C-006 | ADOPT | Moderate | Escape is unique, so the merge cannot add rows. A coercion failure leads to C-001. The remainder is the missing assertion. |
| C-007 | ADOPT | Moderate (Major if the paper compares magnitudes across estimators as same-sample) | Correct PPML behaviour; the defect is interpretation/reporting. |
| C-008 | KEEP | Minor | No change |
| C-009 | KEEP | Moderate | No change |
| G-007 (=C-010) | ADOPT (verified at stressTestR HEAD) | Moderate | R/summary.R L75/L87: no tipping point returns a one-row NA. 03:262 records NA, not Inf; 04:492 prints "NA" in the paper table instead of "> 2.0". Caveat: the Roar version may be older. |
| C-011 | KEEP | Moderate | No change |
| C-012 | ADOPT | Moderate | Changes Check 4 membership against the stated rule (0.50 vs 0.01). |
| C-013 | KEEP | Minor | No change |
| C-014 | KEEP | Minor | No change |
| C-016 | WITHDRAW | n/a | 6- and 7-digit IBGE codes share the 2-digit state prefix (11-53), so substr is correct for both. Malformed IDs are covered by C-001/C-006. |
| C-126 | KEEP | Minor | No change |
