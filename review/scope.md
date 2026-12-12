# Review scope

- Date: 2026-12-10
- Commit: 413d80c2840fef189dc5f7b890cfce0bbc50ed49 (main)
- Mode: deep (red-team on Fable 5.2)
- GPT passes: Codex CLI (logged in via ChatGPT), Mode A

## Files in scope
- replication/escape/master.R
- replication/escape/01_analysis.R
- replication/escape/02_robustness.R
- replication/escape/03_stress_test.R

Out of scope (called by master.R but not listed): replication/escape/04_tables.R, run.sh

## Orchestrator environment checks
- Roar data not reachable (SSH requires MFA); all orchestrator checks are code-level or synthetic.
- Local fixest 0.14.2: default fixef.rm = "perfect_fit" removes singletons in feols and fepois (synthetic test: scratchpad fe_check.R). Roar fixest version unknown.
- Synthetic test: residuals(feols) returns length nobs (not nrow(data)) when rows are dropped; `dt[, r := residuals(m)]` then errors.
- stressTestR not installed locally; measurement_error() semantics not verified.
