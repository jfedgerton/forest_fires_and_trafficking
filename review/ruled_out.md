# Ruled out

Findings withdrawn, or disputed by both models, with reasons. Do not re-raise.

| ID | Reason | Round |
|----|--------|-------|
| C-114 (sub-claim, now in C-008) | Claim that fixest 0.14.2 `fixef.rm="perfect_fit"` does not remove singletons. WITHDRAWN by Claude red-team; rejected by GPT and code-reviewer. Orchestrator check: fe_check.R shows feols 391 (perfect_fit) vs 392 (none) with one singleton. The comment at 01:28 is accurate. | R1 |
| C-016 | State code from the first 2 digits. WITHDRAWN by Claude R2 after GPT DISPUTE: 6- and 7-digit IBGE codes share the 2-digit UF prefix (11-53), so substr works for both; malformed IDs are covered by C-001/C-006. | R2 |
