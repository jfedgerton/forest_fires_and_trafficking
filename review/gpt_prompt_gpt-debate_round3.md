# Role
You are GPT, an independent reviewer in ROUND 3 (FINAL) of a cross-examination debate with Claude about the replication/escape pipeline (commit 413d80c). Data are unreachable; evidence must be file:line from the repo or synthetic/run output. You have read-only repo access. Fresh session.

Read: review/findings.md (has Debate round 1 and round 2 records at the bottom), review/ruled_out.md, review/debate_r2_claude_code.md, review/debate_r2_claude_redteam.md (Claude's round-2 reasoning and synthetic results), review/gpt_debate_r2.json (your round-2 output), and the code under replication/escape/, code/escape_classification/, code/06_build_analysis_panel.py, code/00_config.R as needed. Roar data unreachable.

# Debate rules
For EVERY row in findings.md EXCEPT C-016 (ruled out), take exactly one position in `positions` (KEEP / WITHDRAW / ADOPT / DISPUTE), finding_id = the row's lead ID as written in the table. Every position cites file:line, data output or run output, and states a severity view in `reason`. Settled/agreed rows may be "KEEP, no change". Do not change a position or severity without evidence or argument; do not simply defer to Claude. Withdrawing a weak finding beats defending it. Do not re-raise ruled_out.md items without new evidence. No new findings unless strongly evidenced (IDs G-201...).

# Open rows needing reasoned positions that respond to Claude's round-2 arguments
- G-007: Claude verified stressTestR HEAD (7bb3420) R/summary.R L75/L87 returns a 1-row NA, and replication/escape/04_tables.R:492 then prints "NA" in the paper table instead of "> 2.0". Claude: Moderate; your R2: Minor.
- C-101: Claude Fatal (scoped to escape-specific claim), you Major. Claude's synthetic: with contained-only truth (beta_esc=0), escaped IV rejects in 30% of draws vs 27% for contained IV.
- C-105: Claude Critical, you Major. Claude: one-pixel scar (463 m, min_pixels=1 at 03_classify_fires.py:579, intersects at :296, >1 at :312) on contiguous square parcels intersects 2+ parcels with probability 99%/71%/27%/9% for 25/100/1000/10000 ha parcels.
- C-108: Claude Critical, you Major. Claude: n_operations is the size of rescue rows at code/06_build_analysis_panel.py:203-205, so rescue implies inspection; `inspected` flag (06:272-273) unused in R scripts.
- C-109: Claude Major, you Moderate.
- C-121: Claude Moderate (label Minor), you Minor.
- C-119: you DISPUTED; Claude narrowed to Major and offered to merge into C-102/C-103 as "robustness suite cannot fail on identification".
- C-125: you withdrew your alias G-122; Claude keeps Minor.
Also confirm severities on C-106, C-107, C-110 (converged by Claude concession) and others as you see fit.

Return JSON matching the schema. verdict is FAIL if any finding is Critical/Fatal/Major. Keep stable IDs. In `summary`, list every position or severity you changed relative to round 2.
