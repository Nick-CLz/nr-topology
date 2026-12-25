# Raw logs of the first counterexample hunter (referee R7)

Referee R7 of the first referee pass (25 December 2026) was told to attack the *statements* of the paper
numerically. It was interrupted before it wrote a report. These are its raw run logs, copied unchanged from its
working directory by the coordinator; the scripts that produced them are `code/referee/R7-falsify_*.py`.
Everything here is NUMERICAL EVIDENCE (floating point with 50-digit re-polishing of converged solutions), except
part (1) of `d1_new.log`, which is exact integer arithmetic (MACHINE-CHECKED at the points listed there).
Nobody has reviewed R7's scripts. A second hunter (S7 in `workflows/referee-second-pass.js`) is to repeat the
important parts with independent code.

Totals recomputed from the logs by the coordinator (lines `TOTAL: starts …`):

| Target | Logs | Starts | Converged | Regular n-gons | Other solutions |
|---|---|---|---|---|---|
| System at infinity S_∞ (Theorem A), n = 3..7 | `a2_n*.log` | 137,500 | 99,230 | 99,230 | 0 |
| Large-shift limit S_α (Theorem B), n = 3..7 | `b2_n*.log` | 86,250 | 78,321 | 78,321 | 0 |
| Shifted system, n = 3..6, 36 values of H (0 … 216000) | `c_n*_large.log`, `c_n*_small.log`, `c_n6_*.log` | 595,125 | 541,021 | 541,021 | 0 |
| Shifted system at the new threshold of Theorem `thm:explicitH`, n = 3, 4, 5 (9 values of H) | `c_n*_new.log` | 155,250 | 141,409 | 141,409 | 0 |

In every case all (n−1)! labelled polygon classes were reached, the minimum residual on strata with repeated
points or points at the origin stayed away from zero, and the deflated searches found no further zero.

`d1_new.log`: Theorem `thm:convex` at its threshold X_n — 1389 exact cases (n = 3..48, 64, 100, 200; X ∈ {X_n,
X_n+1, 2X_n}) and 16,950 evaluations with 80 digits: no violation. `d2_new.log`: the numerically determined
convexity thresholds (no failure at all for n ≤ 7; C_n* from 0.0114 at n = 8 to 0.0525 at n = 110).

Not complete: `c_n5_new.log` lacks its final summary table (the run was cut off); `c_n6_large_partial.log` is a
run that R7 stopped itself and replaced by the `c_n6_H*.log` runs. Files without the suffix `2`/`_new`
(`a_n*.log`, `b_n*.log`, `d1.log`, `d2.log`) are earlier runs of the same scripts.
