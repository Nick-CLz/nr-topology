# Referee report S6-consistency (second pass): abstract, Section 1 and Section 10 against Sections 2-9

Object: `paper/main.tex` as it stands (1137 lines, 77589 bytes; unchanged between my first reading and the writing
of this report). Line numbers below refer to that file. I did not re-prove the theorems of Sections 2-9 (not my
part); I compared every claim of the abstract, of Section 1 and of Section 10 with the statements actually proved,
checked all cross-references and the bibliography, re-ran the scripts Section 10 relies on, and compared
`README.md`, `notes/STATUS.md` (sections 3-5) and `notes/BRIEF.md` (section 2 and the end blocks) with the paper.
I formed my view before opening any first-round report; afterwards I read `referee/R6-intro-evidence.md` in full,
the issue list of `referee/R5-index-structure.md` and the notation item of `referee/R9-explicit-rederive.md`, only
to avoid re-reporting points that are settled in the current text. All paths below are relative to the
repository root.

Labels used: PROVED (complete argument written here), MACHINE-CHECKED (exact arithmetic), NUMERICAL EVIDENCE
(floating point or multiprecision at sample points).

## Verdict

**correct_with_minor_fixes.** No fatal error and no gap.

- The abstract, the list (1)-(7), "What is not proved", "Organisation" and Section 10 agree with the theorems of
  Sections 2-9 in their current form. Every number attached to the explicit theorem is the new one
  (`X_n = (n-1)(3n^2-13n+16)/4 < 3n^3/4`, `H >= 3n^3/16`, annulus `(3n^3/4)^(-1/2) < |x| < (3n^3/4)^(1/2)`,
  `[0, X_n/4)` in `thm:structure`, "between 1/18 and 3/4" in `rem:sharpconvex`).
- **No leftover of the old constants** (`2n^3`, `n^3/2`) in the paper: the only occurrence of `2n^3` is line 1089,
  where it is a legitimate test value of the 50-digit check. Leftovers exist in `code/certify_convexity.py`
  (Issue 9) and, as history, in the notes.
- `prop:small` is nowhere presented as a hand proof (its heading says "computer-assisted", item (5) says "exact
  computer verification"). Every mention of `n <= 606` is hedged ("announced", "asserted", "According to",
  hypothesis of `cor:606`); I found no sentence that treats it as proved.
- All 176 cross-references resolve. Two pointers (one `\ref`, one textual "(iv) below") lead to a place that does
  not say what the citing sentence says (Issues 1 and 2).
- Every number of Section 10 was reproduced (author scripts re-run; independent multiprecision recomputation),
  with two exceptions of presentation: the "bisection" thresholds are produced by no script of the supplementary
  material (Issue 3), and "1.2e-3" is slightly exceeded (Issue 4).
- What is wrong is small: one unproved assertion in a connecting sentence (Issue 1), one numerical sentence that
  is false as worded (Issue 2), and several over-/under-statements and documentation mismatches (Issues 3-13).

## Issues

### 1. Line 952 (definition of "critical", before `thm:structure`) - severity: minor (unproved assertion; the cited item does not state it)

Quoted: "By Lemma `lem:rank` a critical solution gives a degenerate zero of `sigma_mu`; the converse does not hold
(see (iv) below)."

Why it is wrong. "The converse does not hold" asserts that there is a solution which is a degenerate zero of
`sigma_mu` but is not critical. By `lem:rank` such a solution has `rank d(E, |.|^2) = rank d_xE = 2n-2`; it cannot
be a regular n-gon (polygon classes are nondegenerate, `thm:index` (ii)), so it would be a non-polygonal solution,
i.e. a counterexample to Conjecture `conj:NR`. Nothing of the kind is proved, and for `n <= 7` (where all nonzero
solutions are polygons by `prop:small`) the converse holds vacuously, so the sentence is literally false there.
`thm:structure` (iv), which is cited, only says that a norm-extremal non-polygonal solution, if there is one, is
a degenerate zero; it does not say that it is non-critical.

Corrected sentence: "By Lemma `lem:rank` a critical solution gives a degenerate zero of `sigma_mu`. We do not
claim the converse: at a solution of extremal norm (see (iv) below) the zero is degenerate, but `d_xE` may still
be onto." The same over-statement is in `notes/BRIEF.md`, block "Changes to the paper", "Critical implies
degenerate, not conversely (turning points of the norm)".

### 2. `rem:sharpconvex`, lines 815-817 - severity: minor (numerical sentence false as worded; wrong attribution)

Quoted: "Numerically (Section `sec:open`), for `8 <= n <= 1200` the sequence `(d_k)` fails to be convex for some
pairs with small D exactly when `e^{2y_2}` is below a threshold `C_n^* n^3` [...]; in all cases examined the
failing index is `j = 2`."

(a) "for `8 <= n <= 1200`": Section 10 (line 1084) examined seven values, `n in {8,19,50,100,300,607,1200}`. The
introduction says it correctly ("for the tested `n >= 8`", line 142); the two places disagree.

(b) "in all cases examined the failing index is `j = 2`": Section 10, cited as the source, contains no statement
about the failing index. The statement is true only for the index that fails first: just below the threshold
only the coefficient `I_2` of `Delta_2` is negative (checked at `0.999 y_n^*`; 40 digits for `n <= 300`, float64
for n = 607, 1200). Deeper inside the non-convex range other indices fail too, for every `n >= 11` that I tested.
MACHINE-CHECKED at the following points (exact rational arithmetic, `code/referee/S6-consistency_failing_index.py`):

| n | `X = e^{2y_2}` | `w = e^D` | `Delta_2` | `Delta_3` |
|---|---|---|---|---|
| 11 | 278/125 | 1001/1000 | -3.2515e-08 | -1.6470e-09 |
| 11 | 278/125 | 11/10 | -3.6995e-04 | -1.1934e-05 |
| 19 | 3151/125 | 1001/1000 | -9.6630e-07 | -4.4231e-07 |
| 19 | 3151/125 | 11/10 | -1.1081e-02 | -4.2239e-03 |

(signs decided exactly; decimals are rounded values of the exact fractions). In the limit `D -> 0` (float scan of
the coefficients `I_j`) the set of failing indices is `{2}` for n = 8, 9, 10, `{2,3}` for n = 11..14, `{2,3,4}`
for n = 15..17, `{2,..,5}` for n = 18..20, `{2,..,8}` for n = 30, and `{2,..,28}` for n = 100.

(c) `C_n^*` is never defined; it appears as "a threshold `C_n^* n^3`" (lines 143, 816) and Open Problem 5 asks to
"determine" it.

Corrected text: "Numerically (Section `sec:open`), for the seven tested values `8 <= n <= 1200` the sequence
`(d_k)` fails to be convex for some pairs with small D exactly when `e^{2y_2} < C_n^* n^3`, where
`C_n^* n^3 := sup{ e^{2y_2} : Delta_j < 0 for some j and some y_1 > y_2 }` increases from about 0.011 n^3 (n = 8)
to about 0.055 n^3 (n = 1200), in agreement with the limit 1/18. The index that fails at the threshold is `j = 2`;
for `n >= 11` further indices fail at smaller radii." (Values I obtained: `C_n^*` = 0.011425, 0.037648, 0.048804,
0.052191, 0.054437, 0.055003, 0.055276.)

### 3. Section 10, "Convexity threshold", lines 1084-1088 - severity: minor (numbers correct, but not reproducible from the supplementary scripts; the text conflates two computations)

Quoted: "on a 140-point geometric grid of `y_2 in [0.05,30]` and `mD in {0.1,0.3,1,3,10,30}`, the sequence [...]
was convex for all tested pairs with `y_2 >= y_n^*` and not convex for some pair below; a bisection gives
`e^{y_n^*}/n^{3/2} ~ 0.107, 0.194, 0.221, 0.228, 0.233, 0.2345, 0.235`", and line 1065: "The scripts are part of
the supplementary material."

Why it is imprecise. The grid experiment is `code/scout_regimes.py`; re-run, it prints
`e^{y*}/n^{1.5}` = 0.11, 0.213, 0.267, 0.236, 0.259, 0.261, 0.319 (the grid is geometric in `y_2`, so near y = 9
one step changes `e^y` by a factor 1.5). No script in `code/` listed in `README.md` performs a bisection; the
printed values are those of the first-round report R6, whose script
`code/referee/R6-intro-evidence_convexity_threshold.py` bisects in `y_2` on a different grid of separations
(`mD` down to 0.01). Moreover they are not the thresholds of the stated grid (`mD >= 0.1`): they agree with the
threshold of the limit `D -> 0`, i.e. with the largest zero of `I_2 = c_1 b_1^2 - 2 c_2 b_2^2 + c_3 b_3^2` of
`rem:sharpconvex`. My independent computation
(`code/referee/S6-consistency_threshold.py`; 40 digits for the root, float64 for finite separations):

| n | 8 | 19 | 50 | 100 | 300 | 607 | 1200 |
|---|---|---|---|---|---|---|---|
| `D -> 0` (root of `I_2`) | 0.10689 | 0.19403 | 0.22092 | 0.22845 | 0.23332 | 0.23453 | 0.23511 |
| `mD = 0.1` (smallest separation of the stated grid) | 0.1061 | 0.1934 | 0.2206 | 0.2282 | 0.2331 | 0.2344 | 0.2350 |
| `mD = 3` | 0.0715 | 0.1417 | 0.1675 | 0.1750 | 0.1799 | 0.1811 | 0.1817 |
| printed in the paper | 0.107 | 0.194 | 0.221 | 0.228 | 0.233 | 0.2345 | 0.235 |

So the printed numbers agree with the `D -> 0` threshold to all printed digits; with the stated separations one
would get 0.106 and 0.193 for n = 8, 19. Above the `D -> 0` threshold I found no non-convex pair (0 of 640 pairs
per n, 0 of 96 for n = 607, 1200; `mD` from 1e-3 to 100; float64).

Corrected text: "The threshold is governed by small separations: `y_n^*` is the largest zero of `I_2` (notation of
Remark `rem:sharpconvex`), and bisection gives `e^{y_n^*}/n^{3/2}` = 0.107, ...; on the grid [...] no non-convex
pair was found with `y_2 >= y_n^*`, and for each fixed separation the largest failing radius is smaller."
Add the bisection script to `code/` and to the reproduction commands of `README.md`.

### 4. Section 10, lines 1080-1081 - severity: typo

Quoted: "to within a relative difference of `4 * 10^-5` for `n <= 100` and `1.2 * 10^-3` for `n = 607`".
Recomputed with 50 digits at the minimising grid point `(y_2, mD, theta) = (10, 0.01, pi)`
(`code/referee/S6-consistency_omega_points.py`): relative differences to `T_n/(n-1)^2` are 5.109e-6 (n = 4),
6.612e-6 (n = 19), 3.811e-5 (n = 100), **1.241e-3** (n = 607). "To within 1.2e-3" is therefore violated in the
third digit. Write "1.3 * 10^-3" or "about 1.24 * 10^-3". (Decomposition for n = 607: 5.6e-6 from the finite
separation, 1.235e-3 from the finite radius, so "a finite-radius effect" is right; for n = 4 and 19 the
difference is almost entirely the finite-separation effect.)

### 5. `conj:Omega` and line 1049 ("At infinity this is a theorem"); lines 146-147; lines 1070-1082 - severity: minor (under-claim; the quoted minima lie in the range that is already a theorem)

Quoted: "At infinity this is a theorem." and (line 1078) "They occur at the largest radius of the grid".

(a) More is true, by the paper's own Lemma `lem:convex`. PROVED: apply (eq:abel) to the sequence `(d_k)` of
`thm:convex`. The term `j = n` is `Delta_n S_n = (1/n) (sin(n theta/2)/sin(theta/2))^2 = F_n(theta)` (the proof of
`thm:convex` records `Delta_n = d_m = 1/n`). Hence

    Omega = V_0 - F_n = sum_{j >= 1, j != n} Delta_j S_j  >=  Delta_1     whenever all Delta_j >= 0.

So Conjecture `conj:Omega` is a theorem for `e^{2y_2} >= X_n` and every `n >= 3` (`thm:convex`), for all
`y_1 > y_2 >= 0` when `3 <= n <= 7`, and for `e^{2y_2} >= ceil(n^3/16)` when `8 <= n <= 20` (`prop:small`,
computer-assisted). It is open exactly where (eq:PCform) is open, and its statement "For all `n >= 3`" includes
cases that the paper has settled. This was already suggested in the first round (R6) and is not in the text.
The same under-claim is in `notes/STATUS.md`, item 17 ("proved only in the limit at infinity").

(b) All minima quoted in the paragraphs "Positivity of `V_0`" and "Positivity of `Omega`" are attained at
`y_2 = 12` resp. `y_2 = 10`, and `e^{24}`, `e^{20}` exceed `X_n` for all n concerned (`X_608 = 1.67e8`,
`e^{20} = 4.85e8`). They are values of quantities whose positivity at those points follows from Theorem
`thm:convex` (for `Omega` by (a)); they carry no information on the open range. The same holds for the location of `min_l W` (y between 12.1 and 15.6).
What the experiments show about the open range is the following (float64, same grids,
`code/referee/S6-consistency_open_range.py`; "limit" is `T_n/(n-1)^2`):

| quantity | n | pairs in the open range | negative | minimum over the open range | at `(y_2, mD)` | ratio to limit |
|---|---|---|---|---|---|---|
| `V_0/(cosh mD - 1)` | 19 | 2136 of 2280 | 0 | 2.3810e-01 | (2.58, 0.3) | 2.908 |
| | 100 | 2226 | 0 | 1.6383e-02 | (6.06, 0.01) | 1.085 |
| | 606 | 2255 | 0 | 2.5358e-03 | (8.53, 0.003) | 1.023 |
| | 607 | 2255 | 0 | 2.5318e-03 | (8.53, 0.003) | 1.023 |
| | 608 | 2255 | 0 | 2.5278e-03 | (8.53, 0.003) | 1.023 |
| `Omega/(cosh mD - 1)` | 19 | 340 of 410 | 0 | 1.7875e-01 | (2.89, 0.3) | 2.183 |
| | 100 | 380 | 0 | 1.6939e-02 | (5.88, 0.01) | 1.122 |
| | 607 | 400 | 0 | 2.5521e-03 | (8.38, 0.01) | 1.032 |

(For n = 19 the open range is `e^{2y_2} < 429` by `prop:small` (b); for n = 4 nothing is open.) These numbers
support the sentence "the infimum [...] is the limit value at infinity" better than the ones printed, and they
should replace or accompany them.

Corrected text, after `conj:Omega`: "By (eq:abel), `Omega = sum_{j != n} Delta_j S_j`, because `Delta_n S_n = F_n`;
hence `Omega >= Delta_1 > 0` whenever `(d_k)` is convex. Thus Conjecture `conj:Omega` holds in the range of
Theorem `thm:convex` and of Proposition `prop:small`, and it is open exactly where (eq:PCform) is." In the
experiments: "the smallest values over the whole grid are attained at the largest radius, inside the range of
Theorem `thm:convex`; over the open range `e^{2y_2} < X_n` the smallest values were [table]".

### 6. Section 10, opening sentence, lines 1028-1029 - severity: minor (the section contradicts its own disclaimer)

Quoted: "The results of this section are *not* theorems: they are floating-point experiments and heuristic
asymptotics". But the paragraph of lines 1049-1061 begins "At infinity this is a theorem", contains a complete
proof of `Omega_infinity >= d_0' - 2 d_1' + d_2' > 0`, and states exact values of `T_n`. I checked that paragraph:
the second-difference formula, the values at `j = m` and `j > m`, and the limit (eq:Tn) are correct (60 digits,
n in {3,4,5,19,100,607}, 0 violations); `T_4 = 4`, `T_19 = 504/19`, `T_100 = 148`, `T_607 = 551460/607` exactly, so
`T_n/(n-1)^2 = 4/9, 14/171, 148/9801, 455/183921` = 0.44444, 0.081871, 0.015100, 0.0024739, as printed.

Corrected sentence: "Apart from the paragraph on the limit at infinity, which is proved, the results of this
section are not theorems: [...]". Optional: the closed form `T_n = (3n-4)/2` for even n and
`(3n-4)/2 + 1/(2n)` for odd n holds for all `3 <= n <= 3000` (MACHINE-CHECKED, exact rationals; I did not write a
proof for general n), so the restriction to four values of n is unnecessary once the summation is done by hand.

### 7. `prop:small` is not propagated: lines 1038, 141, 1102, `thm:structure` (ii) (line 963), `cor:606` - severity: minor (under-claims; part (b) is an orphan)

Quoted (line 1038): "and by Theorem `thm:convex` only the range `e^{2y_2} < X_n` is open." Similarly line 141 ("The
missing statement is [...] when `1 <= s < r` and `s^2 < X_n`"), mechanism (a) in line 1102, and `thm:structure`
(ii): "`T_3` is empty".

By `prop:small` (a) nothing is open for `n <= 7` (and the set of failing shifts is empty for `3 <= n <= 7`, not
only for n = 3); by (b), for `8 <= n <= 20` only `e^{2y_2} < ceil(n^3/16)` is open, e.g. 32 instead of `X_8 = 182`.
Part (b) is stated and never used or cited again: the consequences that give it a meaning - `NR(n,H)` whenever
`(sqrt(H+1)+sqrt(H))^2 >= ceil(n^3/16)`, and the smaller annulus in `cor:annulus`, for `8 <= n <= 20` (same proofs
as `thm:explicitH` and `cor:annulus`) - are not drawn. In `cor:606` the hypothesis is needed only for
`8 <= n <= 606`.

A second under-claim of the same kind is in mechanism (b), line 1104: "numerically this lower bound is positive
when the separation is large (for instance whenever `e^D >= 3`)". This is elementary and need not be numerical.
PROVED: let `w = e^D >= 3`, `n >= 3`, `y_2 >= 0`. By (eq:deltabounds), `0 <= L_k <= (m-k)D`, so

    2 sum_{k=1}^m c_k cosh L_k  <=  sum_{k=1}^m c_k w^{m-k}  +  sum_{k=1}^m c_k w^{-(m-k)} .

The first sum is `w^m [ sum_{k=1}^m w^{-k} - (1/n) sum_{k=1}^m k w^{-k} ] < w^m [ 1/(w-1) - 1/(nw) ] <= w^m/2 - w^{m-1}/n`.
The second is `(1/n) sum_{i=0}^{m-1} (i+1) w^{-i} < (1/n)(1 - 1/w)^{-2} <= 9/(4n)` (put `i = m-k`, `c_k = (i+1)/n`).
Since `cosh mD > w^m/2`,

    V_0 >= cosh(mD) - 2 sum_{k=1}^m c_k cosh L_k  >  (w^{m-1} - 9/4)/n  >  0      (e^D >= 3).

(Exact check of the middle inequality in the limit at infinity for 360 pairs `(n, w)`: 0 violations; the constant
3 is sharp for large n: at `w = 29/10`, `n = 100` the limit bound is negative.) Hence `V_0(r,s,theta) > 0`
whenever `r >= 3s >= 3`, for every n, and the open range of `PC(n)` is `1 <= s < r < 3s`, `s^2 < X_n`.
The first-round report R6 made the same observation.

Corrected sentence (line 1038): "and by Theorem `thm:convex` and Proposition `prop:small` only the range
`e^{2y_2} < X_n` with `n >= 8` is open (`e^{2y_2} < ceil(n^3/16)` if `8 <= n <= 20`)." Either add the corollary of
(b) or say in one sentence why (b) is recorded. In mechanism (b) replace "numerically [...]" by the three-line
proof above (or by "one checks easily that this lower bound is positive whenever `e^D >= 3`").

### 8. Introduction, item (5) (lines 118-119) and lines 144-145 - severity: minor (the caveat on `n <= 7` is missing where the result is claimed)

Quoted: "For `3 <= n <= 7` the same argument, with an exact computer verification of convexity, proves `NR(n,H)`
for all `H >= 0` (Proposition `prop:small`)" in the list introduced by "Our results are the following"; and
"for `n <= 7` it is convex throughout, which settles these cases (Proposition `prop:small`)".

The paper itself says later (line 798): "The cases `n <= 7` of the conjecture are covered by the results announced
in [Shmalo, Khandhawit]; the point of Proposition `prop:small` is that for these n the convexity lemma alone
suffices", and `README.md` carries the same caveat. In the introduction the caveat is absent at the point of
claim (the reader has to combine it with lines 91-93), and line 144 drops "computer-assisted".

Corrected text for item (5): "[...] proves `NR(n,H)` for all `H >= 0` (Proposition `prop:small`, computer-assisted;
these cases are covered by the results announced in [Shmalo, Khandhawit]; the point is that convexity alone
suffices)." Line 144: "which settles these cases by an exact computation".

### 9. Proof of `prop:small` (lines 784-785), `README.md` ("Reproducing the checks"), `code/certify_convexity.py` - severity: minor (reproducibility; leftovers of the old threshold)

Quoted: "This is a finite computation in exact integer arithmetic; it is carried out by the script
`certify_convexity.py` which accompanies this paper."

(a) The default run of the script certifies part (a) only (n = 3..7, and n = 8 as a failing control). Part (b)
needs the two further runs `python3 certify_convexity.py B 16` (n = 8..16) and `python3 certify_convexity.py C 17 20`
(n = 17..20). Neither the proof nor `README.md` says so; the README command reproduces (a) only.
I re-ran all three: the outputs are identical to `logs/certify_convexity_small_n.log`,
`logs/certify_convexity_8_16.log`, `logs/certify_convexity_17_20.log` (timings apart), every n = 8..20 is
CERTIFIED at `X_0 = ceil(n^3/16)`.

(b) Leftovers of the old threshold in the script: docstring line 11 "`X0 = 2 n^3` (the range of Theorem
thm:convex)"; line 188 "`X0 = 2 n^3` (the theorem)"; lines 196-199: the success flag and the exit status of run B
depend only on the certificate at `2n^3`, not on the one at `ceil(n^3/16)` on which `prop:small` (b) rests (the
per-n lines do print it); docstring lines 8-9: "relevant to Remark rem:sharpconvex, which claims a failure
threshold for `3 <= n`" (the remark no longer claims that).

Fix: in the proof write "(default run for (a); runs `B 16` and `C 17 20` for (b); outputs in
`logs/certify_convexity_*.log`)"; add the two commands to `README.md`; in the script replace "the range of
Theorem thm:convex" by "the range of the first proof", and let run B fail if the `ceil(n^3/16)` certificate fails.

### 10. Abstract, lines 50-51, 55, 59-60, 64-65 - severity: minor (four small imprecisions)

(a) Lines 50-51: "the statement that `z^{n-1}` is an orthogonal polynomial for the counting measure of n points
only when the points form a regular polygon centred at the origin". As stated it fails for the n-fold point at
the origin (`z^{n-1}` is then orthogonal to everything, and there is no polygon). `thm:A` has "a multiset of n
points of the plane, not all zero", item (1) has "n distinct points". Write "of n distinct points".

(b) Line 55: "As consequences we obtain: [...]". The explicit regime needs the separate analysis of `thm:convex`
(Jacobi zeros), and the index theorem uses neither the rigidity of the limits nor the transfer (the introduction
says so in lines 135-137). Write "We also obtain".

(c) Lines 59-60: "showing that the regular polygons carry the whole topological degree (n-1)! of the problem
(also within each connected family of solutions)". The parenthesis does not parse; what `thm:index` (iv) proves is
"every connected family of non-polygonal solutions has index 0 on every slice".

(d) Lines 64-65: "for larger n we report numerical evidence". Beyond 606 the experiments cover n = 607 and 608
only (lines 1067, 1075). Write "and we report numerical evidence for some n up to 608".

### 11. Introduction, lines 95-96 and item (4) - severity: typo (wording)

(a) Quoted: "we use [Khandhawit] only in Corollary `cor:606`". The paired test of that preprint is the method of
the whole paper (abstract line 52, line 252; it is re-proved in `prop:criterion`). What is used only in `cor:606`
is the unverified computation. Write "we use the computational results of [Khandhawit] only in [...]".
(b) Item (4), line 114: "(non-effective) constants `H_n` and `0 < c_n <= C_n`": by item (5) an explicit admissible
value `H_n = X_n/4` is known (the remark after `thm:compact` says so); only `c_n`, `C_n` remain non-effective.

### 12. Notation clashes - severity: typo (none causes an error; the first six are worth fixing)

| Symbol | Meaning 1 (location) | Meaning 2 (location) | Further |
|---|---|---|---|
| `s` | second radius of a pair (lines 141-143, 219, 262-322, 457-468, 727-747) | compactification parameter `s = delta/(1+delta)` (lines 560-617, 833-837, 885, 904, 910-926) | `s_1(k)` sum of roots (641, 684-710); `s_n', s_n''` (615-617) |
| `delta` | parameter `(1+H)/‖x‖^2` (558-567, 921-924) | `delta_k = int beta_k` (681-689), `delta_0` (1103), second difference of `delta_k` (1108) | Dirac mass `delta_{a_j}` (366) |
| `D` | `y_1 - y_2` (671 and all of Sections 8, 10) | intrinsic derivative `D sigma(p)`, `D sigma_mu([a])` (847-848, 913-927) | the brief says "D is reserved for `y_1 - y_2`"; the scripts write `D_j` for second differences |
| `Delta_j` | generic second difference (`lem:convex`, 333) | second differences of the sequence at infinity (`lem:Vinf`, 378, 391-393, where `Delta_1(tau)` is a function) | in `thm:convex` the same objects are `Delta_j^0` (695) and `Delta_j` is used for the true sequence (676) |
| `X` / `X_n` / `X_0` / `mathcal X_n` | `X = e^{2y_2}` (681, 779, 808), number `X_n` (eq:Xn), base point `X_0` (782) | exceptional set `mathcal X_n` (947) | both `X_n` and `mathcal X_n` occur in `thm:structure` (i), (ii) (961-963) |
| `C`, `C_n`, `C_n^*`, `mathcal C` | compactness constant `C_n` (114, 590, 617); threshold `C_n^*` (143, 816, 1122); constant `C` in `C n^3` (804-812) | `mathcal C`: open-closed subset of `mathcal N` (841, 864), component of `mathcal X_n` (964) | `C_n` and `C_n^*` both occur in the introduction (114, 143) |
| `c_n` | compactness constant (114, 590, 616) | Fejér coefficient `c_k` at `k = n` (= 0; implicit in 386 and 686, where k runs to n) | `c = cosh D` (792); Chern classes `c_m(L)`, `c_1(O(k))` (889) |
| `T_n` | number of (eq:Tn) (1058-1060, 1079) | `mathcal T_n`, set of failing shifts (949, 963-968) | `T` trigonometric polynomial (242), subspace `T` (532), `TT` unit circle |
| `E` | system `E_k(x)`, `E(x;H)` (185, 550-553) | real vector bundle `E` (845-854) | `mathcal E` (498-513); the number `E := (1+4 rho^2)/5` (795) |
| `U` | `1 - e^{-2D}` (681, 698-701) | open sets (525-536; 850-854; 898-901) | |
| `N`, `N_j` | numerator `N_j(X,w)` (780-783) | index set `N = {i : r_i > 0}` (282-292) | degree `N = m-k` (650-659); `mathcal N` (602, 839) |
| `M`, `M_j` | denominator `M_j` (780-781) | parameter domain `M` (525-526); manifold `M` (846) | |
| `R`, `R_j` | `R_j` of (eq:Rj) (715-719) | radius `R` (261, 266, 507-513); `R, S` mapped radii (474-475) | |
| `rho` | mapped radius `e^{Y_H(r)}` (233) | `e^{-tau}` (410-424); norm `‖x‖` (867, 920-924) | `cosh y_1/cosh y_2` (794-796) |
| `sigma` | `log(cosh u/cosh v)` (441-447) | section `sigma`, `sigma_mu` (Section 9) | |
| `mu` | measure `mu_a` (366) | parameter `mu = (eps, s)` (833 and Section 9) | |
| `L` | scale factor (362) | `L_k` (312 and Sections 8, 10) | bundle `mathcal L` (830); `L^2(mu_a)` (366) |
| `W`, `w` | neighbourhood `W` (527, 538) | `W(y,theta)` (1095-1097, 1116) | `w`: formal variable (179), complex number (613), `e^D` (779), `w_k = cosh((m-k)D)` (1053) |
| `a`, `b` | configuration `a` (358 ff.); `a_k, b_k` in `lem:nondeg` (509-519) | zeros `a_{k,i}` (640); variables `a, b` of the certificate (783) | `b_k = h_k'/h_k` (806); summation index `b` (177, 205, 545) |
| `alpha`, `beta` | `S_alpha` (430) | Jacobi parameters `alpha = beta = k` (650) | `beta_k(y)` (643), in the same lemma as the Jacobi `beta` |
| `gamma` | `gamma_k` (302) | `gamma_{k,b}` (543) | |
| `g` | profiles `g_k` (497, 586) | `g(t)` (386-391) | |
| `nu` | summation index (652) | power sums `nu_k(a)` (885, 894) | |
| `h` | `h_k(y)` | hyperplane class `h` (889) | |
| `K` | kernel `K_phi` (261) | compact set `K` (849) | |
| prime | derivative: `h_k'` (643, 1096), `g_k'` (497) | "modified object": `d_k'` (1051-1055), `sigma'` (850), `mathcal C'` (896), `a'` (922), `n'` (282), `s_n'` (615) | `d_k'` and `h_k'` stand in the same section (1051, 1096) |
| `i` | index of a point (282-297) | imaginary unit in the same formulas (`e^{-ik theta_i}`, 283) | |

Without clash (checked): `e_k` (only 687-710 in the paper; the script `certify_convexity.py` uses `e_k = m-k`);
`eps` (only `1/(1+H)`, and the bound `eps_n`); `q = n-j` (692-707 only). Letters of the exceptional sets:
`Z` (zero set of `Phi` in `S x Q`, 600), `P` (polygon part, 601), `mathcal N = Z \ P` (602, 839), slices
`mathcal N_mu`, `mathcal C_mu` (842), `mathcal C'` (896), `mathcal X_n` (947), `mathcal T_n` (949), `mathcal Q`
(576). `mathcal C` is used for subsets of `mathcal N` in `thm:index` and for components of `mathcal X_n` in
`thm:structure`; the two uses correspond under the homeomorphism (eq:normalise2), so this is consistent.
`P` is also the Poisson kernel `P_rho` (410) and the Jacobi polynomial (652).

### 13. `README.md`, `notes/STATUS.md` (sections 3-5), `notes/BRIEF.md` (section 2, end blocks) against the paper - severity: minor (documentation)

`README.md`
- "Reproducing the checks" does not reproduce `prop:small` (b) nor the bisection thresholds (Issues 9, 3).
- Line 22: "Open (the crux): positivity of the pair kernel at moderate radii for large n." In the paper it is open
  for every `n >= 8` unless the unverified preprint is granted (then for `n >= 607`).
- Otherwise it agrees (strong form, `(3/16)n^3`, annulus, the caveat on `n <= 7`, "critical").
- `code/check_perturbation.py` and `logs/check_perturbation.log` (new, untracked) are mentioned neither in the
  README nor in the paper.

`notes/STATUS.md`
- Section 5, lines 91-92: "limit 1/18 (now proved as a statement about the method)". Only one half is proved
  (`rem:sharpconvex`: for fixed `C < 1/18` and large n convexity fails at `C n^3`); that `C_n^*` tends to 1/18 is
  Open Problem 5 of the paper.
- Section 3, item 17: "proved only in the limit at infinity" (see Issue 5: it is a theorem in the whole convexity
  range); the item also attaches "inf = `T_n/(n-1)^2`" to `conj:Omega`, which states only `Omega > 0`.
- Section 3, item 16: "NUMERICAL EVIDENCE only" for `PC(n)`, while item 19 records `PC(n)` for `n <= 7` as
  MACHINE-CHECKED and item 7 the announced range.
- Section 3, item 18: "(index j = 2)" is right for the asymptotic argument; see Issue 2 for the numerical sentence.
- Section 5, line 93: "relative difference 1.2e-3" (1.241e-3, Issue 4).
- Section 3, item 21 (random searches, about 970,000 starts) is not in the paper; nothing in the paper depends on it.
- Section 4, lines 68-69: "The second pass is prepared but NOT yet run" is out of date.
- Items 1-15, 19, 20 agree with the labels and statements of the paper (403 triples, `n <= 2000`, `X_n`,
  `(3/16)n^3`, `[0,1]^2`, "critical").

`notes/BRIEF.md`
- Section 1: `NR(n,H)` is stated for distinct points; the paper's `conj:NR` is the strong form (`x != 0`, repeated
  points allowed). "Bosuwan for H > 0" against [BR] = Bosuwan and Ruengrot in the paper.
- Section 2: "`PC(n)`: `V_0(r,s,th) > 0` for all `0 < s < r`"; `def:PC` has `1 <= s < r` (equivalent by the
  paragraph after `def:PC`, but not the same statement). "OPEN for `n >= 607`" ignores `prop:small` (the block of
  section 7 says "proved here for `n <= 7`").
- Section 7 still describes the old compactification ("closed parameter rectangle `[0,1] x [0,infinity]`", sides
  "`delta = 0`, `eps = 0`, `delta = infinity`"), the old bundle notation ("`L_1 + ... + L_m`", which clashes with
  the `L_k` of Section 8) and the old terminology of `thm:structure` ("every non-polygon solution is degenerate;
  NR for all H <=> no degenerate non-polygon solution"); all three are superseded by its own "Changes" block.
- Section 7: "inf `Omega/(cosh mD - 1)` [...] attained at `y -> infinity`" against the "Corrections" block ("The
  infimum is approached, not attained") and the paper ("suggests").
- "Changes" block: "Critical implies degenerate, not conversely" (Issue 1); "D is reserved for `y_1 - y_2`"
  (the paper uses `D sigma` in Section 9); "for n = 3, 4 it is convex everywhere" (`prop:small`: `3 <= n <= 7`).
- Section 3 still has "0.26 n^{3/2}" and "O(D^4)" (corrected by the "Corrections" block, not in place).
- The many facts of section 2 that are not in the paper (recurrence in k, ODE, Riccati equation, interlacing,
  hyperbolic picture) are not contradicted by it; I did not check them.

## Statements checked and found consistent (no change needed)

| Claim | Proved statement | Result |
|---|---|---|
| Abstract/intro (1): rigidity at infinity, orthogonal-polynomial form | `thm:A` (via `lem:Vinf`) | agrees (see Issue 10a for "distinct") |
| (2) rigidity of the large-shift limit | `thm:B` | agrees |
| (3) transfer; "`PC(n)` implies `NR(n,H)` for all H" | `thm:transfer`, `def:PC` | agrees |
| (4) compactness, non-effective | `thm:compact` | agrees |
| (5) `H >= (3/16) n^3`; annulus; `n <= 7` | `thm:convex`, `thm:explicitH`, `cor:annulus`, `prop:small` | agrees: `X_n < 3n^3/4` for all n (the difference is `(16n^2 - 29n + 16)/4 > 0`); `(sqrt(H+1)+sqrt H)^2 >= 4H+1`; `X_n^{-1/2} < r < X_n^{1/2}` is inside the stated annulus |
| (6) Euler number (n-1)!, index +1, total index 0, also per connected family | `thm:index` (i)-(iv) | agrees |
| (7) compact semialgebraic set, critical at the largest shift, equivalence, repeated points | `thm:structure` (i), (iii), last statement; line 954 | agrees |
| Lines 131-137 (one method; which items use which) | proofs of `thm:A`, `thm:B`, `thm:convex`, `thm:index` | agrees ((6) uses neither (1) nor (2); its part (iv) uses, besides `lem:nondeg`, `lem:local` and Newton's identities through the proof of `thm:compact`) |
| "What is not proved": open range `1 <= s < r`, `s^2 < X_n`; `C_n^*` from 0.011 towards 1/18; experiments | (eq:Xn), `rem:sharpconvex`, Section 10 | agrees (Issue 7 for `n <= 20`) |
| "Organisation" | section labels `sec:prelim` ... `sec:open` | agrees |
| Section 10, Reformulation; Open Problems 1-5 | `sec:pair`, `thm:transfer`, `thm:explicitH`, `thm:compact`, `thm:structure`, `rem:sharpconvex` | agrees; Problem 5 correctly treats the limit 1/18 as open |
| Mechanisms (a)-(c) | `thm:convex`; (eq:beta) | agrees: the second difference of `delta_k` at j is `4 D m^2/(j(j+1)(j+2) X)` to leading order, against the margin `3D/n`, which gives `X < n^3/18` at j = 2, consistent with `rem:sharpconvex`; "`e^D >= 3`" is correct and in fact provable (Issue 7); numerically the bound divided by `cosh mD` is about `3/(2n)` at `e^D = 3` and negative at `e^D = 2.9` for `n >= 100` |
| `rem:sharpconvex`, asymptotic argument | (eq:beta) | arithmetic re-done by hand: `(6n-16)/n`, `1/2 - 2/3 + 1/4 = 1/12`, `I_2 -> 6 - 1/(3C)` |
| All mentions of 606 (lines 64, 91-96, 141, 323-325, 479-484, 798, 1072) | `cor:606` | all hedged; none unconditional |

## Cross-references and bibliography

- 73 labels, 176 references: no undefined reference, no duplicate label, no `\eqref` on a non-equation or `\ref`
  on an equation (`code/referee/S6-consistency_refs.py`). I read each reference in its sentence against the
  target. Mismatches: "(see (iv) below)" in line 952 (Issue 1) and "Numerically (Section `sec:open`) [...] the
  failing index" in line 815 (Issue 2). All others state what the citing sentence says.
- Labels never referred to (13): `sec:intro`, `lem:fourier`, `eq:Y`, `eq:V`, `rem:forced`, `eq:Sinf`, `rem:poisson`,
  `eq:Vinfpoisson`, `eq:Salpha`, `rem:nonstrict`, `cor:pairsfar`, `rem:small`, `rem:collisions`. Harmless; note
  that `cor:pairsfar` is not used by any later proof.
- Bibliography: the cite keys and the bibitem keys are the same seven: BR, BottTu, Khandhawit, NR, Shmalo, Szego,
  Zygmund. Every `\cite` has a `\bibitem` and vice versa.
- Entries marked "to be verified" (5): BR (line 1128, "title and initials"), BottTu (1129, "section number"),
  Khandhawit (1130, "details"), NR (1131, "title and journal reference"), Shmalo (1132, "details"). BR, NR,
  Khandhawit and Shmalo have no title. Not verified by me (no web access); the locators `[(4.3.2)]` and
  `[Theorem 3.3.1]` of Szego, `[Ch. V]` of Zygmund and `[§11]` of Bott-Tu are not marked but are equally unchecked.

## Checks run

Environment: Python 3.12.0, numpy 1.26.4, scipy 1.12.0, sympy 1.12, mpmath 1.3.0 (all present; nothing installed).
My scripts are in `code/referee/` with prefix `S6-consistency_`; they compute paths from `__file__`.

| # | Script | What it tested | Result | Arithmetic |
|---|---|---|---|---|
| 1 | `code/check_convex.py` | rational facts of the proof of `thm:convex` for `4 <= n <= 2000`; (eq:deltabounds), (eq:defect), (eq:ideal), Step 2, (eq:Rj), conclusion on 403 triples | PASS, 0 violations; output identical to `logs/check_convex.log`; smallest `Delta_j/Delta_j^0` = 0.4880 at n = 4, j = 2, `X = X_4 = 9`, D = 1e-6, as in line 1092 | part 1 exact, part 2 mpmath 50 digits |
| 2 | `code/certify_convexity.py` (default) | `prop:small` (a): n = 3..7; control n = 8 | n = 3..7 CERTIFIED; n = 8: no certificate (j = 2), `Delta_2 = -1.587060e-14` at X = 1, w = 1001/1000 (as in `rem:small`); identical to `logs/certify_convexity_small_n.log` apart from timings | exact integers |
| 3 | `code/certify_convexity.py B 16` and `C 17 20` | `prop:small` (b): n = 8..20 at `X_0 = ceil(n^3/16)` | all CERTIFIED; identical to `logs/certify_convexity_8_16.log` and `logs/certify_convexity_17_20.log` apart from timings (347 s and 549 s wall on a heavily loaded machine; 67 MB and 82 MB) | exact integers |
| 4 | `code/scout_regimes.py` | `Omega` on 410 pairs, n in {4,19,100,607}; grid version of the convexity threshold | `Omega` negative in 0/410 pairs; minima 4.4445e-01, 8.1872e-02, 1.5101e-02, 2.4770e-03 at `(y_2, mD, theta) = (10, 0.01, pi)`: as printed. Thresholds 0.11, 0.213, 0.267, 0.236, 0.259, 0.261, 0.319: NOT the printed ones (Issue 3) | float64 |
| 5 | `code/scout_global.py 19 100` and `606 607 608` | `V_0` on 2280 pairs, 8n angles; `min_l W` | 0 negative pairs; minima 8.2352e-02, 1.5101e-02, 2.4780e-03, 2.4740e-03, 2.4699e-03: as printed; `min W/m^2` positive for all five n. No log of these runs exists in `logs/` | float64 |
| 6 | `code/test_core.py` | the helper `nrcore.py` (reduction identity, polygons, directed identity, convexity at infinity, Lipschitz bound) | all parts pass (identity to 4.5e-13; 0 violations in 200000 samples) | float64; part (d) 50 digits |
| 7 | `S6-consistency_refs.py` | labels, references, citations, "to be verified", old constants in paper, README, notes, top-level scripts | see "Cross-references and bibliography"; old constants: paper line 1089 only (test value) | static |
| 8 | `S6-consistency_Tn_exact.py` | `T_n` for n = 4, 19, 100, 607; closed form for `3 <= n <= 3000`; the paragraph "At infinity this is a theorem" | `T_n` = 4, 504/19, 148, 551460/607; `T_n/(n-1)^2` = 4/9, 14/171, 148/9801, 455/183921; closed form: 0 violations; paragraph: 0 violations | exact rationals; 60 digits |
| 9 | `S6-consistency_omega_points.py` | the quoted minima of `Omega/(cosh mD-1)` and `V_0/(cosh mD-1)` at their grid points, by direct summation of (eq:hk) | all quoted values reproduced; relative differences to the limit 5.109e-6, 6.612e-6, 3.811e-5, 1.241e-3 (Issue 4) | mpmath 50 digits |
| 10 | `S6-consistency_threshold.py` | convexity threshold: root of `I_2`; finite separations; sweep in n; comparison with `ceil(n^3/16)` | `e^{y*}/n^{1.5}` = 0.10689, 0.19403, 0.22092, 0.22845, 0.23332, 0.23453, 0.23511; `C_n^*` from 0.011425 to 0.055276, increasing, below 1/18; no infinitesimal failure for n = 3..7; no non-convex pair above the threshold; `C_n^* n^3 <= ceil(n^3/16)` for n = 8..20 | root: mpmath 40 digits; scans: float64 |
| 11 | `S6-consistency_failing_index.py` | which `Delta_j` are negative below the threshold | n = 8..10: only j = 2; from n = 11 on also j = 3 and more; exact certificates of `Delta_3 < 0` for n = 11 and n = 19 (Issue 2) | float64 scan; certificates exact rationals |
| 12 | `S6-consistency_open_range.py` | where the quoted minima lie relative to `thm:convex` / `prop:small`; minima over the open range; the bound of mechanism (b) at `e^D` in {2, 2.5, 2.9, 3, 4, 10} | all quoted minima lie in the range of `thm:convex`; open-range minima in the table of Issue 5; 0 negative values; mechanism (b) bound positive at `e^D` = 3, 4, 10 for n in {3,4,8,19,100,607} and negative at 2.9 for n = 100, 607; exact part: `LB_inf(w) > (w^{m-1} - 9/4)/n > 0` for 360 pairs `(n, w)`, `w >= 3`, 0 violations | float64; last part exact rationals |
| 13 | by hand | `Omega = sum_{j != n} Delta_j S_j` (Issue 5a); the bound for `e^D >= 3` (Issue 7); arithmetic of `rem:sharpconvex`; heuristic of the last paragraph of "Why the intermediate range is different"; inclusions between the thresholds; hand formulas of `rem:small` for n = 3 and the bounds on `Delta_1`, `Delta_3`, `Delta_4` for n = 4 (not the bound on `Delta_2`) | correct | - |

Runtime of my scripts (rows 7-12): 1 s, 16 s, 21 s, 22 s, 5 s, 13-28 s depending on the load. Memory far below 1 GB.
The author runs of row 3 exceeded the times recorded in the logs (126 s and 150 s) only because the machine was
busy with the other referees.

## What I could not verify

- The content of [NR], [BR], [Shmalo], [Khandhawit] and all bibliographic details (no web access). In particular
  I could not check that the statement certified in [Khandhawit] is exactly `def:PC` (strict positivity of `V_0`
  for all `1 <= s < r` with the weight `r^{2m}`), that its range is `3 <= n <= 606`, that its matrix criterion
  fails at 607, nor the statements "n <= 18" and "the directed test fails for n >= 19" attributed to [Shmalo].
  The paper is consistent in treating all of this as announced and unverified.
- The proofs of Sections 2-9 (not my part). I re-derived only what the consistency check needed.
- `code/certify_convexity.py` was re-run and compared with the logs, but I did not audit its construction of the
  numerators line by line. Independent partial check: my own exact rational evaluation of `Delta_j` from (eq:hk)
  agrees with its control values for n = 8 (`-1.587060e-14`, `-8.606e-09`, `+1.973e-09`).
- Positivity of `V_0`, `Omega` and `W` in the open range is float64 evidence on finite grids, for five (resp.
  four) values of n. It is not a proof, and the grids are coarse in the angle (8n points).
- The convexity thresholds are numerical (root of `I_2` located with 40 digits; scans in float64). That the
  threshold is governed by `D -> 0` and by `j = 2`, and that `C_n^*` is increasing with limit 1/18, is not proved.
- The closed form of `T_n` beyond `n = 3000`.
- The paper has not been compiled (no TeX engine was used); my reference check is static.
- `code/check_perturbation.py` and `logs/check_perturbation.log` appeared during this pass; the paper, the
  README and the status note do not refer to them, and I did not evaluate them.
- The first-round script `code/referee/R6-intro-evidence_convexity_threshold.py` (source of the printed
  thresholds) was read in part, not re-run; my comparison is with my own computation.
- The remaining `scout_*.py` scripts (`scout_convexity`, `scout_infinitesimal`, `scout_pair_beta`,
  `scout_pair_finite`) are not quoted by the paper and were not run.
