# R6-intro-evidence — referee report on the abstract, Section 1 (`sec:intro`) and Section 10 (`sec:open`) of `paper/main.tex`

Assigned part: abstract (lines 43–62), Introduction (lines 67–144), "The pair criterion: evidence and open
problems" (lines 833–926), plus the statements elsewhere that these parts quote (`def:PC`, `cor:606`,
`rem:sharpconvex`, the statements of `thm:A`–`thm:structure`). Line numbers refer to `paper/main.tex` as read on
2026-12-25 (939 lines, LaTeX read as source). Labels used for my own claims: PROVED (complete argument given
here), MACHINE-CHECKED (exact or multiprecision computation), NUMERICAL EVIDENCE (float64 or grid only).

**Inaccuracies found in `notes/BRIEF.md` (rule 0.1 asks to state these first).** None in sections 0–2.
In section 3 ("Numerical facts"), which the paper's Section 10 is based on:

- B1. "V = F_n + (D^2/2) W(y,th) + O(D^4)" is right only if y is the midpoint (y1+y2)/2. With y = y2 (the
  convention of the paper) the remainder is (D^3/4) dW/dy + O(D^4), which is not O(D^4). MACHINE-CHECKED, 40 digits.
  The paper's "O(D^3)" (line 898) is the correct statement.
- B2. "Minimum of V/(cosh mD − 1) ... attained at radius → infinity, D → 0, th = pi": for odd n the minimum is at the
  Fejér zero next to pi (th = pi ± pi/n), not at th = pi, where F_n(pi) = 1/n > 0 and the ratio blows up as D → 0.
  (For Omega the location th = pi is right for both parities.) It is approached, not attained.
- B3. "e^{y*} ≈ 0.26 n^{3/2} (n = 19..1200)" and "c ≈ 0.02" are limited by the grid: a bisection gives
  e^{y*}/n^{3/2} = 0.194, 0.221, 0.228, 0.233, 0.2345, 0.235 for n = 19, 50, 100, 300, 607, 1200, tending to
  1/sqrt(18) = 0.2357, i.e. H*/n^3 → 1/72 ≈ 0.014. NUMERICAL EVIDENCE.
- B4. "The sequence k → c_k cosh(L_k) is NOT convex for moderate radii (e^y << n^{3/2})" is false for n ≤ 7 and,
  for n ≥ 8, holds only for separations below a bound D_c(n, y2) (Issue 1). The reason given ("L_k is concave and
  flat at k = 0") applies only for e^y ≲ n (Issue 9).
- (Not an error: the brief sends scripts to `code/attempts/`; my task sends them to `code/referee/`, which I used.)

## Verdict

**Correct with minor fixes. No fatal error and no gap: nothing I found affects a theorem.** The defects are
(i) three sentences about non-convexity that are false as written, (ii) one grid size and three statements in
"Experiments" that do not match what the scripts compute, (iii) dropped hypotheses in the abstract and in item (7)
of the introduction, (iv) heuristic sentences in Section 10.3 stated as facts, one of which is contradicted by
computation.

| task item | result |
|---|---|
| (a) abstract/intro versus theorems | Every claim is backed by a theorem statement of the paper once three hypotheses are restored: unit-circle normalisation, "x ≠ 0", multiset form (Issue 7). No logical dependence on the preprints outside `cor:606`; the sentences *about* the preprints need rewording (Issue 8). Ranges n ≥ 2 / n ≥ 3 are consistent up to wording (Issue 11). |
| (a) strong form ⇒ original conjecture | Correct. PROVED: for n ≥ 3 distinct points and a circle of centre c, radius ρ, put x' = (x − c)/ρ, H' = H/ρ²; at most one point is at the centre, so x' ≠ 0, and `conj:NR` gives a regular n-gon centred at c. |
| (b) "At infinity this is a theorem" | Correct: second differences of d'_k (formulas and signs), the cases j = m and j > m, Ω∞ ≥ D'_1 > 0, the limit `eq:Tn`. MACHINE-CHECKED exactly. |
| (b) values of T_n | Correct: T_4 = 4, T_19 = 504/19, T_100 = 148, T_607 = 551460/607 (exact fractions); T_n = (3n−4)/2 + [n odd]/(2n) holds for all 2 ≤ n ≤ 1500. |
| (c) experiments | All three author scripts rerun. Every number printed in the paper is what the scripts output, except the grid size "57-point" (Issue 4). Three statements made about those numbers are wrong or over-described (Issues 2, 3, 5). `logs/check_explicit.log` reproduced identically. |
| (d) expansion V_0 = F_n + (D²/2)W + O(D³) | Correct and sharp: the D³ coefficient is (1/4)∂_y W ≠ 0. MACHINE-CHECKED. "PC(n) requires W(y, 2πl/n) ≥ 0" is correct. |
| (d) Section 10.3 | Heuristic; three statements need correction or a caveat (Issue 9). |

## Issues

### 1. Non-convexity is asserted where it does not hold — minor (three places; false as written)

Locations and quotes:
- line 132–133 (Section 1.3): "In this range the coefficient sequence is not convex." (range: 1 ≤ s < r, s² < 2n³)
- `rem:sharpconvex`, lines 705–707: "for $3\le n\le1200$ the sequence $(d_k)$ fails to be convex for some pairs as
  soon as $e^{2y_2}$ drops below a threshold which lies between $10^{-2}n^3$ and $10^{-1}n^3$"
- line 911 (Section 10.3): "For $e^{2y_2}\ll n^3$ the sequence $(d_k)$ is not convex."

Why wrong.
- **n ≤ 7: no non-convex pair exists, as far as can be tested.** n = 3 is PROVED: h_1 = 4 cosh y, so
  L_1 = log(cosh y_1/cosh y_2) ∈ [0, D), D_2 = (2/3)(cosh L_1 − 1) ≥ 0, D_3 = 1/3, and
  D_1 = cosh 2D − (4/3) cosh L_1 + 1/3 > (2/3)(3 cosh D + 1)(cosh D − 1) > 0, for all y_1 > y_2 ≥ 0.
  n = 4,…,7: NUMERICAL EVIDENCE, 0 non-convex pairs out of 9660 per n at 30 digits (y_2 ∈ {0} ∪ [10⁻³, 40],
  mD ∈ [10⁻⁴, 300]). The author's own grid has no non-convex pair for n = 3,…,7 either.
- **The cut-off n = 8 is exact at the unit circle.** PROVED: h_k is even with h_k(0) = C(2m, m−k) and
  h_k''(0) = 2m C(2m−2, m−1−k), so L_k = (m²−k²)D²/(2(2m−1)) + O(D⁴) for y_2 = 0, y_1 = D, and since
  c_1 − 2c_2 + c_3 = 0,

      D_2 = d_1 − 2d_2 + d_3 = P(m) D⁴ / (8n(2m−1)²) + O(D⁶),   P(m) = −4m³ + 20m² + 50m − 130.

  P(m) > 0 for 2 ≤ m ≤ 6 (P(6) = 26) and P(m) < 0 for m ≥ 7 (P(7) = −172). MACHINE-CHECKED at 60 digits for
  n = 3, 4, 7, 8, 12, 40. So for every n ≥ 8 the sequence is not convex for s = 1 and r close to 1; for n ≤ 7
  this local test is positive.
- **n ≥ 8: only part of the range is non-convex.** NUMERICAL EVIDENCE: on every grid I tried, (d_k) is non-convex
  precisely when y_2 < y*_n and 0 < D ≤ D_c(n, y_2), the negative second difference appearing first at j = 2, with

  | n | 8 | 19 | 50 | 100 | 300 | 607 | 1200 | 20000 |
  |---|---|---|---|---|---|---|---|---|
  | e^{2y*}/n³ | 0.0114 | 0.0377 | 0.0488 | 0.0522 | 0.0544 | 0.0550 | 0.0553 | 0.05554 |

  tending to 1/18 = 0.0556 (leading-order computation for D → 0, X = e^{2y_2}: D_2 ≈ (D²/2)(6 − m³/(3X)), which
  agrees with the computed values to 10⁻³ at n = 20000). So for n³/18 ≲ s² < 2n³ — a factor 36 in s² inside the
  "open range" — the sequence is convex on all tested pairs. Below the threshold, the largest failing separation
  is D_c ≈ 0.86, 2.0, 3.6, 5.4 at y_2 = 0 for n = 8, 19, 100, 607 and decreases to 0 at y*_n; beyond D_c the
  sequence is convex again.

Corrected statements.
- Line 132: "In this range convexity is not available in general: for every n ≥ 8 the coefficient sequence fails to
  be convex when s and r/s are close to 1 (numerically: whenever s² ≲ n³/18 and r/s is below a bound depending on
  s), whereas for n ≤ 7 it appears to be convex throughout (this is elementary for n = 3)."
- `rem:sharpconvex`: "for 8 ≤ n ≤ 1200 … below a threshold e^{2y*_n}, where e^{2y*_n}/n³ increases from 0.011
  (n = 8) to 0.055 (n = 1200); for 3 ≤ n ≤ 7 no non-convex pair was found."
- Line 911: "For n ≥ 8 and e^{2y_2} ≲ n³/18 the sequence (d_k) is not convex when D is small."

### 2. "Convexity threshold" paragraph: n = 4 entry and upper end of the range are grid artefacts — minor

Location: lines 891–894. Quote: "For $n\in\{4,8,19,50,100,300,607,1200\}$ … was convex for all tested pairs with
$y_2\ge y_n^*$ and not convex for some pair below, where $e^{y_n^*}/n^{3/2}\in[0.11,0.32]$."

Why wrong. The printed values (0.131, 0.11, 0.213, 0.267, 0.236, 0.259, 0.261, 0.319) are reproduced, but:
(a) for n = 4 there is no non-convex pair at all; `scout_regimes.py` then prints y* = 0.050, the smallest grid
value, so "not convex for some pair below" is false for n = 4 and 0.131 = e^{0.05}/8 has no meaning;
(b) y*_n is the first *passing* grid value on a grid with 4.7 % steps in y_2; the bracket [last failing, first
passing] for e^{y}/n^{3/2} is [0.105, 0.110], [0.187, 0.213], [0.217, 0.267], [0.185, 0.236], [0.187, 0.259],
[0.180, 0.261], [0.208, 0.319]; a bisection gives 0.107, 0.194, 0.221, 0.228, 0.233, 0.2345, 0.235;
(c) the printed value at n = 1200 gives e^{2y*}/n³ = 0.102, outside the interval [10⁻², 10⁻¹] claimed in
`rem:sharpconvex` (the true value 0.055 is inside).

Correction: drop n = 4 (or say "for n = 4 no non-convex pair was found"); write "e^{y*_n}/n^{3/2} increases from
0.11 (n = 8) to 0.24 (n = 1200)", or quote the brackets.

### 3. "coincide to the displayed precision" is false for n = 607 — minor

Location: lines 885–889. Quote: "the smallest values of $\Omega/(\cosh mD-1)$ were $0.444$, $0.0819$, $0.0151$,
$0.00248$. They … coincide to the displayed precision with the limit values $T_n/(n-1)^2$ of \eqref{eq:Tn}
($0.4444$, $0.08187$, $0.01510$, $0.002474$). This suggests that the infimum … is attained at infinity."

Why wrong. For n = 607 the grid minimum is 0.00247696 (40-digit value at y_2 = 10, mD = 0.01, θ = π; the script
prints 2.4770e-03) and the limit is 0.00247389: relative difference 1.24·10⁻³, and to three figures 0.00248 against
0.00247. The difference is real: at y_2 = 10, e^{2y_2}/n³ ≈ 2.2; at y_2 = 40 the same point gives 0.00247390.
For n = 4, 19, 100 the relative differences are 5·10⁻⁶, 7·10⁻⁶, 4·10⁻⁵. Also an infimum that is a limit as
y_2 → ∞, D → 0 is approached, not attained.

Correction: "… and agree with the limit values to within 4·10⁻⁵ for n ≤ 100 and 1.2·10⁻³ for n = 607 (0.002477
against 0.002474, a finite-radius effect at y_2 = 10). This suggests that the infimum of Ω/(cosh mD − 1) is the
limit value at infinity."

### 4. Grid size — typo

Location: line 876. Quote: "$y_2\in\{0\}\cup\{57\text{-point geometric grid in }[10^{-3},12]\}$".
`scout_global.py` line 32 uses `np.r_[0.0, np.geomspace(1e-3, 12.0, 56)]`: a 56-point geometric grid, 57 values
with 0. Only this gives 57·12 + C(57,2) = 2280 pairs; the printed wording would give 58·12 + C(58,2) = 2349.
Correction: "56-point". (The Ω grid, 41 values × 10 separations = 410 pairs, is described correctly.)

### 5. The 50-digit check is over-described — minor

Location: lines 894–895 and 872. Quotes: "A separate check with $50$-digit arithmetic at $e^{2y_2}=2n^3$
($n\le120$, $D\in[10^{-6},8]$) confirmed every inequality in the proof of Theorem~\ref{thm:convex}." and "All
computations in this subsection are in double precision".

Why wrong. `check_explicit.py` (rerun; output identical to `logs/check_explicit.log`, violations = 0) tests nine
values n ∈ {3,4,5,8,13,19,30,60,120}, twelve values of D, and only X = 2n³. It checks `eq:deltabounds`, the first
inequality of `eq:gbound`, `eq:epsbound`, the slack in `eq:star`, u_{j−1} − 2u_j + u_{j+1} ≥ 0, and reports
min D_j > 0, D_1 > 0. It does not check the numerical chains of lines 645–651 separately. The two sentences also
contradict each other.

Correction: "… (n ∈ {3,4,5,8,13,19,30,60,120}, twelve values of D between 10⁻⁶ and 8) confirmed
\eqref{eq:deltabounds}, \eqref{eq:gbound}, \eqref{eq:epsbound}, \eqref{eq:star} and the conclusion"; and line 872:
"… in double precision unless stated otherwise".

### 6. "no counterexample for n up to 608" — minor

Location: lines 133–134. Quote: "floating-point experiments, which found no counterexample for $n$ up to $608$".
The experiments cover five values of n for V_0 and W (19, 100, 606, 607, 608) and four for Ω (4, 19, 100, 607),
and what they could find is a negative value of V_0, which would refute the sufficient criterion PC(n), not the
conjecture. Correction: "which found no negative value of V_0 for n ∈ {19, 100, 606, 607, 608}".
(My sweeps extend this to every 3 ≤ n ≤ 80 for V_0 and Ω and every 3 ≤ n ≤ 400 for W; see Checks.)

### 7. Abstract and item (7): dropped hypotheses — minor

- Lines 56–57: "the shifted conjecture for all $H\ge n^3/2$" and the annulus "$(2n^3)^{-1/2}<|x|<(2n^3)^{1/2}$"
  are stated after a conjecture about an arbitrary circle (line 45). Both presuppose the unit circle centred at the
  origin; for radius ρ the condition is H ≥ n³ρ²/2. Add "after normalising the circle to the unit circle".
- Lines 59–60: "the conjecture for all shifts is equivalent to the absence of degenerate non-polygonal solutions";
  lines 117–120: "The set of non-polygonal solutions, in the space of pairs $(x,H)$, is a compact semialgebraic set
  … if and only if there is no degenerate non-polygonal solution." As written both are false: x = 0 is a solution
  for every H, is not a polygon, makes the set {0} × [0, ∞) non-compact, and is degenerate for n ≥ 3 (d_xE at 0 has
  real rank 2 < 2n − 2, because E_k vanishes to order k). `thm:structure` itself has "x ≠ 0" (lines 785, 803).
  Write "nonzero non-polygonal solutions" in both places.
- The equivalence holds for the strong (multiset) form `conj:NR`. For the distinct-points conjecture of the first
  sentence of the abstract only "no degenerate solution ⇒ conjecture" follows. Say "in the form allowing repeated
  points".
- Line 61: "for large $n$" hides that for n ≤ 606 the positivity rests on the unverified preprint [Khandhawit].
  Write "for n ≥ 607 (for n ≤ 606 it is announced in a computer-assisted preprint)".
- Line 55: the "a priori bounds" are non-effective (remark after `thm:compact`); one word would say so.

### 8. Statements about the two preprints — minor (cannot be verified here)

- Lines 87–89: "the conjecture has been verified … for $n\le18$ … and for $3\le n\le606$" comes right after the
  strong form is introduced (lines 78–83), so "the conjecture" reads as `conj:NR`; according to the archive notes
  both preprints state their theorems for distinct points. Say "in its original form".
- Lines 89–90: "both tests provably stop working beyond these ranges in their present form". By the paper's own
  line 305 and the archive notes, what fails at n = 607 is the *sufficient matrix condition* used to certify the
  paired test; the paired test V_0 > 0 itself is not known to fail, and Section 10 gives evidence that it does not.
  Correction: "Shmalo's directed test fails for n ≥ 19, and the matrix condition by which the paired test was
  certified fails at n = 607."
- Line 439: "Previously the shifted conjecture was known for $n\le18$" — "had been announced", for consistency with
  line 90 ("We have not verified these computations").
- `cor:606` assumes that the certified statement of [Khandhawit] is exactly `def:PC` (strict inequality, all
  1 ≤ s < r). A precise theorem number is needed before circulation; the bibliography itself carries "to be
  verified" comments (lines 929–934). The archive notes say this preprint was read only through a paraphrase.
- The claim "we use [Khandhawit] only in Corollary `cor:606`" (line 90) is accurate.

### 9. Section 10.3: heuristics stated as facts — minor

- Line 904: "Three mechanisms make $V_0$ positive" presupposes the open statement. Write "can make".
- Lines 907–908: "this is positive when the separation is large compared with the radii." The needed separation
  does not grow with the radii. PROVED: since 0 ≤ L_k ≤ (m−k)D, with q = e^{−D} ≤ 1/3 and n ≥ 3,
  2q^m · 2Σ c_k cosh((m−k)D) = 2Σ c_k(q^k + q^{2m−k}) ≤ (1 − 2q/n) + (9/2)q^m/n < 1 + q^{2m}, so the bound is
  positive whenever r ≥ 3s (n = 2 directly). MACHINE-CHECKED exactly for 2 ≤ n ≤ 400; the constant 3 is sharp
  for this bound as n → ∞. NUMERICAL EVIDENCE: the bound is positive exactly for D > D_b(y_2), where
  m D_b ≈ 1.1–1.2 log n at the unit circle ((r−s)/s = 0.22, 0.055, 0.012 for n = 19, 100, 607) and D_b increases
  to 1.04, 1.09, 1.09 (r/s = 2.83, 2.97, 2.99) at large radii.
  Correction: "this is positive when r ≥ 3s, and (numerically) already when mD ≥ 1.2 e^{y_2} log n."
- Line 911–912: "Indeed, for large $m$ the Riccati equation satisfied by $h_k'/h_k$ gives, to leading order, …".
  The Riccati equation is nowhere stated in the paper (I verified b_k' = (b_k − b_−)(b_+ − b_k) to 34 digits).
  The approximation b_k ≈ b_− is not uniform: the ratio (m−k−b_−)/(m−k−b_k) is 1.00–1.03 for e^y ≤ 10, but
  1.43 at e^y = n (k = 0, 1), and for e^y ≫ n it tends to (k+1)/k for k ≥ 1 (2.0, 1.5, 1.2 at k = 1, 2, 5) and to
  e^y/m for k = 0 (25 at n = 607, e^y = n^{3/2}). MACHINE-CHECKED. The error is largest exactly at the small k
  where convexity fails.
- Lines 912–913: "so that $k\mapsto L_k$ is concave and flat near $k=0$, whereas convexity of $(d_k)$ needs $L_k$
  to decrease at least linearly from $k=0$." Contradicted for n² ≪ e^{2y_2} < n³/18: by `eq:deltabounds`,
  L_{k−1} − L_k ≥ D(1 − 2m²/X) (PROVED), so L_k decreases linearly from k = 0; e.g. n = 2000, X = 2·10⁸: all
  slopes (L_{k−1} − L_k)/D lie in [0.980, 1.000], yet D_2 < 0 at D = 10⁻³ (MACHINE-CHECKED, 40 digits). In that
  zone the leading-order computation of Issue 1 says that convexity is lost because the second difference in k of
  δ_k, of size m²D/(j³X), exceeds the margin 2D/n coming from the Fejér weights (the explanation given in section 3
  of the brief; it predicts the constant 1/18). Flatness can explain only e^{2y_2} ≲ n².
- Line 914: "positivity near the Fejér zeros must come from cancellation" presupposes positivity. Write "would
  have to come".

### 10. Item (1): "Equivalently" — minor

Location: lines 103–104. For n distinct points the orthogonal-polynomial statement is a consequence of the
rigidity statement, not an equivalent: `thm:A` also covers repeated points and points at the origin, where "the
monic orthogonal polynomial of degree n−1 of the counting measure" is not defined. Write "In particular", or use
the multiset wording of the theorem (lines 350–351), which is correct.

### 11. Small points — typo level

- Line 98: "all of them hold for every $n$", but item (5) and the abstract require n ≥ 3 (for n = 2 everything is
  trivial). `thm:structure` is stated for n ≥ 2 and refers to "Conjecture NR(n,H)", defined only for n ≥ 3.
- Lines 302–304: "so PC(n) implies \eqref{eq:pairpos}" omits r ≠ s with |log r| = |log s|, where the mapped radii
  coincide and V_0 = cosh(2m log r) − 1 + F_n > 0. The complete argument is in the proof of `thm:transfer`; the
  abstract's "the pair criterion at H = 0 implies the conjecture for every H" is therefore correct. (Also reported
  by R1.)
- Lines 138–144: the Organisation paragraph does not mention Section 10.
- Lines 123–126: item (3) is an identity and is not proved by convexity.

### Suggestions (not errors)

- S1. **Conjecture `conj:Omega` is already a theorem for e^{2y_2} ≥ 2n³.** PROVED from the paper's own lemma: in
  `eq:abel` the term j = n is D_n S_n = (1/n)·nF_n = F_n, so `thm:convex` gives V_0 − F_n = Σ_{j<n} D_j S_j ≥ D_1 > 0
  (same for `thm:A`). MACHINE-CHECKED at 50 digits for eight n. "At infinity this is a theorem" can be replaced
  by "For e^{2y_2} ≥ 2n³ this is a theorem", and the open range of the conjecture stated.
- S2. PC(3) holds by Issue 1, hence NR(3,H) for all H ≥ 0 by `thm:transfer`, with no computer and no preprint.
- S3. The minima quoted in lines 878–879 and 886 all lie at y_2 = 12 or 10, inside the regime already covered by
  `thm:convex`. Restricted to the open range, my scan gives larger minima of V_0/(cosh mD − 1): 8.58·10⁻²,
  1.525·10⁻², 2.4814·10⁻³, 2.4774·10⁻³, 2.4733·10⁻³ for n = 19, 100, 606, 607, 608, each at the largest radius
  below the threshold; min_{D,θ} is non-increasing in y_2. That is the more relevant evidence.
- S4. Open problem 2 could ask for W(y,θ) > 0 for all θ, the infinitesimal form of `conj:Omega`; no negative value
  for 3 ≤ n ≤ 400 on 16n angles, nor for n = 2000, 10000, 32769.

## Checks run

Author's scripts, run from `code/` (float64 unless stated):

| script | result |
|---|---|
| `scout_regimes.py` (10 s) | Ω minima 4.4445e-01, 8.1872e-02, 1.5101e-02, 2.4770e-03, all at (y_2 = 10, mD = 0.01, θ = π), "negative in 0/410 pairs"; convexity values 0.131, 0.11, 0.213, 0.267, 0.236, 0.259, 0.261, 0.319. Matches the paper. |
| `scout_global.py 19 100` (1 s), `606 607 608` (9 s) | 2280 pairs, 741 radii, 8n angles, negative pairs 0; min V/(cosh mD−1) = 8.2352e-02, 1.5101e-02, 2.4780e-03, 2.4740e-03, 2.4699e-03 at (y_2 = 12, mD = 0.003, Fejér zero next to π); min_y min_l W/m² positive (same values). Matches the paper. |
| `check_explicit.py` (23 s; 96 s when the machine was loaded; mpmath 50 digits) | Output identical to `logs/check_explicit.log`; violations = 0 for the nine n. |
| `test_core.py` (30–110 s) | Runs without error; identities hold at rounding level, 0 violations in its part (e). |

My scripts, all in `code/referee/`, paths computed from `__file__`, each at most 37 s on the idle machine (at most
80 s when it was loaded) and far below 1 GB:

| script | what it tests | result | arithmetic |
|---|---|---|---|
| `R6-intro-evidence_Tn_exact.py` | T_n for n = 4, 19, 100, 607 and closed form for 2 ≤ n ≤ 1500; 1344 second differences of d'_k with rational e^D; identity `eq:abel` for Ω∞ and Ω∞ ≥ D'_1; limit `eq:Tn`; W∞ at Fejér zeros | all as in the paper; ratio Ω∞(D,π)/(cosh mD−1) increasing in D; W∞(θ_l) = (2m − n/2)/sin²(πl/n) | exact fractions; mpmath 40 digits for (3)–(5) |
| `R6-intro-evidence_mp_checks.py` | (A) recurrences, ODE, Riccati against the defining sums; (B) Ω ratio at the paper's minimum point versus T_n/m²; (C) V_0 ratio at the paper's minimum point; (D) remainder of the expansion; (E) accuracy of b_k ≈ b_−; (F) `eq:transfer` from the definitions, 300 random samples | (A) errors ≤ 4·10⁻³⁴; (B) Issue 3; (C) 0.082351752, 0.015100517, 0.0024780299, 0.0024739598, 0.00246987; (D) R/D³ → (1/4)∂_yW; (E) Issue 9; (F) error 10⁻³⁹ | mpmath 40 digits |
| `R6-intro-evidence_reproduce.py` | rebuilds the author's grids; counts pairs; brackets [last failing, first passing] for the convexity threshold | Issues 2 and 4; no non-convex pair for n = 3,…,7 | float64 |
| `R6-intro-evidence_convexity_threshold.py` | Part 1: convexity for n = 3,…,9 on 9660 pairs; Part 2: infinitesimal threshold; Part 3: threshold over 40 separations by bisection; Part 4: which separations fail; Part 5: unit-circle coefficient P(m) | Part 1: 0/9660 for n ≤ 7, 4459 and 4875 for n = 8, 9; Parts 2–5: Issue 1 | mpmath 30 digits (1), float64 (2–4, with 30-digit spot checks in 4), exact integers and mpmath 60 digits (5) |
| `R6-intro-evidence_fine_scan.py` (also `A 10000 32769`, `B 606 1000 2000`) | independent implementation (agrees with `nrcore.log_h` to 5·10⁻¹⁴); W on 439 radii × 16n angles; V_0 and Ω on about 10⁴ pairs (201 radii × 50 separations) × 16n angles; minima in the open range | no negative W for n ∈ {3, 4, 5, 8, 19, 100, 607, 2000, 10000, 32769}; no negative V_0 or Ω for n ∈ {3, 4, 8, 19, 100, 606, 607, 608, 1000, 2000}; every minimum ≥ its limit at infinity (ratios 1.000000–1.00003); S3 | float64 |
| `R6-intro-evidence_sweep_all_n.py` | every n: W for 3 ≤ n ≤ 400 (239 radii × 16n angles); Ω and V_0 for 3 ≤ n ≤ 80 (2430 pairs × 16n angles) | no negative value; no minimum below the limit at infinity; min_θ W non-increasing in y | float64 |
| `R6-intro-evidence_mechanisms.py` | (b) threshold D_b(y_2); (b') G_n(D) > 0 for e^{−D} ≤ 1/3; n = 3 convexity on 14520 pairs; (d) slopes of L_k versus convexity | Issue 9; n = 3: all D_j ≥ 0 | float64 (b), exact fractions (b'), mpmath 90 digits (n = 3), 40 digits (d) |
| `R6-intro-evidence_convex_regime_spot.py` | conclusion of `thm:convex` and Ω ≥ D_1 at X ∈ {2, 3, 20}·n³, ten D, n ∈ {3, 6, 7, 11, 25, 47, 101, 250} | 0 violations in 240 cases; (Ω − D_1)/D_1 ≥ 0 | mpmath 50 digits |

By hand: comparison of each sentence of the abstract and of items (1)–(7) with the statements of `thm:A`, `thm:B`,
`thm:transfer`, `thm:compact`, `thm:convex`, `thm:explicitH`, `cor:annulus`, `thm:index`, `thm:structure`; the
reduction strong form ⇒ original conjecture; the second differences in "At infinity this is a theorem"; the
expansion near the diagonal; the proofs in Issues 1 and 9 and in S1. To judge the abstract I also went through
the proofs of `prop:criterion`, `thm:A`, `thm:B`, `thm:transfer`, `thm:convex` (both numerical chains, D ≤ 1 and
D > 1, including the equality 1/36 + 1/288 = 1/32 at n = 3), `thm:explicitH` and `cor:annulus`, and found no error;
these are assigned to other referees and I do not report on them further.

## What I could not verify

- The contents of [NR], [BR], [Shmalo], [Khandhawit] (no web in this task): the original wording of the
  conjecture, the attribution of the shifted version to [BR], the ranges n ≤ 18 and 3 ≤ n ≤ 606, the value 607,
  and whether the statement certified in [Khandhawit] is exactly `def:PC`. My only source is the untrusted archive
  note `reference/nr-conjecture/reports/preprints.md`, itself partly based on a paraphrase.
- Positivity of V_0, Ω and W in the open range: float64 grids only. No interval arithmetic was used.
- Convexity of (d_k) for 4 ≤ n ≤ 7 at all radii: 30-digit grid evidence, plus the proved positive coefficient at
  the unit circle; no proof. The margin at n = 7 is thin (relative second difference 1.3·10⁻³).
- The thresholds e^{2y*_n}/n³, the limit 1/18 and the bounds D_c(n, y_2): float64 bisection and a leading-order
  computation, not proved.
- The proofs of `thm:compact`, `thm:index` and `thm:structure`: I compared their statements with the abstract and
  introduction and read the proofs once, but did not re-derive them (assigned to R3 and R5).
