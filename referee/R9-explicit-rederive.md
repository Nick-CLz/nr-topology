# Referee report R9-explicit-rederive

Second, independent referee for the explicit theorem of `paper/main.tex`, Section 8
(Lemma `lem:zeros`, Theorem `thm:convex`, Corollary `cor:pairsfar`, Theorem `thm:explicitH`,
Corollary `cor:annulus`, Remark `rem:sharpconvex`), working by re-derivation.

Protocol followed: read Sections 2-4 and the five statements only; proved Theorem `thm:convex` myself
(Section A below, written before I opened the paper's proof); then read the paper's proofs and compared
line by line (Section B); then checked the deductions (Section C) and the question of the threshold (Section D).
All scripts are in `code/referee/R9-explicit-rederive_*.py`.

Labels: PROVED = complete written argument (here or in the paper) that I checked by hand;
EXACT = verified in exact rational/integer arithmetic on the stated finite set;
NUMERICAL = mpmath (40-60 digits) or float64 evidence only.

---------------------------------------------------------------------------------------------------

## Verdict

**Correct, with minor fixes. No fatal error and no gap found in the assigned part.**

* Lemma `lem:zeros`: correct (PROVED; also EXACT for n <= 30 by Sturm sequences).
* Theorem `thm:convex`: the statement is true and the paper's proof is complete. I confirmed every
  line of it by hand, every rational side condition exactly for 3 <= n <= 5000, every displayed
  inequality with 60-digit arithmetic on 2465 points (n, X, D) including X = 2n^3 exactly and both
  sides of D = 1, and the conclusion (D_j >= 0, D_1 > 0, V_0 >= D_1) in exact rational arithmetic on
  1560 points. **First line of the paper's proof that I could not confirm: none.**
* My own proof (Section A) is different (additive instead of multiplicative, no case split, no
  lower bound on beta_k needed) and gives the same statement with a *better* constant,
  X >= (n-1)(3n^2-13n+16)/4 < (3/4) n^3 instead of X >= 2 n^3. The two arguments agree wherever
  they overlap; there is no discrepancy in the direction of an inequality or in an index range.
* Corollary `cor:pairsfar`, Theorem `thm:explicitH`, Corollary `cor:annulus`: they follow as claimed,
  including the pairs with Y_H(r) = Y_H(s), r != s, configurations with points at the origin, and
  repeated points (Section C).
* The only incorrect sentence I found is in Remark `rem:sharpconvex` (range "3 <= n"), see Issue 1.

---------------------------------------------------------------------------------------------------

## Issues

### 1. Remark `rem:sharpconvex` (lines 704-709) - severity: minor (false as stated for n <= 7)

Offending text: "Numerically (...), for $3\le n\le1200$ the sequence $(d_k)$ fails to be convex for some
pairs as soon as $e^{2y_2}$ drops below a threshold which lies between $10^{-2}n^3$ and $10^{-1}n^3$."

Why it is wrong.
* n = 3: the sequence is convex for **all** y_1 > y_2 >= 0 (PROVED, three lines): h_1 = 4 cosh y, so
  L_1 = log(cosh y_1 / cosh y_2) in [0, D], and
  D_1 = cosh 2D - (4/3) cosh L_1 + 1/3 >= cosh 2D - (4/3) cosh D + 1/3 = (2/3)(3 cosh D + 1)(cosh D - 1) > 0,
  D_2 = (2/3)(cosh L_1 - 1) >= 0, D_3 = 1/3. So there is no threshold at all (and PC(3) follows from
  Lemma `lem:convex` alone).
* n = 4, 5, 6, 7: no failure of convexity exists on a fine grid (NUMERICAL, mpmath 40 digits:
  245 values of X = e^{2y_2} in [1, 2n^3] x 23 values of D in [1e-8, 30], plus the limit D -> 0,
  plus for n = 5, 6, 7 a denser scan y_2 in [0, 1.2] x D in [1e-4, 4] near the unit circle);
  script `R9-explicit-rederive_remark_small_n.py` (S2), (S2b). For n = 5, 6, 7 the window
  [1e-2 n^3, 1e-1 n^3] lies above 1, so the sentence asserts a failure that does not occur
  (for n = 3, 4 a "threshold" below 1 would make it vacuous).
* n >= 8: convexity does fail. Since h_k'/h_k = (m^2-k^2) y/(2m-1) + O(y^3) as y -> 0, for
  D << y_2 << 1 the sign of D_2 is the sign of
  T_2 = c_1 k_1^2 - 2 c_2 k_2^2 + c_3 k_3^2 with k_j = m^2 - j^2, and (EXACT, sympy)
  n T_2 = -2(2n^3 - 16n^2 + n + 78), which is negative exactly for n >= 8 (positive for
  4 <= n <= 7). EXACT certificate: n = 8, X = 3, e^{-D} = 999/1000 gives D_2 < 0.
* For 8 <= n <= 1200 the window is right: the largest X at which some D_j < 0 is
  X*(n) = 0.0114 n^3 (n = 8), 0.0211 n^3 (10), 0.0377 n^3 (19), 0.0522 n^3 (100), 0.0550 n^3 (607),
  0.0553 n^3 (1200) (NUMERICAL, float64 bisection for 19 values of n in [8, 1200] with ten values of
  mD in [1e-4, 300]; sign change confirmed with mpmath for n <= 50); the worst case is D -> 0, j = 2;
  in the limit D -> 0 the ratio X*(n)/n^3 is strictly increasing for all 8 <= n <= 80 and the failure
  set is the whole interval below X*(n) (float64, `R9-explicit-rederive_small_facts.py` (F2)); the
  first-order asymptotic value is n^3/18 = 0.0556 n^3 (Section D).

Corrected statement (the numbers are those of my runs; the authors should quote their own):
"Numerically, for the tested $n$ with $8\le n\le 1200$ the sequence $(d_k)$ fails to be convex for
some pairs as soon as $e^{2y_2}$ drops below a threshold $X^*(n)$ with $0.011\,n^3<X^*(n)<0.056\,n^3$
(the failure occurs first at $j=2$, $D\to0$, and $X^*(n)/n^3\to1/18$ to first order); for
$3\le n\le7$ the sequence is convex for all pairs $y_1>y_2\ge0$ (proved for $n=3$, numerical for
$4\le n\le7$)."

### 2. Section 10, "Convexity threshold" (lines 891-895) - severity: minor (outside my part; it is the source of Issue 1)

Offending text: "For $n\in\{4,8,19,50,100,300,607,1200\}$ ... the sequence $(d_k)$ ... was convex for all
tested pairs with $y_2\ge y_n^*$ and not convex for some pair below, where
$e^{y_n^*}/n^{3/2}\in[0.11,0.32]$."

I reproduced the experiment with an independent, cancellation-free evaluation
(`R9-explicit-rederive_remark_small_n.py` (S5)) and obtain exactly the range [0.110, 0.319], but:
* for n = 4 there is **no** failing pair on the grid (0 of 140 values of y_2); the reported
  y_4^* = 0.05 is the smallest grid point and "not convex for some pair below" is vacuous;
* the upper end 0.32 (n = 1200) is an artefact of the 4.7% grid step in y_2 (a factor 1.5 in e^{y}
  at y = 9.5): the true value is e^{y*}/n^{3/2} = 0.235 for n = 1200, and it lies in [0.107, 0.235]
  for all tested n in [8, 1200] (every n in 8..80 and 13 further values up to 1200). In particular the
  squares of the paper's numbers, [0.012, 0.102], do not literally give "between 1e-2 n^3 and
  1e-1 n^3" (0.102 > 0.1), while the true thresholds do.

Suggested fix: drop n = 4 from the list (or state that for n = 4 no failure was found), and quote the
bisected thresholds instead of grid points.

### 3. Theorem `thm:convex`, Theorem `thm:explicitH`, Corollary `cor:annulus` - severity: minor (NOT an error; the constants can be improved by the same method, with a shorter proof)

The hypothesis $e^{2y_2}\ge 2n^3$ can be replaced by
$e^{2y_2}\ge X_{R9}(n):=\tfrac14(n-1)(3n^2-13n+16)$ (which is $<\tfrac34n^3$), and for n = 3 by no
condition at all (y_2 >= 0). Complete proof in Section A (PROVED by the written argument there;
each line tested numerically; conclusion EXACT at 273 rational points with X = X_R9(n) and 273 with
X = (3/4)n^3, n = 4..24). Consequences, by the paper's own deductions: `thm:explicitH` for all
H >= 3n^3/16 (indeed whenever (sqrt(H+1)+sqrt(H))^2 >= X_R9(n)), and `cor:annulus` with the annulus
((3/4)n^3)^{-1/2} < |x_j| < ((3/4)n^3)^{1/2}. Independently of this, the proof of `thm:explicitH`
as written already gives slightly more than stated: (sqrt(H+1)+sqrt(H))^2 >= 2n^3 iff
H >= n^3/2 - 1/2 + 1/(8n^3). How far the method can go at all: Section D.

### 4. Proofs of `cor:pairsfar` (line 675) and `thm:explicitH` (lines 686-687) - severity: minor (expository)

"If $|\log r|\ne|\log s|$, Theorem~\ref{thm:convex} applies" / "the first term ... is positive by
Theorem~\ref{thm:convex}". Theorem `thm:convex` is stated for an ordered pair y_1 > y_2; here it is
applied to (max, min) of the two mapped radii, which uses the symmetry
V_0(a, b, theta) = V_0(b, a, theta) (immediate from (eq:V), or from (eq:VH) since cosh is even).
Suggested fix: add "by the symmetry $V_0(a,b,\theta)=V_0(b,a,\theta)$ we may assume
$Y_H(r)>Y_H(s)$".

### 5. Notation - severity: typo

* Line 317 (Lemma `lem:convex`, used in `thm:convex`): `e^{ii\theta}` - the summation index i collides
  with the imaginary unit; write `\sum_{|l|<j}(j-|l|)e^{il\theta}`.
* Section 8 reuses letters that have other meanings elsewhere: D (= y_1 - y_2) next to D_j (second
  differences); Q, delta, eps (Section 7: parameter rectangle and parameters; Section 8:
  (1-e^{-2D})/X, delta_k, epsilon_j); L_k (logs in Sections 3, 8, 10; line bundles in Section 9);
  p_k (polynomials in Section 8; power sums in the proof of `thm:index`, line 763); g (g_j in
  Section 8, radial profiles g_k in Section 7). None of this causes an error.

No other issue. In particular I checked and found correct: the sum of roots s_1(k) = m(m-k)/(k+1);
both bounds in (eq:beta) for all real y; the integration giving (eq:deltabounds); the identity for
A_j; the product formula u_{j-1}+u_{j+1} = 2 cosh(L_j - eps_j) cosh g_j; the integral bound
(valid whatever the sign of L_j - eps_j, since tanh is increasing); tanh t >= t - t^3/3 for t >= 0
(its derivative t^2 - tanh^2 t is >= 0); the two numerical chains (D <= 1 and D > 1) including the
equality 1/(12n) + 1/(32n^2) = 1/32 at n = 3; the three decompositions of D_j in Step 3; the boundary
indices j = m, n, > n; the case n = 3 (m - 1 = 1: only j = 1 is interior, and "2 <= j <= m-1" is empty);
strict versus non-strict inequalities at X = 2n^3, at D = 1, at H = n^3/2 and at the ends of the annulus.

---------------------------------------------------------------------------------------------------

## A. My own proof of Theorem `thm:convex` (written before reading the paper's proof)

Notation: m = n-1, c_k = 1 - k/n, X = e^{2y_2} >= 1, D = y_1 - y_2 > 0, U = 1 - e^{-2D} = 2 e^{-D} sinh D,
s_1(k) = m(m-k)/(k+1). From Lemma `lem:zeros` (statement only): beta_k = (m-k) - h_k'/h_k satisfies
0 <= beta_k(y) <= 2 s_1(k) e^{-2y}, and h_k' >= 0 on [0, oo). Put delta_k = int_{y_2}^{y_1} beta_k. Then

    L_k = (m-k) D - delta_k,   0 <= delta_k <= s_1(k) U / X,   0 <= L_k <= (m-k) D.          (A0)

Ideal sequence: d_k^0 = c_k cosh((m-k)D) for 0 <= k <= n (so d_0^0 = d_0 = cosh mD, d_m^0 = d_m = 1/n,
d_n^0 = d_n = 0). Defect: e_k = d_k^0 - d_k. Then e_0 = e_m = e_n = 0 and, for 1 <= k <= m-1,

    0 <= e_k = c_k int_{L_k}^{(m-k)D} sinh t dt <= c_k delta_k sinh((m-k)D) <= c_k s_1(k) (U/X) sinh((m-k)D).   (A1)

Ideal second differences: for 1 <= j <= m-1 put q = n - j (2 <= q <= n-1). With
cosh(qD) + cosh((q-2)D) = 2 cosh((q-1)D) cosh D and cosh(qD) - cosh((q-2)D) = 2 sinh((q-1)D) sinh D,

    n D_j^0 := (q+1) cosh(qD) - 2q cosh((q-1)D) + (q-1) cosh((q-2)D)
             = 2q (cosh D - 1) cosh((q-1)D) + 2 sinh D sinh((q-1)D)   > 0.                    (A2)

Key inequality: for q >= 2 and D > 0,

    U sinh(qD) <= n D_j^0.                                                                   (A3)

Proof: U sinh(qD) = (1 + e^{-2D}) sinh D sinh((q-1)D) + (1 + e^{-D})^2 (cosh D - 1) cosh((q-1)D)
(expand sinh(qD) and use 2 e^{-D} sinh^2 D = (1+e^{-D})^2 (cosh D - 1)); now 1 + e^{-2D} <= 2 and
(1 + e^{-D})^2 <= 4 <= 2q.

Conclusion for 1 <= j <= m-1: D_j = D_j^0 - e_{j-1} + 2 e_j - e_{j+1} >= D_j^0 - e_{j-1} - e_{j+1}. By (A1), (A3)
and sinh((q-2)D) <= sinh(qD), with s_1(j-1) = m q / j and s_1(j+1) = m (q-2)/(j+2):

    e_{j-1} <= (q+1) q m / (j X) * D_j^0   (j >= 2;  e_0 = 0),
    e_{j+1} <= (q-1)(q-2) m / ((j+2) X) * D_j^0,

    D_j >= D_j^0 * (1 - (m/X) R_j),    R_j := [j >= 2] (n-j+1)(n-j)/j + (n-j-1)(n-j-2)/(j+2).   (A4)

R_j is decreasing in j for 2 <= j <= m-1, R_1 = (n-2)(n-3)/3 < R_2 = (3n^2 - 13n + 16)/4 (n >= 4), and
R_1 = 0 for n = 3. Hence, if X >= m R_2 = X_R9(n) (no condition for n = 3), then D_j >= 0 for
1 <= j <= m-1 and D_1 >= D_1^0 (1 - R_1/R_2) > 0. The remaining indices are trivial:
D_m = (2/n)(cosh L_{m-1} - 1) >= 0, D_n = d_m = 1/n, D_j = 0 for j > n. Since
X_R9(n) < (3/4) n^3 < 2 n^3, this proves Theorem `thm:convex` (and Issue 3). QED

Where my chain is tight / lossy (NUMERICAL, script `..._own_proof.py`):
* (A3) is asymptotically an equality for q = 2, D -> 0 (ratio n D_j^0 / (U sinh qD) -> (3q-2)/(2q) as
  D -> 0, -> q+1 as D -> oo); it costs a factor 3/2 for large q at small D.
* (A1) is sharp to first order in 1/X.
* The main loss is the discarded term +2 e_j: at j = 2, small D, large n, e_1 : e_2 : e_3 is
  1/2 : 1/3 : 1/4, so 1/2 + 1/4 = 3/4 replaces 1/2 - 2/3 + 1/4 = 1/12 (factor 9).
  Together: 9 * 3/2 = 13.5 = (3/4)/(1/18), which is exactly the distance between my constant and
  the numerical truth n^3/18 (Section D).
* At X = X_R9(n) the true value of min_j D_j/D_j^0 over the tested grid is 0.488 (n = 4, j = 2,
  D -> 0), not 0.

## B. Comparison with the paper's proof, line by line

| Paper (lines) | Claim | Status |
|---|---|---|
| 571-572 | h_k(y) = e^{-(m-k)y} p_k(e^{2y}) | confirmed by hand |
| 585-592 | Jacobi formula, N distinct zeros in (-1,1), Moebius map | by hand; EXACT vs sympy's Jacobi polynomials for n <= 14 (104 pairs); EXACT Sturm count of negative roots for all k, n <= 30 (435 pairs) and n = 45, 64 (6 values of k) |
| 593-594 | sum a_{k,i} = m(m-k)/(k+1) | by hand; EXACT (same range) |
| 595-596 | identity and two bounds in (eq:beta) | by hand (2a/(a+x) - 2a/x + 2a^2/x^2 = 2a^3/(x^2(a+x)), symbolic); NUMERICAL 40 digits, y in [-3, 12] |
| 597-598 | palindromy, h_k' >= 0 on [0, oo) | by hand; EXACT palindromy |
| 612-617 | L_k = (m-k)D - delta_k >= 0, (eq:deltabounds), Q <= min(1,2D)/X, Q_2 <= min(1,4D)/(2X^2) | by hand; NUMERICAL 60 digits (2465 points, all k) |
| 618-622 | formulas for g_j, eps_j | by hand; NUMERICAL |
| 623-626 | (eq:gbound), Theta >= 1 - 1/(2n) >= 5/6 | by hand; EXACT for 3 <= n <= 5000 |
| 627-630 | A_j identity, (eq:epsbound) | by hand; EXACT (n <= 400, all j); NUMERICAL |
| 631-637 | product formula; eps_j <= 0 case; integral bound; reduction to (eq:star) | by hand; NUMERICAL (eps_j > 0 in all 63510 tested cases) |
| 638-642 | log cosh t >= t^2/2 - t^4/12 >= 5t^2/12; tanh L_j <= min(1,(m-j)D); (m-j)A_j < n^3/6; (m-j)s_1(j)^2 < n^5/4 | by hand; EXACT (rational parts); NUMERICAL (elementary functions) |
| 643-649 | chain for D <= 1 | by hand; (2/X)[n^3/6 + n^5/(4X)] = 1/6 + 1/(8n) at X = 2n^3 EXACT; whole chain NUMERICAL |
| 649-652 | chain for D > 1; 1/(12n)+1/(32n^2) <= 1/32 (equality at n = 3) | by hand; EXACT; NUMERICAL |
| 654-664 | Step 3 decompositions, D_1 > 0, D_m, D_n | by hand; EXACT at 1560 rational points |
| 663-664 | V_0 = d_0 + 2 sum d_k cos k theta >= D_1 | by hand (Lemma `lem:convex` re-derived); EXACT at theta in {0, pi/3, pi/2, 2pi/3, pi}; NUMERICAL at all Fejer zeros |

Discrepancies between my derivation and the paper's, and their resolution:

1. *Constant.* Mine: X >= X_R9(n) < 0.75 n^3; paper: X >= 2n^3. Not a contradiction (the paper's
   hypothesis is stronger). Resolved EXACTLY: at X = X_R9(n) and at X = (3/4)n^3 all D_j >= 0 on
   273 + 273 rational points (n = 4..24). The paper's intermediate claim of Step 2 (convexity of
   u_k = cosh L_k) still holds at X = (3/4)n^3 on this test set, but it is **false** at X = X_R9(n)
   for small n (first exact failure: n = 4, X = 9, e^{-D} = 1 - 1e-9) and at X = n^3/2
   (n = 20, 40, exact), although (d_k) is convex at all these points. So the difference comes from
   the paper proving more than it needs in Step 2 (convexity of u_k alone) and using the positive
   term (1/n)(u_{j-1} - u_{j+1}) of Step 3 only through its sign; nothing is wrong.
2. *Ingredients.* The paper needs the lower bound in (eq:beta) (to control
   eps_j = (delta_{j-1}+delta_{j+1})/2 - delta_j) and a case split D <= 1 / D > 1; my argument needs
   neither.
3. *Index ranges and directions of inequalities.* Identical coverage: interior 1 <= j <= m-1 (the
   paper treats j = 1 separately because d_0 = cosh mD is not c_0 cosh L_0; I absorb this in e_0 = 0),
   then j = m, j = n, j > n. No discrepancy.
4. *Small n.* My (A4) gives convexity for all pairs when n = 3; this does not contradict the theorem
   but does contradict Remark `rem:sharpconvex` (Issue 1).

Tightness of the paper's chain at X = 2n^3 (NUMERICAL, `..._proof_steps.py`): the margin in (eq:star),
log cosh g_j / (eps_j tanh L_j), is >= 3.07 on the whole grid (minimum at j = 1, D -> 0, large n; limit 3);
the displayed chain itself has margin (5/12)Theta^2 / (1/6 + 1/(8n)) >= 1.71 (n = 3); the D > 1 chain
has margin >= 16.7; and min_j D_j / D_j^0 = 0.947 (n = 4, j = 2, D -> 0): at X = 2n^3 every interior
second difference is at least 94.7% of the ideal one (D_j^0 = the second difference for delta = 0,
i.e. that of Theorem `thm:A`), so the theorem has a large margin at its own threshold.

## C. Do `cor:pairsfar`, `thm:explicitH`, `cor:annulus` follow? (Step 4)

* `cor:pairsfar` (PROVED): the L_k of V_0(r, s, .) depend only on (|log r|, |log s|), and
  cosh(m log(r/s)) >= cosh(m(|log r| - |log s|)); if |log r| != |log s| apply `thm:convex` to
  (max, min) (Issue 4); if |log r| = |log s| and r != s then s = 1/r != 1, all L_k = 0 and
  V_0 = cosh(2m log r) - 1 + F_n > 0. Boundary min(|log r|, |log s|) = (1/2) log(2n^3) is included
  because `thm:convex` assumes e^{2y_2} >= 2n^3 (non-strict). Correct.
* `thm:explicitH` (PROVED): e^{Y_H(r)} = cosh Y + sinh Y >= sqrt(H+1) + sqrt(H), so
  e^{2Y_H(r)} >= 4H + 1 > 4H >= 2n^3 for every r > 0. For r != s:
  if Y_H(r) != Y_H(s), V_H = V_0(e^{Y_H(r)}, e^{Y_H(s)}, .) + bracket >= D_1 + 0 > 0;
  if Y_H(r) = Y_H(s) (this happens exactly when r s = H + 1), all L_k = 0 and
  V_H = F_n + [cosh(m log(r/s)) - 1] > 0. So (eq:pairpos) holds for phi = f and
  Proposition `prop:criterion` applies. I re-derived the proposition: with N = {i : r_i > 0}, n' = |N|,
  the identity is sum_{pairs in N} 2 phi_m phi_m V = -(n - n') sum_{i in N} phi_m(r_i)^2;
  - points at the origin enter only through K(0, R, .) = 1 (needs f_k(0) = 0 for k >= 1: true), and
    force n' = n because the right side would be < 0 while the left side is >= 0;
  - a repeated nonzero point would give a pair term V(r, r, 0) = F_n(0) = n > 0, impossible once both
    sides vanish; so the points are automatically distinct;
  - n' = 1 is covered (empty left side, negative right side).
  Hence every solution x != 0 is a regular n-gon, in the multiset form of Conjecture `conj:NR`. Correct.
  NUMERICAL confirmation: the generalised identity (with the residual terms E_k on the right) holds
  on 48 random configurations with zeros and repeated points; V_H > 0 on 360 pairs x all Fejer zeros
  with H in {n^3/2, n^3/2(1+1e-9), n^3, 25n^3}, including r s = H + 1 and r/s = 1 +- 1e-6; a float
  least-squares search at H = n^3/2 (n = 3..6, 240 starts, some with repeated points or points at 0)
  converged to regular n-gons in all 240 runs.
* `cor:annulus` (PROVED): the proof of `prop:criterion` uses positivity only for pairs of radii of
  nonzero points of x, and nonnegativity V(r, r, .) = F_n >= 0 for equal radii; if all nonzero points
  had e^{2Y_H} >= 2n^3 the argument above would apply verbatim. For H = 0, e^{2Y_0(r)} < 2n^3 iff
  (2n^3)^{-1/2} < r < (2n^3)^{1/2}; a point with |x_j| = 1 is in the annulus; points exactly on the
  boundary circles count as "far", consistently with the non-strict hypothesis of `thm:convex`. Correct.

Edge cases checked explicitly (all fine):
* n = 3: m - 1 = 1, so j = 1 is the only interior index, j = 2 = m, j = 3 = n; the D > 1 chain has
  equality 1/(12n) + 1/(32n^2) = 1/32 only in a non-strict step. n = 2 is excluded in Section 8
  (and the theorem is trivial there: D_1 = cosh D - 1, D_2 = 1/2).
* k = m: h_m = 1, L_m = 0, delta_m = 0, s_1(m) = 0, d_m = 1/n; k = m-1: p_{m-1} = m(1+t), a = 1 = s_1(m-1).
  k = n/2 plays no special role in Section 8.
* X = 2n^3 exactly, D -> 0 (D_j -> 0+ but D_1 > 0 for every D > 0), D = 1 and D = 1 + 1e-6 (both
  branches of the case split), D up to 80 and e^{-D} = 1e-9 (exact).
* Equal radii: V(r, r, .) = F_n >= 0 is used only through nonnegativity; equal mapped radii with
  r != s (r s = H + 1; for H = 0, s = 1/r): bracket > 0.
* Points at the origin; repeated points; a single nonzero point (n' = 1): see above.
* H = n^3/2 exactly: e^{2Y_H} >= 4H + 1 > 2n^3 (strict), so the hypothesis of `thm:convex` holds
  with room; H = 0 in `cor:annulus`: a point with r = 1 has Y_0 = 0 and lies in the annulus.

## D. Can the threshold 2n^3 be lowered by the same method? (Step 5, bonus)

Yes for the constant, no for the exponent (when n >= 8).

| Variant | Threshold for X = e^{2y_2} | Status |
|---|---|---|
| paper, as stated | 2 n^3 | PROVED (paper) |
| paper's displayed inequalities with 2 replaced by c | c >= 1.65 works for all n >= 3 (the binding case is n = 3, D <= 1: 1/(3c) + 1/(6c^2) <= (5/12)(1 - 1/(3c))^2 iff c >= 1.643; the D > 1 chain is far from binding) | by-hand estimate; the D <= 1 inequality EXACT for c = 33/20, 3 <= n <= 2000; not written out as a proof |
| paper's structure (Step 2 = convexity of u_k) | cannot go below X_u(n); X_u(n)/n^3 = 0.089 (n=3), 0.232 (4), 0.445 (8), 0.574 (19), 0.649 (100), 0.665 (1200), limit 2/3 | NUMERICAL; EXACT failures of Step 2 at X = n^3/2 for n = 20, 40 |
| additive argument of Section A | (n-1)(3n^2-13n+16)/4 < (3/4) n^3; nothing for n = 3 | PROVED (Section A) |
| true convexity threshold of (d_k) | none for n <= 7; X*(n)/n^3 = 0.0114 (8), 0.0170 (9), 0.0211 (10), 0.0377 (19), 0.0488 (50), 0.0522 (100), 0.0544 (300), 0.0550 (607), 0.0553 (1200) | NUMERICAL (float bisection; mpmath sign change for n <= 50; EXACT failures at X = 0.03 n^3 and none found at 0.06 n^3 for n = 19, 50) |

First-order explanation of the last line (heuristic, consistent with the numbers): as D -> 0,
D_j ~ (D^2/2) (w_{j-1} - 2 w_j + w_{j+1}) with w_0 = m^2, w_k = c_k b_k(y_2)^2,
b_k = (m-k) - beta_k ~ (m-k)(1 - 2m/((k+1)X)). The unperturbed second difference is (6(n-j)-4)/n, the
perturbation at j = 2 is -(4m/(nX)) P(n) with
P(n) = (n-1)(n-2)^2/2 - 2(n-2)(n-3)^2/3 + (n-3)(n-4)^2/4 ~ n^3/12 (because 1/2 - 2/3 + 1/4 = 1/12), so
convexity fails for X below about 4 m P(n)/(6n-16) ~ n^3/18. (j = 1 is helped by d_0 = cosh mD;
j >= 3 is weaker: 1/3 - 2/4 + 1/5 = 1/30.) Numerically the worst case over D is indeed D -> 0.

So: the convexity method can reach at best about n^3/18, a factor 36 below the paper's 2n^3
(for `thm:explicitH`: H of order n^3/72 instead of n^3/2), and the exponent 3 in Remark
`rem:sharpconvex` is correct for n >= 8. The short argument of Section A already gains a factor
8/3 (H >= 3n^3/16). Side remark: for 3 <= n <= 7 convexity seems to hold for all pairs, which would give
PC(n) for these n without any computation beyond Lemma `lem:convex` (proved only for n = 3 here).

---------------------------------------------------------------------------------------------------

## Checks run

All scripts: `python3 code/referee/<name>`; each runs in under 100 s and well under 1 GB; none writes files;
paths are computed from `__file__`.

| Script | What it tested | Result | Kind |
|---|---|---|---|
| `R9-explicit-rederive_lemma_zeros.py` | Lemma `lem:zeros`: Jacobi identity vs sympy (n <= 14, 104 pairs); Sturm count of distinct negative roots, sum of roots, palindromy, leading coefficient, h_k(0) = C(2m, m-k) (all k, n <= 30: 435 pairs; n = 45, 64: 6 k each); symbolic identity behind the lower bound; beta_k identity and two-sided bounds, h_k' >= 0 (n in {3,4,5,6,8,11,16,23}, y in [-3,12]) | all pass; max abs(beta(sum) - beta(roots)) = 2.2e-39 | EXACT (first five) + mpmath 40 digits (last) |
| `R9-explicit-rederive_exact_rational.py` | Conclusion of `thm:convex` with X and e^{-D} rational, so every D_j is a rational number: L_k >= 0, g_j >= 0, convexity of u_k (Step 2), the Step-3 identities, D_j >= 0, D_1 > 0, V_0 = sum D_j S_j >= D_1 at theta in {0, pi/3, pi/2, 2pi/3, pi}. n = 3..30, 36, 44; X in {2n^3, 2n^3+1e-6, 3n^3, 20n^3}; 13 values of e^{-D} in [1e-9, 1-1e-9]: 1560 points. Also X = (3/4)n^3 and X = X_R9(n), n = 4..24 (273 points each) | 1560/1560 pass. Below the paper's threshold: D_j >= 0 and V_0 >= D_1 > 0 at all 546 points; Step 2 holds at (3/4)n^3 on this set but fails at X_R9(n) (first at n = 4) | EXACT |
| `R9-explicit-rederive_proof_steps.py` | Every displayed inequality of the paper's proof: rational side conditions for 3 <= n <= 5000 (j-dependent ones for n <= 400); elementary inequalities on (0,10]; then (eq:deltabounds), (eq:gbound), (eq:epsbound), product formula, integral bound, (eq:star), both chains, Step 2, Step 3, Abel identity and V_0 >= D_1 at all Fejer zeros, for n in {3,...,10,12,15,19,24,30,40,60,90,130}, X/n^3 in {2, 2(1+1e-12), 3, 30, 1e4}, 29 values of D in [1e-9, 80] incl. 1 and 1+1e-6: 2465 points | all pass; margins quoted in Section B | EXACT (rational part) + mpmath 60 digits |
| `R9-explicit-rederive_own_proof.py` | Section A: (A1)-(A4) and the closed form (A2); R_j facts for 3 <= n <= 3000; n in {3,...,70}, X in {X_R9, 0.75n^3, 2n^3, 50n^3} (n = 3: X in {1, 1.5, 4, 54}), 13 values of D: 676 points | all pass; min n D_j^0/(U sinh qD) = 1.0000 (q = 2, D -> 0); min D_j/D_j^0 at X >= X_R9 is 0.488 | EXACT (R_j) + mpmath 50 digits |
| `R9-explicit-rederive_threshold.py` | True convexity threshold X*(n) (finite D and D -> 0), threshold X_u(n) of the paper's Step 2, for 24 values of n in [3, 1200]; cross-check of L_k against `nrcore.log_h`; exact sign of the y_2 -> 0, D -> 0 limit; mpmath confirmation of sign changes (n <= 50) and of convexity on a grid for n = 3..7 | table in Section D; first-order formula 4mP(n)/(6n-16) agrees within 0.7% at n = 1200 | float64 (bisection) + EXACT (limit sign) + mpmath 40 digits |
| `R9-explicit-rederive_remark_small_n.py` | n = 3 identity; n = 4..7 convex on 245 x 23 grid, and n = 5, 6, 7 on a denser 49 x 40 grid near the unit circle; exact certificates (n = 8 non-convex; n = 19, 50 at 0.03n^3 / 0.06n^3; Step 2 false at n^3/2 for n = 20, 40); reproduction of the Section-10 experiment | all as described in Issues 1, 2; reproduced range [0.110, 0.319] | EXACT (S1, S3, S4) + mpmath 40 digits (S2) + float64 (S5) |
| `R9-explicit-rederive_transfer_explicitH.py` | f_k = r^m h_k(Y_H) from the multinomial sum; V_H from the definition (eq:K)-(eq:V) = (eq:VH) = (eq:transfer); sign of the bracket; e^{2Y_H} >= (sqrt(H+1)+sqrt(H))^2 >= 4H+1; minimal H; V_H > 0 for H >= n^3/2 incl. r s = H+1 and near-diagonal pairs; generalised pair identity with zeros and repeated points; float search for solutions at H = n^3/2 | all pass; 240/240 searches end at regular n-gons | mpmath 50 digits (T1-T5); float64 (T6) |
| `R9-explicit-rederive_small_facts.py` | (F1) n T_2 = -2(2n^3 - 16n^2 + n + 78), sign for 4 <= n <= 3000, and the expansion h_k'/h_k = (m^2-k^2) y/(2m-1) + O(y^3); (F2) D -> 0 threshold X*(n)/n^3 for every n in 8..80 (400-point scan in X plus bisection); (F3) the constant c for which the paper's displayed D <= 1 chain closes | (F1) T_2 > 0 exactly for n = 4..7; (F2) strictly increasing from 0.01143 to 0.05135, failure set = whole interval (1.05, X*); (F3) c >= 1.6425 (n = 3 binding; c = 33/20 verified for 3 <= n <= 2000) | EXACT (F1, F3) + mpmath 40 digits (expansion) + float64 (F2) |

## What I could not verify

* The equation and theorem numbers of the Szego citations ((4.3.2), Theorem 3.3.1): no access to
  the book. The mathematical content was verified independently (exactly for n <= 30, and against
  sympy's Jacobi polynomials for n <= 14); real-rootedness for all n rests on the classical theorem.
* Convexity of (d_k) for all pairs when n = 4, 5, 6, 7: grid evidence only (proved only for n = 3).
* The limit X*(n)/n^3 -> 1/18 and the claim that the worst case is D -> 0: numerical evidence plus a
  first-order expansion, not a proof. The thresholds X*(n) and X_u(n) for n > 50 are float64 only.
* My proof in Section A has not been checked by anyone else; each line was tested numerically and the
  conclusion exactly, at the points listed.
* Numerical checks are on finite grids; the validity of `thm:convex` for all (n, y_1, y_2) rests on
  the written proofs (the paper's and mine), which I checked by hand.
* The sentence of Remark `rem:sharpconvex` "Below this threshold V_0 appears to remain positive" and
  everything in Section 10 other than the convexity-threshold experiment were not examined.
* Results outside my part that Section 8 uses (Lemma `lem:fourier`, Lemma `lem:reduction`,
  Proposition `prop:criterion`, Lemma `lem:convex`, Theorem `thm:transfer`) were re-derived by hand and
  spot-checked numerically, but not refereed with the same thoroughness.
* The literature claims about [Khandhawit] and [Shmalo] (not used in Section 8).
