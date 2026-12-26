# S1-convex-proof — referee report on Section 8 (`sec:explicit`), Lemma `lem:zeros` through Corollary `cor:annulus`

Second referee pass; adversarial reading of the REWRITTEN proof of Theorem `thm:convex` (threshold `X_n` of
`eq:Xn`, comparison with `d_k^0 = c_k cosh((m-k)D)`), and of `lem:zeros`, `cor:pairsfar`, `thm:explicitH`,
`cor:annulus`. Paper version: `paper/main.tex`, 1137 lines, md5 `47996a51676519921487d31270a29e1d` (unchanged
during my pass). Line numbers refer to it. All paths are relative to the repository root.

Labels: PROVED (complete written argument in the paper, re-derived by me by hand), MACHINE-CHECKED (exact
integer arithmetic, or interval arithmetic, at the points stated), NUMERICAL EVIDENCE (multiprecision or
floating point, not interval). I formed my own view before opening `referee/R4-explicit.md` and
`referee/R9-explicit-rederive.md`; both refereed the previous proof (threshold `2n^3`); the present proof is
the argument of R9, Section A. I found nothing wrong in `notes/BRIEF.md` concerning this part.

## Verdict

**Correct, with minor (expository) fixes** (`correct_with_minor_fixes`).

I found **no error and no gap** in Lemma `lem:zeros`, Theorem `thm:convex` (statement and every line of the
new proof), Corollary `cor:pairsfar`, Theorem `thm:explicitH` and Corollary `cor:annulus`. The issues listed
below are expository (severity minor or typo); none affects a statement. Issue 5 lies outside my part.

What I re-derived by hand (PROVED), including the edge cases I was asked to look at:

1. **`lem:zeros`.** `h_k(y) = e^{-(m-k)y} p_k(e^{2y})`. The Jacobi sum with both parameters `k` and degree
   `N = m-k`: `C(N+k,N-nu) = C(m,N-nu) = C(m,nu+k)`, so the display is right; `x -> (x-1)/(x+1)` is an increasing
   bijection `(-1,1) -> (-oo,0)`; degree `N`, leading coefficient `C(m,m-k)C(m,m) = C(m,k)`; sum of the roots
   `C(m,k+1)C(m,m-1)/C(m,k) = m(m-k)/(k+1)`; `h_k = C(m,k) prod_i (e^y + a_i e^{-y})`, hence
   `beta_k = sum_i 2a_i/(a_i + e^{2y})`; the two bounds for all real `y` (the gap of the upper one is
   `2a^2/(x(a+x)) <= 2a^2/x^2`, and `sum a_i^2 <= (sum a_i)^2`); palindromic coefficients, hence
   `h_k = sum_b C(m,b)C(m,b+k) cosh((m-k-2b)y)` and `h_k' >= 0` on `[0,oo)`. Boundary cases: `k = m` (no zeros,
   `s_1(m) = 0`, `beta_m = 0`, `h_m = 1`) and `k = 0` (`s_1(0) = m^2`).
2. **`eq:deltabounds`.** `int_{y_2}^{y_1} 2 s_1 e^{-2y} dy = s_1 (e^{-2y_2} - e^{-2y_1}) = s_1 U/X`; `delta_k >= 0`
   because `beta_k >= 0` (sum formula). **Is `h_k' >= 0` on `[0,oo)` enough for `L_k >= 0` when `y_2 = 0`? Yes:**
   `h_k` is nondecreasing on `[0,oo)` and `y_1 > y_2 >= 0`, so `h_k(y_1) >= h_k(y_2) > 0`; nothing at `y < 0` is
   used. (`y_2 = 0` is admissible only for `n = 3`, because `X_n >= 9` for `n >= 4`.)
3. **`eq:defect`.** `e_0 = cosh(mD) - cosh(mD) = 0` (the sequence has `d_0 = cosh mD`, and `c_0 = 1`);
   `e_m = (1/n)(1 - cosh L_m) = 0` because `h_m = 1`; `e_n = 0 - 0`. For `1 <= k <= m-1`:
   `e_k = c_k (cosh((m-k)D) - cosh L_k) = c_k int_{L_k}^{(m-k)D} sinh t dt`; the interval has length `delta_k` and
   lies in `[0,(m-k)D]`, where `0 <= sinh t <= sinh((m-k)D)`; then `delta_k <= s_1(k)U/X`. Both inequalities and
   the lower bound `0 <= e_k` are right.
4. **Step 1.** `m-(j-1) = q`, `m-j = q-1`, `m-(j+1) = q-2`, `n c_{j-1} = q+1`, `n c_j = q`, `n c_{j+1} = q-1`.
   With `a = (q-1)D`: `(q+1)cosh(a+D) + (q-1)cosh(a-D) - 2q cosh a = 2q(cosh D - 1)cosh a + 2 sinh D sinh a`.
   Valid at `j = 1` (`d^0_0 = cosh mD`, `q = m`) and at `j = m-1` (`d^0_m = 1/n`, `q = 2`); positive because `D > 0`.
5. **Step 2.** `U = 2e^{-D} sinh D`; `2e^{-D} cosh D = 1 + e^{-2D}`;
   `2e^{-D} sinh^2 D = 2e^{-D}(cosh D + 1)(cosh D - 1) = (1+e^{-D})^2 (cosh D - 1)`; the expansion of
   `U sinh(a+D)`; hence
   `n Delta^0_j - U sinh(qD) = (1-e^{-2D}) sinh D sinh((q-1)D) + (2q-(1+e^{-D})^2)(cosh D - 1)cosh((q-1)D) >= 0`
   for `q >= 2`. **`q >= 2` is really needed:** for `q = 1` the right-hand side is `(2-(1+e^{-D})^2)(cosh D - 1)`,
   negative for `D < log(1+sqrt 2)`. In the proof `q = n-j >= 2` because `j <= m-1`. The step is tight to leading
   order at `q = 2`, `D -> 0` (difference `4D^3`, both sides `~ 4D^2`).
6. **Step 3.** `Delta_j = Delta^0_j - e_{j-1} + 2e_j - e_{j+1}` and `e_j >= 0`; `c_{j-1} = (q+1)/n`,
   `s_1(j-1) = m(m-j+1)/j = mq/j`, `c_{j+1} = (q-1)/n`, `s_1(j+1) = m(m-j-1)/(j+2) = m(q-2)/(j+2)`; the two
   displayed bounds (the factor `n` of Step 2 cancels the `1/n` of `c`; `sinh((q-2)D) <= sinh(qD)`).
   `j = 1`: `e_0 = 0`, only the second term remains, `R_1 = (n-2)(n-3)/3`. `j = m-1`: `e_m = 0`, and the displayed
   bound is `0` as well (`q = 2`), so `eq:defect` is not needed at `k = m`. `R_2 = (n-1)(n-2)/2 + (n-3)(n-4)/4 =
   (3n^2-13n+16)/4`; `12(R_2 - R_1) = 5n^2-19n+24` (discriminant -119); `R_j` strictly decreasing on
   `2 <= j <= m-1` (Issue 2); `X_n = mR_2 = (3n^3-16n^2+29n-16)/4` and `(3/4)n^3 - X_n = (16n^2-29n+16)/4 > 0`
   (discriminant -183). `Delta_m = c_{m-1} cosh L_{m-1} - 2/n = (2/n)(cosh L_{m-1} - 1)` (uses `m-1 >= 1`),
   `Delta_n = d_m = 1/n`, `Delta_j = 0` for `j > n`.
   **n = 3:** the only index with `1 <= j <= m-1` is `j = 1`; `R_1 = 0`, `e_0 = 0`, `e_2 = e_m = 0`, so
   `Delta_1 >= Delta^0_1 > 0` for all `y_1 > y_2 >= 0`; `Delta_2 = (2/3)(cosh L_1 - 1) >= 0`, `Delta_3 = 1/3`. (The
   polynomial in `eq:Xn` would give 2 at `n = 3`; `X_3 := 1` is correct and is what the proof gives.)
   **n = 4:** `j in {1, 2}`, `j = 2 = m-1`, `R_1 = 2/3`, `R_2 = 3`, `X_4 = 9`, `1 - R_1/R_2 = 7/9`.
   Final appeal: `lem:convex` needs `Delta_j >= 0` for ALL `j >= 1` (available: `1..m-1`, `m`, `n`, `> n`) and
   `d_k = 0` for large `k`; `V_0(e^{y_1},e^{y_2},theta) = d_0 + 2 sum_k d_k cos k theta` is `eq:VH` with `H = 0`
   and `Y_0(e^y) = y` for `y >= 0`.
7. **`cor:pairsfar`.** The difference identity; `||log r| - |log s|| <= |log r - log s|`; the symmetric use of
   `thm:convex`; the case `s = 1/r != 1`. **n = 3, where the hypothesis is void: `V_0(r,s,theta) > 0` is true for
   ALL `r != s`.** Independent direct proof: `V_0 = cosh 2tau + (4/3) c cos theta + (2/3) cos 2theta` with
   `tau = log(r/s)`, `c = cosh L_1`, `L_1 = log(cosh y_1/cosh y_2)`, where `y_1 >= y_2` are `|log r|`, `|log s|` in
   decreasing order, so `0 <= L_1 <= y_1 - y_2 <= |tau|`. The minimum over `theta` is
   `cosh 2tau - 2/3 - c^2/3 >= (5/3)(c^2 - 1) >= 0` if `c <= 2`, and `cosh 2tau + 2/3 - (4/3)c >= 2c^2 - (4/3)c - 1/3
   > 0` if `c > 2`; equality forces `c = 1` and `tau = 0`, i.e. `r = s`. This includes `r = 1` or `s = 1`.
8. **`thm:explicitH`.** `cosh Y_H(r) = (H+1+r^2)/(2r) >= sqrt(H+1)` (AM-GM); `e^Y = cosh Y + sqrt(cosh^2 Y - 1)`
   for `Y >= 0`, hence `e^{Y_H(r)} >= sqrt(H+1) + sqrt H`, with equality exactly at `r = sqrt(H+1)`. For `X >= 1`,
   `(sqrt(H+1)+sqrt H)^2 >= X` is equivalent to `H >= (X-1)^2/(4X) = X/4 - 1/2 + 1/(4X)`; so `H >= X_n/4` and
   `H >= 3n^3/16` are sufficient, and for `n = 3` every `H >= 0` is admitted (also `H = 0`). Both cases of the
   proof are right: if `Y_H(r) != Y_H(s)`, `thm:convex` applies to the mapped radii in decreasing order (symmetry
   of `V_0`), and the bracket of `eq:transfer` is `>= 0` by `eq:Ylip`; if `Y_H(r) = Y_H(s)` and `r != s`, the
   first term is `F_n >= 0` and the bracket is `cosh(m log(r/s)) - 1 > 0`. At the boundary of the hypothesis
   the mapped radius of `r = sqrt(H+1)` is exactly `X_n^{1/2}`; the non-strict hypothesis of `thm:convex` covers
   it. Points at the origin and repeated points are handled inside `prop:criterion` (the set `N`;
   `V(r,r,.) = F_n >= 0`).
9. **`cor:annulus`.** The proof of `prop:criterion` uses `eq:pairpos` only for pairs `i, j in N` with
   `r_i != r_j` (for the sign of the left side of `eq:pairidentity` and for the conclusion `r_i = r_j`); pairs
   with equal radii need only `F_n >= 0`. If exactly one point is nonzero, the pair sum is empty and the right
   side is negative, so no such solution exists; consistent. `H = 0`: `e^{2|log r|} < X_n` is the stated
   annulus. `n = 3`: the conclusion cannot hold (`X_3 = 1`), so the corollary says that there is no
   non-polygonal solution, which is `thm:explicitH` for `n = 3`.

Machine confirmation (details under "Checks run"): every rational step of the proof and the conclusion hold
EXACTLY at 23 478 triples `(n, X, w)`, `n = 3..40`, `w - 1 = e^D - 1` from `1e-9` to `1e12`, `X = X_n` exactly,
slightly above, far above, and also below (the steps do not need `X >= X_n`); the two steps that involve the
logarithms `delta_k` hold by interval arithmetic at the same points; every displayed relation holds to 60
digits at 2326 real triples with `n` up to 200; the identities of Steps 1-3 are verified symbolically.

### How far below `X_n` does the conclusion really fail?

(NUMERICAL EVIDENCE, with exact confirmation on both sides of the threshold.) Let `X*_n` be the largest zero in
`X` of `min_j lim_{D->0} Delta_j/Delta^0_j` (found by 40-digit bisection). For `8 <= n <= 30`:

- the conclusion fails exactly (integer arithmetic) at `X = X*_n(1 - 1e-6)`, `w = 1 + 1e-9`, index `j = 2`, and
  holds exactly at `X = X*_n(1 + 1e-6)` for all 39 values of `w`;
- on a float grid (400 values of `X` in `[1, X_n]`, 140 values of `D` in `[1e-3, 20]`, and the limit `D -> 0`)
  the failing `X` form the initial segment `[1, X*_n)`, the binding case is always `j = 2`, `D -> 0`, and no
  failure occurs above `X*_n`; exactly, the conclusion fails at `X = 1`, `1.001`, `X*_n/10`, `X*_n/2`
  (`w - 1 in {1e-6, 1e-3, 1e-1}`). So for these `n` the SMALLEST `X` at which the conclusion fails is `X = 1`
  (`y_2 = 0`), and the conclusion holds from `X*_n` on.

For `3 <= n <= 7` no failure was found at any `X >= 1` (float grid; exact at 195 pairs `(X, w)` per `n` with
`X in {1, 1.001, 1.5, 3, 10}`); this is Proposition `prop:small`(a), which I did not referee.

| n | `X_n` | `X*_n` | `X_n / X*_n` | `X_n - X*_n` | `X*_n / n^3` |
|---|---|---|---|---|---|
| 8 | 182 | 5.84962 | 31.113 | 176.15 | 0.01143 |
| 9 | 284 | 12.38039 | 22.940 | 271.62 | 0.01698 |
| 10 | 418.5 | 21.08712 | 19.846 | 397.41 | 0.02109 |
| 11 | 590 | 32.39739 | 18.211 | 557.60 | 0.02434 |
| 12 | 803 | 46.67365 | 17.205 | 756.33 | 0.02701 |
| 13 | 1062 | 64.26167 | 16.526 | 997.74 | 0.02925 |
| 14 | 1371.5 | 85.50110 | 16.041 | 1286.00 | 0.03116 |
| 15 | 1736 | 110.72887 | 15.678 | 1625.27 | 0.03281 |
| 16 | 2160 | 140.28052 | 15.398 | 2019.72 | 0.03425 |
| 17 | 2648 | 174.49082 | 15.176 | 2473.51 | 0.03552 |
| 18 | 3204.5 | 213.69408 | 14.996 | 2990.81 | 0.03664 |
| 19 | 3834 | 258.22436 | 14.848 | 3575.78 | 0.03765 |
| 20 | 4541 | 308.41548 | 14.724 | 4232.58 | 0.03855 |
| 21 | 5330 | 364.60116 | 14.619 | 4965.40 | 0.03937 |
| 22 | 6205.5 | 427.11504 | 14.529 | 5778.38 | 0.04011 |
| 23 | 7172 | 496.29067 | 14.451 | 6675.71 | 0.04079 |
| 24 | 8234 | 572.46157 | 14.383 | 7661.54 | 0.04141 |
| 25 | 9396 | 655.96122 | 14.324 | 8740.04 | 0.04198 |
| 26 | 10662.5 | 747.12307 | 14.271 | 9915.38 | 0.04251 |
| 27 | 12038 | 846.28056 | 14.225 | 11191.72 | 0.04300 |
| 28 | 13527 | 953.76709 | 14.183 | 12573.23 | 0.04345 |
| 29 | 15134 | 1069.91608 | 14.145 | 14064.08 | 0.04387 |
| 30 | 16863.5 | 1195.06091 | 14.111 | 15668.44 | 0.04426 |

The ratio `X_n/X*_n` decreases towards `(3/4)/(1/18) = 13.5`. So the theorem is correct with a margin of a
factor 14 to 31 in `X` for `8 <= n <= 30` (and no hypothesis at all is needed for `n <= 7`). The values agree
with Remark `rem:sharpconvex` and Section 10 (`e^{y*}/n^{3/2} = 0.107`, `0.194` at `n = 8, 19`; mine: `0.1069`,
`0.1940`). At `X = X_n` itself the smallest value of `Delta_j/Delta^0_j` over all tested `w` is `0.488013`
(`n = 4`, `j = 2`, `D -> 0`; the limit is exactly `144952/297025`) and it increases with `n`: `0.650`, `0.730`,
`0.776`, `0.806` for `n = 5..8`, `0.867` (`n = 13`), `0.905` (`n = 30`), `0.911` (`n = 40`), `0.922` (`n = 150`); the
minimum is always at `j = 2` and the smallest `D`. The proof only gives `>= 0` there.

## Issues

No issue of severity "fatal" or "gap".

1. **Proof of `thm:convex`, lines 682-685 (`eq:deltabounds`) — minor (the reason for two of the four
   inequalities is not the one named).** Quoted: "By Lemma `lem:zeros` we have $L_k\ge0$, and integrating the
   upper bound in \eqref{eq:beta} gives $0\le\delta_k\le s_1(k)\,\frac UX$, hence $0\le L_k\le(m-k)D$."
   The inequality `0 <= delta_k` does not come from the upper bound of `eq:beta`, nor from its displayed lower
   bound (`2s_1/e^{2y} - 2s_1^2/e^{4y}` is negative when `e^{2y} < s_1(k)`; e.g. `n = 3`, `k = 0`, `y = 0` gives
   `-24`); it comes from `beta_k >= 0`, which is visible in the sum formula of `eq:beta`. Likewise, after "hence"
   only `L_k <= (m-k)D` follows from the display; `0 <= L_k` is the preceding sentence. Nothing is false.
   Suggested wording: "By Lemma `lem:zeros`, `L_k >= 0` (because `h_k' >= 0` on `[0,oo)`) and
   `0 <= beta_k(y) <= 2s_1(k)e^{-2y}`; integrating over `[y_2, y_1]` gives `0 <= delta_k <= s_1(k)U/X`, and
   therefore `0 <= L_k <= (m-k)D`."

2. **Proof of `thm:convex`, Step 3, line 717 — minor (assertion without reason).** Quoted: "For
   $2\le j\le m-1$ the number $R_j$ decreases in $j$". True, but the range matters (the numerator
   `(n-j-1)(n-j-2)` increases again for `j >= n-1`), and no reason is given. Suggested addition: "(for
   `j <= n-2` the numerators `(n-j+1)(n-j)` and `(n-j-1)(n-j-2)` are nonnegative and nonincreasing in `j`, the
   first one strictly decreasing, while the denominators `j` and `j+2` increase)". MACHINE-CHECKED: with
   `n = j+3+t`, `j = 2+u`, the numerator of `R_j - R_{j+1}` is a polynomial in `t, u >= 0` with nonnegative
   coefficients and constant term 540; brute force for `4 <= n <= 1500`.

3. **Section 10, lines 1088-1092, and `code/check_convex.py` — minor (the description of the check is
   slightly generous; all numbers are right).** Quoted: "A separate check with $50$-digit arithmetic (...)
   confirmed \eqref{eq:deltabounds}, \eqref{eq:defect}, \eqref{eq:ideal}, Step~2, \eqref{eq:Rj} and the
   conclusion of Theorem `thm:convex`". I re-ran the script: its output is identical to `logs/check_convex.log`
   (403 triples, no violation, minimum `0.4880` at `n = 4`, `j = 2`, `X = X_4`, `D = 1e-6`). What it tests, it
   tests correctly: grid and precision are as stated in the paper, the tolerances (`1e-38`; `1e-30` relative
   to `Delta^0_j` for `eq:Rj` and the conclusion) are far below the quantities tested, `n = 3` includes
   `y_2 = 0`, and `Delta_1 > 0` is tested strictly. But it does not test
   (a) the middle inequality of `eq:defect`, `e_k <= c_k delta_k sinh((m-k)D)` (script lines 103-105 test only
   `0 <= e_k` and `e_k <= c_k s_1(k)(U/X) sinh((m-k)D)`);
   (b) the three identities of Step 2 and the expansion of `U sinh(qD)` (line 112 tests only the final
   inequality);
   (c) the two bounds on `e_{j-1}`, `e_{j+1}` displayed in Step 3 (only their consequence `eq:Rj`).
   The list in the script's docstring (lines 6-11) is accurate, but its first line ("Check every displayed
   inequality in the proof") and `notes/STATUS.md` ("every displayed inequality checked") say more than is
   done. All of (a)-(c) hold: MACHINE-CHECKED in `S1-convex-proof_exact.py` (exact / interval) and
   `S1-convex-proof_symbolic.py`. Suggested fix: add the three comparisons to `check_convex.py` (a few lines),
   or say "the outer inequalities of \eqref{eq:defect}" and "the inequality of Step 2". The sentence "the
   smallest value of $\Delta_j/\Delta_j^0$ found was $0.488$" is right, and `0.488` is in fact the minimum over all
   `4 <= n <= 40` at `X = X_n` (exact arithmetic), not only over the ten values of `n` of that check.

4. **`lem:zeros`, lines 643 and 650 — typo (notation clash).** `\beta_k(y)` is defined in the statement, and
   the proof then takes "$\alpha=\beta=k$" for the Jacobi parameters (`\alpha` is also the parameter of the
   system `\mathcal S_\alpha` of `eq:Salpha`). Suggested: "with both parameters equal to $k$".

5. **Outside my part: Remark `rem:sharpconvex`, line 817 — minor (imprecise).** Quoted: "in all cases examined
   the failing index is $j=2$". This is right for the index that fails LAST as `e^{2y_2}` increases (the one
   that determines the threshold), but well below the threshold other second differences are negative too.
   MACHINE-CHECKED (integer arithmetic): at `e^{2y_2} = 1`, `e^D = 1 + 10^{-6}` the negative `Delta_j` are
   `j = 2` for `n = 8, 9, 10`; `j = 2, 3` for `n = 11..14`; `j = 2, 3, 4` for `n = 15, 16, 17`; `j = 2..5` for
   `n = 18, 19, 20`; `j = 2..6` for `n = 21..24`; `j = 2..7` for `n = 25, 26, 27`; `j = 2..8` for `n = 28, 29, 30`
   (the same sets at `e^D = 1001/1000` for `n = 10, 11, 30`, by a direct 50-digit evaluation of `eq:hk`).
   Reason: `h_k'(0) = 0` and `h_k''(0)/h_k(0) = (m^2-k^2)/(2m-1)`, so at `y_2 = 0` and `j >= 2`
   `Delta_j = (D^4/8) [second difference at k = j of c_k (m^2-k^2)^2]/(2m-1)^2 + O(D^6)`; the sign pattern of
   this coefficient coincides with the exact one for all `4 <= n <= 30` (no negative sign for `n <= 7`).
   Suggested: "the index at which convexity is lost at the threshold is `j = 2`".

Remarks that are not errors:

- `eq:deltabounds`, `eq:defect`, Steps 1-2 and `eq:Rj` hold for every `y_1 > y_2 >= 0`; only the last paragraph
  of Step 3 uses `X >= X_n`. (I tested them below `X_n` as well.)
- Since `R_1/R_2 < 4/9` for all `n >= 4`, the theorem gives the uniform explicit bound
  `V_0(e^{y_1},e^{y_2},theta) >= (5/9) Delta_1(D)` with the function `Delta_1(tau)` of Lemma `lem:Vinf`. In all
  exact tests even `Delta_1 >= Delta^0_1` holds (i.e. `2e_1 >= e_2`; 6825 triples with `n <= 24`, also below
  `X_n`); this is not claimed in the paper and not needed.
- The exact range of `H` covered by `thm:explicitH` is `H >= (X_n-1)^2/(4X_n)` (`1.78`, `6.01`, `13.88`, `26.50`,
  `45.00` for `n = 4..8`, against `X_n/4 = 2.25`, `6.5`, `14.375`, `27`, `45.5`); the statement already contains it
  in the form `(sqrt(H+1)+sqrt H)^2 >= X_n`, and `thm:structure`(ii) uses the weaker `X_n/4`. (R4 made the same
  remark for the old threshold.)

## Checks run

All scripts are in `code/referee/` and compute their paths from `__file__`. Peak memory: 25 to 175 MB.
CPU time: on the idle machine every run stays well below 2 minutes (the heaviest, the whole range `n = 3..40`
of the exact script in one go, took 116 s; it is now split into three runs); while other jobs were running on
the machine the same runs needed up to 160 s. Both figures are given where I have them (idle / busy).

| Script (CPU time) | What it tested | Result | Kind |
|---|---|---|---|
| `S1-convex-proof_symbolic.py` (6 s / 14 s) | Step 1 formulas (symbolic `n, j, D`); `eq:ideal` (symbolic `q`; Laurent polynomials in `w = e^D` for `q = 2..60`); the three identities of Step 2 and the expansion of `U sinh(qD)` (symbolic `q`); `n Delta^0_j - U sinh(qD)` as the explicitly nonnegative expression of item 5, plus a coefficientwise certificate in `b = w-1` for `q = 2..40`, and failure of the same for `q = 1`; Step 3 bookkeeping (`c_{j-1}`, `s_1(j-1)`, `c_{j+1}`, `s_1(j+1)`, the two constants of `R_j`); `R_2`; `12(R_2-R_1)`; `X_n = mR_2`; `(3/4)n^3 - X_n`; monotonicity of `R_j` (certificate, and brute force `n <= 1500`); `n = 3`, `n = 4`; `(sqrt(H+1)+sqrt H)^2 >= X <=> H >= (X-1)^2/(4X)`; `(X_n-1)^2/(4X_n) < X_n/4 < 3n^3/16` (`n <= 2000`) | all pass | exact / symbolic |
| `S1-convex-proof_lemma_zeros.py` (10 s / 32 s) | the Jacobi sum with both parameters `k` against sympy's `jacobi` and against `((x+1)/2)^N p_k((x-1)/(x+1))` (`m <= 12`, 90 pairs); `p_k` squarefree with exactly `m-k` zeros in `(-oo,0)` by Sturm sequences (`m <= 34`, 629 pairs); `s_1(k)`, leading coefficient (`m <= 400`), palindromy (`m <= 60`); both bounds of `eq:beta` and `beta_k >= 0` at 29 rational `x = e^{2y}` in `[1e-12, 1e12]`, on both sides of 1 (`m <= 30` and `m = 45, 60`; 17 458 triples); certificate for `h_k' >= 0` on `[0,oo)` (`m <= 40`); the integral of the upper bound | all pass | exact |
| same, part Z7 | identity `eq:beta` and the product formula, roots from `polyroots`, 396 samples with `y in [-4, 6]` | max rel. error `2e-60` | 60 digits, numerical |
| `S1-convex-proof_exact.py`, three runs `3 30`, `31 36`, `37 40` (116 s in all on the idle machine; 97 s, 86 s, 87 s busy) | for `n = 3..40`; `X in {X_n, X_n(1+1e-12), X_n(1+1e-6), X_n+1/1000, 1.01X_n, 1.5X_n, 2X_n, 10X_n, 1000X_n, 3n^3/4, 2n^3}` and, for the steps only, `X in {1, 3/2, X_n/10, X_n/2, 0.999X_n}`; 39 rational `w = e^D`, `w-1` from `1e-9` to `1e12` (23 478 triples, 16 302 of them with `X >= X_n`): the conclusion (`Delta_j >= 0` for `1 <= j <= m`, `Delta_1 > 0`); `0 <= L_k <= (m-k)D`; `e_m = 0`; `e_k >= 0`; last bound of `eq:defect`; `eq:ideal` and its positivity; Step 2; the two bounds of Step 3; `eq:Rj` | 0 violations | exact (integers) |
| same | `0 <= delta_k <= s_1(k)U/X` and the middle bound of `eq:defect` (485 589 enclosures of `delta_k`) | 0 violations, 0 undecided | interval arithmetic (`mpmath.iv`, 80 digits) |
| same, self-tests | the integer model against a 50-digit evaluation of `eq:hk` (`3e-49`); the script finds `Delta_2 < 0` at `n = 8`, `X = 1`, `w = 1001/1000`; below `X_n` it reports failures of the conclusion for `n >= 8` (35 to 50 of 195 pairs), none for `n <= 7` | pass | - |
| `S1-convex-proof_random.py` (17 s / 28 s) | (a) 1500 random triples (`n in 3..40`, `X/X_n - 1 in {0} U [1e-12, 10]`, `w-1 in [1e-9, 1e6]`): conclusion and `eq:Rj`; (b) control at `X = X_n/40`, `n >= 12`, small `D`: the conclusion must fail (60 of 60 do) while `eq:Rj` holds; (c) `n in {50, 64, 81, 100, 128, 150}` at `X = X_n`, five values of `w`; (d) `Delta_1 >= Delta^0_1` (6825 triples); (e) indices with `Delta_j < 0` at `X = 1` against the sign of the `D^4` coefficient, `n = 4..30`, and the identities `h_k(0) = C(2m,m-k)`, `h_k''(0)/h_k(0) = (m^2-k^2)/(2m-1)` | 0 violations, 0 mismatches | exact (integers) |
| `S1-convex-proof_steps.py` (67 s / 158 s) | each displayed (in)equality separately: `eq:beta` (both bounds, at `y_1` and `y_2`), `eq:deltabounds`, `delta_k = int beta_k` (192 quadratures), `e_0 = e_m = e_n = 0`, all four relations of `eq:defect`, Step 1, `eq:ideal`, the three identities and the inequality of Step 2, the decomposition and the two bounds of Step 3, `eq:Rj`, the conclusion, `Delta_m`, `Delta_n`, the Abel identity of `lem:convex`, `V_0 >= Delta_1` at 8 angles including Fejer zeros (4 angles for `n >= 100`); 2326 real triples: `n in {3,4,5,6,7,8,10,13,19,30,41,60,100,200}`, `X in {X_n, X_n(1+1e-9), sqrt2 X_n, pi X_n, 3n^3/4, 2n^3, 50n^3}` and below (`1, e^{0.002}, 1.7, X_n/3, 0.9X_n`), 16 values of `D` from `1e-9` to 40 | no violation; smallest relative margins: Step 2 `1e-9` (`q = 2`, `D = 1e-9`, as predicted in item 5), `eq:defect` `1e-8`, Step 3 bounds `5e-15` and `3e-8`, `eq:Rj` `4e-21` (large `D`), conclusion `0.488`; identities to `1e-42` or better. One margin is not resolved at 60 digits: the lower bound of `eq:beta` at `k = m-1` and huge `x = e^{2y}` (computed relative margin `-1.5e-61`; the true relative gap is `1/x^2`, far below 60 digits there); that inequality is decided exactly in `lemma_zeros`, part Z4 | 60 digits, numerical |
| `S1-convex-proof_threshold.py` (11 s / 30 s) | for `n = 3..30`: float scan of `min_j Delta_j/Delta^0_j` on 400 values of `X in [1, X_n]` and 140 of `D in [1e-3, 20]` plus the limit `D -> 0`; 40-digit bisection for `X*_n`; 40-digit values at `X*_n(1 +- 1e-4)` for ten `D`; exact signs at `X*_n(1 +- 1e-6)` and at `X = 1, 1.001, X*_n/10, X*_n/2` | the table above | float + 40 digits + exact, as stated |
| `S1-convex-proof_explicitH.py` (9 s / 27 s) | starting from the definitions `eq:fk`, `eq:K`, `eq:V`: `f_k` = Fourier integral = `r^m h_k(Y_H(r))`; `e^{Y_H(r)} >= sqrt(H+1)+sqrt H` (4000 random `(H, r)`, `H <= 1e5`, `r in [1e-8, 1e8]`), equality at `r = sqrt(H+1)`; definition of `V_H` = `eq:VH` = right side of `eq:transfer`, sign of the bracket (240 samples); `thm:explicitH` at `H = (X_n-1)^2/(4X_n)`, `X_n/4`, `3n^3/16` (`n in {3,4,5,6,8,12}`; for `n = 3`: `H in {0, 0.05, 1, 5.0625}`; random pairs, `r/s = 1+1e-6`, `rs = H+1`, `r = sqrt(H+1)`, extreme radii; 13 125 evaluations): `V_H > 0` and `V_H >= Delta_1 +` bracket; `cor:pairsfar` (`n in {3,4,5,7,10}`): both radii outside, both inside, one on each side, `s = 1/r`, the boundary, and for `n = 3` all pairs including `r = 1`, compared with the closed-form minimum of item 7; the identity behind `prop:criterion` for arbitrary configurations with points at the origin and repeated points | all pass | 40 digits, numerical (the threshold equivalence: exact) |
| `code/check_convex.py` (the author's; 16-19 s) | re-run without changes | output identical to `logs/check_convex.log`; see Issue 3 | exact part + 50 digits |

## What I could not verify

- The two references to Szego's book: I have no access to it here (no web). From memory, (4.3.2) is the
  explicit sum for `P_n^{(alpha,beta)}` and Theorem 3.3.1 the theorem on the zeros of orthogonal polynomials,
  but the numbers are unchecked. The formula agrees with sympy's Jacobi polynomials (exact, `m <= 12`), and the
  real-rootedness of `p_k` was confirmed independently of the citation by Sturm sequences (`m <= 34`).
- For general real parameters and general `n` the theorem rests on the written proof, which I checked by hand
  line by line; the machine checks are exact only at rational points with `n <= 40` (spot checks to `n = 150`)
  and numerical (60 digits, not interval) elsewhere. The interval checks assume that `mpmath.iv` rounds
  outward correctly.
- The true threshold `X*_n` is numerical. The limit `D -> 0` is solved to 40 digits, but "no failure above
  `X*_n` for any `D`" and "failure on all of `[1, X*_n)`" were tested only on grids (float for
  `D in [1e-3, 20]`; exact for 39 values of `w` just above `X*_n` and three values of `w` at four `X` below; 40
  digits for ten values of `D` at `X*_n(1 +- 1e-4)`). I did not prove that `D -> 0` is the binding case.
- Results from outside my part that the proofs here use — `lem:convex`, `lem:reduction` with `eq:Ylip`,
  `eq:VH`, `thm:transfer`, `prop:criterion`, `lem:Vinf` — I read and re-derived as far as they are used, and
  tested numerically (rows `steps` and `explicitH`), but their line-by-line refereeing belongs to other
  reports. `prop:small`, `rem:small` and `rem:sharpconvex` were not refereed here (Issue 5 is an incidental
  finding of the threshold computation).
- The LaTeX source was read, not compiled.
