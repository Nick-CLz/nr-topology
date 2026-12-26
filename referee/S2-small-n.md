# S2-small-n — Proposition `prop:small`, Remarks `rem:small` and `rem:sharpconvex` (end of Section 8)

Second-pass adversarial report on `paper/main.tex` (version of 2026-12-25 21:24, 1137 lines), lines 767–820,
plus the places where the same numbers are quoted (Section 1, lines 141–145; Section 10, lines 1084–1088 and
1107–1110). I formed my view and wrote my own implementation before opening `code/certify_convexity.py`, the
logs, or `referee/R*.md`.

Labels: PROVED = complete written argument checked by me; MACHINE-CHECKED = exact integer/rational arithmetic;
NUMERICAL EVIDENCE = float64 or mpmath on grids.

## Verdict

**No error found in any statement that is claimed as proved. Verdict: correct with minor fixes.**

* `prop:small` (a) and (b) — **MACHINE-CHECKED, independently reproduced.** My own exact implementation
  (different construction: `p_k` from the Laurent expansion of `(t+1/t+z+1/z)^m`, dense integer tables,
  Kronecker products, built in `(X,w)` and Taylor-shifted, and a second time directly in the shifted variables)
  confirms: every coefficient of `N_j(X_0+a,1+b)` is `>= 0` for all `j = 1..m`, for `n = 3..7` with `X_0 = 1`
  and for **all** `n = 8..20` with `X_0 = ceil(n^3/16)`; `N_1` has the pure power `b^2` with positive
  coefficient. `Delta_j = N_j/M_j` with the denominator stated in the paper was confirmed against the definition
  in exact rational arithmetic (all `j`, `n = 3..20`). Only afterwards did I compare with the author's script:
  its polynomials `N_j(X_0+a,1+b)` and denominators coincide with mine coefficient by coefficient for every
  `n = 3..20` at the bases used in the proposition, and the logs are reproduced.
* The **logic** of the certificate is complete: `M_j > 0`; nonnegative coefficients in `(a,b)` give
  `Delta_j >= 0` on `X >= X_0`, `w >= 1`; the pure `b`-power gives `Delta_1 > 0` for `w > 1`; `j = m` is inside
  the certified range (and trivial: `N_m = 2m^2 (w-1)^2 (Xw-1)^2`); `Delta_n = 1/n`, `Delta_j = 0` for `j > n`;
  `y_2 = 0` is `a = 0` in case (a). The conclusion is exactly `PC(n)` of `def:PC` (`1 <= s < r`), and
  `thm:transfer` + `prop:criterion` then give "for every `H >= 0` every solution `x != 0` is a regular `n`-gon",
  including configurations with points at the origin (`n' < n` is contradictory) and repeated points
  (`F_n(0) = n != 0`). I re-derived both steps by hand and found no gap.
* `rem:small` — **PROVED** (all formulas verified by hand and with sympy; the `n = 8` claim is exact:
  `Delta_2 = -1.5870599989...e-14 < 0` at `e^{2y_2} = 1`, `e^D = 1001/1000`).
* `rem:sharpconvex`, italic statement and its proof — **PROVED**; every term of the asymptotic computation is
  right, and the statement is justified as worded (fixed `C < 1/18`, then `n >= n_0(C)`, then `D < D_0(n,C)`).
  The bracket "between 1/18 and 3/4" is right.
* `rem:sharpconvex`, numerical paragraph, and the threshold values in Sections 1 and 10 — **NUMERICAL EVIDENCE,
  reproduced**: `C_n^* = 0.011425, 0.037648, 0.052191, 0.055276` for `n = 8, 19, 100, 1200`. One sentence of
  that paragraph is false as worded (Issue 1), and the description of how the numbers were obtained does not
  match the numbers in the third digit (Issue 2). The last sentence (`V_0` stays positive below the threshold)
  is consistent with my own float64 scan for eleven values of `n` between 8 and 100.

New, beyond the paper (Issue 6): for `8 <= n <= 20` the same certificate works with the much smaller bases
`X_0 = 6, 13, 22, 33, 47, 65, 86, 111, 141, 175, 214, 259, 309`, and these integers are sharp
(exact `Delta_2 < 0` at `X_0 - 1`). MACHINE-CHECKED.

## Issues

### 1. `rem:sharpconvex`, lines 815–817 — severity: **minor** (a sentence of the numerical paragraph is false as worded)

Quoted: "in all cases examined the failing index is $j=2$."

Why it is wrong. For `n >= 11` other second differences fail as well, at smaller radii. Exact rational values
from the definition of `Delta_j`, at `e^D = 1001/1000`:

| n | `e^{2y_2}` | indices with `Delta_j < 0` |
|---|---|---|
| 8, 9, 10 | 1 | {2} |
| 11–14 | 1 | {2, 3} |
| 15–17 | 1 | {2, 3, 4} |
| 18–20 | 1 | {2, 3, 4, 5} |
| 19 | 4 / 16 / 64 / 144, 256 / 259 | {2,3,4,5} / {2,3,4} / {2,3} / {2} / none |
| 50 | 4 / 100 / 1000 / 6000 / 6101 | {2..13} / {2..8} / {2,3,4} / {2} / none |

For instance `n = 11`, `e^{2y_2} = 1`: `Delta_2 = -5.12e-14`, `Delta_3 = -5.03e-15`; `n = 19`, `e^{2y_2} = 64`:
`Delta_2 = -1.24e-6`, `Delta_3 = -1.41e-7` (signs exact). `n = 19, 50, 100, ...` are among the "cases examined".
In the limit `D -> 0` the set of indices that fail somewhere is `{2}` for `n = 8`, `{2..5}` for `n = 19`,
`{2..14}` for `n = 50`, `{2..28}` for `n = 100`, `{2..86}`, `{2..175}`, `{2..347}` for `n = 300, 607, 1200`
(float64 scan of all `I_j`; exactly the same sets come out, in exact arithmetic, at `y_2 = 0` from the
`D^4`-coefficient `(1/8) SD_j[c_k (m^2-k^2)^2/(2m-1)^2]`).

The remark's own computation shows the same thing: for fixed `j >= 2` the second difference of `1/(k+1)` at
`k = j` is `2/(j(j+1)(j+2))` and that of `c_k(m-k)^2` is `(6(n-j)-4)/n`, so

    I_j -> 6 - 8/(C j(j+1)(j+2))        (X = C n^3, n -> infinity; j = 2 gives 6 - 1/(3C)),

which is negative for `C < 4/(3j(j+1)(j+2))`: `1/18, 1/45, 1/90, ...` for `j = 2, 3, 4, ...`. So for fixed
`C < 1/45` and large `n` also `Delta_3 < 0` for small `D`. (Confirmed with mpmath: `I_3 = -0.438, -0.595, -0.643`
at `C = 1/50`, `n = 300, 1000, 3000`, limit `-2/3`; at `n = 1200` the largest zeros of `I_3, ..., I_6` are at
about `0.022, 0.011, 0.006, 0.004 n^3` on a float64 grid with 4 % resolution.)

What is true (numerically): `j = 2` is the **last** index to fail as `e^{2y_2}` increases, so it alone determines
the threshold, and it is always among the failing indices (0 exceptions among 21 042 non-convex grid pairs,
`n in {8, 19, 50, 100}`, `mD in [0.02, 80]`, float64).

Corrected sentence: "in all cases examined the index that determines the threshold is $j=2$: $\Delta_2$ is
negative whenever some $\Delta_j$ is, while for $n\ge11$ further indices $j=3,4,\dots$ fail at smaller radii
(asymptotically, $\Delta_j$ fails below about $\frac{4n^3}{3j(j+1)(j+2)}$)."

### 2. Section 10 "Convexity threshold", lines 1084–1088 (the numbers quoted in `rem:sharpconvex` and Section 1) — severity: **minor**

Quoted: "on a $140$-point geometric grid of $y_2\in[0.05,30]$ and $mD\in\{0.1,0.3,1,3,10,30\}$ ... a bisection
gives $e^{y_n^*}/n^{3/2}\approx0.107,\,0.194,\,0.221,\,0.228,\,0.233,\,0.2345,\,0.235$".

The values are correct **as thresholds for `D -> 0`** (largest zero of `I_2`, mpmath 40 digits), but they are not
what a bisection over the six stated separations gives; the first two differ in the third digit:

| n | 8 | 19 | 50 | 100 | 300 | 607 | 1200 |
|---|---|---|---|---|---|---|---|
| paper | 0.107 | 0.194 | 0.221 | 0.228 | 0.233 | 0.2345 | 0.235 |
| `D -> 0`: `e^{y^*}/n^{3/2}` | 0.106888 | 0.194030 | 0.220916 | 0.228453 | 0.233317 | 0.234527 | 0.235109 |
| `D -> 0`: `C_n^* = e^{2y^*}/n^3` | 0.011425 | 0.037648 | 0.048804 | 0.052191 | 0.054437 | 0.055003 | 0.055276 |
| smallest stated separation `mD = 0.1` | 0.106097 | 0.193406 | 0.220577 | 0.228216 | 0.233150 | 0.234378 | 0.234969 |

(For small `D` the threshold at separation `D` is close to `y^* - D/2`, because
`L_k = b_k(y_2 + D/2) D + O(D^3)`, hence `Delta_2(y_2,D) = (D^2/2) I_2(y_2 + D/2) + O(D^4)`; larger separations
give smaller thresholds, e.g. `0.0968, 0.1812` at `mD = 1` for `n = 8, 19`.) On the stated grid, pairs with `y_2`
between the fourth and the second row are convex for all six separations, so the sentence "not convex for some
pair below" describes the `D -> 0` threshold, not that grid. "About 0.011 (n = 8)" and "about 0.055 (n = 1200)"
in `rem:sharpconvex` and Section 1 are right.

Correction: say that the quoted values are the thresholds in the limit `D -> 0`, i.e. the largest zero of
`I_2(y) = c_1b_1^2 - 2c_2b_2^2 + c_3b_3^2`, and that on the grid no non-convex pair was found above them; or add
smaller separations to the described grid.

### 3. `rem:sharpconvex`, line 815 — severity: **minor** (scope of a numerical statement)

Quoted: "for $8\le n\le1200$ the sequence $(d_k)$ fails to be convex ... exactly when $e^{2y_2}$ is below a
threshold $C_n^*n^3$, where $C_n^*$ increases".

Section 10 reports seven values of `n`, and Section 1 says "for the tested `n >= 8`". Write "for the tested
values `n in {8, 19, 50, 100, 300, 607, 1200}`". (For what it is worth: in the limit `D -> 0` I checked every
`n = 8..64`: `C_n^*` is strictly increasing and below 1/18; `I_2 > 0` at `C = 1/18` for every `n <= 400` and for
`n = 500, 700, ..., 2900, 3000`. For `8 <= n <= 20` see Issue 6, which makes "exactly when" rigorous up to the
integer part.)

### 4. Proof of `prop:small`, lines 779–787 — severity: **minor** (reproducibility of a computer-assisted proof)

Quoted: "is a rational function $N_j(X,w)/M_j(X,w)$ ... it is carried out by the script
\texttt{certify\_convexity.py} which accompanies this paper."

(i) `N_j` is defined only implicitly (as `Delta_j M_j`). Since the certificate is a statement about this specific
polynomial, print it. With `B_k = p_k(X)p_k(Xw^2)`, `T_k = p_k(Xw^2)^2 + w^{2(m-k)}p_k(X)^2` for `1 <= k <= m`
and the conventions `B_0 = B_n = 1`, `T_0 = w^{2m}+1`:

    N_j = (n-j+1) T_{j-1} B_j B_{j+1} - 2(n-j) w T_j B_{j-1} B_{j+1} + (n-j-1) w^2 T_{j+1} B_{j-1} B_j ,   1 <= j <= m.

(I verified that this is `Delta_j M_j`, and that it is the polynomial the script builds.) One may add that
`N_m = 2m^2 (w-1)^2 (Xw-1)^2`, so `j = m` needs no computer, and that every `N_j` is divisible by `(w-1)^2`
(`d_k = c_k + O(D^2)` and `c_k` is linear in `k`).

(ii) The default run of the script covers only `n = 3..8` with `X_0 = 1`. Part (b) needs the arguments `B 16`
(`n = 8..16`) and `C 17 20`; the paper should say so (or the script should run everything by default). The
header of the script is out of date: it calls `X_0 = 2n^3` "the range of Theorem thm:convex" and refers to a
version of `rem:sharpconvex` "which claims a failure threshold for 3 <= n".

### 5. `rem:small`, lines 794–797 — severity: **minor** (two steps left to the reader; both are correct)

Quoted: "one finds $e^{L_1}\ge E:=(1+4\rho^2)/5$" and "$\Delta_1\ge\cosh3D-\frac32\cosh2D+\frac12$".

(i) The first is the identity, with `u = cosh^2 y_2 >= 1`,
`e^{L_1} - E = (1+4 rho^2 u)/(1+4u) - (1+4 rho^2)/5 = 4 (rho^2-1)(u-1) / (5(1+4u)) >= 0`
(equality iff `y_2 = 0`); the next step uses `L_1 >= log E >= 0`.
(ii) The second uses `L_1 <= 2D` and `cosh L_2 >= 1`, i.e. (`eq:deltabounds`); say so.
Both factor signs are right: `48 rho^3+16 rho^2+48 rho-20 = 48t^3+160t^2+224t+92` at `rho = 1+t`, and
`4c^2+c-2 = 4t^2+9t+3` at `c = 1+t`.

### 6. `prop:small` (b) is far from sharp, and no consequence is drawn from it — severity: **minor** (improvement, not an error)

Quoted: "$e^{2y_2}\ge\lceil n^3/16\rceil$".

With the same certificate (all coefficients of `N_j(X_0+a,1+b)` nonnegative for all `j`, positive pure power of
`b` in `N_1`), the smallest admissible integer base `X_0(n)` is

| n | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 | 17 | 18 | 19 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| smallest `X_0(n)` | 6 | 13 | 22 | 33 | 47 | 65 | 86 | 111 | 141 | 175 | 214 | 259 | 309 |
| `ceil(n^3/16)` (paper) | 32 | 46 | 63 | 84 | 108 | 138 | 172 | 211 | 256 | 308 | 365 | 429 | 500 |
| `C_n^* n^3` (numerical, `D -> 0`) | 5.85 | 12.4 | 21.1 | 32.4 | 46.7 | 64.3 | 85.5 | 110.7 | 140.3 | 174.5 | 213.7 | 258.2 | 308.4 |

and at `e^{2y_2} = X_0(n) - 1`, `e^D = 1 + 10^{-6}` the exact value of `Delta_2` is negative for each of these
`n`. So for `8 <= n <= 20`: the sequence is convex (and `Delta_1 > 0`) for every pair with
`e^{2y_2} >= X_0(n)`, and it is not convex for some pair with `e^{2y_2} = X_0(n) - 1` (MACHINE-CHECKED, exact);
the integers cannot be lowered. In particular (b) holds with `ceil(n^3/18)`, and the supremum `T_n` of the
values `e^{2y_2}` admitting a non-convex pair satisfies `X_0(n) - 1 < T_n <= X_0(n)`; the numerical values
`C_n^* n^3` of `rem:sharpconvex` lie in these intervals.

Suggested statement of (b): "... for all $y_1>y_2$ with $e^{2y_2}\ge X_0(n)$, where
$X_0(8),\dots,X_0(20)=6,13,22,33,47,65,86,111,141,175,214,259,309$; these integers cannot be lowered."

The paper draws no consequence from (b). The proofs of `thm:explicitH` and `cor:annulus`, with (b) in place of
`thm:convex`, give verbatim: for `8 <= n <= 20`, `NR(n,H)` holds whenever `(sqrt(H+1)+sqrt(H))^2 >= X_0(n)`,
i.e. `H >= (X_0(n)-1)^2/(4X_0(n))`, and for `H = 0` every non-polygonal solution has a point with
`X_0(n)^{-1/2} < |x_j| < X_0(n)^{1/2}`. In numbers: `n = 8`: `H >= 25/24` (the paper's base 32 gives
`H >= 7.51`; `thm:explicitH` with `X_8 = 182` gives `H >= 45.01`); `n = 20`: `H >= 76.76` (base 500: `H >= 124.51`;
`X_20 = 4541`: `H >= 1134.76`).

### 7. `rem:sharpconvex`, lines 804–805 — severity: **minor** (optional clarifications; the statement is correct)

Quoted: "The exponent $3$ cannot be improved by the convexity method: if $0<C<\frac1{18}$ is fixed and $n$ is
large, then for $e^{2y_2}=Cn^3$ and small $D>0$ ...".

(i) "small `D`" means `D << 1/n`: the constant in `O(D^3)` grows with `n`. Example (mpmath, 80 digits):
`n = 1000`, `C = 1/20`: `2 Delta_2/D^2 = -0.6187, -0.6186, -0.6126, +0.0034` for `D = 10^-6, 10^-5, 10^-4, 10^-3`
(`I_2 = -0.618755`).
(ii) "`n` large" depends strongly on `C` near `1/18`, because `I_2 = 6 - 1/(3C) + K(C)/n + ...` with large `K`
(`K = 162, 48, 36` for `C = 0.03, 0.05, 1/18`): the first `n` with `I_2 < 0` is 14, 22, 61, 132 for
`C = 0.03, 0.04, 0.05, 0.053`, and lies in `(500, 700]` for `C = 0.055`. In particular `I_2 > 0` at
`C = 0.05`, `n = 50`.
(iii) The opening sentence speaks of "the convexity method", but the argument concerns the sequence `(d_k)` of
`thm:convex`, i.e. the weight `lambda = phi_m^2` of the pair identity, which `rem:forced` says is not forced.
Say "by Theorem `thm:convex`" or add one sentence on other weights. (Exploration, float64, `D -> 0` only,
`n = 50, 100, 300`: for the power weights `lambda(r) = r^{2g}` the sequence becomes `d_0 = cosh gD`,
`d_k = c_k cosh(L_k + (m-g)D)`. For `g/m in {0.5, 0.8, 0.9, 0.95, 1.05, 1.1, 1.2, 1.5, 2}` it is not convex at
any radius up to `50 n^3`. For `g = m + delta` the limit sequence at infinity has
`I_1 = (6n-10)/n + 4 delta (n^2-n-1)/n` and `I_m = (2/n)(1-2 delta)`, so `-(6n-10)/(4(n^2-n-1)) <= delta <= 1/2`
is necessary, and for `delta = -(6n-10)/(8(n^2-n-1))` and `delta = 1/4` the threshold found is the same as for
`delta = 0`. So power weights do not help. NUMERICAL EVIDENCE, not a claim of the paper.)

No typos found in lines 767–820.

## Checks run

All scripts are in `code/referee/` with prefix `S2-small-n_`; paths are computed from `__file__`. Times are CPU
times of single runs; the machine was shared and at times three to four times slower (where two numbers are
given they are the fastest and the slowest run), so wall-clock times are meaningless. Every run reported here stayed
below three minutes of CPU time except one run of `S2-small-n_thresholds.py 50 100` (181 s; 41 s on the idle machine).
"Exact" = Python integers / `fractions.Fraction`.

| script | what it tests | result | arithmetic |
|---|---|---|---|
| `S2-small-n_lib.py` | my library: `p_k` from `(t+1/t+z+1/z)^m` (asserted equal to (`eq:hk`)); dense bivariate integer polynomials, Kronecker products; `N_j`, `M_j` in `(X,w)` and directly in `(a,b)`; Taylor shift; `Delta_j` from the definition | — | exact |
| `S2-small-n_selftest.py` (2–6 s) | Kronecker vs schoolbook (200 random pairs); `p_k` for `m <= 24`; `N_j/M_j == Delta_j` (definition) for `n = 3..10`, all `j`, 13 rational points each (also `X < 1`, `w < 1`); `M_j` has nonnegative coefficients; shifted construction == Taylor shift, `n = 3..9`, both bases | all pass | exact |
| `S2-small-n_certificate.py 3 7 --both` (0.1 s) | prop (a): coefficients of `N_j(1+a,1+b)` | 0 negative among 36, 183, 548, 1227, 2316 table entries (21, 143, 471, 1101, 2129 nonzero = the counts in the author's log); lowest `b`-power 2 for every `j`; pure powers `b^2, b^3, ...` in `N_1` all positive (coefficient of `b^2`: 192, 291600, 196689920, 95256000000, 38731231123200) | exact |
| `S2-small-n_certificate.py 8 8 --X0 1 --both` | negative control | fails only at `j = 2`: 298 negative coefficients of 1268 nonzero (same numbers as the author's log) | exact |
| `S2-small-n_certificate.py 8 12 --both`, `13 20 --both` (2 s, 108 s), `3 20` (one construction, 8.7 s) | prop (b): `X_0 = ceil(n^3/16)` = 32, 46, 63, 84, 108, 138, 172, 211, 256, 308, 365, 429, 500 | CERTIFIED for every `n = 8..20`; the two constructions give identical tables | exact |
| `S2-small-n_certificate.py n n --X0 X` for the 13 pairs of Issue 6 (0.1–7 s each) | certificate at the minimal bases | all coefficients `>= 0`, pure `b`-power in `N_1` positive, for all 13 | exact |
| `S2-small-n_min_base.py 20` (35 s) | smallest integer base with a certificate, `n = 8..20` (bisection; the property is monotone in `X_0`); exact `Delta_2` at `(X_0-1, 1+10^-6)` | table of Issue 6; at `X_0 - 1` the certificate fails only at `j = 2`, and `Delta_2 < 0` there in all 13 cases | exact |
| `S2-small-n_crosscheck.py` (14–41 s) | (1) `N_j/M_j == Delta_j` (definition) for `n = 11..20`, all `j`, 2 points; `Delta_n = 1/n`, `Delta_{n+1} = 0`. (2) the author's `numerators(n, X0)` == my tables, coefficient by coefficient, `n = 3..10`, `X_0 in {1, ceil(n^3/16)}`, 88 triples, numerators and denominators | all pass | exact |
| `S2-small-n_crosscheck.py author 11 15`, `author 16 18`, `author 19 19`, `author 20 20` (17, 63, 103, 125 s) | the same comparison with the author's polynomials for `n = 11..20`, `X_0 = ceil(n^3/16)` (145 triples) | all identical | exact |
| `code/certify_convexity.py` (author's; default run, and `C 20 20`, 54 s) | reproducibility of the logs | default output identical to `logs/certify_convexity_small_n.log` (timings stripped); `n = 20`: CERTIFIED | exact |
| `S2-small-n_remark_small.py` (1.4 s) | `rem:small`: `h_1, h_2, h_3` for `n = 3, 4`; both factorisations; `e^{L_1} - E`; signs of the factors; all displayed (in)equalities at 4000 rational points; `n = 8` claim; `D^4`-coefficient of `Delta_2` at `y_2 = 0` for `n = 4..12` | all identities True; `n = 8`: `Delta_2 = -1.587059998989351e-14` (exact rational, 121-digit numerator), all `Delta_j > 0` for `n = 7` at the same point; coefficient `26/847 > 0` for `n = 7`, `-43/338 < 0` for `n = 8` | sympy + exact |
| `S2-small-n_sharpconvex.py ABC` (6.6 s) | `I_2` at `X = Cn^3` (table below), exact and mpmath (agree to `< 1e-54`); (`eq:beta`) bounds; `n|c_kb_k^2 - approx|` bounded; `SD_2[c_k(m-k)^2] = (6n-16)/n` exactly; `n|SD_2[4c_k(m-k)s_1/X] - 1/(3C)|` bounded; `(Delta_2 - (D^2/2)I_2)/D^3 -> (1/4) dI_2/dy`, `(L_2 - b_2D)/D^2 -> b_2'/2` | all confirmed | exact + mpmath (60/80 digits) |
| `S2-small-n_sharpconvex.py D` (102 s) | first `n` with `I_2(n, Cn^3) < 0` | `C = 0.02, 0.03, 0.04, 0.05, 0.053`: `n = 10, 14, 22, 61, 132`, exactly one sign change each; `C = 0.055`: between 501 and 700; `C = 1/18`: never for `n <= 3000` (`I_2 = +0.0120` at 3000) | exact (every `n <= 400`), mpmath 50 digits for `n = 500, 700, ..., 2900, 3000` |
| `S2-small-n_thresholds.py` (`7 8 19`: 10 s; `50 100`: 41–181 s, run `50` and `100` separately on a busy machine; `300`: 14 s; `607`: 31 s; `1200`: 74 s) | largest zero of `I_2`; which `I_j` are negative and where; thresholds at fixed `mD`; search for non-convex pairs above `y^*` | table of Issue 2; `I_2 < 0` on the whole of `0 < y_2 < y^*`; for `y_2 > y^*` all `I_j > 0` and no non-convex pair at any tested `D`; `n = 7`: nothing negative | mpmath 40 digits for the roots; float64 for the scans over all `j` |
| `S2-small-n_failing_index.py` (36 s) | table of Issue 1; `j = 2` always among the failing indices; `C_n^*` for every `n = 8..64` | strictly increasing, all `< 1/18` | exact (i),(ii); float64 (iii); mpmath 30 digits (iv) |
| `S2-small-n_endtoend.py` (13–47 s) | `n = 3..7`: `V_H` computed from (`eq:fk`), (`eq:K`), (`eq:V`) (not through `h_k`) at 23 760 points incl. `s = 1/r`, `r/s = 1+10^-6`, `s = 1`, `s = sqrt(H+1)`, all Fejér zeros, `H in {0, 1e-3, 0.1, 1, 10, 1e3}`; (`eq:transfer`); `V_0 >= Delta_1 > 0` | `V_H > 0` always; identity to `1e-29`; convex on a `(y_2,D)` grid for `n <= 7`, not for `n = 8` | mpmath 30/60 digits (evidence only) |
| `S2-small-n_v0_below.py` (4 s) | last sentence of `rem:sharpconvex`: `V_0` on 3050 pairs (`1 <= e^{2y_2} <= n^3/16`, `mD in [0.01, 60]`) and `4n+1` angles incl. the Fejér zeros, `n in {8, 9, 10, 12, 14, 16, 19, 20, 30, 50, 100}`; `W(y, 2 pi l/n)` at 400 radii | `V_0 > 0` at all points, including the 21 866 non-convex pairs; `min V_0/(cosh mD - 1) = 0.81, 0.21, 0.049, 0.0195` over the non-convex pairs for `n = 8, 19, 50, 100`; `W > 0` at all Fejér zeros | float64 (evidence only) |
| `S2-small-n_other_weights.py` (3 s) | exploration for Issue 7 (iii) | see there | float64 |

`I_2` at `e^{2y_2} = Cn^3` (exact rationals, rounded):

| C | n = 50 | n = 100 | n = 300 | n = 1000 | limit `6 - 1/(3C)` |
|---|---|---|---|---|---|
| 0.03 | -2.623474 | -3.693438 | -4.592993 | -4.950428 | -5.111111 |
| 0.05 | **+0.112565** | -0.232594 | -0.511019 | -0.618755 | -0.666667 |
| 1/18 | +0.582228 | +0.324550 | +0.116346 | +0.035806 | 0 |
| 0.06 | +0.904899 | +0.701811 | +0.536817 | +0.472881 | 0.444444 |
| 0.1 | +2.641051 | +2.660574 | +2.666218 | +2.666703 | 2.666667 |

(`n (I_2 - limit)` tends to about 162, 48, 36, 29, 0.1 for the five values of `C`: the convergence is `O(1/n)` as
claimed. The positive entry at `C = 0.05`, `n = 50` is consistent with `C_50^* = 0.0488 < 0.05`.)

Checked by hand (no script needed, but all re-confirmed above):
* `e^{L_k} = w^{-(m-k)}p_k(Xw^2)/p_k(X)`, `cosh mD = (w^{2m}+1)/(2w^m)`; the common denominator of
  `d_{j-1}, d_j, d_{j+1}` is the stated `M_j` in the three cases `j = 1` (term `d_0`), `2 <= j <= m-1`, `j = m`
  (`d_n = 0`, `p_m = 1`); `n = 3` (`m = 2`, `j in {1, 2}`) included.
* `N_m = 2T_{m-1} - 4wB_{m-1} = 2m^2[(1+Xw^2) - w(1+X)]^2 = 2m^2(w-1)^2(Xw-1)^2` (`p_{m-1}(t) = m(1+t)`);
  `Delta_m = (2/n)(cosh L_{m-1} - 1)`, `Delta_n = d_m = 1/n`, `Delta_j = 0` (`j > n`).
* `lem:convex` (coefficient comparison), `prop:criterion` (points at the origin, repeated points, `n' = 1`),
  `def:PC` and the paragraph after it, (`eq:Vcosh`), (`eq:VH`), (`eq:transfer`) for `H = 0` and `H > 0`,
  including the case `Y_H(r) = Y_H(s)`, `r != s`.
* `rem:small`: `h_1 = 4cosh y` (`n = 3`); `h_1 = 3+12cosh^2 y`, `h_2 = 6cosh y` (`n = 4`); `c_k`; all four
  second differences for each `n`; both factorisations; the monotonicity in `u` behind `e^{L_1} >= E`.
* `rem:sharpconvex`: `d_k = c_k + c_kb_k^2D^2/2 + O(D^3)` and `SD[c_k] = 0`;
  `c_kb_k^2 = c_k(m-k)^2 - 4c_k(m-k)s_1/X + R`, `0 <= R <= 4/(C^2(k+1)^2 n) + O(n^{-2})`;
  `SD[u(u-1)^2/n] = (6u-4)/n`, at `u = n-2`: `(6n-16)/n`; `1/2 - 2/3 + 1/4 = 1/12`; `X_n < (3/4)n^3` for all `n`
  (`(3/4)n^3 - X_n = (16n^2-29n+16)/4 > 0`); `I_1 -> 6 + 8/(3C) > 0`, `I_j -> 6 - 8/(C j(j+1)(j+2))` for fixed
  `j >= 2` (also confirmed with mpmath for `j <= 5`, `C in {1/50, 1/100}`, `n = 300, 1000, 3000`).
* Section 10, lines 1107–1110: the second difference of `delta_k` is about `4m^2D/(j^3X)` and the margin is about
  `3D/m`; the orders of magnitude stated there are right.

## What I could not verify

* The statements of the preprints [Shmalo], [Khandhawit] mentioned in `rem:small`.
* For `n > 20`, that the convexity threshold over **all** `D > 0` and all `j` equals the largest zero of `I_2`:
  this rests on float64 scans (all `j`; 300–2000 values of `y_2`, 6–60 separations) and a few mpmath spot
  checks; it is numerical evidence. For `n <= 20` it is rigorous up to the integer part (Issue 6).
* Monotonicity of `C_n^*` beyond `n = 64` (only `n = 100, 300, 607, 1200` checked) and `C_n^* < 1/18` for all
  `n` (only the sampled `n <= 3000`); the limit `1/18` itself is proved only in the sense of the italic statement
  (`liminf C_n^* >= 1/18`), as the paper says (open problem 5).
* "For `n >= 8` and `e^{2y_2}` below the threshold, `V_0` appears to remain positive": my scan is float64 on a
  grid, for eleven values of `n <= 100` only; it is evidence, not a proof, and I did not test larger `n`.
* I did not re-run the author's `B 16` and `C 17 19` runs (only the default run and `C 20 20`); their content
  is covered by my own certificate for the same `n` and bases and by the coefficient-by-coefficient comparison
  of the polynomials.
* Correctness of CPython big-integer arithmetic and of sympy `Poly` is assumed (my implementation uses only the
  former; the author's uses both; the results agree).
* I did not compile the LaTeX source.
