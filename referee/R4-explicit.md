# R4-explicit — referee report on Section 8, "An explicit convexity regime" (`sec:explicit`)

Scope: Lemma `lem:zeros`, Theorem `thm:convex`, Corollary `cor:pairsfar`, Theorem `thm:explicitH`,
Corollary `cor:annulus`, Remark `rem:sharpconvex`, and the existing check `code/check_explicit.py` /
`logs/check_explicit.log`. All paths are relative to the repository root.

**Two versions of the paper are involved; please read this first.**
- **V0** = the imported version (git HEAD; 939 lines; md5 `c4e381cd…`). This is the version I refereed line by
  line. Line numbers below are V0 line numbers (retrievable with `git show HEAD:paper/main.tex`).
- **V1** = the working copy as I last read it on 25 Dec, 21:09 (1009 lines; md5 `92cfa649…`). While I was finishing,
  `paper/main.tex` was being revised; the revisions include the findings of a preliminary version of this
  report (in this file since 20:26). I re-read every change inside Section 8 and the related sentences of
  Sections 1 and 10 in V1. For V1 I cite labels only, because its line numbers were still moving. Nothing later
  than V1 is covered. In V1 the second differences of `thm:convex` are called `Delta_j` (in V0 and in my scripts:
  `D_j`).
- This final report supersedes the preliminary one. New since then: exact polynomial certificates (item C below),
  the status of each issue in V1, Issues 7 and 8, corrected details in "Checks run".

Honesty labels: PROVED (complete written argument, re-derived by me), MACHINE-CHECKED (exact rational/integer
arithmetic, or interval arithmetic at the points stated), NUMERICAL EVIDENCE (floating point or non-interval
multiprecision).

## Verdict

**Correct, with minor fixes.** I found **no error and no gap in `lem:zeros`, `thm:convex`, `cor:pairsfar`,
`thm:explicitH`, `cor:annulus`** (V1 differs from V0 there only by the clarifications of Issues 3–5 and by
notation). The only false statement of the section was the numerical Remark `rem:sharpconvex` of V0 (and the
sentences of Sections 1 and 10 it rested on): for 3 <= n <= 7 the claimed failure of convexity does not occur.
V1 has replaced it by a correct text; two small points remain open (Issues 7, 8).

A. What I checked by hand and found correct (PROVED):

1. **`lem:zeros`.** Szegő (4.3.2) with alpha = beta = k and degree N = m−k gives
   `P_N^{(k,k)}(x) = sum_nu C(m,N−nu) C(m,nu) ((x−1)/2)^nu ((x+1)/2)^(N−nu) = ((x+1)/2)^N p_k((x−1)/(x+1))`
   (C(N+k, N−nu) = C(m, N−nu) = C(m, nu+k)); x ↦ (x−1)/(x+1) is an increasing bijection (−1,1) → (−∞,0);
   deg p_k = N with leading coefficient C(m,k); sum of roots `C(m,k+1)·m/C(m,k) = m(m−k)/(k+1)`;
   `h_k = C(m,k) prod (e^y + a e^(−y))`, `beta_k = sum 2a/(a+e^{2y})`; the two bounds
   (`2a/x − 2a²/x² <= 2a/(a+x) <= 2a/x`, the gap being `2a²/(x(a+x))`, and `sum a² <= s_1²`) hold for all real y;
   coefficient symmetry `C(m,b)C(m,b+k) = C(m,N−b)C(m,N−b+k)` gives `h_k = sum_b coeff·cosh((N−2b)y)`, so h_k' >= 0
   on [0,∞).
2. **`thm:convex`, every line.** `L_k = (m−k)D − delta_k`, `delta_m = 0`, `L_k >= 0`; (`eq:deltabounds`):
   `∫2s_1e^{−2y} = s_1Q`, `∫2s_1²e^{−4y} = s_1²Q_2`, `Q <= min(1,2D)/X`, `Q_2 <= min(1,4D)/(2X²)`; the formulas
   for g_j and eps_j; (`eq:gbound`) `g_j >= D − s_1(j−1)Q/2 >= D(1−m²/X)`, `Theta >= 1 − 1/(2n) >= 5/6`;
   `A_j`: with `s_1(k) = m[(m+1)/(k+1) − 1]` the half second difference is
   `m(m+1)[1/(2j) + 1/(2(j+2)) − 1/(j+1)] = m(m+1)/(j(j+1)(j+2))`; (`eq:epsbound`);
   Step 2: `u_{j−1}+u_{j+1} = 2cosh(L_j − eps_j)cosh g_j` (note `L_j − eps_j = (L_{j−1}+L_{j+1})/2 >= 0`), the case
   eps_j <= 0, the case eps_j > 0 with `∫tanh <= eps_j tanh L_j`, so (`eq:star`) suffices;
   `tanh t >= t − t³/3` (the derivative of the difference is `t² − tanh²t >= 0`), hence
   `log cosh t >= t²/2 − t⁴/12 >= (5/12)t²` on [0,1] (equality at t = 1);
   `(m−j)A_j <= (m−1)m(m+1)/6 < n³/6`, `(m−j)s_1(j)² = m²(m−j)³/(j+1)² <= m²(m−1)³/4 < n⁵/4` (both maximal at j = 1);
   case D <= 1: `eps_j tanh L_j <= (2D²/X)[(m−j)A_j + (m−j)s_1(j)²/X] < D²[1/6 + 1/(8n)] <= (5/24)D² < (125/432)D²
   <= (5/12)Theta²D² <= log cosh(Theta·D) <= log cosh g_j` (1/6 + 1/(8n) = 5/24 exactly at n = 3);
   case D > 1: `g_j >= Theta·D > 5/6`, `log cosh(5/6) = 0.3132 >= 125/432 = 0.2894`,
   `eps_j <= A_1/X + s_1(1)²/(2X²) < 1/(12n) + 1/(32n²) <= 1/32` (equality at n = 3);
   Step 3: `c_{j±1} = c_j ∓ 1/n` gives the decomposition for 2 <= j <= m−1 and, with c_0 = 1, for j = 1 (needs
   m >= 2); `D_m = c_{m−1}u_{m−1} − 2c_m = (2/n)(cosh L_{m−1} − 1)`; `D_n = d_m = 1/n`; `D_j = 0` for j > n.
   **n = 3** (m = 2): the range 2 <= j <= m−1 is empty, Step 2 is used once (j = 1 = m−1, u_2 = 1),
   D_1 = cosh 2D − (4/3)cosh L_1 + 1/3, D_2 = (2/3)(cosh L_1 − 1), D_3 = 1/3: consistent.
3. **`cor:pairsfar`**: the difference identity, the reduction to mapped radii, and the case s = 1/r
   (all L_k = 0, V_0 = cosh(2m log r) − 1 + F_n > 0).
4. **`thm:explicitH`**: `cosh Y_H >= sqrt(H+1)` (AM–GM), `e^Y = cosh Y + sqrt(cosh²Y − 1) >= sqrt(H+1) + sqrt(H) >= 2 sqrt(H)`,
   so `e^{2Y_H(r)} >= 4H >= 2n³`; the two cases with (`eq:transfer`). I re-derived (`eq:transfer`), (`eq:Ylip`),
   (`eq:Vcosh`)/(`eq:VH`), `lem:convex` and the proof of `prop:criterion` (V0 text), on which the theorem depends.
5. **`cor:annulus`**: yes, the proof of `prop:criterion` uses (`eq:pairpos`) only at the pairs (r_i, r_j) with
   i, j in N (nonzero points) and r_i ≠ r_j — once for the sign of the left side of (`eq:pairidentity`), once to
   conclude r_i = r_j from the vanishing of each pair term; pairs with r_i = r_j only need V(r,r,·) = F_n >= 0.
   Hence a non-polygonal solution has two nonzero points with distinct radii and a non-positive pair term, and at
   least one of the two has e^{2Y_H} < 2n³. The H = 0 reformulation is correct.
6. Edge cases: n = 3; k = m (no zeros, s_1(m) = beta_m = delta_m = L_m = 0); j = m−1 (A_{m−1} = 1/(m−1),
   delta_{j+1} = 0); equal mapped radii (treated separately in both proofs); points at the origin (set N of
   `prop:criterion`); the boundaries e^{2y_2} = 2n³ and H = n³/2 (non-strict hypotheses are right, since
   (sqrt(H+1)+sqrt(H))² > 4H and the proof has slack); strict/non-strict signs in the conclusions.

B. Machine confirmation of the proof (MACHINE-CHECKED): every displayed identity and inequality of the proof of
`thm:convex` (54 named checks) holds, in 70-digit interval arithmetic, at n = 3..40, X ∈ {1, 3/2, 50}·2n³ and 17
values of D ∈ [1e−8, 50]; the conclusion holds in exact rational arithmetic at 467 324 second differences
(n = 3..40, X = λ·2n³ for 11 values λ ∈ [1, 1e12], 52 values of D ∈ [1e−8, 50]) and at 2500 random points; zero
failures. Nothing fails just below the threshold either (X = 1.999n³, 1.9n³, 1.5n³, n³, …; see Issue 1).

C. **New: exact certificates on the continuum** (MACHINE-CHECKED; `code/referee/R4-explicit_small_n_certificate.py`).
With X = e^{2y_2}, w = e^D, the second difference D_j equals N_j(X,w)/Den_j(X,w) with integer polynomials and
Den_j > 0. If all coefficients of N_j(X_0 + a, 1 + b) are >= 0, then D_j >= 0 for all X >= X_0 and all D >= 0.
- **n = 3, 4, 5, 6, 7, X_0 = 1: all coefficients are >= 0 for every j** (and N_1 has a positive pure power of b).
  So for 3 <= n <= 7 the sequence (d_k) is convex, with D_1 > 0, **for all y_1 > y_2 >= 0**, and by `lem:convex`
  V_0(e^{y_1}, e^{y_2}, θ) >= D_1 > 0: **PC(n) holds for 3 <= n <= 7** without any reference to the preprints
  (and then NR(n,H) for all H >= 0 by `thm:transfer`, which I did not referee in depth).
- **8 <= n <= 20, X_0 = ceil(n³/16): all coefficients are >= 0 for every j.** So for these n the conclusion of
  `thm:convex` holds for all e^{2y_2} >= ceil(n³/16) and all D > 0 — in particular on the whole range
  e^{2y_2} >= 2n³ of the theorem. This is an independent exact verification of the theorem for n <= 20, and it
  shows that the constant 2 can be replaced by 1/16 for these n.
- Control: for n = 8, X_0 = 1 the certificate fails exactly for j = 2, and D_2 < 0 at (X, w) = (1, 1001/1000) and
  (5, 1001/1000), while all D_j >= 0 at (6, 1001/1000) (the threshold is X = 5.85).

## Issues

Severity as in the task (fatal | gap | minor | typo). No issue of severity "fatal" or "gap" was found.

1. **`rem:sharpconvex` (V0 lines 704–709) — minor: a false numerical statement (in a remark; no theorem uses it).
   RESOLVED in V1; the new text is correct.**
   Quoted (V0): "Numerically (Section sec:open), for $3\le n\le1200$ the sequence $(d_k)$ fails to be convex for
   some pairs as soon as $e^{2y_2}$ drops below a threshold which lies between $10^{-2}n^3$ and $10^{-1}n^3$."
   Why it is wrong: for 3 <= n <= 7 there is no non-convex pair at all (item C; for n = 3, 4 also by hand, see
   Issue 7), although for n = 5, 6, 7 the claimed window [n³/100, n³/10] = [1.25, 12.5], [2.16, 21.6], [3.43, 34.3]
   lies inside the admissible range e^{2y_2} > 1. Section 10 had tested only n ∈ {4, 8, 19, 50, 100, 300, 607, 1200}.
   What is true: for n >= 8 convexity fails for small D below C_n* n³, with (exact arithmetic for n <= 40,
   float for n >= 50)

   | n | 8 | 9 | 10 | 12 | 15 | 19 | 20 | 30 | 40 | 50 | 100 | 300 | 607 | 1200 |
   |---|---|---|----|----|----|----|----|----|----|----|-----|-----|-----|------|
   | C_n* | 0.01142 | 0.01698 | 0.02109 | 0.02701 | 0.03281 | 0.03765 | 0.03855 | 0.04426 | 0.04710 | 0.0488 | 0.0522 | 0.0544 | 0.0550 | 0.0553 |

   always at the index j = 2 and at D → 0; above C_n* n³ no failure at any D was found (exact, 6 values of X and 52
   of D for each 8 <= n <= 40; certified on the continuum above n³/16 for n <= 20).
   V1 text: "The exponent 3 cannot be improved by the convexity method: if 0 < C < 1/18 is fixed and n is large,
   then for e^{2y_2} = Cn³ and small D > 0 the sequence (d_k) … is not convex", with proof, followed by the numerical
   paragraph restricted to n >= 8. I checked the new proof: `Delta_2 = (D²/2)I_2 + O(D³)`,
   `I_2 = c_1b_1² − 2c_2b_2² + c_3b_3²`; `c_kb_k² = c_k(m−k)² − 4c_k(m−k)s_1(k)/X + O(1/n)` follows from (`eq:beta`)
   (the neglected terms are `4c_k(m−k)s_1²/X² = O(1/n)` and `beta_k² = O(n^{−2})`); the second difference of
   `(n−k)(n−1−k)²/n` at k = 2 is `(6n−16)/n`; `(4/C)(1/2 − 2/3 + 1/4) = 1/(3C)`. PROVED. Exact confirmation:
   I_2 at X = n³/20 is +0.257, −0.233, −0.437, −0.549 for n = 40, 100, 200, 400 (limit −2/3); at X = n³/18 it is
   +0.689, +0.325, +0.171, +0.088 (limit 0); at X = n³/17 it is +0.913, +0.607, +0.478, +0.408 (limit 1/3).
   (A copy of V1 at 21:06 had "(1 − 2/3 + 1/4)" in this computation; it was already corrected to
   "(1/2 − 2/3 + 1/4)" at 21:07.)
   Residual, typo-level: "for $8\le n\le1200$" should name the values of n that were tested (all 8 <= n <= 40 in
   exact arithmetic here; 50, 100, 200, 300, 607, 1200 in floating point); "(1+O(k/n))" is "(1+O((k+1)/n))".

2. **`sec:open`, paragraph "Convexity threshold" (V0 lines 891–895); Introduction (V0 line 133); V0 line 911 —
   minor. (Outside my assigned part; reported because these are the source of Issue 1 and describe the existing
   check.) RESOLVED in V1 except for Issue 8.**
   Quoted (V0): "… was convex for all tested pairs with $y_2\ge y_n^*$ and not convex for some pair below, where
   $e^{y_n^*}/n^{3/2}\in[0.11,0.32]$. A separate check with $50$-digit arithmetic at $e^{2y_2}=2n^3$ ($n\le120$,
   $D\in[10^{-6},8]$) confirmed every inequality in the proof"; "In this range the coefficient sequence is not
   convex."; "For $e^{2y_2}\ll n^3$ the sequence $(d_k)$ is not convex."
   Why: (a) for n = 4 there is no non-convex pair; `convex_threshold` in `code/scout_regimes.py` returns the bottom
   grid point (y* = 0.050) when nothing fails, and e^{0.05}/8 = 0.131 falls into the quoted interval by accident
   (I re-ran it). (b) The upper end 0.32 is a grid artefact (grid ratio 1.047, i.e. steps of 0.45 in y near
   y = 9.5); the true values are 0.107 … 0.235. (c) `code/check_explicit.py` (re-run: output identical to the
   log) tests nine values of n, twelve of D, only X = 2n³; it checks (`eq:deltabounds`), g_j >= Theta·D,
   (`eq:epsbound`), the conclusion of Step 2, the slack in (`eq:star`) and the final D_j — not the bound
   tanh L_j <= min(1,(m−j)D), the two numerical chains of Step 2, the identity for A_j, or the decompositions of
   Step 3; it is non-interval, with an absolute tolerance 1e−35 (adequate); what it checks, it checks correctly.
   (d) "In this range [s² < 2n³] the coefficient sequence is not convex" is false as a blanket statement.
   V1: the paragraph now lists n ∈ {8, 19, 50, 100, 300, 607, 1200}, gives bisection values 0.107, 0.194, 0.221,
   0.228, 0.233, 0.2345, 0.235 (mine: 0.1069, 0.1940, 0.2209, 0.2285, 0.2333, 0.2345, 0.2351 — agreement) and
   describes the 50-digit check accurately; the two other sentences were rewritten.

3. **`thm:explicitH` (V0 lines 686–687), `cor:pairsfar` (V0 line 675) — minor (one clause missing). RESOLVED in V1.**
   Quoted (V0): "If $Y_H(r)\ne Y_H(s)$, the first term on the right of \eqref{eq:transfer} is positive by
   Theorem thm:convex". `thm:convex` is stated for y_1 > y_2; when Y_H(r) < Y_H(s) one needs
   V_0(a,b,θ) = V_0(b,a,θ), which is immediate from (`eq:V`) but was not stated. V1 states the symmetry after
   (`eq:Vcosh`) and invokes it in both proofs.

4. **Proof of `thm:convex`, Step 3 (V0 line 662) — minor (justification implicit). RESOLVED in V1.**
   Quoted (V0): "the first bracket being positive since $0\le L_0=mD-\delta_0<mD$". This needs delta_0 > 0, which
   holds because beta_0 > 0 by the identity in (`eq:beta`) (p_0 has m >= 2 zeros). V1 adds exactly this.

5. **`lem:zeros` (V0 lines 574–582, 593–594) — typo. RESOLVED in V1.** The range 0 <= k <= m was not in the
   statement, and for k = m (N = 0) "the quotient of the coefficients of t^{N−1} and t^N" is void. V1 adds both.

6. **Notation overload in Sections 7–9 — typo (cosmetic). Mostly RESOLVED in V1** (the rectangle and the
   exceptional set are now calligraphic, the line bundles are O(k), the power sums nu_k, the second differences
   Delta_j). Still overloaded, harmlessly: `N` (the degree m−k in `lem:zeros`; the index set in `prop:criterion`),
   and `delta_k`, `epsilon_j` of Section 8 next to the parameters `delta`, `eps` of Section 7.

7. **`rem:sharpconvex` and `sec:open` in V1 — minor (assertion without argument; the statement is true and can be
   strengthened). OPEN.**
   Quoted (V1): "For $3\le n\le7$ no non-convex pair was found, and for $n=3,4$ convexity for all $y_1>y_2\ge0$ is
   elementary."; in `sec:open`: "For $3\le n\le7$ no non-convex pair was found (for $n=3$ … elementary, since
   $h_1=4\cosh y$ and $h_2=1$; thus $\PC(3)$ holds)". For n = 4 no argument is given anywhere in the paper.
   Either supply it — n = 4: h_2 = 6cosh y, h_1 = 3 + 12cosh²y; with rho = cosh y_1/cosh y_2 = e^{L_2} > 1 and
   C = cosh y_2 >= 1, `e^{L_1} = (1+4rho²C²)/(1+4C²)` is increasing in C, so `e^{L_1} >= E := (1+4rho²)/5 >= 1` and
   `4D_2 = 3cosh L_1 + 1 − 4cosh L_2 >= (3/2)(E+1/E) + 1 − 2(rho+1/rho) = (rho−1)²(48rho³+16rho²+48rho−20)/(50·E·rho) >= 0`;
   `D_1 >= cosh 3D − (3/2)cosh 2D + 1/2 = (c−1)(4c²+c−2) > 0` with c = cosh D (using 0 <= L_1 <= 2D, cosh L_2 >= 1);
   D_3 = (1/2)(cosh L_2 − 1) >= 0, D_4 = 1/4 (n = 3: `D_1 >= cosh 2D − (4/3)cosh D + 1/3 = (2/3)(3c+1)(c−1) > 0`,
   D_2 = (2/3)(cosh L_1 − 1), D_3 = 1/3) — or, better, replace both sentences by the certified statement of item C:
   "for 3 <= n <= 7 the sequence (d_k) is convex, with Delta_1 > 0, for all y_1 > y_2 >= 0 (exact computation: after
   the substitution e^{2y_2} = 1 + a, e^D = 1 + b the numerators of all Delta_j have nonnegative integer
   coefficients); hence PC(n) holds for n <= 7."

8. **Introduction, "What is not proved", in V1 — minor (imprecise). OPEN. (Outside my assigned part.)**
   Quoted (V1): "numerically, for every $n\ge8$ the coefficient sequence fails to be convex when $s^2$ is below
   about $n^3/18$ and $r/s$ is close to $1$." The threshold is C_n* n³ with C_n* = 0.0114 (n = 8), 0.0376 (n = 19),
   0.0522 (n = 100); it only tends to 1/18. For n = 8 and 5.85 < s² < n³/18 = 28.4 the sequence is convex for every
   D on all exact grids. Also "for every n >= 8" is tested for 8 <= n <= 40 and six larger n, and proved only for
   large n (`rem:sharpconvex`). Suggested: "… fails to be convex when $s^2<C_n^*n^3$ and $r/s$ is close to $1$, where
   $C_n^*$ increases from about $0.011$ $(n=8)$ towards $\frac1{18}$ (Remark rem:sharpconvex)".

Remarks that are not errors:
- `thm:explicitH` holds under the slightly weaker hypothesis sqrt(H+1) + sqrt(H) >= sqrt(2n³), i.e.
  H >= n³/2 − 1/2 + 1/(8n³). With a convexity theorem down to e^{2y_2} >= n³/16 (true for n <= 20 by item C,
  plausible for all n since sup C_n* appears to be 1/18) the same proof would give H >= n³/64.
- In all 37 791 tested cases (n, X >= 2n³, D, j) one has eps_j > 0, so the branch "eps_j <= 0" of Step 2 never
  occurred; the proof correctly covers both branches.
- `cor:annulus` can be stated for a pair: a non-polygonal solution has two nonzero points of distinct radii, one
  of which satisfies e^{2Y_H} < 2n³.

## Checks run

All scripts are in `code/referee/`, compute paths from `__file__`, and stay under 3 minutes (times vary with load).

| Script | What it tested | Result | Arithmetic |
|---|---|---|---|
| `R4-explicit_lemma_zeros.py` | m = 1..8, all k: Szegő (4.3.2) as quoted vs sympy `jacobi`, Rodrigues' formula, the 2F1 sum; `P_N^{(k,k)}(x) = ((x+1)/2)^N p_k((x−1)/(x+1))`; h_k = [w^k](2cosh y + w + 1/w)^m; beta_k = 2N − 2t p_k'/p_k. m = 1..40, all k: Sturm count (exactly N roots, all in (−∞,0), squarefree), leading coefficient, sum of roots (also the paper's expression), palindromy, (`eq:beta`) at 14 rational e^{2y} ∈ [1e−3, 1e9], sum a² <= s_1² | 0 failures (8 s) | exact (sympy / Fractions) |
| `R4-explicit_exact_convexity.py A` | Conclusion of `thm:convex`: all D_j, j = 1..n, for n = 3..40, X = λ·2n³, λ ∈ {1, 1+1e−9, 1.01, 1.1, 1.5, 2, 5, 20, 1e3, 1e6, 1e12}, 52 values of D ∈ [1e−8, 50] (X, e^D rational, so each D_j is an exact rational) | 467 324 second differences in 21 736 triples: all >= 0, D_1 > 0 (97 s) | exact |
| `R4-explicit_exact_convexity.py B` | Below the threshold: X = C n³, 30 values of C from 1.999 down to 0.001 (only X > 1), same D grid | n = 3..7: convex at every tested point; n = 8..40: first negative D_j at C = 0.011 (n = 8) … 0.042 (n = 26..40), always j = 2, and at every smaller tested C (52 s) | exact |
| `R4-explicit_exact_random.py` | 2500 random triples (n <= 40, X >= 2n³, D log-uniform in [1e−8, 50]); n ∈ {50, 64, 80, 100, 128, 160, 200} at X = 2n³, 8 values of D; n = 3..40 at X = 2n³·1e30 | 0 failures (33 s) | exact |
| `R4-explicit_proof_steps.py` | 54 named checks: every identity and inequality of the proof of `thm:convex` ((`eq:deltabounds`) both sides and the bounds on Q, Q_2; g_j, eps_j; (`eq:gbound`) in three links; A_j; (`eq:epsbound`); sum-to-product identity; tanh L_j <= min(1,(m−j)D); the tanh-integral step; (`eq:star`); both numerical chains with all constants; Step 3 for 2 <= j <= m−1, j = 1, j = m, j = n; `lem:convex` identity and V_0 >= D_1 on θ-grids for n <= 12) at n = 3..40, X ∈ {1, 1.5, 50}·2n³, 17 values of D incl. 0.999, 1, 1.001; rational side conditions for n = 3..3000 | 0 failed, 0 undecided; 7 956 instances of the calculus fact "∫tanh <= eps·tanh L" with L_j >= 40 skipped as numerically unresolvable (35–90 s) | interval arithmetic (mpmath `iv`, 70 digits) + exact Fractions |
| `R4-explicit_small_n_certificate.py` (default; `B 16`; `C 17 19`; `C 20 20`) | Polynomial certificates of item C: nonnegativity of all coefficients of N_j(X_0+a, 1+b); cross-checks of N_j/Den_j against the definition (exact) and against (`eq:hk`) (mpmath) at random points | n = 3..7 with X_0 = 1: certified; n = 8..16 with X_0 = 2n³, ceil(n³/10), ceil(n³/16): certified; n = 17..20 with X_0 = ceil(n³/16): certified; control n = 8, X_0 = 1: fails for j = 2 only, with explicit negative values (2 s; 148 s; 119 s; 67 s) | exact (integer polynomials, sympy) |
| `R4-explicit_threshold.py` | Infinitesimal criterion I_j(X) (240 X per n, bisection) for n = 3..40; finite-D scan just above the threshold; sympy factorisations for n = 3, 4; float thresholds up to n = 1200 via `code/nrcore.py` | table in Issue 1; n <= 7: no failure; no finite-D failure above the infinitesimal threshold (76–98 s) | exact for n <= 40; float for n >= 50 |
| `R4-explicit_small_n.py` | n = 3..8: all D_j on 181 × 90 pairs (X = 1 and y_2 geometric in [1e−4, ½log(2n³)]; D ∈ [1e−6, 40]) | n = 3..7: 0 of 16 290 pairs non-convex; n = 8 (control): 10 874 non-convex (11 s) | exact |
| `R4-explicit_transfer_explicitH.py` | V_H computed directly from (`eq:fk`), (`eq:K`), (`eq:V`) vs the right side of (`eq:transfer`); f_k = r^m h_k(Y_H); bracket > 0; e^{2Y_H} >= (sqrt(H+1)+sqrt H)² >= 4H with minimum at r = sqrt(H+1); V_H >= D_1 + bracket > 0 on 5n angles (incl. the Fejér zeros) for H ∈ {n³/2, n³/2·(1+1e−6), n³, 5n³, 1e6·n³}, n ∈ {3,4,5,6,8,11,16,24}, 14 pairs each incl. s = (H+1)/r and r/s − 1 = 1e−7; `cor:pairsfar` cases; annulus bookkeeping | 0 failures; max relative error of the identities 7.5e−59 (23 s) | mpmath 60 digits (not interval) |
| `R4-explicit_float_sweep.py` | n = 3..40, H = n³/2 and 3n³: 4000 random pairs each (half with nearly equal radii), 8n angles: V_H > 0, sequence convex, e^{2Y} >= 2n³; H = 0 with both points far from the unit circle | all positive (smallest printed V/cosh(m log r/s): 3.7e−10, at nearly equal radii), no non-convex sequence (19 s) | float64 only |
| `R4-explicit_solution_search.py` | End-to-end attempt to falsify `thm:explicitH`: random least-squares searches for solutions of E_1 = … = E_m = 0 from the multinomial formula (no pair kernel), n = 3..6, H ∈ {n³/2, 2n³}, 160–240 starts each (incl. coinciding and nearly zero points); control at H = 0 | every converged run (at least 98.7 % of the starts) is a regular n-gon; 0 non-polygonal solutions (55 s) | float64 only |
| `code/check_explicit.py` (existing) | re-run | output identical to `logs/check_explicit.log` (21 s); coverage as in Issue 2(c) | mpmath 50 digits (not interval) |
| `code/scout_regimes.py::convex_threshold` (existing) | re-run for the 8 values of n of V0 | reproduces [0.11, 0.32]; n = 4 → bottom of the grid | float64 |
| inline exact check | I_2 at X = n³/20, n³/18, n³/17 for n = 40, 100, 200, 400 (proof in V1 `rem:sharpconvex`) | values in Issue 1, consistent with the limit 6 − 1/(3C) | exact |

By hand: every item of list A; n = 3 example at X = 54, D = 1 (delta_1 = 0.015846 lies between
s_1Q − s_1²Q_2 = 0.015844 and s_1Q = 0.016012); the n = 3 and n = 4 computations of Issue 7 (factorisations also
with sympy).

## What I could not verify

- The equation and theorem numbers in Szegő's book ((4.3.2), Theorem 3.3.1) were not compared with the book (no
  library or web access in this task). The formula itself was verified against three independent definitions of
  the Jacobi polynomials (m <= 8) and the statement on the zeros by Sturm sequences (m <= 40); for general m it
  rests on the classical theorem on zeros of orthogonal polynomials (weight (1−x²)^k on [−1,1], k >= 0), which
  applies.
- `thm:convex` for n > 20 rests on the written proof, which I checked line by line; the machine checks for
  n > 20 are at grid and random points (n <= 40 densely, n <= 200 sparsely), not on a continuum. For n <= 20 the
  conclusion is certified exactly on the whole range (item C).
- `thm:explicitH` and `cor:annulus` depend on `lem:reduction`, `prop:criterion`, `lem:convex`, `thm:transfer`,
  which belong to other referees; I re-derived them (V0 text) and spot-checked them numerically but did not
  referee them at the depth of Section 8.
- "Convexity fails exactly below C_n* n³" (n >= 8) is a statement about exact values on grids (plus the
  certificates above n³/16 for n <= 20); the values of C_n* for n >= 50 are floating point; that C_n* → 1/18 is
  proved only in the direction "not convex below", the other direction is numerical.
- The solution search and the float sweep are floating-point evidence only.
- The other numerical claims of Section 10 (positivity of V_0 and Ω, T_n, the near-diagonal expansion), the new
  sentence in `sec:open` that the bound in (b) is positive "whenever e^D >= 3", and the bibliographic details
  were not checked.
- Any change made to `paper/main.tex` after V1 (25 Dec, 21:09).
